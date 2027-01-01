/*---------------------------------------------------------------------------*\
Copyright (C) 2015 Cyrille Bonamy, Julien Chauchat, Tian-Jian Hsu
                   and contributors

License
    This file is part of SedFOAM.

    SedFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    SedFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with SedFOAM.  If not, see <http://www.gnu.org/licenses/>.

Description
    Fields needed by dynamic meshes:
    - face velocities Ufa and Ufb (only for a dynamic mesh): they are used to
      rebuild the absolute fluxes after a mesh change (motion or topology
      change) and for the ddt flux correction on a moving mesh;
    - overset masks cellMask, faceMask and interpolatedCells. They are only
      computed from the overset stencil when the mesh is an overset mesh
      (dynamicOversetFvMesh). Otherwise they are uniform (= 1), no stencil is
      built and no oversetInterpolation dictionary is required in fvSchemes.

    This file is inside the \dir solver directory
\*---------------------------------------------------------------------------*/

// Overset mesh?
const bool oversetMesh(isA<oversetFvMeshBase>(mesh));

// cyclicAMI patches? (fluxes made consistent across the AMI interfaces, see
// consistentAMIFlux.H and the PIMPLE switch consistentAMIFlux)
const bool cyclicAMIMesh(hasCyclicAMI(mesh));

if (mesh.dynamic())
{
    Info<< "Dynamic mesh: " << mesh.type()
        << (oversetMesh ? " (overset)" : "") << nl << endl;
}

autoPtr<surfaceVectorField> Ufa;
autoPtr<surfaceVectorField> Ufb;

if (mesh.dynamic())
{
    Info<< "Constructing face velocities Ufa and Ufb\n" << endl;

    Ufa.reset
    (
        new surfaceVectorField
        (
            IOobject
            (
                "Ufa",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            fvc::interpolate(Ua)
        )
    );

    Ufb.reset
    (
        new surfaceVectorField
        (
            IOobject
            (
                "Ufb",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            fvc::interpolate(Ub)
        )
    );
}

if (oversetMesh)
{
    // Add solver-specific interpolations
    wordHashSet& nonInt =
        const_cast<wordHashSet&>(Stencil::New(mesh).nonInterpolatedFields());
    nonInt.insert("surfaceIntegrate(phia)");
    nonInt.insert("surfaceIntegrate(phib)");
    nonInt.insert("cellMask");
    nonInt.insert("cellDisplacement");
    nonInt.insert("interpolatedCells");
    nonInt.insert("cellInterpolationWeight");
}

// Mask field for zeroing out contributions on hole cells
volScalarField cellMask
(
    IOobject
    (
        "cellMask",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    scalar(1),
    dimless,
    fvPatchFieldBase::zeroGradientType()
);

surfaceScalarField faceMask
(
    "faceMask",
    localMin<scalar>(mesh).interpolate(cellMask)
);

// Mask field for interpolated cells
volScalarField interpolatedCells
(
    IOobject
    (
        "interpolatedCells",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    scalar(1),
    dimless,
    fvPatchFieldBase::zeroGradientType()
);

if (oversetMesh)
{
    #include "setCellMask.H"
    #include "setInterpolatedCells.H"
}

// ************************************************************************* //
