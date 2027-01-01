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
    Correct the ABSOLUTE mixture flux phi after a mesh change so that it is
    divergence free (pcorr equation, solver "pcorr" in fvSolution). The same
    flux correction is applied to both phase fluxes, so that the relative
    flux phia - phib is unchanged and phi = alphaf*phia + betaf*phib holds.

    Non-overset meshes use the standard OpenFOAM CorrectPhi. Overset meshes
    use one pressure reference per mesh zone, in a calculated cell.

    This file is inside the \dir solver directory
\*---------------------------------------------------------------------------*/

{
    // Pressure-like correction: dimensions of p_rbgh, rAUf = 1 s m3/kg
    const dimensionedScalar rAUf("rAUf", dimTime/dimDensity, 1.0);

    surfaceScalarField phi0("phi0", phi);

    if (!oversetMesh)
    {
        CorrectPhi
        (
            U,
            phi,
            p_rbgh,
            rAUf,
            geometricZeroField(),
            pimple
        );
    }
    else
    {
        wordList pcorrTypes
        (
            p_rbgh.boundaryField().size(),
            fvPatchFieldBase::zeroGradientType()
        );

        forAll(p_rbgh.boundaryField(), patchi)
        {
            if (p_rbgh.boundaryField()[patchi].fixesValue())
            {
                pcorrTypes[patchi] = fixedValueFvPatchScalarField::typeName;
            }
        }

        volScalarField pcorr
        (
            IOobject
            (
                "pcorr",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar(p_rbgh.dimensions(), Zero),
            pcorrTypes
        );

        if (pcorr.needReference())
        {
            fvc::makeRelative(phi, U);
            adjustPhi(phi, U, pcorr);
            fvc::makeAbsolute(phi, U);
        }

        mesh.setFluxRequired(pcorr.name());

        // One reference cell per zone, in a calculated cell
        const cellCellStencilObject& overlap = Stencil::New(mesh);
        const labelList& cellTypes = overlap.cellTypes();
        const labelIOList& zoneIDs = overlap.zoneID();

        const label nZones = gMax(zoneIDs) + 1;
        labelList refCells(nZones, -1);

        forAll(zoneIDs, celli)
        {
            const label zonei = zoneIDs[celli];
            if
            (
                refCells[zonei] == -1
             && cellTypes[celli] == cellCellStencil::CALCULATED
            )
            {
                refCells[zonei] = celli;
            }
        }

        DynamicList<label> validCells(nZones);
        for (const label celli : refCells)
        {
            if (celli != -1)
            {
                validCells.append(celli);
            }
        }

        while (pimple.correctNonOrthogonal())
        {
            fvScalarMatrix pcorrEqn
            (
                fvm::laplacian(rAUf, pcorr) == fvc::div(phi)
            );

            pcorrEqn.setReferences(validCells, scalar(0), true);

            const dictionary& d =
                mesh.solver(pcorr.select(pimple.finalInnerIter()));

            // Bypass the overset interpolation
            mesh.fvMesh::solve(pcorrEqn, d);

            if (pimple.finalNonOrthogonalIter())
            {
                phi -= pcorrEqn.flux();
            }
        }
    }

    // Same correction for both phases (phia - phib unchanged)
    surfaceScalarField dPhi(phi - phi0);
    phia += dPhi;
    phib += dPhi;
}

// ************************************************************************* //
