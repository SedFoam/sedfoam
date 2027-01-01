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
    Mesh update (motion, topology change, overset) at the beginning of the
    time step, and reconstruction of the phase fluxes on the new mesh.

    Flux convention on a moving mesh (as in pimpleFoam): outside the pressure
    corrector phia, phib and phi are relative to the mesh motion; they are
    used as such for the transport terms (alpha, momentum, granular
    temperature, turbulence...). The absolute fluxes are used for the
    pressure equation, the drag coupling and div(U).

    On a static mesh (no dynamicMeshDict), mesh.changing() is false and this
    file does nothing.

    This file is inside the \dir solver directory
\*---------------------------------------------------------------------------*/

mesh.controlledUpdate();

if (mesh.changing())
{
    if (oversetMesh)
    {
        #include "setCellMask.H"
        #include "setInterpolatedCells.H"
    }

    // Hydrostatic pressure on the new cell centres
    gh = gravity & mesh.C();

    // Cell indices are renumbered by topology changes
    if (mesh.topoChanging())
    {
        // Fields which are not mapped by the mesh (not registered, their
        // name being already in use): granular stress models and viscosity
        // of the phase transport models (both named "nu", same value since
        // read from the same transportProperties entries)
        kineticTheory.topoChange();
        granularRheology.topoChange();
        topoChangeField(const_cast<volScalarField&>(phaseaTransport.nu()()));
        topoChangeField(const_cast<volScalarField&>(phasebTransport.nu()()));
        phaseaTransport.correct();
        phasebTransport.correct();

        setRefCell
        (
            p,
            p_rbgh,
            mesh.solutionDict().subDict("PIMPLE"),
            pRefCell,
            pRefValue
        );
    }

    // Absolute phase fluxes from the (mapped) face velocities
    if (oversetMesh)
    {
        // Update Uf on the new calculated-interpolated faces
        surfaceScalarField faceMaskOld
        (
            localMin<scalar>(mesh).interpolate(cellMask.oldTime())
        );
        Ufa() *= faceMaskOld;
        Ufb() *= faceMaskOld;
        Ufa() += (1 - faceMaskOld)*fvc::interpolate(Ua);
        Ufb() += (1 - faceMaskOld)*fvc::interpolate(Ub);
    }
    phia = mesh.Sf() & Ufa();
    phib = mesh.Sf() & Ufb();

    // Velocity BCs on the moving walls (e.g. movingWallVelocity) evaluated
    // on the new mesh, and consistent boundary fluxes
    correctUphiBCs(Ua, phia);
    correctUphiBCs(Ub, phib);
    // Fluxes consistent across the cyclicAMI interfaces
    if (cyclicAMIMesh && consistentAMIFlux)
    {
        makeAMIFluxConsistent(phia);
        makeAMIFluxConsistent(phib);
    }
    // Mixture velocity (calculated BCs) consistent with the new wall velocities
    U = alpha*Ua + beta*Ub;
    {
        surfaceScalarField alphaf(fvc::interpolate(alpha));
        phi = alphaf*phia + (scalar(1) - alphaf)*phib;
    }

    if (correctPhi)
    {
        #include "correctPhiSed.H"
    }

    // Make the fluxes relative to the mesh motion
    fvc::makeRelative(phia, Ua);
    fvc::makeRelative(phib, Ub);
    fvc::makeRelative(phi, U);

    if (oversetMesh)
    {
        phia *= faceMask;
        phib *= faceMask;
        phi *= faceMask;
    }

    if (checkMeshCourantNo && mesh.moving())
    {
        #include "meshCourantNo.H"
    }
}

// ************************************************************************* //
