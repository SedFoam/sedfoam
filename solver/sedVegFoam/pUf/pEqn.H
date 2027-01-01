/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011-2016 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Description
    This file is in the \dir pUf directory

\*---------------------------------------------------------------------------*/
{
    word schemeA("div(alpha,nu)");

    // Compute volume fraction of phase a and b at cell faces
    surfaceScalarField alphaf(fvc::interpolate(alpha));
    surfaceScalarField alphaVegf(fvc::interpolate(alphaVeg));
    surfaceScalarField betaf(scalar(1.0) - alphaf - alphaVegf);

    // Compute inverse matrix for momentum balance of phase a and b
    //     at cell centers
    volScalarField rUaA(1.0/UaEqn.A());
    volScalarField rUbA(1.0/UbEqn.A());

    // Interpolate inverse matrix for momentum balance of phase a and b
    //     at cell faces
    surfaceScalarField rUaAf(fvc::interpolate(rUaA));
    surfaceScalarField rUbAf(fvc::interpolate(rUbA));

    // limiter for the explicit stress terms to avoid numerical instability and
    // too strong limitation on the time step
    volScalarField nuFraExp(nuFra);
    nuFraExp.min(nuMaxExp);
    nuFraExp.correctBoundaryConditions();

    // interpolate 1/(alpha+alphaSmall) on the faces
    surfaceScalarField oneOverAlpha
    (
        fvc::interpolate
        (
            scalar(1.0)/(alpha+alphaSmall),
            "interpolate(oneoveralpha)"
        )
    );

    // local Schmidt number
    if (SUSlocal)
    {
        volScalarField ustar
        (
            sqrt(mag(beta*nuEffb*(fvc::grad(Ub)+gradUbT)))
        );
        SUStilde = scalar(1.0) + scalar(2.0)*pow(Ufall/(ustar+Usmall), 2);
        SUStilde.min(scalar(3.0));
        SUS = SUStilde;

        Info<<"ustarmax"<<max(ustar).value()<<endl;
    }

    // PIMPLE algorithm loop
    while (pimple.correct())
    {
        // Compute predicted velocity of phase a and b at cell centers
        volVectorField HabyA(Ua);
        HabyA = rUaA*UaEqn.H();
        volVectorField HbbyA(Ub);
        HbbyA = rUbA*UbEqn.H();

        // overset: interpolated HbyA on the calculated-interpolated faces
        if (oversetMesh && massFluxInterpolation)
        {
            #include "interpolatedFaces.H"
        }

        // Momentum flux at the cell faces for phase a
        surfaceScalarField phiDraga
        (
          // grad(pa)
          - (oneOverAlpha/rhoa*fvc::snGrad(pa))*rUaAf*mesh.magSf()
          // grad(Pf)
          - (oneOverAlpha/rhoa*fvc::snGrad(pff))*rUaAf*mesh.magSf()
          // diagonal part of stress
          + (oneOverAlpha/rhoa*fvc::snGrad(lambdaUa*tr(gradUaT)))
           *rUaAf*mesh.magSf()
          // diagonal part of stress 2
          - (
                scalar(2.0/3.0)*oneOverAlpha
               *fvc::snGrad((alpha+alphaSmall)*(CtIso*sqr(Ct)*turbulenceb->k()
              + nuEffa*tr(gradUaT) + spherSigmaSGSa))
            )
           *rUaAf*mesh.magSf()
          - (scalar(2.0/3.0)*oneOverAlpha*fvc::snGrad(nuFraExp*tr(gradUaT)))
           *rUaAf*mesh.magSf()
          // stress part 3
          + rUaAf*(oneOverAlpha
           *fvc::interpolate
            (
                fvc::div((alpha+alphaSmall)*nuEffa*gradUaT, schemeA)
            )
          & mesh.Sf())
          + rUaAf*(oneOverAlpha
           *fvc::interpolate(fvc::div(nuFraExp*gradUaT, schemeA)) & mesh.Sf())
          // gravity
          + rUaAf
           *(
               (1.0-rhob/rhoa)*(gravity & mesh.Sf())
            )
          // mean pressure gradient
          + rUaAf*((gradPOSC/(tilt*rhob +(1.0-tilt)*rhoa)) & mesh.Sf())
        );
    if (not SUSaniso)
    {
        // turbulent suspension term
        phiDraga += -(fvc::interpolate(SUS*(K/rhoa)*turbulenceb->nut()
                   *(beta/(alpha + alphaSmall)))
                   *fvc::snGrad(alpha))*rUaAf*mesh.magSf();
    }

        // Momentum flux at the cell faces for phase b
        surfaceScalarField phiDragb
        (
        // drag modification to account for particle fluctuations
        // -phiTempb
            // diagnoal part of stress
          - (fvc::interpolate(scalar(2.0)/(beta*scalar(3.0)))
           *fvc::snGrad(((nuEffb*tr(gradUbT) + spherSigmaSGSb))*beta))
           *rUbAf*mesh.magSf()
          // stress part 3
          + rUbAf*(fvc::interpolate(scalar(1.0)/beta)
           *fvc::interpolate
            (
                fvc::div(beta*nuEffb*gradUbT, schemeA)) & mesh.Sf()
            )
          // driving force
          + rUbAf*((gradPOSC/rhob) & mesh.Sf())
          // Convective acceleration for 1D non-uniform simulation
          - rUbAf*fvc::interpolate(neg(alpha-0.3))*((gradConvAcc/rhob)
            & mesh.Sf())
        );
    if (not SUSaniso)
    {
        // turbulent suspension term
        phiDragb += fvc::interpolate(SUS*(K/rhob)*
                        turbulenceb->nut())*fvc::snGrad(alpha)
                        *rUbAf*mesh.magSf();
    }
        //    fvOptions.makeRelative(phiHabyA);
        //    fvOptions.makeRelative(phiHbbyA);

        // Fix for gravity on outlet boundary.
        forAll(p_rbgh.boundaryField(), patchi)
        {
             if (isA<zeroGradientFvPatchScalarField>
                 (p_rbgh.boundaryField()[patchi]))
             {
                 phiDraga.boundaryFieldRef()[patchi] = 0.0;
                 phiDragb.boundaryFieldRef()[patchi] = 0.0;
             }
             if (isA<symmetryFvPatchScalarField>
                 (p_rbgh.boundaryField()[patchi]))
             {
                 phiDraga.boundaryFieldRef()[patchi] = 0.0;
                 phiDragb.boundaryFieldRef()[patchi] = 0.0;
             }
             if (p_rbgh.boundaryField().types()[patchi] ==
                 "symmetryPlane")
             {
                 phiDraga.boundaryFieldRef()[patchi] = 0.0;
                 phiDragb.boundaryFieldRef()[patchi] = 0.0;
             }
             if (p_rbgh.boundaryField().types()[patchi] ==
                 "groovyBC")
             {
                 phiDraga.boundaryFieldRef()[patchi] = 0.0;
                 phiDragb.boundaryFieldRef()[patchi] = 0.0;
             }
             if (p_rbgh.boundaryField().types()[patchi] ==
                 "outletInlet")
             {
                 phiDraga.boundaryFieldRef()[patchi] = 0.0;
                 phiDragb.boundaryFieldRef()[patchi] = 0.0;
             }
        }
        // overset: no momentum flux on the hole faces
        if (oversetMesh)
        {
            phiDraga *= faceMask;
            phiDragb *= faceMask;
        }
        // ddt flux correction (with the face velocities on a dynamic mesh),
        //      not on the faces which were hole faces at the previous time
        //      step (overset)
        surfaceScalarField ddtCorra(rUaAf*fvc::ddtCorr(Ua, phia, Ufa));
        surfaceScalarField ddtCorrb(rUbAf*fvc::ddtCorr(Ub, phib, Ufb));
        if (oversetMesh)
        {
            const surfaceScalarField faceMaskOld
            (
                localMin<scalar>(mesh).interpolate(cellMask.oldTime())
            );
            ddtCorra *= faceMaskOld;
            ddtCorrb *= faceMaskOld;
        }
        // Compute corrected velocity fluxes at cell faces
        //      (account for time evolution)
        surfaceScalarField phiUa
        (
            (fvc::interpolate(HabyA) & mesh.Sf()) + ddtCorra
        );
        surfaceScalarField phiUb
        (
            (fvc::interpolate(HbbyA) & mesh.Sf()) + ddtCorrb
        );
        // Compute predicted velocity fluxes at cell faces
        //      (account for momentum fluxes computed at cell faces)
        surfaceScalarField phiaHbyA(phiUa + phiDraga);
        surfaceScalarField phibHbyA(phiUb + phiDragb);
        // Fluxes consistent across the cyclicAMI interfaces
        const bool amiFluxCorr(cyclicAMIMesh && consistentAMIFlux);
        if (amiFluxCorr)
        {
            makeAMIFluxConsistent(phiaHbyA);
            makeAMIFluxConsistent(phibHbyA);
        }

        // Face-drag coefficients
        surfaceScalarField rAUKda(fvc::interpolate(beta/rhoa*K*rUaA));
        surfaceScalarField rAUKdb(fvc::interpolate(alpha/rhob*K*rUbA));
        // overset: no drag coupling on the hole faces
        if (oversetMesh)
        {
            rAUKda *= faceMask;
            rAUKdb *= faceMask;
        }
        // Compute predicted velocity fluxes at cell faces including
        //       including semi-implicit drag contribution
        surfaceScalarField phiHbyA
        (
            alphaf*(phiaHbyA + rAUKda*fvc::absolute(phib, Ub))
          + betaf*(phibHbyA + rAUKdb*fvc::absolute(phia, Ua))
        );

        if (amiFluxCorr)
        {
            makeAMIFluxConsistent(phiHbyA);
        }

        // overset: adjust the fluxes on the fringe to obey continuity
        if (oversetMesh && adjustFringe)
        {
            fvc::makeRelative(phiHbyA, U);
            oversetAdjustPhi(phiHbyA, U, zoneIdMass);
            fvc::makeAbsolute(phiHbyA, U);
        }

        // Assemble Poisson operator for the pressure
        surfaceScalarField Dp
        (
            "(rho*(1|A(U)))",
            alphaf*rUaAf/rhoa + betaf*rUbAf/rhob
        );

        // Update the fixedFluxPressure BCs to ensure flux consistency
        setSnGrad<fixedFluxPressureFvPatchScalarField>
        (
            p_rbgh.boundaryFieldRef(),
            (
                phiHbyA.boundaryField()
              - (alphaf.boundaryField()
               *(mesh.Sf().boundaryField() & Ua.boundaryField())
              + betaf.boundaryField()
               *(mesh.Sf().boundaryField() & Ub.boundaryField()))
             )
            /(mesh.magSf().boundaryField()*Dp.boundaryField())
        );

        while (pimple.correctNonOrthogonal())
        {
            // Solve for the Poisson equation on the pressure
            fvScalarMatrix pEqn
            (
                fvm::laplacian(Dp, p_rbgh) == fvc::div(phiHbyA)
            );
            // Set pressure reference
            pEqn.setReference(pRefCell, getRefCellValue(p_rbgh, pRefCell));

#if (defined(OFVERSION) && (OFVERSION >= 700))
            pEqn.solve();
#else
            pEqn.solve(mesh.solver(p_rbgh.select(pimple.finalInnerIter())));
#endif

            if (pimple.finalNonOrthogonalIter())
            {
                // Compute pressure gradient at cell faces
                surfaceScalarField SfGradp(pEqn.flux()/Dp);
                if (oversetMesh)
                {
                    SfGradp *= faceMask;
                }
                // Compute corrected velocity fluxes at cell faces
                //       due to pressure gradient
                surfaceScalarField phias(phiaHbyA - rUaAf*SfGradp/rhoa);
                surfaceScalarField phibs(phibHbyA - rUbAf*SfGradp/rhob);
                // Compute mixture velocity flux at cell faces
                phi = phiHbyA - pEqn.flux();
                // Compute corrected relative velocity fluxes due to drag force
                //       at cell faces
                surfaceScalarField phir
                (
                    ((phias + rAUKda*phibs) - (phibs + rAUKdb*phias))
                   /(1 - rAUKda*rAUKdb)
                );
                // Compute corrected phase velocity fluxes at cell faces
                //       using updated semi-implicit drag
                phia = 1/(alphaf+betaf)*(phi + betaf*(phir));
                phib = 1/(alphaf+betaf)*(phi - alphaf*(phir));
                if (amiFluxCorr)
                {
                    makeAMIFluxConsistent(phia);
                    makeAMIFluxConsistent(phib);
                }

                // Compute contibuity error
                #include "continuityErrs.H"
                p_rbgh.relax();
                // Is it useful?
                SfGradp = pEqn.flux()/Dp;

                // Velocity correction step at cell centers
                volVectorField Ubs
                (
                    HbbyA + rUbA*fvc::reconstruct(phiDragb/rUbAf-SfGradp/rhob)
                );
                volVectorField Uas
                (
                    HabyA + rUaA*fvc::reconstruct(phiDraga/rUaAf-SfGradp/rhoa)
                );
                // Compute corrected relative velocity due to drag force
                //       at cell centers
                volScalarField Da(beta/rhoa*K*rUaA);
                volScalarField Db(alpha/rhob*K*rUbA);
                volVectorField Ur(((1 - Db)*Uas - (1 - Da)*Ubs)/(1 - Da*Db));
                // Compute mixture velocity flux at cell centers
                U = alpha*(Uas + Da*Ub) + beta*(Ubs + Db*Ua);
                // overset: zero velocities in the hole cells
                if (oversetMesh)
                {
                    Ur *= cellMask;
                    U *= cellMask;
                }
                // Compute corrected phase velocity at cell centers
                //       using updated semi-implicit drag
                Ua = 1/(alpha+beta)*(U + beta*Ur);
                Ua.correctBoundaryConditions();
                fvOptions.correct(Ua);

                Ub = 1/(alpha+beta)*(U - alpha*Ur);
                Ub.correctBoundaryConditions();
                fvOptions.correct(Ub);

                // Compute total pressure including hydrostatic contribution
                p = p_rbgh + rhob*gh;
                if (p_rbgh.needReference())
                {
                    p += dimensionedScalar
                    (
                        "p",
                        p.dimensions(),
                        pRefValue - getRefCellValue(p, pRefCell)
                    );
                    p_rbgh = p - rhob*gh;
                    p_rbgh.correctBoundaryConditions();
                }
                // Apply velocity limiters and correct boundary conditions
                #include "UaUbLimiter.H"
                Ua.correctBoundaryConditions();
                // Update mixture velocity
                U = alpha*Ua + beta*Ub;
                U.correctBoundaryConditions();
            }
        }

        // Dynamic mesh: update Ufa, Ufb and make the fluxes relative
        #include "correctUfSed.H"
    }
}
