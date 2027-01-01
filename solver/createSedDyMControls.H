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
    Dynamic mesh controls, read from the PIMPLE dictionary (system/fvSolution)
    and re-read at each time step in readSedDyMControls.H:

        correctPhi            false; // flux correction after mesh change
        checkMeshCourantNo    false; // print the mesh Courant number
        consistentAMIFlux     true;  // fluxes consistent across cyclicAMI
        // overset only
        massFluxInterpolation false; // interpolated HbyA on C-I faces
        oversetAdjustPhi      false; // adjust the fluxes on the fringe
        adjustZone            -1;    // zone for oversetAdjustPhi

    This file is inside the \dir solver directory
\*---------------------------------------------------------------------------*/

bool correctPhi
(
    pimple.dict().getOrDefault("correctPhi", false)
);

bool checkMeshCourantNo
(
    pimple.dict().getOrDefault("checkMeshCourantNo", false)
);

bool consistentAMIFlux
(
    pimple.dict().getOrDefault("consistentAMIFlux", true)
);

bool massFluxInterpolation
(
    pimple.dict().getOrDefault("massFluxInterpolation", false)
);

bool adjustFringe
(
    pimple.dict().getOrDefault("oversetAdjustPhi", false)
);

label zoneIdMass
(
    pimple.dict().getOrDefault<label>("adjustZone", -1)
);

// ************************************************************************* //
