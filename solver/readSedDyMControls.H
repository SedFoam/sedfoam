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
    Re-read the dynamic mesh controls (see createSedDyMControls.H)

    This file is inside the \dir solver directory
\*---------------------------------------------------------------------------*/

correctPhi = pimple.dict().getOrDefault("correctPhi", correctPhi);

checkMeshCourantNo =
    pimple.dict().getOrDefault("checkMeshCourantNo", checkMeshCourantNo);

consistentAMIFlux =
    pimple.dict().getOrDefault("consistentAMIFlux", consistentAMIFlux);

massFluxInterpolation =
    pimple.dict().getOrDefault("massFluxInterpolation", massFluxInterpolation);

adjustFringe = pimple.dict().getOrDefault("oversetAdjustPhi", adjustFringe);

zoneIdMass = pimple.dict().getOrDefault<label>("adjustZone", zoneIdMass);

// ************************************************************************* //
