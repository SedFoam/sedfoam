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
    End of a pressure corrector on a dynamic mesh: update the face velocities
    Ufa and Ufb from the absolute fluxes, then make the fluxes relative to the
    mesh motion. Nothing is done on a static mesh.

    This file is inside the \dir solver directory
\*---------------------------------------------------------------------------*/

if (mesh.dynamic())
{
    fvc::correctUf(Ufa, Ua, phia);
    fvc::correctUf(Ufb, Ub, phib);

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
}

// ************************************************************************* //
