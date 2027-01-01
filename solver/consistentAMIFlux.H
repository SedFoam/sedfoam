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

Function
    Foam::makeAMIFluxConsistent

Description
    Make a face flux consistent across the cyclicAMI interfaces.

    The flux on each side of a cyclicAMI interface is computed independently
    (own face normals and areas, AMI-interpolated neighbour values), so that
    the total flux leaving one side is not exactly the total flux entering
    the other side. In a closed domain the pressure equation cannot remove
    this net source: it remains as a continuity error and the volume
    fraction transported with these fluxes is not conserved.

    On each pair of cyclicAMI patches, the flux density of a face is replaced
    by the average of its own value and of the opposite of the flux density
    of the other side, interpolated with the AMI weights. As the AMI weights
    conserve the face areas, the sum of the fluxes over both sides is then
    zero (up to the accuracy of the weights).

    Nothing is done if the mesh has no cyclicAMI patch.

    This file is inside the \dir solver directory
\*---------------------------------------------------------------------------*/

#ifndef consistentAMIFlux_H
#define consistentAMIFlux_H

#include "cyclicAMIFvPatch.H"
#include "surfaceFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- True if the mesh has at least one cyclicAMI patch
inline bool hasCyclicAMI(const fvMesh& mesh)
{
    for (const fvPatch& p : mesh.boundary())
    {
        if (isA<cyclicAMIFvPatch>(p))
        {
            return true;
        }
    }
    return false;
}


inline void makeAMIFluxConsistent(surfaceScalarField& phi)
{
    const fvMesh& mesh = phi.mesh();
    surfaceScalarField::Boundary& bphi = phi.boundaryFieldRef();

    forAll(mesh.boundary(), patchi)
    {
        const cyclicAMIFvPatch* amiPtr =
            isA<cyclicAMIFvPatch>(mesh.boundary()[patchi]);

        // Each pair is treated once, from the owner side
        if (!amiPtr || !amiPtr->owner())
        {
            continue;
        }

        const cyclicAMIFvPatch& own = *amiPtr;
        const cyclicAMIFvPatch& nbr = own.neighbPatch();
        const label nbri = nbr.index();

        // Flux densities (outward of each side)
        const scalarField uOwn(bphi[patchi]/own.magSf());
        const scalarField uNbr(bphi[nbri]/nbr.magSf());

        // Flux density of the other side interpolated on each side
        const scalarField uNbrOnOwn(own.interpolate(uNbr));
        const scalarField uOwnOnNbr(nbr.interpolate(uOwn));

        bphi[patchi] = 0.5*(uOwn - uNbrOnOwn)*own.magSf();
        bphi[nbri] = 0.5*(uNbr - uOwnOnNbr)*nbr.magSf();
    }
}

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
