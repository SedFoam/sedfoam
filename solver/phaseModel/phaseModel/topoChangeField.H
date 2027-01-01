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
    Foam::topoChangeField

Description
    After a topology change of the mesh (e.g. dynamicRefineFvMesh), the
    fields registered to the mesh are mapped by the mesh, but not the fields
    which could not be registered because their name was already in use
    (e.g. "pa", "mua", "lambda", "delta" or "CohesionDistrb" of the granular
    stress models). Such a field still has the size of the old mesh: it is
    set to the registered field with the same name (mapped by the mesh) or
    to zero, on the new mesh, and its old-time levels are cleared.

    Nothing is done for a registered field.

\*---------------------------------------------------------------------------*/

#ifndef topoChangeField_H
#define topoChangeField_H

#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

inline void topoChangeField(volScalarField& fld)
{
    if (fld.registered())
    {
        return;
    }

    const fvMesh& mesh = fld.mesh();

    fld.clearOldTimes();

    const volScalarField* regFldPtr =
        mesh.cfindObject<volScalarField>(fld.name());

    if (regFldPtr && regFldPtr != &fld)
    {
        fld == *regFldPtr;
    }
    else
    {
        fld == volScalarField
        (
            IOobject
            (
                fld.name() + ":topoChange",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            ),
            mesh,
            dimensionedScalar(fld.dimensions(), Zero)
        );
    }
}

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
