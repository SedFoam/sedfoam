 3D settling sediment cloud - adaptive mesh refinement
 ============

A cloud of sand (volume fraction 0.3) settles in a closed box filled with water
(kinetic theory of granular flows, two-phase k-epsilon). The mesh
(dynamicRefineFvMesh, constant/dynamicMeshDict) is refined every 5 time steps
around the edges of the cloud (0.02 < alpha.a < 0.5) and unrefined elsewhere.

dynamicRefineFvMesh only works with 3D hexahedral meshes. The surface fields of
the solver are listed in `correctFluxes`; the phase fluxes are rebuilt by the
solver from the face velocities after each refinement. The flux correction is
enabled in system/fvSolution (`correctPhi yes;`).

Usage
-----

```bash
./Allrun
```
