 2D stirred suspension - rotating zone with AMI
 ============

A two-blade rotor (cellZone `rotor`, solid body rotation at 1 rev/s) stirs a
suspension (initial volume fraction 0.1) in a 2D vessel, in a vertical plane
(gravity along -y). The rotating and static regions are coupled by cyclicAMI
patches. The mesh is the one of the OpenFOAM tutorial
`incompressible/pimpleFoam/laminar/mixerVesselAMI2D`.

The flux correction after each mesh motion is enabled in system/fvSolution
(`correctPhi yes;`).

The fluxes computed on both sides of a cyclicAMI interface are not exactly
consistent in OpenFOAM, which makes the sediment leak at the sliding interface
(-0.4 % after 2 revolutions). sedFoam_rbgh makes them consistent (PIMPLE
switch `consistentAMIFlux`, true by default): the sediment volume is then
conserved (relative drift about 4e-6 after 2 s with this tutorial).

Usage
-----

```bash
./Allrun
```
