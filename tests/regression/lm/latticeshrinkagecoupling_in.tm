latticeshrinkagecoupling_out.tm
Prescribed suction: humidity 0.98 -> 0.5 at time 100 -> 0.98 at time 200. Units: N, mm, day
TransientTransport nsteps 40 deltat 5. alpha 1. rtolf 1.e-6 nmodules 0
domain 2dMassLatticeTransport
OutputManager tstep_all dofman_all element_all
ndofman 2 nelem 1 ncrosssect 1 nmat 1 nbc 1 nic 1 nltf 1 nset 2
node 1 coords 2 50. -50.
node 2 coords 2 50. 50.
latticemt2d 1 nodes 2 1 2 dim 2 mat 1 thick 100. width 100. gpCoords 2 50. 0. crackwidth 0
simpletransportcs 1 mat 1 set 1
latticetransmat 1 d 1.e-9 k 1.e-13 vis 1.e-9 thetas 0.0924 thetar 0. contype 1 m 0.4396 a 18.6237 kelvin 135.29
BoundaryCondition 1 loadTimeFunction 1 dofs 1 11 values 1 1. set 2
InitialCondition 1 conditions 1 u 2.7332390 dofs 1 11 set 2
PiecewiseLinFunction 1 nPoints 3 t 3 0. 100. 200. f(t) 3 2.7332390 93.7758822 2.7332390
Set 1 elements 1 1
Set 2 nodes 2 1 2
