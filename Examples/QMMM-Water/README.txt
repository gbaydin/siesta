How to run this test:
You need to have the binaries for both siesta and siesta_qmmm.
Then you need to execute both as simultaneous processes:


siesta < 216-H20.siestain.fdf >  216-H20.siesta.out &
siesta_qmmm < 216-H20.fdf >  216-H20.out


Should you change systemlabels, be sure to edit the pipe names in 216-H20.siestain.fdf
accordingly (change the 216-H20 for the new system label).

QMMM.Driver.QMRegionFile 216-H20.siesta.coords
QMMM.Driver.MMChargeFile 216-H20.siesta.pc
QMMM.Driver.ForceOutFile 216-H20.siesta.forces
