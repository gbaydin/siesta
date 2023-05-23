#
# Single-test makefile template
#
# You can edit the SIESTA macro here, or pass it on the command line

SIESTABINDIR=../../../../../_siesta_bin/bin
name=216-H20
MPI=mpirun -np 2
SIESTAQMMM=$(SIESTABINDIR)/siesta_qmmm
SIESTA=$(SIESTABINDIR)/siesta

EXTRAFILES= amber.parm H-pbe.psf MM.psf O-pbe-pcec.psf $(name).fdf $(name).siestain.fdf
.PHONY: completed

variant=work

completed:
	@echo ">>>> Running $(name) test..."
	@if [ -d $(variant) ] ; then rm -rf $(variant) ; fi; mkdir $(variant)
	@cp -f $(EXTRAFILES) $(variant)/.
	@(cd $(variant) ; $(SIESTAQMMM) < $(name).fdf > $(name).out &)
	@(cd $(variant) ; $(MPI) $(SIESTA) < $(name).siestain.fdf > $(name).siesta.out)

clean:
	@echo ">>>> Cleaning $(name) test..."
	rm -rf $(variant) 
