#
# Single-test makefile template
#
# You can edit the SIESTA macro here, or pass it on the command line

name=di-benzene

MPI=#mpirun -np 2

SIESTA=../../../siesta-qmmm

EXTRAFILES= amber.parm H.psf MM.psf C.psf $(name).fdf

.PHONY: completed

variant=work
#variant=primitive

completed:
	@echo ">>>> Running $(name) test..."
	@if [ -d $(variant) ] ; then rm -rf $(variant) ; fi; mkdir $(variant)
	@cp -f $(EXTRAFILES) $(variant)/.
	@echo "    ==> Running SIESTA as $(MPI) $(SIESTA) < ../$(name).fdf "
	@(cd $(variant) ; ln -s ../../../siesta siesta ; $(MPI) $(SIESTA) < $(name).fdf > $(name).out )

clean:
	@echo ">>>> Cleaning $(name) test..."
	rm -rf $(variant) 
