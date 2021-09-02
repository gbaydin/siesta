#
# Single-test makefile template
#
# You can edit the SIESTA macro here, or pass it on the command line

name=fe

MPI=mpirun -np 2

SIESTA=../../../Obj/siesta

EXTRAFILES= Fe.psf

label=work

.PHONY: completed

variant=contracted
#variant=primitive

completed:
	@echo ">>>> Running $(name) test..."
	@if [ -d $(variant) ] ; then rm -rf $(variant) ; fi; mkdir $(variant)
	@cp -f Si.psf $(variant)/.
	@echo "    ==> Running SIESTA as $(MPI) $(SIESTA) -fdf ../$(name)_$(variant).fdf "
	@(cd $(variant) ; $(MPI) $(SIESTA) ../$(name)_$(variant).fdf 2>&1 > $(name).out )

clean:
	@echo ">>>> Cleaning $(name) test..."
	rm -rf $(variant) 
