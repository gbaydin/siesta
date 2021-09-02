#
# Single-test makefile template
#
# You can edit the SIESTA macro here, or pass it on the command line

name=sih

MPI=mpirun -np 2

SIESTA=../../../Obj/siesta

EXTRAFILES= Si.psf H.psf

label=work

.PHONY: completed
completed: completed_$(label)

completed_$(label):
	@echo ">>>> Running $(name) test..."
	@if [ -d $(label) ] ; then rm -rf $(label) ; fi; mkdir $(label)
	@if [ -n "$(EXTRAFILES)" ] ; then cp -f $(EXTRAFILES) $(label) ; fi
	@echo "    ==> Running SIESTA as $(MPI) $(SIESTA) -fdf ../$(name).fdf "
	@(cd $(label) ; $(MPI) $(SIESTA) ../$(name).fdf 2>&1 > $(name).out )

clean:
	@echo ">>>> Cleaning $(name) test..."
	rm -rf $(label) completed_$(label) $(name).out $(name).xml
