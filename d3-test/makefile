#
# Single-test makefile template
#
# You can edit the SIESTA macro here, or pass it on the command line

name=molec

MPI=mpirun -np 2

SIESTA=~/Siesta/siesta-dftd3/Obj/siesta

# Make compatibility layer for old test-runs
ifeq ($(strip $(firstword $(SIESTA))),mpirun)
MPI=
endif
ifeq ($(strip $(firstword $(SIESTA))),mpiexec)
MPI=
endif

EXTRAFILES= C.psf H.psf O.psf N.psf

label=work

.PHONY: completed
completed: completed_$(label)

completed_$(label):
	@echo ">>>> Running $(name) test..."
	@if [ -d $(label) ] ; then rm -rf $(label) ; fi; mkdir $(label)
	@if [ -n "$(EXTRAFILES)" ] ; then cp -f $(EXTRAFILES) $(label) ; fi
	@echo "    ==> Running SIESTA as $(MPI) $(SIESTA) -fdf ../$(name).fdf "
	@(cd $(label) ; $(MPI) $(SIESTA) ../$(name).fdf 2>&1 > $(name).out )
	@echo "    ===> SIESTA finished successfully";\

clean:
	@echo ">>>> Cleaning $(name) test..."
	rm -rf $(label) completed_$(label) $(name).out $(name).xml
