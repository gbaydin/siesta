#
# Single-test makefile template
#
# You can edit the SIESTA macro here, or pass it on the command line

name=graph

MPI=mpirun -np 2

SIESTA=../../../Obj/siesta

EXTRAFILES=

label=work

.PHONY: completed
completed: completed_$(label)

completed_$(label):
	@echo ">>>> Running $(name) test..."
	@if [ -d $(label) ] ; then rm -rf $(label) ; fi; mkdir $(label)
	@if [ -n "$(EXTRAFILES)" ] ; then cp -f $(EXTRAFILES) $(label) ; fi
	@for i in `cat $(name).pseudos` ; do \
          echo "    ==> Copying pseudopotential file for $$i..." ;\
          ln ../../Tests/Pseudos/$$i.psf $(label)/$$i.psf ;\
         done
	@echo "    ==> Running SIESTA as $(MPI) $(SIESTA) -fdf ../$(name).fdf "
	@(cd $(label) ; $(MPI) $(SIESTA) ../$(name).fdf 2>&1 > $(name).out )

clean:
	@echo ">>>> Cleaning $(name) test..."
	rm -rf $(label) completed_$(label) $(name).out $(name).xml
