#
# Single-test makefile template
#
# You can edit the SIESTA macro here, or pass it on the command line

SIESTABINDIR=../../../../../_siesta_bin/bin
name=H2O-elec
SIESTAQMMM=$(SIESTABINDIR)/siesta_qmmm

EXTRAFILES= amber.parm $(name).fdf
.PHONY: completed

variant=work

completed:
	@echo ">>>> Running $(name) test..."
	@if [ -d $(variant) ] ; then rm -rf $(variant) ; fi; mkdir $(variant)
	@cp -f $(EXTRAFILES) $(variant)/.
	@(cd $(variant) ; $(SIESTAQMMM) < $(name).fdf > $(name).out )

clean:
	@echo ">>>> Cleaning $(name) test..."
	rm -rf $(variant) 
