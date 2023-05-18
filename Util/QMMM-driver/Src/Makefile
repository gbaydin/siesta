# Makefile for SIESTA-QMMM
.SUFFIXES: .f .F .o .a  .f90 .F90

SIESTA-QMMM_PATH = $(PWD)
VPATH            = $(SIESTA_DIR)
LD_LIBRARY_PATH  += $(SIESTA_DIR)
export LD_LIBRARY_PATH

default: what libsiesta.a siesta-qmmm

include Makefile.options
include Makefile.depends

ifeq ($(WITH_MODERN_SIESTA),1)
  ifndef SIESTA_DIR
   $(error To use a modern siesta compilation you need to define SIESTA_DIR)
  endif
else
  SIESTA_DIR = siesta-library/Obj
endif

include $(SIESTA_DIR)/arch.make

INCFLAGS := -I$(SIESTA_DIR) $(INCLFLAGS)
LIBS     := libsiesta.a $(LIBS)

what:
	@echo
	@echo "Compilation architecture to be used: ${SIESTA_ARCH}"
	@echo "If this is not what you want, create the right"
	@echo "arch.make file using the models in Sys"
	@echo
	@echo "Hit ^C to abort..."
	@sleep 1

#------------------------------------------------------------------------------
ifeq ($(WITH_QMMM_OMP),1)
  FFLAGS += -fopenmp
  LIBS   += -lgomp
endif

OLD_SIESTA_LIBS:=
ifeq ($(WITH_MODERN_SIESTA),1)
  NCPS_INCFLAGS =-I$(SIESTA_DIR)/ncps/src
  PSOP_INCFLAGS =-I$(SIESTA_DIR)/psoplib/src
  NCPS = $(SIESTA_DIR)/ncps/src/libncps.a
  PSOP = $(SIESTA_DIR)/psoplib/src/libpsop.a

  FFLAGS   += -DMODERN_SIESTA
  INCFLAGS += $(NETCDF_INCFLAGS) $(PSML_INCFLAGS) $(NCPS_INCFLAGS) \
              $(PSOP_INCFLAGS) $(XMLF90_INCFLAGS) $(GRIDXC_INCFLAGS) \
              $(PEXSI_INCFLAGS)
  LIBS     += $(NCPS) $(PSOP) $(GRIDXC_LIBS) $(PSML_LIBS) $(XMLF90_LIBS)
else
  # FoX build targets:
  FoX_configured=$(VPATH)/FoX/.config
  FoX_built=$(VPATH)/FoX/.FoX

  # This is how we pick up modules and libraries for FoX:
  FoX_FCFLAGS=`$(VPATH)/FoX/FoX-config --fcflags`
  FoX_LIBS=`$(VPATH)/FoX/FoX-config --libs --wcml`

  # And add them to global compiler flags:
  INCFLAGS+= $(FoX_FCFLAGS)

  # First, it needs to be configured. This may have been done
  # by the main SIESTA configure, but in case not:
  FC_DEFAULT=$(FC)
  FC_SERIAL?=$(FC_DEFAULT)

  OLD_SIESTA_LIBS += $(WXML) $(XMLPARSER) $(FoX_LIBS)
endif

$(FoX_configured):
	(cd $(VPATH)/FoX; touch arch.make ; \
         CONFIGURE="$(VPATH)/FoX/configure"; \
         $$CONFIGURE VPATH="$(VPATH)/FoX" \
         FC="$(FC_SERIAL)" FCFLAGS="$(FFLAGS)" \
         --enable-wcml $(DUMMY_FOX) || false )
# Note we have to make sure to use the same compiler as SIESTA,
# and pick up all the same FFLAGS, and also remember to maybe ask for a dummy
# library. Note also that the "false" clause will stop the 'make' process if
# the configuration fails. Then we want to make FoX itself. Like so:
$(FoX_built): $(FoX_configured)
	(cd $(VPATH)/FoX; $(MAKE))

#------------------------------------------------------------------------------
XMLPARSER=libxmlparser.a
$(XMLPARSER):
	(cd xmlparser ; $(MAKE) "VPATH=$(VPATH)/xmlparser" module)
XC=libSiestaXC.a
$(XC):
	(cd SiestaXC ; $(MAKE) \
                    "VPATH_ROOT=$(VPATH)"  \
	            "INCFLAGS=-I../MPI" \
                    "FFLAGS=$(FFLAGS)"  module )
FDF=libfdf.a
$(FDF):
	(cd $(SIESTA_DIR)/fdf ; $(MAKE) "VPATH=$(VPATH)/fdf" module)
ALL_OBJS=$(OBJS) $(SYSOBJ)

# Interfaces to libraries
libmpi_f90.a:
	@(cd $(SIESTA_DIR)/MPI ; $(MAKE) "VPATH=$(VPATH)/MPI")

#------------------------------------------------------------------------------
# Libraries that might need to be compiled
libblas.a: $(SIESTA_DIR)/Libs/blas.f
	@echo "==> Compiling libblas.a in Libs..."
	@(cd $(SIESTA_DIR)/Libs ; $(MAKE) "VPATH=$(VPATH)/Libs" libblas.a)
liblapack.a: $(SIESTA_DIR)/Libs/lapack.f  Libs/extra_lapack.f
	@echo "==> Compiling liblapack.a in Libs..."
	@(cd $(SIESTA_DIR)/Libs ; $(MAKE) "VPATH=$(VPATH)/Libs" liblapack.a)
linalg.a: $(SIESTA_DIR)/Libs/blas.f $(SIESTA_DIR)Libs/lapack.f
	@echo "==> Compiling linalg.a in Libs..."
	@(cd $(SIESTA_DIR)/Libs ; $(MAKE) "VPATH=$(VPATH)/Libs" linalg.a)
dc_lapack.a:  $(SIESTA_DIR)/Libs/dc_lapack.f
	@echo "==> Compiling dc_lapack.a in Libs..."
	@(cd $(SIESTA_DIR)/Libs ; $(MAKE) "VPATH=$(VPATH)/Libs" dc_lapack.a)

#------------------------------------------------------------------------------
version: version.F90
	@echo
	@echo "==> Incorporating information about present compilation (compiler and flags)"
	@sed "s'SIESTA_ARCH'${SIESTA_ARCH}'g;s'FFLAGS'${FC} ${FFLAGS}'g;s'QMMM_DRIVER_VERSION'\
                                       $$(cat version.info)'g" $<  > compinfo.F90
	@($(MAKE) compinfo.o)
	@mv compinfo.o version.o
	@echo


siesta-qmmm: version $(OBJS)
	cd $(SIESTA-QMMM_PATH)
	@if [ -f $(SIESTA_DIR)/libfdf.a ]      ; then ln -sf $(SIESTA_DIR)/libfdf.a .      ; fi
	@if [ -f $(SIESTA_DIR)/libxmlparser.a ]; then ln -sf $(SIESTA_DIR)/libxmlparser.a .; fi
	@if [ -f $(SIESTA_DIR)/libmpi_f90.a ]  ; then ln -sf $(SIESTA_DIR)/libmpi_f90.a .  ; fi
	@if [ -f $(SIESTA_DIR)/dc_lapack.a ]   ; then ln -sf $(SIESTA_DIR)/dc_lapack.a .   ; fi
	@if [ -f $(SIESTA_DIR)/liblapack.a ]   ; then ln -sf $(SIESTA_DIR)/liblapack.a .   ; fi
	@if [ -f $(SIESTA_DIR)/libblas.a ]     ; then ln -sf $(SIESTA_DIR)/libblas.a .     ; fi
	@if [ -f $(SIESTA_DIR)/libSiestaXC.a  ]; then ln -sf $(SIESTA_DIR)/libSiestaXC.a . ; fi
	@if [ -f $(SIESTA_DIR)/siesta ]        ; then ln -sf $(SIESTA_DIR)/siesta .        ; fi
	@if [ -f ./libSiestaXC.a ]; then \
	echo "$(FC) -o siesta-qmmm \
               $(LDFLAGS) $(ALL_OBJS) $(LIBS) $(FDF) $(XC) \
               $(MPI_INTERFACE) $(COMP_LIBS) $(OLD_SIESTA_LIBS)"; \
	$(FC) -o siesta-qmmm \
               $(LDFLAGS) $(ALL_OBJS) $(LIBS) $(FDF) $(XC) \
               $(MPI_INTERFACE) $(COMP_LIBS) $(OLD_SIESTA_LIBS); \
	else \
	echo "$(FC) -o siesta-qmmm \
               $(LDFLAGS) $(ALL_OBJS) $(LIBS) $(COMP_LIBS) \
               $(MPI_INTERFACE) $(FDF) $(OLD_SIESTA_LIBS)";\
	$(FC) -o siesta-qmmm \
               $(LDFLAGS) $(ALL_OBJS) $(LIBS) $(COMP_LIBS) \
               $(MPI_INTERFACE) $(FDF) $(OLD_SIESTA_LIBS); \
	fi

siesta:
	@( cd $(VPATH); $(MAKE) siesta)

libsiesta.a:
	cd $(SIESTA-QMMM_PATH)
	rm -f libsiesta.a
	ar rvs libsiesta.a $(VPATH)/*.o
	ar d libsiesta.a siesta.o
	ranlib libsiesta.a

clean:
	@echo "==> Cleaning object, library, and executable files"
	rm -f siesta-qmmm siesta *.o  *.a *.pcl *.pc
	rm -f *.mod
	rm -f libsiesta.a

