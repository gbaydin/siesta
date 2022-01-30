#
# This file (build.mk) takes care of the low-level details It needs to
# be included at the *bottom* of the users' arch.make file using the
# (uncommented) lines:
#
#SELF_DIR := $(dir $(lastword $(MAKEFILE_LIST)))
#include $(SELF_DIR)build.mk
#------------------------------------------------------------
#
ifdef BUILD_MK_H__
$(info multiple inclusion of build.mk...)
else
  BUILD_MK_H__=1

#
SIESTA_ARCH=build-mk-scheme

# Options and machine specific settings (paths, libraries, etc)
# might be:
#
# 1. Set here, perhaps inherited from environmental variables
#    (See examples below)
#
# 2. Set from a 'arch.make' file that includes this file.
#    This is the recommended operation mode.
#
#===========================================================
# Symbols to request particular features or options
# To turn on, set '=1'.
#--------------
# These are mandatory for PSML-enabled Versions
WITH_PSML=1
WITH_GRIDXC=1
#-------------

# These are  for MaX-2 Versions

WITH_PSOLVER=0

# These are both mandatory until wrapped correctly.
# In particular, the omm-bundle provides MatrixSwitch,
# needed also for TD-DFT.
#
WITH_OMM_SPARSE_BUNDLE=1
WITH_DBCSR=1
#------------------------------

# Other options supported:
#
# WITH_MPI=
#
# WITH_ELPA=
# WITH_EXTERNAL_ELPA=    (synonymous with the above)

# WITH_POST_2020_ELPA=
# WITH_POST_2020_EXTERNAL_ELPA=
# GPU_TYPE=NVIDIA_GPU  # or AMD_GPU, or INTEL_GPU (for >=2021 external ELPA)

# WITH_ELSI=
# WITH_FLOOK=

# WITH_NETCDF=
# WITH_EXPLICIT_NETCDF_SYMBOLS=
# WITH_NCDF=
# WITH_NCDF_PARALLEL=

# WITH_GRID_SP=
# WITH_LEGACY_GRIDXC_INSTALL=

#===========================================================
# Symbols for locating the appropriate libraries
# (Either explicit or through shell variables, perhaps
#  set by a module system)
#--------------------------------------------------------

#XMLF90_ROOT=
#PSML_ROOT=
#GRIDXC_ROOT=
#
#ELSI_ROOT=
#ELPA_ROOT=
#ELPA_INCLUDE_DIRECTORY=
#FLOOK_ROOT=
#
# OMM bundle section example
#DBCSR_ROOT=$(HOME)/lib/gfortran-9.2.0/dbcsr/2.1.0
#OMM_SPARSE_BUNDLE_ROOT=$(HOME)/G/Siesta/...../ExtLibs/omm-bundle
#
#NETCDF_ROOT=$(NETCDF_HOME)
#NETCDF_LIBS=-lnetcdff -lnetcdf -L/opt/hdf5/lib -lhdf5_hl -lhdf5 -lcurl -lz
#NETCDF_INCFLAGS=-I/usr/include
#
#SCALAPACK_LIBS=-lscalapack
#LAPACK_LIBS=-llapack -lblas
#FFTW_ROOT=/apps/FFTW/3.3.8/GCC/OPENMPI/
# Needed for PEXSI (ELSI) support
#LIBS_CPLUS=-lstdc++ -lmpi_cxx

#===========================================================
# Compiler names and flags
#
# FC_PARALLEL=mpif90
# FC_SERIAL=gfortran
# FFLAGS = -O2 
# FFLAGS_DEBUG= -g -O0
#
# FPP = $(FC_SERIAL) -E -P -x c
# RANLIB=echo

#===========================================================
# Possible section on specific recipes for troublesome files, using
# a lower optimization level.
#
#atom.o: atom.F
#	$(FC) -c $(FFLAGS_DEBUG) $(INCFLAGS) $(FPPFLAGS) $(FPPFLAGS_fixed_F) $< 
#state_analysis.o: 
#create_Sparsity_SC.o:

# Note that simply using target-specific variables, such as:
#atom.o: FFLAGS=$(FFLAGS_DEBUG)
# would compile *all* dependencies of atom.o with that setting...

#===========================================================
# Support for idiosynchratic compilers
#
# In case your compiler does not understand the special meaning of 
# the .F and .F90 extensions ("files in need of preprocessing"), you
# will need to use an explicit preprocessing step.
#WITH_EXPLICIT_FPP = 1

# Explicit Fortran preprocessor. Typically this is sufficient to be the
# compiler with options '-E -P -x c'.
#FPP = $(FC) -E -P -x c

# Some compilers (notably IBM's) are not happy with the standard syntax for
# definition of preprocessor symbols (-DSOME_SYMBOL), and thy need a prefix
# (i.e. -WF,-DSOME_SYMBOL). This is used in some utility makefiles. Typically
# this need not be defined.
#DEFS_PREFIX = -WF,

# This enables specific preprocessing options for certain source files.
# (example for the IBM compilers)
#FPPFLAGS_fixed_f = -qsuffix=cpp=F -qfixed
#FPPFLAGS_free_f90 = -qsuffix=cpp=F90 -qfree=F90

#===========================================================
#--------------------------------------------------------
# Nothing should need to be changed below
#--------------------------------------------------------

FC_ASIS=$(FC_SERIAL)

# These are for initialization of variables added to below
FPPFLAGS= $(DEFS_PREFIX)-DF2003 
LIBS=
COMP_LIBS=

# ---- OMM_BUNDLE configuration -----------

ifeq ($(WITH_OMM_SPARSE_BUNDLE),1)

   ifndef OMM_SPARSE_BUNDLE_ROOT	
     $(error you need to define OMM_SPARSE_BUNDLE_ROOT in your arch.make)
   endif

   OMMPATH = $(OMM_SPARSE_BUNDLE_ROOT)
   MSPATH = $(OMMPATH)/build_MatrixSwitch
   MSLIB = -L$(MSPATH)/lib -lMatrixSwitch
   MSINC = -I$(MSPATH)/include

   PSPPATH = $(OMMPATH)/build_pspBLAS
   PSPLIB = -L$(PSPPATH)/lib -lpspBLAS
   PSPINC = -I$(PSPPATH)/include

   OMMLIBPATH = $(OMMPATH)/build_libOMM
   OMMLIB = -L$(OMMLIBPATH)/lib -lOMM
   OMMINC = -I$(OMMLIBPATH)/include

   FPPFLAGS += -DHAVE_LIBOMM
   LIBS += $(OMMLIB) $(MSLIB) $(PSPLIB)
   INCFLAGS += $(OMMINC) $(MSINC) $(PSPINC)

   ifeq ($(WITH_DBCSR),1)

     ifndef DBCSR_ROOT	
       $(error you need to define DBCSR_ROOT in your arch.make)
     endif
     DBCSR     = $(DBCSR_ROOT)
     DBCSRINC  = -I$(DBCSR)/include
     DBCSRLIB  = -L$(DBCSR)/lib -ldbcsr
     FPPFLAGS += -DHAVE_DBCSR

     LIBS += $(DBCSRLIB)
     INCFLAGS += $(DBCSRINC)
    endif
endif

# ---- PSOLVER configuration -----------

#
# Notes: Some systems might not need the fmalloc-1 library
# The LD_LIBRARY_PATH setting might need to be extended to find
# libyaml and libfmalloc-1
#
ifeq ($(WITH_PSOLVER),1)
 ifndef PSOLVER_ROOT
   $(error you need to define PSOLVER_ROOT in your arch.make)
 endif
 FPPFLAGS_PSOLVER=-DSIESTA__PSOLVER
 PSOLVER_INCFLAGS = -I$(PSOLVER_ROOT)/include
 PSOLVER_LIBS = -L$(PSOLVER_ROOT)/lib -lPSolver-1 -latlab-1 -lfutile-1 -ldicts  -lyaml -lfmalloc-1
 #
 FPPFLAGS += $(FPPFLAGS_PSOLVER) 
 INCFLAGS += $(PSOLVER_INCFLAGS) 
 LIBS += $(PSOLVER_LIBS) 
endif

# ---- ELPA configuration -----------

# For backwards compatibility, we allow both WITH_ELPA and WITH_EXTERNAL_ELPA to enable
# the native ELPA interface.
# An external ELPA library can be used through the native interface (-DSIESTA__ELPA) and
# through the ELSI interface. Due to namespace collisions, the *same* external library
# must be used.

ifeq ($(WITH_ELPA),1)
   WITH_EXTERNAL_ELPA=1
endif
ifeq ($(WITH_POST_2020_ELPA),1)
   WITH_POST_2020_EXTERNAL_ELPA=1
endif

ifeq ($(WITH_EXTERNAL_ELPA),1)
   ifndef ELPA_ROOT	
     $(error you need to define ELPA_ROOT in your arch.make)
   endif
   ifndef ELPA_INCLUDE_DIRECTORY
     # It cannot be generated directly from ELPA_ROOT...
     $(error you need to define ELPA_INCLUDE_DIRECTORY in your arch.make)
   endif

   FPPFLAGS_ELPA=$(DEFS_PREFIX)-DSIESTA__ELPA
   ifeq ($(WITH_POST_2020_EXTERNAL_ELPA),1)
     ifndef GPU_TYPE
       $(info NVIDIA_GPU used for post-2020 ELPA kernel interface compilation)
       $(info Set GPU_TYPE if you need another kind)
       $(info or disregard if you do not have gpus)
       GPU_TYPE=NVIDIA_GPU
     endif
     FPPFLAGS_ELPA+=$(DEFS_PREFIX)-DELPA_2STAGE_REAL_GPU=ELPA_2STAGE_REAL_$(GPU_TYPE)
     FPPFLAGS_ELPA+=$(DEFS_PREFIX)-DELPA_2STAGE_COMPLEX_GPU=ELPA_2STAGE_COMPLEX_$(GPU_TYPE)
   endif

   ELPA_INCFLAGS= -I$(ELPA_INCLUDE_DIRECTORY)
   INCFLAGS += $(ELPA_INCFLAGS)
   FPPFLAGS += $(FPPFLAGS_ELPA)
   ELPA_LIB = -L$(ELPA_ROOT)/lib -lelpa
   LIBS +=$(ELPA_LIB) 
endif

# ---- ELSI configuration -----------

ifeq ($(WITH_ELSI),1)
 ifndef ELSI_ROOT
   $(error you need to define ELSI_ROOT in your arch.make)
 endif
 #  Add the second symbol for MAGMA and EigenExa support
 FPPFLAGS_ELSI=$(DEFS_PREFIX)-DSIESTA__ELSI # -DSIESTA__ELSI_2_4_SOLVERS

 ELSI_INCFLAGS = -I$(ELSI_ROOT)/include

 ifeq ($(WITH_EXTERNAL_ELPA),1)
   ELSI_ELPA_ROOT=$(ELPA_ROOT)
   $(echo Make sure that ELSI is compiled with external ELPA...)
   # Explicit checks?
 else
   ELSI_ELPA_ROOT=$(ELSI_ROOT)
 endif

 # We assume that PEXSI is compiled by default
 ifeq ($(WITH_ELSI_PEXSI),0)
    PEXSI_LIBS =
 else
    PEXSI_LIBS =  -lpexsi -lsuperlu_dist \
               -lptscotchparmetis -lptscotch -lptscotcherr \
               -lscotchmetis -lscotch -lscotcherr
 endif	

 ELSI_LIB = -L$(ELSI_ROOT)/lib -lelsi \
               -lfortjson -lOMM -lMatrixSwitch \
               -lNTPoly \
               $(PEXSI_LIBS) \
               -L$(ELSI_ELPA_ROOT)/lib -lelpa

 INCFLAGS += $(ELSI_INCFLAGS)
 FPPFLAGS += $(FPPFLAGS_ELSI)
 LIBS += $(ELSI_LIB) $(LIBS_CPLUS)
endif

#--------- NetCDF --------------

ifeq ($(WITH_NETCDF),1)

   ifeq ($(WITH_EXPLICIT_NETCDF_SYMBOLS),1)

     ifndef NETCDF_INCFLAGS
      $(error you need to define NETCDF_INCFLAGS in your arch.make)
     endif
     ifndef NETCDF_LIBS
      $(error you need to define NETCDF_LIBS in your arch.make)
     endif

   else

     ifndef NETCDF_ROOT
       $(error you need to define NETCDF_ROOT in your arch.make)
     endif

     NETCDF_INCFLAGS = -I$(NETCDF_ROOT)/include
     NETCDF_LIBS = -L$(NETCDF_ROOT)/lib -lnetcdff
   endif

   FPPFLAGS_CDF = $(DEFS_PREFIX)-DCDF
   FPPFLAGS += $(FPPFLAGS_CDF) 
   INCFLAGS += $(NETCDF_INCFLAGS)
   LIBS += $(NETCDF_LIBS)
endif

ifeq ($(WITH_NCDF),1)
 ifneq ($(WITH_NETCDF),1)
   $(error For NCDF you need to define also WITH_NETCDF=1 in your arch.make)
 endif
 FPPFLAGS += $(DEFS_PREFIX)-DNCDF $(DEFS_PREFIX)-DNCDF_4
 ifeq ($(WITH_NCDF_PARALLEL),1)
   FPPFLAGS += $(DEFS_PREFIX)-DNCDF_PARALLEL
 endif
 COMP_LIBS += libncdf.a libfdict.a
endif

#---------- Flook -------------------------

ifeq ($(WITH_FLOOK),1)
 ifndef FLOOK_ROOT
   $(error you need to define FLOOK_ROOT in your arch.make)
 endif
 FLOOK_INCFLAGS=-I$(FLOOK_ROOT)/include
 INCFLAGS += $(FLOOK_INCFLAGS)
 FLOOK_LIBS= -L$(FLOOK_ROOT)/lib -lflookall -ldl
 FPPFLAGS_FLOOK = $(DEFS_PREFIX)-DSIESTA__FLOOK
 FPPFLAGS += $(FPPFLAGS_FLOOK) 
 LIBS += $(FLOOK_LIBS)
 COMP_LIBS += libfdict.a
endif

#----------- MPI ----------------

ifeq ($(WITH_MPI),1)
 FC=$(FC_PARALLEL)
 MPI_INTERFACE=libmpi_f90.a
 MPI_INCLUDE=.      # Note . for no-op
 FPPFLAGS_MPI = $(DEFS_PREFIX)-DMPI $(DEFS_PREFIX)-DMPI_TIMING
 LIBS += $(SCALAPACK_LIBS)
 LIBS += $(LAPACK_LIBS)
 FPPFLAGS += $(FPPFLAGS_MPI) 
else
 FC = $(FC_SERIAL)
 LIBS += $(LAPACK_LIBS)
endif

# ------------- libGridXC configuration -----------

ifeq ($(WITH_GRID_SP),1)
  GRIDXC_CONFIG_PREFIX=sp
  FPPFLAGS_GRID= $(DEFS_PREFIX)-DGRID_SP
else
  GRIDXC_CONFIG_PREFIX=dp
endif
ifeq ($(WITH_MPI),1)
  GRIDXC_CONFIG_PREFIX:=$(GRIDXC_CONFIG_PREFIX)_mpi
endif
FPPFLAGS += $(FPPFLAGS_GRID) 
# -------------------------------------------------

# ------------- DFT-D3 configuration -----------

# Must set DFTD3_ROOT to the installation location of the D3 library.
# https://github.com/awvwgk/simple-dftd3
# 
ifeq ($(WITH_DFTD3),1)

ifndef DFTD3_ROOT
   $(error you need to define DFTD3_ROOT in your arch.make)
 endif

FPPFLAGS_DFTD3 = $(DEFS_PREFIX)-DSIESTA__DFTD3

 # pkgconfig (or pkgconf) is needed to handle this

 DFTD3_INCFLAGS = $(shell PKG_CONFIG_PATH=$(DFTD3_ROOT)/lib/pkgconfig pkg-config --cflags s-dftd3 mctc-lib)
 DFTD3_LIBS = $(shell PKG_CONFIG_PATH=$(DFTD3_ROOT)/lib/pkgconfig pkg-config --libs s-dftd3 mctc-lib)

 FPPFLAGS += $(FPPFLAGS_DFTD3)
 INCFLAGS += $(DFTD3_INCFLAGS)
 LIBS     += $(DFTD3_LIBS)
endif

SYS=nag

# These lines make use of a custom mechanism to generate library lists and
# include-file management. The mechanism is not implemented in all libraries.
#---------------------------------------------
ifeq ($(WITH_PSML),1)
 include $(XMLF90_ROOT)/share/org.siesta-project/xmlf90.mk
 include $(PSML_ROOT)/share/org.siesta-project/psml.mk
endif

# A legacy libGridXC installation will have dual 'serial' and 'mpi' subdirectories,
# whereas a modern one, generated with the 'multiconfig' option,  will have split
# include directories but a flat lib directory. The details are still handled by
# appropriate .mk files in the installation directories.
#
# The multiconfig option appeared in 0.9.X, but the legacy compilation option is
# still allowed. For single-precision support with the 'legacy' option, you need to
# make sure that your installation is 'single'...
#
ifeq ($(WITH_GRIDXC),1)
  ifeq ($(WITH_LEGACY_GRIDXC_INSTALL),1)
    include $(GRIDXC_ROOT)/gridxc.mk
  else
    include $(GRIDXC_ROOT)/share/org.siesta-project/gridxc_$(GRIDXC_CONFIG_PREFIX).mk
  endif
endif

# Define default compilation methods
.c.o:
	$(CC) -c $(CFLAGS) $(INCFLAGS) $(CPPFLAGS) $< 
.F.o:
	$(FC) -c $(FFLAGS) $(INCFLAGS) $(FPPFLAGS) $(FPPFLAGS_fixed_F)  $< 
.F90.o:
	$(FC) -c $(FFLAGS) $(INCFLAGS) $(FPPFLAGS) $(FPPFLAGS_free_F90) $< 
.f.o:
	$(FC) -c $(FFLAGS) $(INCFLAGS) $(FFLAGS_fixed_f)  $<
.f90.o:
	$(FC) -c $(FFLAGS) $(INCFLAGS) $(FFLAGS_free_f90)  $<

endif
