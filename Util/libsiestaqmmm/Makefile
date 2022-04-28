# ---
# Copyright (C) 1996-2016	The SIESTA group
#  This file is distributed under the terms of the
#  GNU General Public License: see COPYING in the top directory
#  or http://www.gnu.org/copyleft/gpl.txt .
# See Docs/Contributors.txt for a list of contributors.
# ---
#
# This makefile is based on the one present in the SOCKET example.
#
# The idea is to use the code in the top Src directory as much as possible.
# This is achieved by the VPATH directive below.
# Other points to note, until we switch to a better building system:
#
#  The arch.make file is supposed to be in $(OBJDIR). This is normally
#  the top Obj, but if you are using architecture-dependent build directories
#  you might want to change this. (If you do not understand this, you do not
#  need to change anything. Power users can do "make OBJDIR=Whatever".)
OBJDIR=Obj
.SUFFIXES:
.SUFFIXES: .f .F .o .a  .f90 .F90 .c

VPATH:=$(shell pwd)/../../Src

default: libsiestaqmmm.so

ARCH_MAKE=../../$(OBJDIR)/arch.make
include $(ARCH_MAKE)

FC_DEFAULT:=$(FC)
FC_SERIAL?=$(FC_DEFAULT)
FC:=$(FC_SERIAL)

DEFS:=$(DEFS_PREFIX)-UMPI $(DEFS) $(DEFS_PREFIX)-UMPI -UMPI_TIMING
FPPFLAGS:=$(DEFS_PREFIX)-UMPI $(FPPFLAGS) $(DEFS_PREFIX)-UMPI -UMPI_TIMING
INCFLAGS:=$(INCFLAGS) -I ../../$(OBJDIR)
LDFLAGS:=$(LDFLAGS) #-nostartfiles
LIBS:= -L ../../$(OBJDIR)

SYSOBJ=$(SYS).o

# Use the makefile in Src/fdf and all the sources there.
OTHER_OBJS=fsockets.o sockets.o
FDF = libfdf.a

libsiestaqmmm.so: siestaqmmm.o siestaqmmm_m.o $(OTHER_OBJS) libfdf.a
	$(FC) -shared -o $@ \
	       $(LDFLAGS) $(OTHER_OBJS) $(INCFLAGS) $(LIBS) \
				 siestaqmmm.o siestaqmmm_m.o $(FDF)

# Dependencies.
fsockets.o: sockets.o
siestaqmmm.o: siestaqmmm_m.o
siestaqmmm_m.o: fsockets.o sockets.o fdf
libfdf.a:
	@if [ -d fdf ]; then rm -rf fdf; fi
	@mkdir fdf
	@cp $(VPATH)/fdf/* fdf/.
	(cd fdf ; $(MAKE) -j 1 \
	  ARCH_MAKE=../../../$(OBJDIR)/arch.make \
		FPPFLAGS="$(FPPFLAGS)" )


# Clean
clean:
	@echo "==> Cleaning object, library, and executable files"
	rm -f fdf.Standard
	rm -rf fdf
	rm -f *.mod *.o *.a *.so

