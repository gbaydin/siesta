# ---
# Copyright (C) 1996-2016	The SIESTA group
#  This file is distributed under the terms of the
#  GNU General Public License: see COPYING in the top directory
#  or http://www.gnu.org/copyleft/gpl.txt .
# See Docs/Contributors.txt for a list of contributors.
# ---
#
# Makefile for QMMM library communication example.

.SUFFIXES: .f .F .o .a  .f90 .F90 .c

OBJDIR=Obj
VPATH:=$(shell pwd)/../../../../Src

default: driver

ARCH_MAKE=../../../../$(OBJDIR)/arch.make
include $(ARCH_MAKE)

FC_DEFAULT:=$(FC)
FC_SERIAL?=$(FC_DEFAULT)
FC:=$(FC_SERIAL)

DEFS:=$(DEFS_PREFIX)-UMPI $(DEFS) $(DEFS_PREFIX)-UMPI
FPPFLAGS:=$(DEFS_PREFIX)-UMPI $(FPPFLAGS) $(DEFS_PREFIX)-UMPI
INCFLAGS:=$(INCFLAGS)
SYSOBJ=$(SYS).o

driver: driver.o
	$(FC) -o $@ \
	       $(LDFLAGS) driver.o -L ../../ -lsiestaqmmm

clean:
	@echo "==> Cleaning object, library, and executable files"
	rm -f driver
	rm -f *.mod *.o

