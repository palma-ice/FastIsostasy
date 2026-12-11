.SUFFIXES: .f .F .F90 .f90 .o .mod
.SHELL: /bin/sh

# PATH options
srcdir = src
objdir = libisostasy/include
bindir = libisostasy/bin

# Command-line options at make call
debug  ?= 0
openmp ?= 0 

## COMPILER CONFIGURATION ##
# Loaded from a config/<host> fragment by `python config.py config/<host>`,
# or assembled by `configme`. The fragment defines the compiler (FC,
# FFLAGS, FFLAGS_OPENMP, DFLAGS_*), netCDF wiring (INC_NC, LIB_NC), and
# any host-specific overrides (e.g. LFLAGS_EXTRA).

<COMPILER_CONFIGURATION>

## SHARED DEPENDENCY WIRING ##
# Pulled in after the compiler/machine fragment so it can reference FFLAGS,
# FFLAGS_OPENMP, LIB_NC, and LFLAGS_EXTRA set there. Defines the FESMUTILS
# and FFTW paths, the openmp= build switch, and the final LFLAGS.

include config/common.mk

# Determine whether to use normal flags or debugging flags
DFLAGS   = $(DFLAGS_NODEBUG)
ifeq ($(debug), 1)
	DFLAGS   = $(DFLAGS_DEBUG)
endif

# Debugging flags with profiling output enabled
ifeq ($(debug), 2)
	DFLAGS   = $(DFLAGS_PROFILE)
endif

###############################################
##
## List of source files
##
###############################################

# 0 dependence
$(objdir)/precision.o: $(srcdir)/precision.f90
	$(FC) $(DFLAGS) $(FFLAGS) $(INC_NC) -c -o $@ $<

$(objdir)/isostasy_defs.o: $(srcdir)/isostasy_defs.f90
	$(FC) $(DFLAGS) $(FFLAGS) -c -o $@ $<

# 1 dependence
$(objdir)/isos_utils.o: $(srcdir)/isos_utils.f90 $(objdir)/isostasy_defs.o
	$(FC) $(DFLAGS) $(FFLAGS) -c -o $@ $<

$(objdir)/finite_differences.o: $(srcdir)/finite_differences.f90 $(objdir)/isostasy_defs.o
	$(FC) $(DFLAGS) $(FFLAGS) -c -o $@ $<

$(objdir)/green_functions.o: $(srcdir)/green_functions.f90 $(objdir)/isostasy_defs.o
	$(FC) $(DFLAGS) $(FFLAGS) -c -o $@ $<

$(objdir)/kelvin_function.o: $(srcdir)/kelvin_function.f90 $(objdir)/isostasy_defs.o
	$(FC) $(DFLAGS) $(FFLAGS) -c -o $@ $<

$(objdir)/integrators.o: $(srcdir)/integrators.f90 $(objdir)/isostasy_defs.o
	$(FC) $(DFLAGS) $(FFLAGS) -c -o $@ $<

# 2 dependences
$(objdir)/convolutions.o: $(srcdir)/convolutions.f90 $(objdir)/isostasy_defs.o $(objdir)/isos_utils.o
	$(FC) $(DFLAGS) $(FFLAGS) -c -o $@ $<

$(objdir)/lv_xlra.o: $(srcdir)/lv_xlra.f90 $(objdir)/isostasy_defs.o $(objdir)/convolutions.o
	$(FC) $(DFLAGS) $(FFLAGS) -c -o $@ $<

$(objdir)/sealevel.o: $(srcdir)/sealevel.f90 $(objdir)/isostasy_defs.o $(objdir)/isos_utils.o
	$(FC) $(DFLAGS) $(FFLAGS) -c -o $@ $<

# > 2 dependences
$(objdir)/barysealevel.o: $(srcdir)/barysealevel.f90 $(objdir)/isos_utils.o
	$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) -c -o $@ $<

$(objdir)/isostasy_io.o: $(srcdir)/isostasy_io.f90 $(objdir)/isostasy_defs.o
	$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_NC) -c -o $@ $<

$(objdir)/lv_elva.o: $(srcdir)/lv_elva.f90 $(objdir)/isostasy_defs.o $(objdir)/finite_differences.o $(objdir)/isos_utils.o
	$(FC) $(DFLAGS) $(FFLAGS) -c -o $@ $<

$(objdir)/fastisostasy.o: $(srcdir)/fastisostasy.f90 $(objdir)/isostasy_defs.o $(objdir)/isos_utils.o \
						$(objdir)/isostasy_io.o $(objdir)/lv_elva.o \
						$(objdir)/green_functions.o $(objdir)/kelvin_function.o $(objdir)/sealevel.o \
						$(objdir)/lv_xlra.o $(objdir)/barysealevel.o $(objdir)/integrators.o
	$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_NC) -c -o $@ $<

$(objdir)/isostasy_benchmarks.o: $(srcdir)/isostasy_benchmarks.f90 $(objdir)/isostasy_defs.o
	$(FC) $(DFLAGS) $(FFLAGS) -c -o $@ $<

isostasy_libs = 	$(objdir)/precision.o \
					$(objdir)/isostasy_defs.o \
					$(objdir)/isos_utils.o \
					$(objdir)/convolutions.o \
					$(objdir)/finite_differences.o \
					$(objdir)/green_functions.o \
					$(objdir)/kelvin_function.o \
					$(objdir)/integrators.o \
					$(objdir)/sealevel.o \
					$(objdir)/lv_xlra.o \
					$(objdir)/barysealevel.o \
					$(objdir)/isostasy_io.o \
					$(objdir)/lv_elva.o \
					$(objdir)/fastisostasy.o \

###############################################
##
## Compilation of complete programs
##
###############################################

# Static library compilation
isostasy-static: $(isostasy_libs)
	ar rc $(objdir)/libisostasy.a $(isostasy_libs)
	ranlib $(objdir)/libisostasy.a
	@echo " "
	@echo "    $(objdir)/libisostasy.a is ready."
	@echo " "

test_isostasy : isostasy-static $(objdir)/isostasy_benchmarks.o
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_NC) -o $(bindir)/test_isostasy.x tests/test_isostasy.f90 \
			-L${CURDIR}/libisostasy/include -lisostasy $(objdir)/isostasy_benchmarks.o $(LFLAGS)
		@echo " "
		@echo "    test_isostasy.x is ready."
		@echo " "

test_isostasy_looped : isostasy-static $(objdir)/isostasy_benchmarks.o
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_NC) -o $(bindir)/test_isostasy_looped.x tests/test_isostasy_looped.f90 \
			-L${CURDIR}/libisostasy/include -lisostasy $(objdir)/isostasy_benchmarks.o $(LFLAGS)
		@echo " "
		@echo "    test_isostasy_looped.x is ready."
		@echo " "

test_sealevel_bsl : isostasy-static
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_NC) -o $(bindir)/test_sealevel_bsl.x tests/test_sealevel_bsl.f90 \
			-L${CURDIR}/libisostasy/include -lisostasy $(LFLAGS)
		@echo " "
		@echo "    test_sealevel_bsl.x is ready. Run it from this directory:"
		@echo "    ./libisostasy/bin/test_sealevel_bsl.x"
		@echo " "

clean:
	rm -f $(bindir)/*.x
	rm -f  *.x gmon.out $(objdir)/*.o $(objdir)/*.mod $(objdir)/*.a $(objdir)/*.so
	rm -rf *.x.dSYM

