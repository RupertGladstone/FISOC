# GNU Makefile for TestFISOCParentPattern -- the standalone smoke test for
# the FISOC_parent Init/Run/Finalize split (see TestFISOCParentPattern.f90
# and the "embed-run-split" plan). Modelled on the main FISOC Makefile
# (../../Makefile), but:
#   - always builds against the dependency-free dummy ISM/OM wrappers
#     (FISOC_ISM=dummy, FISOC_OM=dummy are hardcoded below, not read from
#     the environment) -- this test has no interest in a real ISM/OM.
#   - compiles TestFISOCParentPattern.f90 instead of FISOC_caller.f90, and
#     links against the same FISOC_parent/FISOC_OM/FISOC_ISM/FISOC_coupler/
#     FISOC_utils/FISOC_types objects, sourced from ../../src via VPATH.
#   - builds into its own local build/ subdirectory so its .o/.mod files
#     never collide with (or overwrite) whatever the main Makefile has
#     already built in ../../src for a real ISM/OM combination.
#
# NOTE: this Makefile has not been build-tested (no local ESMF/gfortran
# available while writing it) -- sanity-check FISOC_ISM_INCLUDE/
# FISOC_OM_INCLUDE and friends below against whatever ../../buildFISOC_*.sh
# normally exports before relying on it.
#
# Usage:
#   export ESMFMKFILE=/path/to/esmf.mk
#   make
#   ( cd ../.. && ./Tests/TestFISOCParentPattern/TestFISOCParentPattern )
# (run from the FISOC repo root so ./FISOC_config.rc is found, exactly like
# FISOC_caller normally is)

TEST_EXE = TestFISOCParentPattern
SRCDIR   = ../../src
BUILDDIR = build

FISOC_ISM ?= dummy
FISOC_OM  ?= dummy

ifneq ($(origin ESMFMKFILE), environment)
 $(error Environment variable ESMFMKFILE was not set.)
endif

include $(ESMFMKFILE)

VPATH = $(SRCDIR)

CPPFLAGS += -D FISOC_ISM_MESH -D FISOC_OM_GRID

# Dummy wrappers need no real include/lib paths -- kept here (rather than
# left unset) because the shared compile rule below always passes
# -I$(FISOC_ISM_INCLUDE)/-I$(FISOC_OM_INCLUDE), and an empty value there
# would pass a bare "-I" to the compiler.
FISOC_ISM_INCLUDE ?= .
FISOC_OM_INCLUDE  ?= .

.SUFFIXES: .f90
$(BUILDDIR)/%.o : %.f90 | $(BUILDDIR)
	$(ESMF_F90COMPILER) $(FFLAGS) -c $(ESMF_F90COMPILEOPTS) $(ESMF_F90COMPILEPATHS) $(ESMF_F90COMPILEFREENOCPP) -I$(FISOC_ISM_INCLUDE) -I$(FISOC_OM_INCLUDE) $(CPPFLAGS) -cpp -J$(BUILDDIR) -I$(BUILDDIR) -o $@ $<

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

CORE_OBJS = $(BUILDDIR)/FISOC_types.o $(BUILDDIR)/FISOC_utils.o \
            $(BUILDDIR)/FISOC_coupler.o \
            $(BUILDDIR)/FISOC_ISM_Wrapper_$(FISOC_ISM).o $(BUILDDIR)/FISOC_ISM.o \
            $(BUILDDIR)/FISOC_OM_Wrapper_$(FISOC_OM).o $(BUILDDIR)/FISOC_OM.o \
            $(BUILDDIR)/FISOC_parent.o

$(TEST_EXE): $(BUILDDIR)/$(TEST_EXE).o $(CORE_OBJS)
	$(ESMF_F90LINKER) $(ESMF_F90LINKOPTS) $(ESMF_F90LINKPATHS) $(ESMF_F90LINKRPATHS) -o $@ $(BUILDDIR)/$(TEST_EXE).o $(CORE_OBJS) $(ESMF_F90ESMFLINKLIBS) $(FFLAGS)

$(BUILDDIR)/$(TEST_EXE).o:          TestFISOCParentPattern.f90 $(BUILDDIR)/FISOC_parent.o | $(BUILDDIR)
$(BUILDDIR)/FISOC_parent.o:         FISOC_parent.f90 $(BUILDDIR)/FISOC_OM.o $(BUILDDIR)/FISOC_ISM.o $(BUILDDIR)/FISOC_coupler.o $(BUILDDIR)/FISOC_types.o | $(BUILDDIR)
$(BUILDDIR)/FISOC_coupler.o:        FISOC_coupler.f90 | $(BUILDDIR)
$(BUILDDIR)/FISOC_ISM.o:            FISOC_ISM.f90 $(BUILDDIR)/FISOC_ISM_Wrapper_$(FISOC_ISM).o $(BUILDDIR)/FISOC_utils.o | $(BUILDDIR)
$(BUILDDIR)/FISOC_OM.o:             FISOC_OM.f90 $(BUILDDIR)/FISOC_OM_Wrapper_$(FISOC_OM).o $(BUILDDIR)/FISOC_utils.o | $(BUILDDIR)
$(BUILDDIR)/FISOC_ISM_Wrapper_$(FISOC_ISM).o: FISOC_ISM_Wrapper_$(FISOC_ISM).f90 $(BUILDDIR)/FISOC_types.o $(BUILDDIR)/FISOC_utils.o | $(BUILDDIR)
$(BUILDDIR)/FISOC_OM_Wrapper_$(FISOC_OM).o:   FISOC_OM_Wrapper_$(FISOC_OM).f90 $(BUILDDIR)/FISOC_types.o $(BUILDDIR)/FISOC_utils.o $(BUILDDIR)/FISOC_coupler.o | $(BUILDDIR)
$(BUILDDIR)/FISOC_utils.o:          FISOC_utils.f90 $(BUILDDIR)/FISOC_types.o | $(BUILDDIR)
$(BUILDDIR)/FISOC_types.o:          FISOC_types.f90 | $(BUILDDIR)

.PHONY: clean
clean:
	rm -rf $(BUILDDIR) $(TEST_EXE)
