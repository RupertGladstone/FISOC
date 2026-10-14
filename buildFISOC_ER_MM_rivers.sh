#!/usr/bin/env bash
                                                                                  
export CPPFLAGS="$CPPFLAGS -D FISOC_MPI"

export FISOC_INSTALL_DIR="/projappl/project_2002875/installs/FISOC_ER_MM_rivers"

export FISOC_EXE="FISOC_caller"

module purge

module load cmake
module load esmf/release
module load elmer/FISOC
##module load roms/MM_rivers
module list

export FFLAGS="-g -fbacktrace -fbounds-check" # -check bounds"
##export FFLAGS="-g -traceback -debug extended"
##export FFLAGS=" += -fbacktrace -g -O0 -fbounds-check" #-Wall
## -O0 -g -fbacktrace -fcheck=all # -Wall
## -fbacktrace -g -debug -DD  -O0 # -inline-debug-info
##export FFLAGS="$FFLAGS -g -check all -fpe0 -warn -traceback -debug extended -check bounds"
##export FFLAGS="$FFLAGS -g"
## -O3 -xHost #-ipo

export FISOC_AM="dummy"
export FISOC_AM_LIBS=""
export FISOC_AM_LIBPATH="$HOME"
export FISOC_AM_INCLUDE="$HOME"

# $ELMER_HOME is set by module
export FISOC_ISM="Elmer"
export FISOC_ISM_LIBS="-lelmersolver -lmatc -lfhuti -larpack -lparpack"
export FISOC_ISM_INCLUDE="$ELMER_HOME/share/elmersolver/include"
export FISOC_ISM_LIBPATH="$ELMER_HOME/lib/elmersolver/"

export FISOC_OM="ROMS"
export FISOC_OM_LIBS="-lROMS"
export FISOC_OM_INCLUDE="/projappl/project_2002875/source/ROMSIceShelf_rivers/Build_roms"
export FISOC_OM_LIBPATH="/projappl/project_2002875/source/ROMSIceShelf_rivers/Build_roms"
export CPPFLAGS="$CPPFLAGS -D ROMS4"
export CPPFLAGS="$CPPFLAGS -D ROMS_DDDT"
export CPPFLAGS="$CPPFLAGS -D ROMS_DSDT"

#make info
make clean
make install

# to run, for example:
# mpirun -np 4 FISOC_caller

