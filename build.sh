#!/bin/bash
# Build the CASIM driver with gfortran through the MPI wrapper mpif90.
#
#   ./build.sh                    build/ and ./casim_driver
#   OPT=-O3 TAG=_O3 ./build.sh    build_O3/ and ./casim_driver_O3
#   ./build.sh clean              remove every build directory and executable
#
# Environment:
#   OPT        optimisation flags (default -O2, as for the manuscript runs)
#   TAG        suffix for the build directory and the executable (default none)
#   CASIM_SRC  CASIM source tree (default ../src)
#
# Needs mpif90 (e.g. Open MPI with gfortran), NetCDF-Fortran with nf-config on
# the PATH, and python3.  Every .F90/.f90 file under CASIM_SRC and under this
# folder is compiled, in the order given by sort_deps.py (each module before
# the files that use it), and the objects are linked into one executable.
set -euo pipefail

DRIVER_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
CASIM_SRC=${CASIM_SRC:-$DRIVER_DIR/../src}
OPT=${OPT:--O2}
TAG=${TAG:-}
FC=mpif90

if [[ ${1:-} == clean ]]; then
  rm -rf "$DRIVER_DIR"/build "$DRIVER_DIR"/build_* "$DRIVER_DIR"/casim_driver "$DRIVER_DIR"/casim_driver_*
  exit 0
elif [[ $# -gt 0 ]]; then
  echo "usage: [OPT=...] [TAG=...] [CASIM_SRC=...] ./build.sh [clean]" >&2
  exit 2
fi

BUILD=$DRIVER_DIR/build$TAG
TARGET=$DRIVER_DIR/casim_driver$TAG

# -g -fbacktrace: a backtrace on a run-time error.  -ffree-line-length-none:
# a few CASIM lines are longer than 132 characters.  CASIM is preprocessed
# as for its MONC interface.
FFLAGS="$OPT -g -fbacktrace -ffree-line-length-none"
PPFLAGS="-DDEF_MODEL=MODEL_MONC -DMODEL_MONC=4 $(nf-config --fflags)"
MODFLAGS="-J $BUILD -I $BUILD"
NETCDF_LIBS="$(nf-config --flibs) -L$(dirname "$(dirname "$(command -v nf-config)")")/lib"

echo "FC        : $FC ($($FC --version | head -1))"
echo "Flags     : $FFLAGS $PPFLAGS"
echo "CASIM src : $CASIM_SRC"
echo "Build dir : $BUILD"

mkdir -p "$BUILD"
SOURCES=()
while IFS= read -r src; do
  SOURCES+=("$src")
done < <(python3 "$DRIVER_DIR/sort_deps.py" "$CASIM_SRC" "$DRIVER_DIR")

for src in "${SOURCES[@]}"; do
  name=$(basename "$src")
  echo "  FC  $name"
  $FC -c $FFLAGS $PPFLAGS $MODFLAGS -o "$BUILD/${name%.*}.o" "$src"
done
echo "  LD  ${TARGET##*/}"
$FC $FFLAGS $PPFLAGS $MODFLAGS $NETCDF_LIBS -o "$TARGET" "$BUILD"/*.o

echo "Built $TARGET"
echo "Run:  mpirun -np 3 $TARGET input_cases.lst"
