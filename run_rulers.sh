#!/bin/bash
# Runs for the statistical tests: base pools and ruler ladders
#
#   ./run_rulers.sh OUTDIR [INPUT.lst]
#
# From INPUT.lst (default input_cases.lst), with the in-run ensemble switched
# on (nudges of 1e-14 in theta and vapour), writes and runs:
#   base_s0, base_s1, base_s2      the same build with three nudge seeds
#   qv_<size>, dv_<size>, nc_<size>, na_<size>
#                                   one ruler at a time (ruler_qv_rel,
#                                   ruler_dv_rel, ruler_nc_rel, ruler_na_rel),
#                                   seed 0, so each pairs member by member
#                                   with base_s0
# into OUTDIR (inputs, logs and NetCDF files).  The statistical tests are in
# ../analysis/repro_test.py (fpr, power, equiv).
# Relative paths are taken from this folder, which the inputs' case files are
# relative to.
#
# Environment:
#   DRIVER  executable (default ./casim_driver)
#   NP      MPI ranks per run (default 3)
#   JOBS    runs at the same time (default 4)
#   SIZES   ruler sizes (default 1e-14 ... 1e-2)
#   RULERS  rulers to run (default "qv dv nc"; nc needs iopt_act = 0, na
#           needs aerosol, e.g. RULERS="qv dv na" with input_cases_aero.lst)
#   BASE    1 (default) also runs the base pools; 0 skips them, to add a
#           ruler to a folder that has them already
set -euo pipefail
cd "$(dirname "$0")"

out=${1:?usage: run_rulers.sh OUTDIR [INPUT.lst]}
input=${2:-input_cases.lst}
DRIVER=${DRIVER:-./casim_driver}
NP=${NP:-3}
JOBS=${JOBS:-4}
SIZES=${SIZES:-"1e-14 1e-13 1e-12 1e-11 1e-10 1e-9 1e-8 1e-7 1e-6 1e-5 1e-4 1e-3 1e-2"}
RULERS=${RULERS:-"qv dv nc"}
BASE=${BASE:-1}
NUDGE=1.0e-14

mkdir -p "$out"
out=$(cd "$out" && pwd)

# Write OUTDIR/NAME.lst: INPUT with the ensemble on, seed SEED, output NAME.nc,
# and the given extra namelist lines added at the end of driver_nml.
make_input() {
  local name=$1 seed=$2; shift 2
  awk -v out="$out/$name.nc" -v nudge="$NUDGE" -v seed="$seed" -v extra="$*" '
    /^  output_file *=/   { print "  output_file = \x27" out "\x27"; next }
    /^  ens_theta_rel *=/ { print "  ens_theta_rel = " nudge; next }
    /^  ens_qv_rel *=/    { print "  ens_qv_rel    = " nudge; next }
    /^  ens_seed *=/      { print "  ens_seed      = " seed; next }
    /^\/$/ && !done       { n = split(extra, e, ";"); for (i = 1; i <= n; i++) if (e[i] != "") print "  " e[i]; done = 1 }
    { print }' "$input" > "$out/$name.lst"
}

names=()
if [ "$BASE" != 0 ]; then
  for seed in 0 1 2; do
    make_input "base_s$seed" "$seed"
    names+=("base_s$seed")
  done
fi
for r in $RULERS; do
  for s in $SIZES; do
    make_input "${r}_${s}" 0 "ruler_${r}_rel = ${s}"
    names+=("${r}_${s}")
  done
done

run_one() {
  if mpirun -np "$NP" "$DRIVER" "$out/$1.lst" > "$out/$1.log" 2>&1; then
    echo "done   $1"
  else
    echo "FAILED $1 (see $out/$1.log)"
  fi
}
export -f run_one
export out NP DRIVER
printf '%s\n' "${names[@]}" | xargs -P "$JOBS" -I{} bash -c 'run_one {}'
echo "All runs in $out"
