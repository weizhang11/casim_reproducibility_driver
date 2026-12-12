# CASIM column driver

A standalone driver that runs the CASIM cloud microphysics scheme on columns
of four published single-column cases and writes the member output used by
the statistical reproducibility test of the accompanying PASC paper.

Each column is lifted by a prescribed updraft, as in the 1-D cases of the
Kinematic Driver (KiD; Shipway and Hill 2012). There are no other dynamics,
and columns do not interact. With a small in-run perturbation switched on,
every column of a case becomes one member of an ensemble, so one run gives
150 members per case in the configurations supplied here.

The driver is CPU only and runs with MPI. It covers what the paper's runs
need: the case-column set-up, the rulers, the warm-rain scheme switch and
CASIM's process-rate diagnostics.

## Files

| File | Content |
| --- | --- |
| `main.F90` | the program: configuration, initial state, time loop, output records |
| `driver_cases.F90` | case files, stretched grid, hydrostatic profiles, updraft, upwind advection |
| `driver_io.F90` | NetCDF output |
| `driver_procs.F90` | CASIM's process-rate diagnostics |
| `stubs/` | stand-ins for the ECMWF modules `parkind1` and `yomhook` (profiling off) |
| `mphys_radar_mod.f90` | UM module with the reflectivity constants CASIM needs (Crown copyright) |
| `cases/` | the four case files and `make_cases.py`, which writes them and cites their sources |
| `input_cases.lst` | main configuration: fixed droplet number |
| `input_cases_aero.lst` | activation configuration: droplets activated from aerosol |
| `run_rulers.sh` | base pools and ruler ladders for the statistical tests |
| `compare_nc.py` | bit-for-bit comparison of two output files |
| `build.sh`, `sort_deps.py` | the build |

The CASIM source is not part of this folder. The build uses the tree in
`../src` (CASIM 2026.07.1 with the local modifications used for the paper).
The statistical tests are in `../analysis/repro_test.py`.

## Requirements

- a Fortran compiler with an MPI wrapper called `mpif90` (tested: GNU Fortran
  16.2.0 with Open MPI 5.0.11);
- NetCDF-Fortran with `nf-config` on the `PATH` (tested: 4.6.4);
- `python3` for the build;
- for `compare_nc.py`: numpy and netCDF4; for the statistical tests also
  scipy; for `cases/make_cases.py`: numpy.

The tests were made on macOS 26 on Apple silicon (arm64) with Homebrew
packages (`gcc`, `open-mpi`, `netcdf-fortran`). Other platforms and
compilers have not been tried.

## Build

```
./build.sh                       # build/ and ./casim_driver (-O2)
OPT=-O3 TAG=_O3 ./build.sh       # build_O3/ and ./casim_driver_O3
CASIM_SRC=/path/to/src ./build.sh   # another CASIM tree
./build.sh clean                 # remove every build
```

The flags are `$OPT -g -fbacktrace -ffree-line-length-none` (default `OPT=-O2`)
and the preprocessor flags `-DDEF_MODEL=MODEL_MONC -DMODEL_MONC=4`, as for the
paper. Every `.F90`/`.f90` file under `CASIM_SRC` and under this folder is
compiled, so keep no other Fortran files here.

## Run

Run from this folder (the inputs give the case files relative to it):

```
mpirun -np 3 ./casim_driver input_cases.lst
```

On the test machine a run takes 40 to 50 s on three ranks and writes a file
of 12 to 13 MB, more with member profiles. The console shows the
settings, a line of domain-mean water paths and maxima at step 1 and every
`diag_freq` steps, and a timing summary. Configuration errors stop the run
with an `ERROR:` line and a non-zero exit status.

## Input: `&driver_nml`

Every variable has a default. The supplied inputs set all that matter.

| Variable | Default | Meaning |
| --- | --- | --- |
| `nx`, `ny` | 256, 256 | columns in x and y; the rows (y) are split over the MPI ranks, so `ny` must be at least the number of ranks |
| `dt` | 10.0 | time step (s) |
| `nsteps` | 360 | number of time steps |
| `diag_freq` | 36 | console line at step 1 and every `diag_freq` steps (0: none) |
| `output_freq` | 36 | output record at step 1, every `output_freq` steps and the last step |
| `validation_output` | `.true.` | write the NetCDF file (the name is kept for compatibility with the paper's inputs) |
| `output_file` | `casim_out.nc` | output file |
| `mphys_option` | 22000 | CASIM option code: 22222 is two-moment cloud, rain, ice, snow and graupel, 22000 two-moment cloud and rain without ice |
| `aerosol_option`, `process_level`, `iopt_act` | 0, 0, 0 | CASIM switches (CASIM's defaults): aerosol, aerosol processing, activation (0: fixed droplet number) |
| `fixed_droplet_number` | -1 | droplet number (kg-1) set when cloud forms with `iopt_act = 0`; 0 or less keeps CASIM's value |
| `z_top`, `dz_low`, `z_low`, `dz_top` | 10000, 50, 2000, 400 | stretched grid (m): layers of `dz_low` up to `z_low`, then thickening linearly to `dz_top` at `z_top`; the number of levels follows, and the last layer can end above `z_top` |
| `l_cases` | `.true.` | must be `.true.` (kept for compatibility with the paper's inputs) |
| `case_file(i)`, `case_weight(i)` | none, 1.0 | case files (up to 8, no gaps) and their shares of the columns; with equal weights `nx*ny` must be a multiple of the number of cases |
| `aero_*_N_init`, `aero_*_rm`, `dust_coarse_*`, `aero_kappa` | see `main.F90` | aerosol (numbers m-3, dry radii m) for a case that does not set its own |
| `ens_theta_rel`, `ens_qv_rel`, `ens_seed` | 0, 0, 0 | in-run ensemble: relative perturbation amplitudes of theta and vapour, and the seed |
| `ruler_qv_rel`, `ruler_dv_rel`, `ruler_nc_rel`, `ruler_na_rel` | 0 | rulers (relative changes, below) |
| `kk2013` | `.false.` | Kogan (2013) warm rain instead of Khairoutdinov and Kogan (2000) |
| `member_profile_times(i)` | none | times (s) with full profiles of every member; each must be an output time |
| `process_rate_output` | `.false.` | CASIM's rate of every process for every member |

`process_rate_output` needs `validation_output`, `dt` no longer than CASIM's
microphysics step (10 s with the MONC settings used here) and fixed
sedimentation substeps (`l_subseds_maxv = .false.`, CASIM's default).

A case file holds the namelist `&case_nml`: name and source, surface
pressure, theta and vapour against height, the theta gradient above the last
level, the updraft (`w_max`, pulse length `w_t1`, `w_ztop`, `w_dz_taper`)
and, optionally, aerosol numbers. The updraft is
`w(z,t) = w_max S(z) sin(pi t / w_t1)` for `0 < t < w_t1`, with `S = 1` up to
`w_ztop`, falling to 0 as cos^2 over `w_dz_taper`. In the supplied cases the
pulse lasts the first hour of the two-hour runs.

## Ensemble, rulers and the scheme switch

**Ensemble.** With `ens_theta_rel` or `ens_qv_rel` above zero, every level of
every column except the first column of each case gets its own relative
change of theta and vapour at the start, `rel * u` with `u` in [-1, 1). The
values of `u` come from an integer hash of the seed, the field, the level
and the column's global position, so they do not depend on the number of
MPI ranks.
The air the updraft brings in at the bottom of a column carries that
column's perturbed lowest level. The first column of each case keeps the
unperturbed profile and is member 1, the reference member. The paper uses
`1e-14` for both fields.

**Reference ensemble and pools.** A base pool is one run of a configuration
with the ensemble on. `base_s0` of the `-O2` build is the reference
ensemble. `base_s1` and `base_s2` (other seeds) serve to estimate how often
the tests reject two ensembles of the same build.

**Rulers.** A ruler is a deliberate change of known size, the same in every
column, that measures what the tests can detect and sets the equivalence
tolerance. Each is relative (new = old (1 + rel)):

- `ruler_qv_rel`: starting water vapour of every case and of the inflowing air;
- `ruler_dv_rel`: CASIM's diffusivity of water vapour in air (`Dv`);
- `ruler_nc_rel`: the fixed droplet number (needs `iopt_act = 0` and a CASIM
  that keeps `fixed_cloud_number` in double precision, as `../src` does; the
  driver stops otherwise);
- `ruler_na_rel`: the accumulation-mode aerosol number, with the mass scaled
  so the particle size is unchanged (needs `aerosol_option > 0`).

**Scheme switch.** `kk2013 = .true.` sets CASIM's `l_kk00 = .false.`, so
autoconversion and accretion follow Kogan (2013). The paper uses it as the
deliberate scheme change.

## Output

One NetCDF-4 file, written by rank 0. Run settings are global attributes
(grid, options, `mpi_ranks`, `timestep_s`, ensemble settings, rulers,
`fixed_cloud_number`, `Dv`, `kk2013`, wall-clock times). The attribute
`build_mode` is always `OpenMP CPU`, as in the archived runs, although this
driver has no OpenMP.

At every output time:

| Variable | Dimensions | Units | Content |
| --- | --- | --- | --- |
| `time` | time | s | elapsed time |
| `z` | nz | m | cell-centre height |
| `cwp`, `rwp` | time | g m-2 | domain-mean cloud and rain water path |
| `hydrometeor_water_path` | 5, time | g m-2 | domain-mean path of cloud, rain, ice, snow, graupel |
| `thermodynamic_state`, `thermodynamic_tendency` | nz, 2, time | kg kg-1, K (per s) | vapour and theta of global column (1, 1), and their tendencies |
| `q_state`, `q_tendency` | nz, 13, time | see below | CASIM's q1..q13 in column (1, 1) |
| `aerosol_state`, `aerosol_tendency` | nz, 20 (17), time | CASIM units | CASIM's a1..a20 in column (1, 1) |
| `cloud_fraction` | nz, 5, time | 1 | liquid, rain, ice, snow, graupel |
| `qc`, `qr` | nz, time | kg kg-1 | cloud and rain mass in column (1, 1) |
| `*_stats` | 4, field, time | as the field | minimum, maximum, sum and sum of squares over every grid point |
| `*_types` | nz, field, case, time | as the field | the same profiles for the first column of each case |
| `type_column` | 2, case | | global (i, j) of that column |
| `type_columns_differing` | case, time | | values where the columns of a case are not all equal (all of them in an ensemble) |
| `member_water_path` | 5, member, case, time | g m-2 | column mass path of each hydrometeor |
| `member_number_path` | 5, member, case, time | m-2 | column number path of each hydrometeor |
| `member_vapour_path` | member, case, time | kg m-2 | column vapour path |
| `member_theta_change_path` | member, case, time | K kg m-2 | sum of rho dz (theta - starting theta of the case) |
| `member_surface_precip_rate` | member, case, time | mm h-1 | surface precipitation in the last step, all hydrometeors, from the column water budget of the CASIM tendencies |
| `member_surface_precip` | member, case, time | mm | surface precipitation since the start |
| `member_process_total` | 67, member, case, time | kg m-2 (p*), m-2 (n*) | column total of each CASIM process since the start (`process_rate_output`) |

At the times of `member_profile_times`: `member_profile` (nz, field, member,
case, profile_time), the state and tendency of every member, and with
`process_rate_output` also `member_process_profile`, CASIM's process rates in
the last step (single precision, kg kg-1 s-1 or kg-1 s-1). The attributes
`field_order` and `process_order` name the fields and processes (the process
names are those of CASIM's `generic_diagnostic_variables`).

`member_count` and `member_column` give the members of each case and their
global (i, j). Members are numbered in the order of their global column
number, so a member has the same number for any number of ranks. With
unequal case weights the members past `member_count` hold the fill value.

CASIM's q fields: q1 cloud, q2 rain, q6 ice, q7 snow and q8 graupel mass
(kg kg-1); q3, q4, q9, q10 and q11 the matching numbers (kg-1); q5, q12 and
q13 third moments (unused in the two-moment options). Tendencies are per
second. The aerosol attributes `aerosol_index_order` and `aerosol_indices`
give CASIM's index of each aerosol variable.

## Reproducing the paper's runs

From this folder, after `./build.sh` (OUT is any output folder, and
relative paths are taken from this folder):

```
# main configuration: base pools (seeds 0, 1, 2) and the qv, dv, nc ladders
SIZES="1e-16 1e-15 1e-14 1e-13 1e-12 1e-11 1e-10 1e-9 1e-8 1e-7 1e-6 1e-5 1e-4 1e-3 1e-2 1e-1" \
  ./run_rulers.sh $OUT/main_ladder
BASE=0 RULERS="dv nc" SIZES=1e0 ./run_rulers.sh $OUT/main_ladder

# activation configuration: the same with the qv, dv, na ladders
SIZES="1e-16 1e-15 1e-14 1e-13 1e-12 1e-11 1e-10 1e-9 1e-8 1e-7 1e-6 1e-5 1e-4 1e-3 1e-2 1e-1" \
  RULERS="qv dv na" ./run_rulers.sh $OUT/activation_ladder input_cases_aero.lst
BASE=0 RULERS="dv na" SIZES=1e0 ./run_rulers.sh $OUT/activation_ladder input_cases_aero.lst
```

`run_rulers.sh` also takes `DRIVER` (executable, default `./casim_driver`),
`NP` (ranks, default 3) and `JOBS` (runs at the same time, default 4).

The scheme change and the compiler options use the seed-0 input of each
configuration:

```
# Kogan (2013) warm rain
awk '/^  output_file/ { sub(/base_s0\.nc/, "kk2013_base_s0.nc") }
     /^\/$/ { print "  kk2013 = .true." } { print }' \
    $OUT/main_ladder/base_s0.lst > $OUT/kk2013_main_base_s0.lst
mpirun -np 3 ./casim_driver $OUT/kk2013_main_base_s0.lst

# compiler options: -O0, -O3, "-O2 -ffast-math", "-O2 -ffp-contract=off"
OPT=-O0 TAG=_O0 ./build.sh
sed 's/base_s0\.nc/O0_main_base_s0.nc/' $OUT/main_ladder/base_s0.lst > $OUT/O0_main_base_s0.lst
mpirun -np 3 ./casim_driver_O0 $OUT/O0_main_base_s0.lst
```

Repeat with `$OUT/activation_ladder/base_s0.lst` for the activation
configuration. The statistical tests (`compare`, `fpr`, `power`, `tost`,
`equiv`) are run with `../analysis/repro_test.py`, and the archive of the
paper gives the exact invocations.

## Checking a run bit for bit

```
python3 compare_nc.py ARCHIVED.nc NEW.nc            # every variable
python3 compare_nc.py ARCHIVED.nc NEW.nc --only member_
```

`compare_nc.py` compares the stored arrays bit for bit, fill values
included, and lists differences in dimensions and attributes separately (it
ignores the wall-clock attributes). The exit status is 0 when every array is
identical.

With the same compiler, flags, CASIM source and number of ranks, a rebuilt
driver reproduced the archived output arrays bit for bit on the test
machine. Expect two kinds of attribute difference against the archive: the
free-text attribute `process_note` was reworded, and files written before
the attributes `kk2013` and `ruler_na_rel` existed do not have them.

The domain statistics (`*_stats`) and the domain-mean paths (`cwp`, `rwp`,
`hydrometeor_water_path`) are sums over the MPI ranks, so their last bits
depend on the number of ranks. The member variables do not, so compare
them with `--only member_`. One exception: with a single rank,
`member_surface_precip_rate` can hold -0.0 where more ranks give +0.0 (on
several ranks the sum over ranks adds +0.0 from the ranks that do not hold
the member). The values are equal, but their bits differ.

## Limitations

- Prescribed updraft only: no other dynamics, no mixing between columns and
  no subgrid cloud scheme (cloud fractions are 0 or 1).
- Bit-for-bit agreement needs the same compiler, flags, CASIM source and,
  for the domain statistics, the same number of ranks.
- `process_rate_output` and `ruler_nc_rel` rely on the CASIM tree in
  `../src`. With another tree the driver stops if the process rates are not
  filled as it expects or if the droplet-number change cannot be made.
  Other CASIM versions have not been tested.
- CASIM stores its process rates in single precision, so a process total
  cannot resolve a relative change below about 6e-8 of its value.
- Input files of the development versions that set an idealised domain
  (`nz`, `T_sfc`, `qc_init` and similar) are not accepted.
- CPU only.

## Licence

CASIM is (C) Crown Copyright, Met Office, and is distributed under the BSD
3-Clause licence (`LICENCE` and `COPYRIGHT.txt` at the top of the
repository). `mphys_radar_mod.f90` is Met Office code with its own Crown
copyright notice, which refers to `COPYRIGHT.txt`. The licence of the
driver's own files is to be added by the authors before release.

## How this version was made

This public version was prepared from the development driver with the help
of an AI coding assistant. Code for other platforms and unused options was
removed, and comments and messages were edited. The numerical code was not
changed, and every step was checked by bit-for-bit regression tests against
the outputs of the original driver.

## References

Khairoutdinov, M. and Kogan, Y. (2000): A new cloud physics parameterization
in a large-eddy simulation model of marine stratocumulus. Mon. Wea. Rev. 128,
229-243. https://doi.org/10.1175/1520-0493(2000)128%3C0229:ANCPPI%3E2.0.CO;2

Kogan, Y. (2013): A cumulus cloud microphysics parameterization for
cloud-resolving models. J. Atmos. Sci. 70, 1423-1436.
https://doi.org/10.1175/JAS-D-12-0183.1

Shipway, B. J. and Hill, A. A. (2012): Diagnosis of systematic differences
between multiple parametrizations of warm rain microphysics using a
kinematic framework. Q. J. R. Meteorol. Soc. 138, 2196-2211.
https://doi.org/10.1002/qj.1913
