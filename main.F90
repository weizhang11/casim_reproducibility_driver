! CASIM standalone driver
!
! Runs the CASIM microphysics scheme on columns of published single-column
! cases (one case_file each), lifted by a prescribed updraft as in the 1-D
! cases of the Kinematic Driver (KiD; Shipway and Hill 2012).  There are no
! other dynamics, and columns do not interact.  With ens_theta_rel or
! ens_qv_rel above zero, each column of a case is one member of an ensemble:
! every level gets a small deterministic change in potential temperature and
! water vapour at the start, except in the first column of the case (the
! reference).
!
! Each time step:
!   1. prescribed updraft of each case at the middle of the step
!   2. first-order upwind advection of every field with it, then the cloud
!      fractions (all or nothing) for CASIM
!   3. CASIM microphysics (shipway_microphysics), which returns tendencies in
!      units per second (l_tendency = .true., CASIM's default)
!   4. surface precipitation from the column water budget and, with
!      process_rate_output, CASIM's own process rates
!   5. new = old + tendency * dt, clipped at zero for every field but theta
!      (aerosol fields only with l_process), then the cloud fractions again
!   6. diagnostics on the console and, at output times, the NetCDF output
!
! Parallelisation: each MPI rank owns ny_local consecutive rows of the
! nx x ny columns.  Only diagnostics and output need communication (reduced
! to rank 0).  The case, member number and perturbation of a column depend
! only on its global position, so the members are the same for any number of
! ranks.
!
! Files: driver_cases.F90 (cases, grid, updraft, advection), driver_io.F90
! (NetCDF output), driver_procs.F90 (process rates).  README.md describes the
! namelist &driver_nml, the output and how to reproduce the manuscript runs.
!
! Usage: mpirun -np N ./casim_driver INPUT_FILE

program casim_driver

  use mpi
  use variable_precision,  only: wp
  use mphys_parameters,    only: rain_params
  use mphys_switches,      only: set_mphys_switches, l_warm, aerosol_option, iopt_act, &
       max_step_length, max_sed_length, l_subseds_maxv, l_kk00,                     &
       process_level, l_process, l_passivenumbers, l_passivenumbers_ice, &
       i_am1, i_an1, i_am2, i_an2, i_am3, i_an3, i_am4, i_am5, i_am6, i_an6, &
       i_am7, i_am8, i_am9, i_am10, i_an10, i_an11, i_an12, i_ak1, i_ak2, i_ak3
  use mphys_constants,     only: fixed_aerosol_sigma, fixed_aerosol_density, fixed_cloud_number, &
                                 Dv
  use casim_parent_mod,    only: casim_parent, parent_monc
  use initialize,          only: mphys_init, mphys_finalise
  use micro_main,          only: shipway_microphysics
  use driver_io,           only: io_create, io_write_step, io_write_types, io_write_timing, &
                                 io_close, nprof_g, ip_ts, ip_tt, ip_qs, &
                                 ip_qt, ip_as, ip_at, ip_cf, io_add_members,               &
                                 io_write_member_summaries, io_write_member_profile,       &
                                 nmsum_g, im_wp, im_np, im_vp, im_thp, im_pr, im_pt,       &
                                 io_write_member_process_totals,                           &
                                 io_write_member_process_profile, io_put_global_real
  use driver_procs,        only: nproc_g, proc_names, procs_enable, procs_get_column, &
                                 ip_psedr, ip_nsedr
  use driver_cases,        only: max_cases, case_t, read_case, count_grid_levels, build_grid, &
                                 case_profiles, hydrostatic, updraft_shape, &
                                 updraft_time_factor, upwind_column

  implicit none

  ! ---------------------------------------------------------------------------
  ! MPI
  ! ---------------------------------------------------------------------------
  integer :: ierr, my_rank, n_ranks

  ! ---------------------------------------------------------------------------
  ! Namelist &driver_nml.  Every variable has a default (README.md lists
  ! them); at least case_file(1) must be given.
  ! ---------------------------------------------------------------------------
  integer  :: nx           = 256          ! columns in x
  integer  :: ny           = 256          ! columns in y (distributed across ranks)
  real(wp) :: dt           = 10.0_wp      ! timestep (s)
  integer  :: nsteps       = 360          ! number of timesteps
  integer  :: diag_freq    = 36           ! console diagnostic print every N steps
  integer  :: output_freq  = 36           ! NetCDF output every N steps
  logical  :: validation_output = .true.  ! write the NetCDF output file
  integer  :: mphys_option = 22000        ! CASIM moment option (22000 = 2M cloud+rain)
  character(len=256) :: input_file
  character(len=256) :: output_file = 'casim_out.nc'

  real(wp) :: z_top      = 10000.0_wp    ! domain top height (m)
  real(wp) :: aero_aitken_N_init = 5.0e7_wp  ! soluble Aitken number (#/m3)
  real(wp) :: aero_accum_N_init  = 1.0e8_wp  ! soluble accumulation number (#/m3)
  real(wp) :: aero_coarse_N_init = 1.0e6_wp  ! soluble coarse number (#/m3)
  real(wp) :: dust_coarse_N_init = 1.0e5_wp  ! insoluble coarse dust number (#/m3)
  real(wp) :: aero_aitken_rm     = 2.0e-8_wp ! soluble Aitken dry mean radius (m)
  real(wp) :: aero_accum_rm      = 5.0e-8_wp ! soluble accumulation dry mean radius (m)
  real(wp) :: aero_coarse_rm     = 5.0e-7_wp ! soluble coarse dry mean radius (m)
  real(wp) :: dust_coarse_rm     = 5.0e-7_wp ! insoluble coarse dust dry mean radius (m)
  real(wp) :: aero_kappa         = 0.5_wp    ! soluble hygroscopicity field

  ! Case columns.  Each column type is one case, read from the namelist file
  ! case_file(i); case_weight(i) is its relative share of the columns.  The
  ! aerosol numbers above are the default for a case that does not set its own.
  ! All cases share a stretched grid from the surface to z_top: layers of
  ! dz_low up to z_low, then growing linearly with height to dz_top at z_top
  ! (nz follows from the grid).
  logical  :: l_cases = .true.
  character(len=256) :: case_file(max_cases) = ''
  real(wp) :: case_weight(max_cases) = 1.0_wp
  real(wp) :: dz_low = 50.0_wp                 ! layer thickness near the ground (m)
  real(wp) :: z_low  = 2000.0_wp               ! top of the layers of dz_low (m)
  real(wp) :: dz_top = 400.0_wp                ! layer thickness at z_top (m)
  ! Ensemble in one run.  Every level of every column,
  ! except the first column of each type, gets its own relative change in
  ! potential temperature and in water vapour, uniform in [-ens_*_rel, ens_*_rel],
  ! at the start.  The air that the updraft brings in at the bottom of a
  ! column has that column's changed lowest-level values, so each member is
  ! one changed sounding, the air below it included.  Columns do not interact,
  ! so each column is one ensemble member and the unchanged first column is
  ! the reference.  0 = off (all columns of a type stay identical).  ens_seed
  ! picks another set of changes.
  real(wp) :: ens_theta_rel    = 0.0_wp
  real(wp) :: ens_qv_rel       = 0.0_wp
  integer  :: ens_seed         = 0
  ! Droplet number (/kg) that CASIM sets when cloud forms with iopt_act = 0.
  ! 0 or less keeps CASIM's own value (fixed_cloud_number in mphys_constants).
  real(wp) :: fixed_droplet_number = -1.0_wp
  ! Warm-rain scheme: .true. uses Kogan (2013) autoconversion and accretion
  ! instead of Khairoutdinov and Kogan (2000), CASIM's default (it sets
  ! CASIM's own switch l_kk00 = .false.).  The intentional scheme change of
  ! the reproducibility test.
  logical  :: kk2013 = .false.
  ! Rulers: deliberate changes of known size, the same in every column, that
  ! measure what the tests can detect and set the equivalence tolerance.  Each
  ! is a relative change (new = old * (1 + rel)); 0 = off.
  !   ruler_qv_rel: starting water vapour of every case, and of the air that
  !                 flows in at the bottom (pressure profile unchanged, as for
  !                 the ensemble changes)
  !   ruler_dv_rel: CASIM's diffusivity of water vapour in air (Dv), used by
  !                 every vapour-diffusion process (rain evaporation, ice
  !                 deposition and sublimation, melting, ...)
  !   ruler_nc_rel: the droplet number CASIM sets with iopt_act = 0; needs a
  !                 CASIM that keeps fixed_cloud_number in double precision
  !   ruler_na_rel: the accumulation-mode aerosol number of every case, in the
  !                 starting column and in the air that flows in (mass scaled
  !                 with it, so the particle size is unchanged); the ruler for
  !                 droplet activation (aerosol_option > 0)
  real(wp) :: ruler_qv_rel = 0.0_wp
  real(wp) :: ruler_dv_rel = 0.0_wp
  real(wp) :: ruler_nc_rel = 0.0_wp
  real(wp) :: ruler_na_rel = 0.0_wp
  real(wp) :: nc_base                        ! droplet number before the ruler
  ! Full profiles of every member at these times (s).  Each
  ! must be an output time (step 1, every output_freq steps, the last step).
  ! None by default: the column summaries of every member are always written.
  integer, parameter :: max_prof_times = 100
  real(wp) :: member_profile_times(max_prof_times) = -1.0_wp
  ! CASIM's rate of every process for every member (driver_procs.F90)
  logical  :: process_rate_output = .false.

  namelist /driver_nml/ &
    nx, ny, dt, nsteps, diag_freq, output_freq, validation_output, output_file, &
    mphys_option, aerosol_option, process_level, iopt_act, z_top,     &
    aero_aitken_N_init, aero_accum_N_init, aero_coarse_N_init,        &
    dust_coarse_N_init, aero_aitken_rm, aero_accum_rm,                &
    aero_coarse_rm, dust_coarse_rm, aero_kappa,                       &
    l_cases, case_file, case_weight, dz_low, z_low, dz_top,           &
    ens_theta_rel, ens_qv_rel, ens_seed, fixed_droplet_number, kk2013, &
    member_profile_times, process_rate_output, ruler_qv_rel, ruler_dv_rel, ruler_nc_rel, &
    ruler_na_rel

  ! ---------------------------------------------------------------------------
  ! MPI decomposition
  ! ---------------------------------------------------------------------------
  integer :: ny_local     ! j-columns owned by this rank
  integer :: ny_rem       ! remainder when ny does not divide evenly

  ! ---------------------------------------------------------------------------
  ! Vertical grid  (k = 1 at the surface, k = nz at the top)
  ! ---------------------------------------------------------------------------
  integer :: nz                         ! levels, set by the grid
  real(wp), allocatable :: z_c(:)       ! cell-centre heights (m)
  real(wp), allocatable :: dz_1d(:)     ! layer thickness (m)
  real(wp), allocatable :: dzc_1d(:)    ! distance from the centre of the level below (m)

  ! ---------------------------------------------------------------------------
  ! Cases: one starting profile and updraft per case (column type)
  ! ---------------------------------------------------------------------------
  integer  :: ntypes = 0                     ! number of cases
  type(case_t) :: cases(max_cases)
  character(len=32*max_cases) :: type_names = ''   ! case names, comma separated
  integer,  allocatable :: column_type(:,:)  ! type of each column (nx, ny_local)
  real(wp), allocatable :: case_theta(:,:)   ! potential temperature (nz, ntypes)
  real(wp), allocatable :: case_qv(:,:)      ! vapour (nz, ntypes)
  real(wp), allocatable :: case_q(:,:,:)     ! q1..q13 (nz, 13, ntypes)
  real(wp), allocatable :: case_a(:,:,:)     ! a1..a20 (nz, 20, ntypes)
  real(wp), allocatable :: case_p(:,:), case_rho(:,:), case_exner(:,:)   ! (nz, ntypes)
  real(wp), allocatable :: case_wshape(:,:)  ! w_max * S(z) of each case (nz, ntypes)
  real(wp), allocatable :: w_prof(:,:)       ! updraft of each case at this step (nz, ntypes)
  ! Value flowing in at the bottom of each column, for each field moved by the
  ! updraft: inflow_q(n,:) for qn, inflow_a(n,:) for an
  real(wp), allocatable :: inflow_q(:,:)     ! (13, ntypes)
  real(wp), allocatable :: inflow_a(:,:)     ! (20, ntypes)
  ! Theta and vapour flowing in at the bottom of each column: the column's own
  ! lowest level at the start, so an ensemble member's air keeps its nudge
  ! (and the reference column the case value).
  real(wp), allocatable :: inflow_th(:,:), inflow_qv(:,:)   ! (nx, ny_local)
  integer  :: n_sub = 1                      ! upwind steps per time step
  real(wp) :: dt_sub                         ! length of one upwind step (s)

  ! ---------------------------------------------------------------------------
  ! 3-D state arrays, shape (nz, nx, ny_local) on each rank
  !
  ! Mapping to CASIM positional q-arguments:
  !   qv  = water vapour mass mixing ratio     (kg/kg)
  !   q1  = ql  cloud liquid mass              (kg/kg)
  !   q2  = qr  rain mass                      (kg/kg)
  !   q3  = Nl  cloud droplet number           (#/kg)   [active: nq_l=2]
  !   q4  = Nr  rain drop number               (#/kg)   [active: nq_r=2]
  !   q5  = rain third moment                  [active only if nq_r=3]
  !   q6/q7/q8    = qi/qs/qg                   [active in cold options]
  !   q9/q10/q11  = Ni/Ns/Ng                   [active in 2M cold options]
  !   q12/q13     = snow/graupel third moments [active only if nq_s/g=3]
  !   a1..a20   aerosol fields; initialized when aerosol_option > 0
  ! ---------------------------------------------------------------------------
  real(wp), allocatable :: qv(:,:,:),    theta(:,:,:)
  real(wp), allocatable :: q1(:,:,:),    q2(:,:,:),    q3(:,:,:),    q4(:,:,:)
  real(wp), allocatable :: q5(:,:,:),    q6(:,:,:),    q7(:,:,:),    q8(:,:,:)
  real(wp), allocatable :: q9(:,:,:),    q10(:,:,:),   q11(:,:,:),   q12(:,:,:)
  real(wp), allocatable :: q13(:,:,:)
  real(wp), allocatable :: a1(:,:,:),    a2(:,:,:),    a3(:,:,:),    a4(:,:,:)
  real(wp), allocatable :: a5(:,:,:),    a6(:,:,:),    a7(:,:,:),    a8(:,:,:)
  real(wp), allocatable :: a9(:,:,:),    a10(:,:,:),   a11(:,:,:),   a12(:,:,:)
  real(wp), allocatable :: a13(:,:,:),   a14(:,:,:),   a15(:,:,:),   a16(:,:,:)
  real(wp), allocatable :: a17(:,:,:),   a18(:,:,:),   a19(:,:,:),   a20(:,:,:)

  ! Environmental fields (read-only by CASIM)
  real(wp), allocatable :: exner_3d(:,:,:), pressure_3d(:,:,:), rho_3d(:,:,:)
  real(wp), allocatable :: w(:,:,:),        tke(:,:,:),          dz_3d(:,:,:)

  ! Cloud fractions (no intent in the CASIM interface: treated as inout)
  real(wp), allocatable :: cfliq(:,:,:),  cfice(:,:,:),  cfsnow(:,:,:)
  real(wp), allocatable :: cfrain(:,:,:), cfgr(:,:,:)

  ! ---------------------------------------------------------------------------
  ! Tendency arrays, zeroed before each CASIM call; CASIM returns its
  ! microphysical rates (units/s) in them.
  ! ---------------------------------------------------------------------------
  real(wp), allocatable :: dqv(:,:,:),  dth(:,:,:)
  real(wp), allocatable :: dq1(:,:,:),  dq2(:,:,:),  dq3(:,:,:),  dq4(:,:,:)
  real(wp), allocatable :: dq5(:,:,:),  dq6(:,:,:),  dq7(:,:,:),  dq8(:,:,:)
  real(wp), allocatable :: dq9(:,:,:),  dq10(:,:,:), dq11(:,:,:), dq12(:,:,:)
  real(wp), allocatable :: dq13(:,:,:)
  real(wp), allocatable :: da1(:,:,:),  da2(:,:,:),  da3(:,:,:),  da4(:,:,:)
  real(wp), allocatable :: da5(:,:,:),  da6(:,:,:),  da7(:,:,:),  da8(:,:,:)
  real(wp), allocatable :: da9(:,:,:),  da10(:,:,:), da11(:,:,:), da12(:,:,:)
  real(wp), allocatable :: da13(:,:,:), da14(:,:,:), da15(:,:,:), da16(:,:,:)
  real(wp), allocatable :: da17(:,:,:)

  ! Output: profiles of the column at global (1, 1), and domain statistics of
  ! every field (minimum, maximum, sum, sum of squares).
  real(wp), allocatable :: thermo_state_out(:,:), thermo_tendency_out(:,:)
  real(wp), allocatable :: q_state_out(:,:), q_tendency_out(:,:)
  real(wp), allocatable :: aerosol_state_out(:,:), aerosol_tendency_out(:,:)
  real(wp), allocatable :: cloud_fraction_out(:,:)
  real(wp) :: thermo_state_stats(4,2), thermo_tendency_stats(4,2)
  real(wp) :: q_state_stats(4,13), q_tendency_stats(4,13)
  real(wp) :: aerosol_state_stats(4,20), aerosol_tendency_stats(4,17)
  integer  :: aerosol_indices(20)
  real(wp), allocatable :: column_prof(:,:)         ! one column, packed (nz, nprof_g)

  ! Rank 0 writes the profiles of the first column of each case (type),
  ! type_columns(:,itype) = its global (i, j), 0 if rank 0 has no such column.
  ! type_min/type_max hold the smallest and largest value over all columns of
  ! each type, (nz, nprof_g, ntypes), to check that those columns are identical.
  integer, allocatable :: type_columns(:,:)         ! (2, ntypes)
  integer, allocatable :: type_differing(:)
  real(wp), allocatable :: type_prof(:,:,:)
  real(wp), allocatable :: type_min_l(:,:,:), type_max_l(:,:,:)
  real(wp), allocatable :: type_min_g(:,:,:), type_max_g(:,:,:)

  ! Ensemble (ens_*_rel > 0): every column of a case but its reference column
  ! gets a nudge; the members are written as member output (below)
  logical  :: l_ens = .false.
  integer  :: j_offset = 0                          ! global j of local row 0

  ! Members.  Case it has exactly case_ncol(it) columns: the
  ! same number for every case when the weights are equal.  Its members are
  ! numbered 1..case_ncol(it) in the order of their global column number, so
  ! member 1 is the reference column (the one without a nudge).
  integer, allocatable :: case_ncol(:)              ! (ntypes)
  integer, allocatable :: case_end(:)               ! cumulative case_ncol (ntypes)
  integer  :: col_stride = 1                        ! scatter step (golden ratio)
  integer  :: nmem = 0                              ! largest case_ncol
  integer, allocatable :: member_index(:,:)         ! member number (nx, ny_local)
  integer, allocatable :: member_columns(:,:,:)     ! global (i,j) (2, nmem, ntypes)
  ! Surface precipitation of each column, all hydrometeors: rate in the last
  ! step (kg m-2 s-1) and total since the start (kg m-2), (nx, ny_local)
  real(wp), allocatable :: sfc_precip_rate(:,:), sfc_precip_total(:,:)
  ! Column summaries of each member (nmsum_g, nmem, ntypes), layout im_* of
  ! driver_io; full profiles of each member of one case (nz, n_prof_fields, nmem)
  real(wp), allocatable :: msum_l(:,:,:), msum_g(:,:,:)
  real(wp), allocatable :: mprof_l(:,:,:), mprof_g(:,:,:)
  integer  :: n_prof_times = 0                      ! times with full profiles
  integer  :: n_sed_sub = 1                         ! CASIM sedimentation substeps per call
  integer  :: n_prof_fields = 0                     ! packed fields written
  ! Process rates (process_rate_output): rates of one column (nz, nproc_g);
  ! column total of each process since the start, sum over steps of
  ! dt*rho*dz*rate (kg m-2 for p*, m-2 for n*), (nproc_g, nx, ny_local); the
  ! same gathered by member (nproc_g, nmem, ntypes); profiles of the members
  ! of one case (nz, nproc_g, nmem)
  real(wp), allocatable :: proc_col(:,:), proc_total(:,:,:)
  real(wp), allocatable :: ptot_l(:,:,:), ptot_g(:,:,:)
  real(wp), allocatable :: pprof_l(:,:,:), pprof_g(:,:,:)

  ! ---------------------------------------------------------------------------
  ! Local scalars
  ! ---------------------------------------------------------------------------
  integer  :: i, j, k, istep, ios, itype, icase, ia, unit_in
  logical  :: do_diag, do_output
  character(len=256) :: msg
  real(wp) :: time, t_mid, courant_max, col_water

  ! ---------------------------------------------------------------------------
  ! Timing  (MPI_Wtime wall-clock seconds; MPI_MAX reduction -> slowest rank)
  ! ---------------------------------------------------------------------------
  real(wp) :: t_total_start                  ! wall time before mphys_init
  real(wp) :: t_casim_start, t_casim_end     ! per-step CASIM bracket
  real(wp) :: t_casim_accum  = 0.0_wp        ! accumulated shipway_microphysics time
  real(wp) :: t_total                        ! total wall time (this rank)
  real(wp) :: t_total_max, t_casim_max       ! max across ranks (for rank-0 report)
  real(wp) :: water_path_l(5), water_path_g(5)   ! cloud, rain, ice, snow, graupel
  real(wp) :: qc_max_l, qr_max_l                  ! local diagnostic maxima
  real(wp) :: qc_max_g, qr_max_g                  ! global maxima after MPI_Reduce
  real(wp) :: T_sfc_out

  ! MPI type for wp (assumes double precision; adjust if wp is changed)
  integer, parameter :: mpi_wp = MPI_DOUBLE_PRECISION

  ! ==========================================================================
  ! 1.  MPI initialisation
  ! ==========================================================================
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, my_rank, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, n_ranks, ierr)

  ! ==========================================================================
  ! 2.  Read the namelist  (every rank reads the same file)
  ! ==========================================================================
  call get_command_argument(1, input_file)
  if (len_trim(input_file) == 0) call fatal('usage: mpirun -np N ./casim_driver INPUT_FILE')
  open(newunit=unit_in, file=trim(input_file), status='old', action='read', iostat=ios)
  if (ios /= 0) call fatal('cannot open ' // trim(input_file))
  read(unit_in, nml=driver_nml, iostat=ios, iomsg=msg)
  close(unit_in)
  if (ios /= 0) call fatal('cannot read &driver_nml in ' // trim(input_file) // ': ' // trim(msg))

  ! ==========================================================================
  ! 3.  Decompose ny across MPI ranks
  !
  !   Rank r owns rows j = j_offset+1 .. j_offset+ny_local of the global
  !   index space, but local arrays are always indexed 1..ny_local.
  !   Remainder rows go to the first ny_rem ranks (one extra each).
  ! ==========================================================================
  ny_local = ny / n_ranks
  ny_rem   = mod(ny, n_ranks)
  if (my_rank < ny_rem) ny_local = ny_local + 1
  j_offset = my_rank * (ny / n_ranks) + min(my_rank, ny_rem)

  if (ny < n_ranks) then
    write(msg, '(A,I0,A,I0,A)') 'ny (', ny, ') is smaller than the number of MPI ranks (', &
      n_ranks, ')'
    call fatal(msg)
  end if

  ! ==========================================================================
  ! 4.  Read the cases and check the configuration
  ! ==========================================================================
  if (.not. l_cases) call fatal('l_cases must be .true.: the driver runs case columns only')
  ! The number of cases is the number of case_file given
  ntypes = count(len_trim(case_file) > 0)
  if (ntypes < 1 .or. any(len_trim(case_file(1:ntypes)) == 0)) &
    call fatal('give case_file(1), case_file(2), ... with no gaps')
  if (any(case_weight(1:ntypes) < 0.0_wp) .or. sum(case_weight(1:ntypes)) <= 0.0_wp) &
    call fatal('case_weight must not be negative or all zero')
  do icase = 1, ntypes
    call read_case(case_file(icase), cases(icase), ios, msg)
    if (ios /= 0) call fatal(msg)
    if (icase == 1) then
      type_names = trim(cases(icase)%name)
    else
      type_names = trim(type_names) // ',' // trim(cases(icase)%name)
    end if
  end do
  if (dz_low <= 0.0_wp .or. dz_top <= 0.0_wp .or. z_top <= dz_low) &
    call fatal('dz_low and dz_top must be positive and z_top above dz_low')
  nz = count_grid_levels(z_top, dz_low, z_low, dz_top)

  ! Columns of each case: exact counts, the same for every case when the
  ! weights are equal (a fair comparison between cases)
  allocate(case_ncol(ntypes), case_end(ntypes))
  if (.not. set_case_counts()) then
    write(msg, '(A,I0,A,I0,A)') 'with equal case_weight, nx*ny (', nx*ny, &
      ') must be a multiple of the number of cases (', ntypes, ')'
    call fatal(msg)
  end if

  if (process_rate_output .and. .not. validation_output) &
    call fatal('process_rate_output needs validation_output')

  ! Full member profiles: case columns and the output file only, at output times
  n_prof_times = count(member_profile_times >= 0.0_wp)
  if (n_prof_times > 0) then
    ios = 0
    if (.not. validation_output) ios = 1
    if (any(member_profile_times(1:n_prof_times) < 0.0_wp)) ios = 1
    do i = 1, n_prof_times
      if (.not. is_output_time(member_profile_times(i))) ios = 1
    end do
    if (ios /= 0) call fatal('member_profile_times needs validation_output, no gaps, ' // &
      'and only output times (step 1, every output_freq steps, the last step)')
  end if

  if (ens_theta_rel < 0.0_wp .or. ens_qv_rel < 0.0_wp .or. ens_seed < 0) &
    call fatal('ens_theta_rel, ens_qv_rel and ens_seed must not be negative')
  l_ens = ens_theta_rel > 0.0_wp .or. ens_qv_rel > 0.0_wp

  if (ruler_qv_rel <= -1.0_wp .or. ruler_dv_rel <= -1.0_wp .or. ruler_nc_rel <= -1.0_wp .or. &
      ruler_na_rel <= -1.0_wp .or.                                                       &
      (ruler_nc_rel /= 0.0_wp .and. iopt_act /= 0) .or.                                  &
      (ruler_na_rel /= 0.0_wp .and. aerosol_option == 0)) &
    call fatal('the rulers must be above -1; ruler_nc_rel needs iopt_act = 0, ' // &
               'ruler_na_rel needs aerosol (aerosol_option > 0)')

  ! ==========================================================================
  ! 5.  CASIM switches and the rulers  (before mphys_init)
  ! ==========================================================================
  casim_parent   = parent_monc   ! use MONC substep lengths (max_step=10s, max_sed=2s)
  if (mphys_option >= 1 .and. mphys_option <= 5) then
    l_warm       = .true.
  else
    l_warm       = (mod(mphys_option, 1000) == 0)  ! no ice/snow/graupel moments
  end if

  call set_mphys_switches(mphys_option, aerosol_option)
  if (fixed_droplet_number > 0.0_wp) fixed_cloud_number = fixed_droplet_number
  if (kk2013) l_kk00 = .false.        ! after set_mphys_switches, which keeps the default

  ! Rulers on CASIM's settings (the humidity ruler is applied to the cases)
  if (ruler_nc_rel /= 0.0_wp) then
    nc_base = fixed_cloud_number
    fixed_cloud_number = nc_base * (1.0_wp + ruler_nc_rel)
    ! A CASIM that keeps fixed_cloud_number in single precision cannot make
    ! small changes: stop rather than run a different ruler than asked for.
    if (abs((real(fixed_cloud_number, wp) / nc_base - 1.0_wp) - ruler_nc_rel) > &
        max(1.0e-3_wp * abs(ruler_nc_rel), 4.0_wp * epsilon(1.0_wp))) then
      write(msg, '(A,ES10.3,A,ES10.3)') 'ruler_nc_rel = ', ruler_nc_rel, &
        ' but this CASIM can only change fixed_cloud_number by ', &
        real(fixed_cloud_number, wp) / nc_base - 1.0_wp
      call fatal(msg)
    end if
  end if
  if (ruler_dv_rel /= 0.0_wp) Dv = Dv * (1.0_wp + ruler_dv_rel)

  ! Process rates: CASIM fills its process diagnostics once per microphysics
  ! step, and the sedimentation rates are means over its sedimentation
  ! substeps.  Only one microphysics step per call is allowed here, and the
  ! number of sedimentation substeps goes in the output.
  if (process_rate_output) then
    if (dt > max_step_length .or. l_subseds_maxv) then
      write(msg, '(A,F6.1,A)') 'process_rate_output needs dt <= ', max_step_length, &
        ' s (one CASIM microphysics step per call) and fixed sedimentation substeps'
      call fatal(msg)
    end if
    n_sed_sub = max(1, ceiling(dt / max_sed_length))
  end if

  aerosol_indices = [i_am1, i_an1, i_am2, i_an2, i_am3, i_an3, &
                     i_am4, i_am5, i_am6, i_an6, i_am7, i_am8, &
                     i_am9, i_am10, i_an10, i_an11, i_an12, &
                     i_ak1, i_ak2, i_ak3]

  if (my_rank == 0) then
    write(*,'(A)') ''
    write(*,'(A)') '============================================================'
    write(*,'(A)') '  CASIM Standalone Driver'
    write(*,'(A)') '============================================================'
    write(*,'(A,3I6)')     '  Domain (nx, ny, nz)    :', nx, ny, nz
    write(*,'(A,F8.1,A)')  '  Domain top             :', z_top,      ' m'
    write(*,'(A,F8.1,A,F7.1,A,F8.1,A)') '  Layer thickness (dz)   :', dz_low, &
      ' m up to', z_low, ' m, then to', dz_top, ' m'
    write(*,'(A,F8.2,A)')  '  Timestep               :', dt,         ' s'
    write(*,'(A,I8)')      '  Steps / sim duration   :', nsteps
    write(*,'(A,F8.0,A)')  '  Simulation time        :', nsteps*dt,  ' s'
    write(*,'(A,I8)')      '  CASIM option code      :', mphys_option
    write(*,'(A,L8)')      '  Warm-only mode         :', l_warm
    write(*,'(A,I8)')      '  Aerosol option         :', aerosol_option
    write(*,'(A,I8)')      '  Process level          :', process_level
    write(*,'(A,L8)')      '  l_process              :', l_process
    write(*,'(A,L8)')      '  l_passivenumbers       :', l_passivenumbers
    write(*,'(A,L8)')      '  l_passivenumbers_ice   :', l_passivenumbers_ice
    write(*,'(A,I8)')      '  iopt_act               :', iopt_act
    if (iopt_act == 0) &
      write(*,'(A,ES10.3,A)') '  Fixed droplet number   :', fixed_cloud_number, ' /kg'
    write(*,'(A,A)')       '  Warm rain              : ', &
      trim(merge('Kogan (2013)                  ', 'Khairoutdinov and Kogan (2000)', .not. l_kk00))
    if (ruler_qv_rel /= 0.0_wp .or. ruler_dv_rel /= 0.0_wp .or. ruler_nc_rel /= 0.0_wp .or. &
        ruler_na_rel /= 0.0_wp) &
      write(*,'(A,4ES10.2)')  '  Rulers qv,Dv,Nc,Na rel :', ruler_qv_rel, ruler_dv_rel, &
                              ruler_nc_rel, ruler_na_rel
    write(*,'(A,I8)')      '  MPI ranks              :', n_ranks
    write(*,'(A,I8)')      '  ny_local (rank 0)      :', ny_local
    write(*,'(A,L8)')      '  NetCDF output          :', validation_output
    if (validation_output) write(*,'(A,A)') '  Output file            : ', trim(output_file)
    do icase = 1, ntypes
      write(*,'(A,I2,A,A12,A,F6.3,A,F5.2,A,F7.0,A,F7.0,A)') '  Case ', icase, ': ', &
        trim(cases(icase)%name), '  weight', case_weight(icase), '  w_max', &
        cases(icase)%w_max, ' m/s  pulse', cases(icase)%w_t1, ' s  to', &
        cases(icase)%w_ztop, ' m'
      write(*,'(A,A)') '           ', trim(cases(icase)%source)
    end do
    write(*,'(A,8I8)')     '  Members of each case   :', case_ncol
    if (l_ens) &
      write(*,'(A,2ES10.2,A,I6)') '  Ensemble theta, qv rel :', ens_theta_rel, ens_qv_rel, &
                                  '   seed', ens_seed
    if (n_prof_times > 0) &
      write(*,'(A,10F8.0)') '  Member profiles at (s) :', member_profile_times(1:n_prof_times)
    write(*,'(A,L8)')      '  Process rates output   :', process_rate_output
    write(*,'(A)') '============================================================'
    write(*,'(A)') ''
  end if

  ! ==========================================================================
  ! 6.  Vertical grid  (the same on every rank)
  ! ==========================================================================
  allocate(z_c(nz), dz_1d(nz), dzc_1d(nz))
  call build_grid(nz, z_top, dz_low, z_low, dz_top, z_c, dz_1d)
  dzc_1d(1) = dz_1d(1)
  do k = 2, nz
    dzc_1d(k) = z_c(k) - z_c(k-1)
  end do
  if (my_rank == 0) then
    write(*,'(A,I5,A,F8.1,A,F8.1,A)') '  Grid: nz =', nz, ',  top of the last layer', &
      z_c(nz) + 0.5_wp * dz_1d(nz), ' m, last layer', dz_1d(nz), ' m'
    write(*,'(A)') ''
  end if

  ! ==========================================================================
  ! 7.  Allocate the arrays  (3-D fields: (nz, nx, ny_local) on each rank)
  ! ==========================================================================
  allocate(qv(nz,nx,ny_local),        theta(nz,nx,ny_local))
  allocate(q1(nz,nx,ny_local),        q2(nz,nx,ny_local))
  allocate(q3(nz,nx,ny_local),        q4(nz,nx,ny_local))
  allocate(q5(nz,nx,ny_local),        q6(nz,nx,ny_local))
  allocate(q7(nz,nx,ny_local),        q8(nz,nx,ny_local))
  allocate(q9(nz,nx,ny_local),        q10(nz,nx,ny_local))
  allocate(q11(nz,nx,ny_local),       q12(nz,nx,ny_local),   q13(nz,nx,ny_local))
  allocate(a1(nz,nx,ny_local),        a2(nz,nx,ny_local),    a3(nz,nx,ny_local))
  allocate(a4(nz,nx,ny_local),        a5(nz,nx,ny_local),    a6(nz,nx,ny_local))
  allocate(a7(nz,nx,ny_local),        a8(nz,nx,ny_local),    a9(nz,nx,ny_local))
  allocate(a10(nz,nx,ny_local),       a11(nz,nx,ny_local),   a12(nz,nx,ny_local))
  allocate(a13(nz,nx,ny_local),       a14(nz,nx,ny_local),   a15(nz,nx,ny_local))
  allocate(a16(nz,nx,ny_local),       a17(nz,nx,ny_local),   a18(nz,nx,ny_local))
  allocate(a19(nz,nx,ny_local),       a20(nz,nx,ny_local))
  allocate(exner_3d(nz,nx,ny_local),  pressure_3d(nz,nx,ny_local))
  allocate(rho_3d(nz,nx,ny_local),    w(nz,nx,ny_local),     tke(nz,nx,ny_local))
  allocate(dz_3d(nz,nx,ny_local))
  allocate(cfliq(nz,nx,ny_local),     cfice(nz,nx,ny_local), cfsnow(nz,nx,ny_local))
  allocate(cfrain(nz,nx,ny_local),    cfgr(nz,nx,ny_local))
  allocate(dqv(nz,nx,ny_local),       dth(nz,nx,ny_local))
  allocate(dq1(nz,nx,ny_local),       dq2(nz,nx,ny_local),   dq3(nz,nx,ny_local))
  allocate(dq4(nz,nx,ny_local),       dq5(nz,nx,ny_local),   dq6(nz,nx,ny_local))
  allocate(dq7(nz,nx,ny_local),       dq8(nz,nx,ny_local),   dq9(nz,nx,ny_local))
  allocate(dq10(nz,nx,ny_local),      dq11(nz,nx,ny_local),  dq12(nz,nx,ny_local))
  allocate(dq13(nz,nx,ny_local))
  allocate(da1(nz,nx,ny_local),       da2(nz,nx,ny_local),   da3(nz,nx,ny_local))
  allocate(da4(nz,nx,ny_local),       da5(nz,nx,ny_local),   da6(nz,nx,ny_local))
  allocate(da7(nz,nx,ny_local),       da8(nz,nx,ny_local),   da9(nz,nx,ny_local))
  allocate(da10(nz,nx,ny_local),      da11(nz,nx,ny_local),  da12(nz,nx,ny_local))
  allocate(da13(nz,nx,ny_local),      da14(nz,nx,ny_local),  da15(nz,nx,ny_local))
  allocate(da16(nz,nx,ny_local),      da17(nz,nx,ny_local))
  allocate(thermo_state_out(nz,2),     thermo_tendency_out(nz,2))
  allocate(q_state_out(nz,13),         q_tendency_out(nz,13))
  allocate(aerosol_state_out(nz,20),   aerosol_tendency_out(nz,17))
  allocate(cloud_fraction_out(nz,5))
  allocate(column_prof(nz,nprof_g))
  allocate(column_type(nx,ny_local))
  allocate(case_theta(nz,ntypes), case_qv(nz,ntypes), case_q(nz,13,ntypes), case_a(nz,20,ntypes))
  allocate(case_p(nz,ntypes), case_rho(nz,ntypes), case_exner(nz,ntypes))
  allocate(case_wshape(nz,ntypes), w_prof(nz,ntypes), inflow_q(13,ntypes), inflow_a(20,ntypes))
  allocate(inflow_th(nx,ny_local), inflow_qv(nx,ny_local))
  case_q = 0.0_wp
  case_a = 0.0_wp
  allocate(type_columns(2,ntypes), type_differing(ntypes))
  type_columns = 0
  allocate(type_prof(nz,nprof_g,ntypes))
  allocate(type_min_l(nz,nprof_g,ntypes), type_max_l(nz,nprof_g,ntypes))
  allocate(type_min_g(nz,nprof_g,ntypes), type_max_g(nz,nprof_g,ntypes))
  allocate(member_index(nx,ny_local), member_columns(2,nmem,ntypes))
  allocate(msum_l(nmsum_g,nmem,ntypes), msum_g(nmsum_g,nmem,ntypes))
  ! Member profiles: state and tendency of theta, vapour and q1..q13, and of
  ! the aerosol fields when there is aerosol (packed order of driver_io)
  if (n_prof_times > 0) then
    n_prof_fields = merge(ip_cf, ip_as, aerosol_option > 0)
    allocate(mprof_l(nz,n_prof_fields,nmem), mprof_g(nz,n_prof_fields,nmem))
  end if
  if (process_rate_output) then
    allocate(proc_col(nz,nproc_g), proc_total(nproc_g,nx,ny_local))
    allocate(ptot_l(nproc_g,nmem,ntypes), ptot_g(nproc_g,nmem,ntypes))
    proc_total = 0.0_wp
    if (n_prof_times > 0) allocate(pprof_l(nz,nproc_g,nmem), pprof_g(nz,nproc_g,nmem))
  end if
  ! Surface precipitation of each column
  allocate(sfc_precip_rate(nx,ny_local), sfc_precip_total(nx,ny_local))
  sfc_precip_rate  = 0.0_wp
  sfc_precip_total = 0.0_wp

  ! ==========================================================================
  ! 8.  Initial state: every column gets the starting state of its case
  ! ==========================================================================
  q1=0.0_wp;  q2=0.0_wp;  q3=0.0_wp;  q4=0.0_wp;  q5=0.0_wp;  q6=0.0_wp;  q7=0.0_wp
  q8=0.0_wp;  q9=0.0_wp;  q10=0.0_wp; q11=0.0_wp; q12=0.0_wp; q13=0.0_wp
  a1=0.0_wp;  a2=0.0_wp;  a3=0.0_wp;  a4=0.0_wp;  a5=0.0_wp
  a6=0.0_wp;  a7=0.0_wp;  a8=0.0_wp;  a9=0.0_wp;  a10=0.0_wp
  a11=0.0_wp; a12=0.0_wp; a13=0.0_wp; a14=0.0_wp; a15=0.0_wp
  a16=0.0_wp; a17=0.0_wp; a18=0.0_wp; a19=0.0_wp; a20=0.0_wp
  w=0.0_wp;   tke=0.0_wp
  call build_case_profiles()
  call set_column_types()
  call find_type_columns()
  call set_case_state()

  ! ==========================================================================
  ! 9.  Create the output file  (rank 0; none with validation_output = .false.)
  ! ==========================================================================
  if (validation_output .and. my_rank == 0) then
    if (l_ens) then
      call io_create(trim(output_file), nx, ny, nz, z_c, mphys_option, aerosol_option, &
                     iopt_act, process_level, n_ranks, dt, nsteps, output_freq, &
                     aerosol_indices, type_columns, trim(type_names), &
                     ens_rel=[ens_theta_rel, ens_qv_rel], ens_seed=ens_seed)
    else
      call io_create(trim(output_file), nx, ny, nz, z_c, mphys_option, aerosol_option, &
                     iopt_act, process_level, n_ranks, dt, nsteps, output_freq, &
                     aerosol_indices, type_columns, trim(type_names))
    end if
    ! The rulers, and the values CASIM uses
    if (iopt_act == 0) call io_put_global_real('fixed_cloud_number', real(fixed_cloud_number, wp))
    call io_put_global_real('Dv', Dv)
    call io_put_global_real('kk2013', merge(1.0_wp, 0.0_wp, .not. l_kk00))   ! warm-rain scheme
    call io_put_global_real('ruler_qv_rel', ruler_qv_rel)
    call io_put_global_real('ruler_dv_rel', ruler_dv_rel)
    call io_put_global_real('ruler_nc_rel', ruler_nc_rel)
    call io_put_global_real('ruler_na_rel', ruler_na_rel)
    ! Every member of every case
    if (process_rate_output) then
      call io_add_members(case_ncol, member_columns, n_prof_fields, &
                          member_profile_times(1:n_prof_times), nproc_g, proc_names, &
                          n_sed_sub)
    else
      call io_add_members(case_ncol, member_columns, n_prof_fields, &
                          member_profile_times(1:n_prof_times))
    end if
  end if

  ! ==========================================================================
  ! 10. Initialise CASIM  (each rank for its own columns)
  ! ==========================================================================
  t_total_start = MPI_Wtime()   ! start total timer (includes init + loop + finalise)
  call mphys_init(1, nx, 1, ny_local, 1, nz)
  ! CASIM's process-rate diagnostics, for every local column
  if (process_rate_output) call procs_enable(1, nx, 1, ny_local, 1, nz)

  ! ==========================================================================
  ! 11. Time loop
  ! ==========================================================================
  if (my_rank == 0) then
    write(*,'(A8, 8A13)') 'Time(s)', 'CWP(g/m2)', 'RWP(g/m2)', 'IWP(g/m2)', &
                           'SWP(g/m2)', 'GWP(g/m2)', 'qcmax(g/kg)', &
                           'qrmax(mg/kg)', 'T_sfc(K)'
    write(*,'(A)') repeat('-', 112)
  end if

  do istep = 1, nsteps

    time = real(istep, wp) * dt

    ! Console diagnostics at step 1 and every diag_freq steps; output at
    ! step 1, every output_freq steps and the last step
    do_diag = .false.
    if (diag_freq > 0) do_diag = (mod(istep, diag_freq) == 0 .or. istep == 1)
    do_output = .false.
    if (validation_output .and. output_freq > 0) then
      do_output = (mod(istep, output_freq) == 0 .or. istep == 1 .or. istep == nsteps)
    end if

    ! -------------------------------------------------------------------------
    ! Prescribed updraft at the middle of the step, upwind advection of every
    ! field with it, and the cloud fractions for CASIM.  Outside the CASIM
    ! timer.
    ! -------------------------------------------------------------------------
    t_mid = (real(istep, wp) - 0.5_wp) * dt
    do itype = 1, ntypes
      w_prof(:,itype) = case_wshape(:,itype) * updraft_time_factor(cases(itype), t_mid)
    end do
    ! Upwind steps short enough for a Courant number of at most 0.9
    courant_max = maxval(w_prof) * dt / minval(dzc_1d)
    n_sub  = max(1, ceiling(courant_max / 0.9_wp))
    dt_sub = dt / real(n_sub, wp)
    do j = 1, ny_local
      do i = 1, nx
        itype = column_type(i,j)
        w(:,i,j) = w_prof(:,itype)
        call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, theta(:,i,j), inflow_th(i,j))
        call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, qv(:,i,j),    inflow_qv(i,j))
        call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, q1(:,i,j),    inflow_q(1,itype))
        call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, q2(:,i,j),    inflow_q(2,itype))
        call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, q3(:,i,j),    inflow_q(3,itype))
        call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, q4(:,i,j),    inflow_q(4,itype))
        call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, q5(:,i,j),    inflow_q(5,itype))
        call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, q6(:,i,j),    inflow_q(6,itype))
        call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, q7(:,i,j),    inflow_q(7,itype))
        call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, q8(:,i,j),    inflow_q(8,itype))
        call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, q9(:,i,j),    inflow_q(9,itype))
        call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, q10(:,i,j),   inflow_q(10,itype))
        call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, q11(:,i,j),   inflow_q(11,itype))
        call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, q12(:,i,j),   inflow_q(12,itype))
        call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, q13(:,i,j),   inflow_q(13,itype))
        do k = 1, nz
          cfliq(k,i,j)  = merge(1.0_wp, 0.0_wp, q1(k,i,j) > 0.0_wp)
          cfrain(k,i,j) = merge(1.0_wp, 0.0_wp, q2(k,i,j) > 0.0_wp)
          cfice(k,i,j)  = merge(1.0_wp, 0.0_wp, q6(k,i,j) > 0.0_wp)
          cfsnow(k,i,j) = merge(1.0_wp, 0.0_wp, q7(k,i,j) > 0.0_wp)
          cfgr(k,i,j)   = merge(1.0_wp, 0.0_wp, q8(k,i,j) > 0.0_wp)
        end do
      end do
    end do
    if (aerosol_option > 0) then
      do j = 1, ny_local
        do i = 1, nx
          itype = column_type(i,j)
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a1(:,i,j),  inflow_a(1,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a2(:,i,j),  inflow_a(2,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a3(:,i,j),  inflow_a(3,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a4(:,i,j),  inflow_a(4,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a5(:,i,j),  inflow_a(5,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a6(:,i,j),  inflow_a(6,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a7(:,i,j),  inflow_a(7,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a8(:,i,j),  inflow_a(8,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a9(:,i,j),  inflow_a(9,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a10(:,i,j), inflow_a(10,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a11(:,i,j), inflow_a(11,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a12(:,i,j), inflow_a(12,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a13(:,i,j), inflow_a(13,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a14(:,i,j), inflow_a(14,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a15(:,i,j), inflow_a(15,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a16(:,i,j), inflow_a(16,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a17(:,i,j), inflow_a(17,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a18(:,i,j), inflow_a(18,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a19(:,i,j), inflow_a(19,itype))
          call upwind_column(nz, n_sub, dt_sub, w(:,i,j), dzc_1d, a20(:,i,j), inflow_a(20,itype))
        end do
      end do
    end if

    ! -------------------------------------------------------------------------
    ! Zero the tendency arrays: they are intent(inout) in CASIM, so values
    ! left from the last step would otherwise accumulate.
    ! -------------------------------------------------------------------------
    dqv=0.0_wp; dth=0.0_wp
    dq1=0.0_wp; dq2=0.0_wp; dq3=0.0_wp;  dq4=0.0_wp;  dq5=0.0_wp
    dq6=0.0_wp; dq7=0.0_wp; dq8=0.0_wp;  dq9=0.0_wp;  dq10=0.0_wp
    dq11=0.0_wp; dq12=0.0_wp; dq13=0.0_wp
    da1=0.0_wp;  da2=0.0_wp;  da3=0.0_wp;  da4=0.0_wp;  da5=0.0_wp
    da6=0.0_wp;  da7=0.0_wp;  da8=0.0_wp;  da9=0.0_wp;  da10=0.0_wp
    da11=0.0_wp; da12=0.0_wp; da13=0.0_wp; da14=0.0_wp; da15=0.0_wp
    da16=0.0_wp; da17=0.0_wp

    ! -------------------------------------------------------------------------
    ! CASIM microphysics.  is_in/ie_in/js_in/je_in must be passed:
    ! shipway_microphysics uses them without a PRESENT() check, although they
    ! are optional in its interface (the UM and MONC always pass them).
    ! -------------------------------------------------------------------------
    t_casim_start = MPI_Wtime()
    call shipway_microphysics(                                                  &
      1, nx, 1, ny_local, 1, nz,  dt,                                          &
      qv,  q1,  q2,  q3,  q4,  q5,  q6,  q7,  q8,  q9,  q10, q11, q12, q13,  &
      theta,                                                                    &
      a1,  a2,  a3,  a4,  a5,  a6,  a7,  a8,  a9,  a10,                       &
      a11, a12, a13, a14, a15, a16, a17, a18, a19, a20,                        &
      exner_3d, pressure_3d, rho_3d, w, tke, dz_3d,                            &
      cfliq, cfice, cfsnow, cfrain, cfgr,                                       &
      dqv,  dq1,  dq2,  dq3,  dq4,  dq5,  dq6,  dq7,  dq8,                   &
      dq9,  dq10, dq11, dq12, dq13, dth,                                       &
      da1,  da2,  da3,  da4,  da5,  da6,  da7,  da8,  da9,  da10,              &
      da11, da12, da13, da14, da15, da16, da17,                                 &
      is_in=1, ie_in=nx, js_in=1, je_in=ny_local)
    t_casim_end    = MPI_Wtime()

    ! -------------------------------------------------------------------------
    ! Surface precipitation of every column, all hydrometeors together.
    ! CASIM's processes conserve water (its tidying too, l_tidy_conserve_q)
    ! and its sedimentation is in flux form over rho*dz, so minus the column
    ! integral of the water tendencies is the flux out at the ground.
    ! -------------------------------------------------------------------------
    do j = 1, ny_local
      do i = 1, nx
        col_water = 0.0_wp
        do k = 1, nz
          col_water = col_water + rho_3d(k,i,j) * dz_3d(k,i,j) *                 &
            (dqv(k,i,j) + dq1(k,i,j) + dq2(k,i,j) + dq6(k,i,j) + dq7(k,i,j) + dq8(k,i,j))
        end do
        sfc_precip_rate(i,j)  = -col_water
        sfc_precip_total(i,j) = sfc_precip_total(i,j) - col_water * dt
      end do
    end do

    ! -------------------------------------------------------------------------
    ! Process rates: add this step to the column total of every process
    ! -------------------------------------------------------------------------
    if (process_rate_output) then
      do j = 1, ny_local
        do i = 1, nx
          call procs_get_column(i, j, proc_col)
          do ia = 1, nproc_g
            proc_total(ia,i,j) = proc_total(ia,i,j) + &
              dt * sum(rho_3d(:,i,j) * dz_3d(:,i,j) * proc_col(:,ia))
          end do
        end do
      end do
    end if

    ! -------------------------------------------------------------------------
    ! Apply microphysical tendencies  (CASIM returns rates in /s)
    ! -------------------------------------------------------------------------
    qv    = max(0.0_wp, qv    + dqv * dt)
    theta =             theta + dth * dt
    q1    = max(0.0_wp, q1    + dq1 * dt)   ! ql
    q2    = max(0.0_wp, q2    + dq2 * dt)   ! qr
    q3    = max(0.0_wp, q3    + dq3 * dt)   ! Nl
    q4    = max(0.0_wp, q4    + dq4 * dt)   ! Nr
    q5    = max(0.0_wp, q5    + dq5 * dt)   ! rain third moment
    q6    = max(0.0_wp, q6    + dq6 * dt)   ! ice mass
    q7    = max(0.0_wp, q7    + dq7 * dt)   ! snow mass
    q8    = max(0.0_wp, q8    + dq8 * dt)   ! graupel mass
    q9    = max(0.0_wp, q9    + dq9 * dt)   ! ice number
    q10   = max(0.0_wp, q10   + dq10 * dt)  ! snow number
    q11   = max(0.0_wp, q11   + dq11 * dt)  ! graupel number
    q12   = max(0.0_wp, q12   + dq12 * dt)  ! snow third moment
    q13   = max(0.0_wp, q13   + dq13 * dt)  ! graupel third moment

    if (l_process) then
      a1  = max(0.0_wp, a1  + da1  * dt)
      a2  = max(0.0_wp, a2  + da2  * dt)
      a3  = max(0.0_wp, a3  + da3  * dt)
      a4  = max(0.0_wp, a4  + da4  * dt)
      a5  = max(0.0_wp, a5  + da5  * dt)
      a6  = max(0.0_wp, a6  + da6  * dt)
      a7  = max(0.0_wp, a7  + da7  * dt)
      a8  = max(0.0_wp, a8  + da8  * dt)
      a9  = max(0.0_wp, a9  + da9  * dt)
      a10 = max(0.0_wp, a10 + da10 * dt)
      a11 = max(0.0_wp, a11 + da11 * dt)
      a12 = max(0.0_wp, a12 + da12 * dt)
      a13 = max(0.0_wp, a13 + da13 * dt)
      a14 = max(0.0_wp, a14 + da14 * dt)
      a15 = max(0.0_wp, a15 + da15 * dt)
      a16 = max(0.0_wp, a16 + da16 * dt)
      a17 = max(0.0_wp, a17 + da17 * dt)
    end if

    ! Reconstruct the parent cloud fractions from the updated mass fields.
    ! All or nothing (no subgrid cloud scheme): a hydrometeor fills the grid
    ! box wherever it has any mass.  CASIM scales growth by these fractions
    ! (e.g. ice deposition), so a cut-off above zero would stop small, newly
    ! formed ice from ever growing.
    do k = 1, nz
      cfliq(k,:,:) = merge(1.0_wp, 0.0_wp, q1(k,:,:) > 0.0_wp)
      cfrain(k,:,:) = merge(1.0_wp, 0.0_wp, q2(k,:,:) > 0.0_wp)
      cfice(k,:,:) = merge(1.0_wp, 0.0_wp, q6(k,:,:) > 0.0_wp)
      cfsnow(k,:,:) = merge(1.0_wp, 0.0_wp, q7(k,:,:) > 0.0_wp)
      cfgr(k,:,:) = merge(1.0_wp, 0.0_wp, q8(k,:,:) > 0.0_wp)
    end do

    t_casim_accum = t_casim_accum + (t_casim_end - t_casim_start)

    ! -------------------------------------------------------------------------
    ! Diagnostics: all hydrometeor paths, liquid/rain maxima, and surface T.
    ! do_diag   -> print to console (every diag_freq steps)
    ! do_output -> write to NetCDF  (every output_freq steps)
    ! The MPI_Reduce is only performed when at least one output is needed.
    ! -------------------------------------------------------------------------
    if (do_diag .or. do_output) then

      water_path_l = 0.0_wp
      water_path_g = 0.0_wp
      qc_max_l = 0.0_wp
      qr_max_l = 0.0_wp
      do k = 1, nz
        water_path_l(1) = water_path_l(1) + sum(q1(k,:,:) * rho_3d(k,:,:)) * dz_1d(k)
        water_path_l(2) = water_path_l(2) + sum(q2(k,:,:) * rho_3d(k,:,:)) * dz_1d(k)
        water_path_l(3) = water_path_l(3) + sum(q6(k,:,:) * rho_3d(k,:,:)) * dz_1d(k)
        water_path_l(4) = water_path_l(4) + sum(q7(k,:,:) * rho_3d(k,:,:)) * dz_1d(k)
        water_path_l(5) = water_path_l(5) + sum(q8(k,:,:) * rho_3d(k,:,:)) * dz_1d(k)
        qc_max_l = max(qc_max_l, maxval(q1(k,:,:)))
        qr_max_l = max(qr_max_l, maxval(q2(k,:,:)))
      end do

      call MPI_Reduce(water_path_l, water_path_g, 5, mpi_wp, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
      call MPI_Reduce(qc_max_l, qc_max_g, 1, mpi_wp, MPI_MAX, 0, MPI_COMM_WORLD, ierr)
      call MPI_Reduce(qr_max_l, qr_max_g, 1, mpi_wp, MPI_MAX, 0, MPI_COMM_WORLD, ierr)

      if (my_rank == 0) then
        water_path_g = water_path_g / real(nx * ny, wp) * 1.0e3_wp
        T_sfc_out = theta(1,1,1) * exner_3d(1,1,1)

        if (do_diag) &
          write(*,'(F8.1, 7ES13.5, F13.4)') time, water_path_g, &
            qc_max_g*1.0e3_wp, qr_max_g*1.0e6_wp, T_sfc_out
      end if

      if (do_output) call write_output_record(time, water_path_g)

    end if

  end do   ! istep

  if (my_rank == 0) then
    write(*,'(A)') repeat('-', 112)
    write(*,'(A)') ''
    write(*,'(A)') 'Run complete.'
  end if

  ! ==========================================================================
  ! 12. Timing report
  ! ==========================================================================
  call mphys_finalise()
  t_total = MPI_Wtime() - t_total_start   ! stop total timer after finalise

  ! Reduce to rank 0: MPI_MAX gives the slowest rank (the true wall time)
  call MPI_Reduce(t_total,       t_total_max, 1, mpi_wp, MPI_MAX, 0, MPI_COMM_WORLD, ierr)
  call MPI_Reduce(t_casim_accum, t_casim_max, 1, mpi_wp, MPI_MAX, 0, MPI_COMM_WORLD, ierr)

  if (my_rank == 0) then
    write(*,'(A)') ''
    write(*,'(A)') '============================================================'
    write(*,'(A)') '  Timing summary  (wall-clock, slowest MPI rank)'
    write(*,'(A)') '------------------------------------------------------------'
    write(*,'(A,F10.3,A)') '  Total  (init + loop + finalise) : ', t_total_max,             ' s'
    write(*,'(A,F10.3,A)') '  CASIM  (shipway_microphysics)   : ', t_casim_max,             ' s'
    write(*,'(A,F10.3,A)') '  Other  (setup, I/O, tendencies) : ', t_total_max-t_casim_max, ' s'
    write(*,'(A,F10.4,A)') '  Per-step CASIM average          : ', t_casim_max/nsteps,      ' s'
    write(*,'(A,F9.1,A)')  '  CASIM fraction of total         : ', &
                            100.0_wp * t_casim_max / t_total_max,  ' %'
    write(*,'(A)') '============================================================'
    write(*,'(A)') ''

    if (validation_output) then
      call io_write_timing(t_total_max, t_casim_max, nsteps)
      call io_close()
    end if
  end if

  call MPI_Finalize(ierr)

contains

  ! Stop every rank after a configuration error that every rank has found
  subroutine fatal(message)
    character(len=*), intent(in) :: message

    if (my_rank == 0) write(*,'(A)') 'ERROR: ' // trim(message)
    call MPI_Finalize(ierr)
    stop 1
  end subroutine fatal

  subroutine reduce_field_stats(field, global_stats)
    real(wp), intent(in)  :: field(:,:,:)
    real(wp), intent(out) :: global_stats(4)
    real(wp) :: local_stats(4)

    local_stats(1) = minval(field)
    local_stats(2) = maxval(field)
    local_stats(3) = sum(field)
    local_stats(4) = sum(field * field)
    global_stats = 0.0_wp

    call MPI_Reduce(local_stats(1), global_stats(1), 1, mpi_wp, MPI_MIN, 0, MPI_COMM_WORLD, ierr)
    call MPI_Reduce(local_stats(2), global_stats(2), 1, mpi_wp, MPI_MAX, 0, MPI_COMM_WORLD, ierr)
    call MPI_Reduce(local_stats(3), global_stats(3), 1, mpi_wp, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    call MPI_Reduce(local_stats(4), global_stats(4), 1, mpi_wp, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
  end subroutine reduce_field_stats

  ! One output record: domain statistics, the profiles of global column
  ! (1, 1) and of the first column of each case, and the member output
  subroutine write_output_record(record_time, water_path)
    real(wp), intent(in) :: record_time, water_path(5)
    integer :: i_col, j_col, itype

    ! Every rank enters these reductions in the same order. Rank 0 receives the
    ! domain-wide statistics and writes its (global i=1,j=1) profile.
    call reduce_field_stats(qv,    thermo_state_stats(:,1))
    call reduce_field_stats(theta, thermo_state_stats(:,2))
    call reduce_field_stats(dqv,   thermo_tendency_stats(:,1))
    call reduce_field_stats(dth,   thermo_tendency_stats(:,2))

    call reduce_field_stats(q1,  q_state_stats(:,1))
    call reduce_field_stats(q2,  q_state_stats(:,2))
    call reduce_field_stats(q3,  q_state_stats(:,3))
    call reduce_field_stats(q4,  q_state_stats(:,4))
    call reduce_field_stats(q5,  q_state_stats(:,5))
    call reduce_field_stats(q6,  q_state_stats(:,6))
    call reduce_field_stats(q7,  q_state_stats(:,7))
    call reduce_field_stats(q8,  q_state_stats(:,8))
    call reduce_field_stats(q9,  q_state_stats(:,9))
    call reduce_field_stats(q10, q_state_stats(:,10))
    call reduce_field_stats(q11, q_state_stats(:,11))
    call reduce_field_stats(q12, q_state_stats(:,12))
    call reduce_field_stats(q13, q_state_stats(:,13))

    call reduce_field_stats(dq1,  q_tendency_stats(:,1))
    call reduce_field_stats(dq2,  q_tendency_stats(:,2))
    call reduce_field_stats(dq3,  q_tendency_stats(:,3))
    call reduce_field_stats(dq4,  q_tendency_stats(:,4))
    call reduce_field_stats(dq5,  q_tendency_stats(:,5))
    call reduce_field_stats(dq6,  q_tendency_stats(:,6))
    call reduce_field_stats(dq7,  q_tendency_stats(:,7))
    call reduce_field_stats(dq8,  q_tendency_stats(:,8))
    call reduce_field_stats(dq9,  q_tendency_stats(:,9))
    call reduce_field_stats(dq10, q_tendency_stats(:,10))
    call reduce_field_stats(dq11, q_tendency_stats(:,11))
    call reduce_field_stats(dq12, q_tendency_stats(:,12))
    call reduce_field_stats(dq13, q_tendency_stats(:,13))

    call reduce_field_stats(a1,  aerosol_state_stats(:,1))
    call reduce_field_stats(a2,  aerosol_state_stats(:,2))
    call reduce_field_stats(a3,  aerosol_state_stats(:,3))
    call reduce_field_stats(a4,  aerosol_state_stats(:,4))
    call reduce_field_stats(a5,  aerosol_state_stats(:,5))
    call reduce_field_stats(a6,  aerosol_state_stats(:,6))
    call reduce_field_stats(a7,  aerosol_state_stats(:,7))
    call reduce_field_stats(a8,  aerosol_state_stats(:,8))
    call reduce_field_stats(a9,  aerosol_state_stats(:,9))
    call reduce_field_stats(a10, aerosol_state_stats(:,10))
    call reduce_field_stats(a11, aerosol_state_stats(:,11))
    call reduce_field_stats(a12, aerosol_state_stats(:,12))
    call reduce_field_stats(a13, aerosol_state_stats(:,13))
    call reduce_field_stats(a14, aerosol_state_stats(:,14))
    call reduce_field_stats(a15, aerosol_state_stats(:,15))
    call reduce_field_stats(a16, aerosol_state_stats(:,16))
    call reduce_field_stats(a17, aerosol_state_stats(:,17))
    call reduce_field_stats(a18, aerosol_state_stats(:,18))
    call reduce_field_stats(a19, aerosol_state_stats(:,19))
    call reduce_field_stats(a20, aerosol_state_stats(:,20))

    call reduce_field_stats(da1,  aerosol_tendency_stats(:,1))
    call reduce_field_stats(da2,  aerosol_tendency_stats(:,2))
    call reduce_field_stats(da3,  aerosol_tendency_stats(:,3))
    call reduce_field_stats(da4,  aerosol_tendency_stats(:,4))
    call reduce_field_stats(da5,  aerosol_tendency_stats(:,5))
    call reduce_field_stats(da6,  aerosol_tendency_stats(:,6))
    call reduce_field_stats(da7,  aerosol_tendency_stats(:,7))
    call reduce_field_stats(da8,  aerosol_tendency_stats(:,8))
    call reduce_field_stats(da9,  aerosol_tendency_stats(:,9))
    call reduce_field_stats(da10, aerosol_tendency_stats(:,10))
    call reduce_field_stats(da11, aerosol_tendency_stats(:,11))
    call reduce_field_stats(da12, aerosol_tendency_stats(:,12))
    call reduce_field_stats(da13, aerosol_tendency_stats(:,13))
    call reduce_field_stats(da14, aerosol_tendency_stats(:,14))
    call reduce_field_stats(da15, aerosol_tendency_stats(:,15))
    call reduce_field_stats(da16, aerosol_tendency_stats(:,16))
    call reduce_field_stats(da17, aerosol_tendency_stats(:,17))

    ! Smallest and largest value over all columns of each type,
    ! over the whole domain.  Where the two agree, every column of that type holds
    ! the same value, so the type profile written below stands for all of them.
    ! The type profile is the first column of each type; rank 0 holds them.
    if (my_rank == 0) then
      do itype = 1, ntypes
        if (type_columns(1,itype) > 0) then
          call get_column(type_columns(1,itype), type_columns(2,itype), type_prof(:,:,itype))
        else
          type_prof(:,:,itype) = 0.0_wp
        end if
      end do
    end if
    type_min_l = huge(1.0_wp)
    type_max_l = -huge(1.0_wp)
    do j_col = 1, ny_local
      do i_col = 1, nx
        itype = column_type(i_col,j_col)
        call get_column(i_col, j_col, column_prof)
        type_min_l(:,:,itype) = min(type_min_l(:,:,itype), column_prof)
        type_max_l(:,:,itype) = max(type_max_l(:,:,itype), column_prof)
      end do
    end do
    call MPI_Reduce(type_min_l, type_min_g, size(type_min_l), mpi_wp, MPI_MIN, 0, &
                    MPI_COMM_WORLD, ierr)
    call MPI_Reduce(type_max_l, type_max_g, size(type_max_l), mpi_wp, MPI_MAX, 0, &
                    MPI_COMM_WORLD, ierr)
    ! Every member: column summaries, and full profiles at the chosen times
    call reduce_member_summaries()
    if (process_rate_output) call reduce_member_process_totals()
    call write_member_profiles(record_time)

    if (my_rank /= 0) return

    call get_column(1, 1, column_prof)
    thermo_state_out     = column_prof(:,ip_ts+1:ip_ts+2)
    thermo_tendency_out  = column_prof(:,ip_tt+1:ip_tt+2)
    q_state_out          = column_prof(:,ip_qs+1:ip_qs+13)
    q_tendency_out       = column_prof(:,ip_qt+1:ip_qt+13)
    aerosol_state_out    = column_prof(:,ip_as+1:ip_as+20)
    aerosol_tendency_out = column_prof(:,ip_at+1:ip_at+17)
    cloud_fraction_out   = column_prof(:,ip_cf+1:ip_cf+5)

    call io_write_step(record_time, water_path, thermo_state_out, thermo_tendency_out, &
                       q_state_out, q_tendency_out, aerosol_state_out, &
                       aerosol_tendency_out, cloud_fraction_out, thermo_state_stats, &
                       thermo_tendency_stats, q_state_stats, q_tendency_stats, &
                       aerosol_state_stats, aerosol_tendency_stats)

    do itype = 1, ntypes
      if (type_max_g(1,1,itype) < type_min_g(1,1,itype)) then
        type_differing(itype) = -1          ! no column of this type anywhere
      else
        type_differing(itype) = count(type_max_g(:,:,itype) /= type_min_g(:,:,itype))
      end if
    end do
    call io_write_types(type_prof, type_differing)
    call io_write_member_summaries(msum_g)
    if (process_rate_output) call io_write_member_process_totals(ptot_g)

  end subroutine write_output_record

  ! True for the reference column of its type (the first one, left unchanged)
  logical function is_reference(i_col, j_col, itype)
    integer, intent(in) :: i_col, j_col, itype

    is_reference = i_col == type_columns(1,itype) .and. j_offset + j_col == type_columns(2,itype)
  end function is_reference

  ! Copy every state, tendency and cloud-fraction profile of local column
  ! (i_col, j_col) into prof(nz, nprof_g), in the order set in driver_io.
  subroutine get_column(i_col, j_col, prof)
    integer,  intent(in)  :: i_col, j_col
    real(wp), intent(out) :: prof(:,:)

    prof(:,ip_ts+1) = qv(:,i_col,j_col)
    prof(:,ip_ts+2) = theta(:,i_col,j_col)
    prof(:,ip_tt+1) = dqv(:,i_col,j_col)
    prof(:,ip_tt+2) = dth(:,i_col,j_col)

    prof(:,ip_qs+1) = q1(:,i_col,j_col)
    prof(:,ip_qs+2) = q2(:,i_col,j_col)
    prof(:,ip_qs+3) = q3(:,i_col,j_col)
    prof(:,ip_qs+4) = q4(:,i_col,j_col)
    prof(:,ip_qs+5) = q5(:,i_col,j_col)
    prof(:,ip_qs+6) = q6(:,i_col,j_col)
    prof(:,ip_qs+7) = q7(:,i_col,j_col)
    prof(:,ip_qs+8) = q8(:,i_col,j_col)
    prof(:,ip_qs+9) = q9(:,i_col,j_col)
    prof(:,ip_qs+10) = q10(:,i_col,j_col)
    prof(:,ip_qs+11) = q11(:,i_col,j_col)
    prof(:,ip_qs+12) = q12(:,i_col,j_col)
    prof(:,ip_qs+13) = q13(:,i_col,j_col)
    prof(:,ip_qt+1) = dq1(:,i_col,j_col)
    prof(:,ip_qt+2) = dq2(:,i_col,j_col)
    prof(:,ip_qt+3) = dq3(:,i_col,j_col)
    prof(:,ip_qt+4) = dq4(:,i_col,j_col)
    prof(:,ip_qt+5) = dq5(:,i_col,j_col)
    prof(:,ip_qt+6) = dq6(:,i_col,j_col)
    prof(:,ip_qt+7) = dq7(:,i_col,j_col)
    prof(:,ip_qt+8) = dq8(:,i_col,j_col)
    prof(:,ip_qt+9) = dq9(:,i_col,j_col)
    prof(:,ip_qt+10) = dq10(:,i_col,j_col)
    prof(:,ip_qt+11) = dq11(:,i_col,j_col)
    prof(:,ip_qt+12) = dq12(:,i_col,j_col)
    prof(:,ip_qt+13) = dq13(:,i_col,j_col)
    prof(:,ip_as+1) = a1(:,i_col,j_col)
    prof(:,ip_as+2) = a2(:,i_col,j_col)
    prof(:,ip_as+3) = a3(:,i_col,j_col)
    prof(:,ip_as+4) = a4(:,i_col,j_col)
    prof(:,ip_as+5) = a5(:,i_col,j_col)
    prof(:,ip_as+6) = a6(:,i_col,j_col)
    prof(:,ip_as+7) = a7(:,i_col,j_col)
    prof(:,ip_as+8) = a8(:,i_col,j_col)
    prof(:,ip_as+9) = a9(:,i_col,j_col)
    prof(:,ip_as+10) = a10(:,i_col,j_col)
    prof(:,ip_as+11) = a11(:,i_col,j_col)
    prof(:,ip_as+12) = a12(:,i_col,j_col)
    prof(:,ip_as+13) = a13(:,i_col,j_col)
    prof(:,ip_as+14) = a14(:,i_col,j_col)
    prof(:,ip_as+15) = a15(:,i_col,j_col)
    prof(:,ip_as+16) = a16(:,i_col,j_col)
    prof(:,ip_as+17) = a17(:,i_col,j_col)
    prof(:,ip_as+18) = a18(:,i_col,j_col)
    prof(:,ip_as+19) = a19(:,i_col,j_col)
    prof(:,ip_as+20) = a20(:,i_col,j_col)
    prof(:,ip_at+1) = da1(:,i_col,j_col)
    prof(:,ip_at+2) = da2(:,i_col,j_col)
    prof(:,ip_at+3) = da3(:,i_col,j_col)
    prof(:,ip_at+4) = da4(:,i_col,j_col)
    prof(:,ip_at+5) = da5(:,i_col,j_col)
    prof(:,ip_at+6) = da6(:,i_col,j_col)
    prof(:,ip_at+7) = da7(:,i_col,j_col)
    prof(:,ip_at+8) = da8(:,i_col,j_col)
    prof(:,ip_at+9) = da9(:,i_col,j_col)
    prof(:,ip_at+10) = da10(:,i_col,j_col)
    prof(:,ip_at+11) = da11(:,i_col,j_col)
    prof(:,ip_at+12) = da12(:,i_col,j_col)
    prof(:,ip_at+13) = da13(:,i_col,j_col)
    prof(:,ip_at+14) = da14(:,i_col,j_col)
    prof(:,ip_at+15) = da15(:,i_col,j_col)
    prof(:,ip_at+16) = da16(:,i_col,j_col)
    prof(:,ip_at+17) = da17(:,i_col,j_col)
    prof(:,ip_cf+1) = cfliq(:,i_col,j_col)
    prof(:,ip_cf+2) = cfrain(:,i_col,j_col)
    prof(:,ip_cf+3) = cfice(:,i_col,j_col)
    prof(:,ip_cf+4) = cfsnow(:,i_col,j_col)
    prof(:,ip_cf+5) = cfgr(:,i_col,j_col)
  end subroutine get_column

  ! First column of each type on rank 0, as global (i, j).  Rank 0
  ! owns global rows 1..ny_local, so its local and global indices are the same.
  ! set_column_types gives every rank its share of each type, so rank 0 normally
  ! has them all; warn if a type in the domain is missing there.
  subroutine find_type_columns()
    integer :: i_col, j_col, itype, counts_l(ntypes), counts_g(ntypes)

    type_columns = 0
    if (my_rank == 0) then
      do j_col = 1, ny_local
        do i_col = 1, nx
          itype = column_type(i_col,j_col)
          if (type_columns(1,itype) == 0) type_columns(:,itype) = [i_col, j_col]
        end do
      end do
    end if

    do itype = 1, ntypes
      counts_l(itype) = count(column_type == itype)
    end do
    call MPI_Reduce(counts_l, counts_g, ntypes, MPI_INTEGER, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    if (my_rank == 0) then
      do itype = 1, ntypes
        if (counts_g(itype) > 0 .and. type_columns(1,itype) == 0) &
          write(*,'(A,I2,A)') '  WARNING: no column of type ', itype, &
                              ' on rank 0, so its profile is not written'
      end do
    end if

    ! Every rank needs the reference columns to leave them unchanged
    if (l_ens) then
      call MPI_Bcast(type_columns, size(type_columns), MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
      if (my_rank == 0) then
        if (any(counts_g > 0 .and. type_columns(1,:) == 0)) then
          write(*,'(A)') 'ERROR: the ensemble needs a reference column of every type on rank 0'
          call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
        end if
      end if
    end if
  end subroutine find_type_columns

  ! Ensemble member: give every level of this column its own relative change in
  ! theta and qv.  The reference column of each type is left unchanged.
  subroutine perturb_column(i_col, j_col, itype)
    integer, intent(in) :: i_col, j_col, itype
    integer :: k_lev

    if (is_reference(i_col, j_col, itype)) return
    do k_lev = 1, nz
      theta(k_lev,i_col,j_col) = theta(k_lev,i_col,j_col) * &
        (1.0_wp + ens_theta_rel * point_noise(i_col, j_offset + j_col, k_lev, 1))
      qv(k_lev,i_col,j_col) = qv(k_lev,i_col,j_col) * &
        (1.0_wp + ens_qv_rel * point_noise(i_col, j_offset + j_col, k_lev, 2))
    end do
  end subroutine perturb_column

  ! A value in [-1, 1) for global grid point (i_glob, j_glob, k), field number
  ! (1 or 2) and ens_seed, from an integer hash of its position, so the same
  ! on any number of ranks.  All products stay below 2**63.
  real(wp) function point_noise(i_glob, j_glob, k, field)
    integer, intent(in) :: i_glob, j_glob, k, field
    integer, parameter :: i8 = selected_int_kind(18)
    integer(i8), parameter :: mask32 = 4294967295_i8
    integer(i8) :: x

    x = (((int(ens_seed, i8) * 3_i8 + int(field, i8)) * int(ny, i8)              &
          + int(j_glob - 1, i8)) * int(nx, i8) + int(i_glob - 1, i8)) * int(nz, i8) &
        + int(k - 1, i8)
    x = iand(x, mask32)
    x = iand(ieor(x, ishft(x, -16)) * 2146121005_i8, mask32)
    x = iand(ieor(x, ishft(x, -15)) * 1663851763_i8, mask32)
    x = ieor(x, ishft(x, -16))
    point_noise = 2.0_wp * real(x, wp) / 4294967296.0_wp - 1.0_wp
  end function point_noise

  real(wp) function aerosol_mass_from_number(number_mixing, dry_radius)
    real(wp), intent(in) :: number_mixing, dry_radius
    real(wp) :: sigma, density

    sigma = real(fixed_aerosol_sigma, wp)
    density = real(fixed_aerosol_density, wp)
    aerosol_mass_from_number = number_mixing * (4.0_wp/3.0_wp) * acos(-1.0_wp) * &
         density * dry_radius**3 * exp(4.5_wp * log(sigma)**2)
  end function aerosol_mass_from_number

  ! Starting profile, pressure, density, updraft shape and inflow of every
  ! case.  The air holds the case's aerosol (or the driver's default, set in
  ! driver_nml) and no condensate; numbers are given per m3 and stored per kg.
  subroutine build_case_profiles()
    integer  :: k, it
    real(wp) :: rho_k, N_ait, N_acc, N_coa, N_dus

    do it = 1, ntypes
      call case_profiles(cases(it), nz, z_c, case_theta(:,it), case_qv(:,it))
      call hydrostatic(nz, z_c, case_theta(:,it), case_qv(:,it), cases(it)%p_sfc, &
                       case_p(:,it), case_rho(:,it), case_exner(:,it))
      ! Humidity ruler: after the pressure profile, as for the ensemble changes
      if (ruler_qv_rel /= 0.0_wp) case_qv(:,it) = case_qv(:,it) * (1.0_wp + ruler_qv_rel)
      do k = 1, nz
        case_wshape(k,it) = cases(it)%w_max * updraft_shape(cases(it), z_c(k))
      end do

      N_ait = merge(cases(it)%aitken_N, aero_aitken_N_init, cases(it)%aitken_N >= 0.0_wp)
      N_acc = merge(cases(it)%accum_N,  aero_accum_N_init,  cases(it)%accum_N  >= 0.0_wp)
      ! Aerosol ruler: before the mass is set from the number, so the mass
      ! follows and the size stays; case_a also gives the inflow
      if (ruler_na_rel /= 0.0_wp) N_acc = N_acc * (1.0_wp + ruler_na_rel)
      N_coa = merge(cases(it)%coarse_N, aero_coarse_N_init, cases(it)%coarse_N >= 0.0_wp)
      N_dus = merge(cases(it)%dust_N,   dust_coarse_N_init, cases(it)%dust_N   >= 0.0_wp)
      if (aerosol_option > 0) then
        do k = 1, nz
          rho_k = case_rho(k,it)
          call set_case_aerosol(i_am1, k, it, aerosol_mass_from_number(N_ait / rho_k, aero_aitken_rm))
          call set_case_aerosol(i_an1, k, it, N_ait / rho_k)
          call set_case_aerosol(i_am2, k, it, aerosol_mass_from_number(N_acc / rho_k, aero_accum_rm))
          call set_case_aerosol(i_an2, k, it, N_acc / rho_k)
          call set_case_aerosol(i_am3, k, it, aerosol_mass_from_number(N_coa / rho_k, aero_coarse_rm))
          call set_case_aerosol(i_an3, k, it, N_coa / rho_k)
          call set_case_aerosol(i_am6, k, it, aerosol_mass_from_number(N_dus / rho_k, dust_coarse_rm))
          call set_case_aerosol(i_an6, k, it, N_dus / rho_k)
          call set_case_aerosol(i_ak1, k, it, aero_kappa)
          call set_case_aerosol(i_ak2, k, it, aero_kappa)
          call set_case_aerosol(i_ak3, k, it, aero_kappa)
        end do
      end if

      ! What flows in at the bottom: the starting state of the lowest level.
      ! Theta and vapour are set per column in set_case_state (inflow_th,
      ! inflow_qv).
      inflow_q(:,it) = case_q(1,:,it)
      inflow_a(:,it) = case_a(1,:,it)
    end do
  end subroutine build_case_profiles

  subroutine set_case_aerosol(index, k, it, value)
    integer,  intent(in) :: index, k, it
    real(wp), intent(in) :: value

    if (index > 0) case_a(k,index,it) = value
  end subroutine set_case_aerosol

  ! Number of columns of each case, case_ncol, adding up to nx*ny.  Equal
  ! weights give every case the same number; false if nx*ny is not a multiple
  ! of the number of cases.  Other weights: shares rounded by largest remainder.
  ! Also the scatter step of case_of_column: near the golden ratio times nx*ny
  ! and with no common factor with it.
  logical function set_case_counts()
    integer  :: ncol, it, extra
    real(wp) :: share(ntypes), frac(ntypes)

    ncol = nx * ny
    set_case_counts = .true.
    if (all(case_weight(1:ntypes) == case_weight(1))) then
      if (mod(ncol, ntypes) /= 0) set_case_counts = .false.
      case_ncol = ncol / ntypes
    else
      share = case_weight(1:ntypes) / sum(case_weight(1:ntypes)) * real(ncol, wp)
      case_ncol = int(share)
      frac = share - real(case_ncol, wp)
      do extra = 1, ncol - sum(case_ncol)
        it = maxloc(frac, 1)
        case_ncol(it) = case_ncol(it) + 1
        frac(it) = -1.0_wp
      end do
    end if
    case_end(1) = case_ncol(1)
    do it = 2, ntypes
      case_end(it) = case_end(it-1) + case_ncol(it)
    end do
    nmem = maxval(case_ncol)

    col_stride = max(1, nint(0.6180339887498949_wp * real(ncol, wp)))
    do while (gcd(col_stride, ncol) /= 1)
      col_stride = col_stride + 1
    end do
  end function set_case_counts

  integer function gcd(a, b)
    integer, intent(in) :: a, b
    integer :: x, y, t

    x = a
    y = b
    do while (y /= 0)
      t = mod(x, y)
      x = y
      y = t
    end do
    gcd = x
  end function gcd

  ! Case of the column with global number n = (j-1)*nx + (i-1).  The step
  ! col_stride has no common factor with nx*ny, so n -> mod(n*col_stride, nx*ny)
  ! visits every position once: each case gets exactly case_ncol columns, and
  ! because the step is near the golden ratio the cases are scattered evenly
  ! (every rank gets its share of each case; neighbours usually differ).
  integer function case_of_column(n)
    integer, intent(in) :: n
    integer, parameter :: i8 = selected_int_kind(18)
    integer :: p

    p = int(mod(int(n, i8) * int(col_stride, i8), int(nx, i8) * int(ny, i8)))
    case_of_column = 1
    do while (p >= case_end(case_of_column))
      case_of_column = case_of_column + 1
    end do
  end function case_of_column

  ! Case and member number of each column, from its position in the whole
  ! domain, so both are the same for any number of ranks.  Members of a case
  ! are numbered in the order of their global column number.
  subroutine set_column_types()
    integer :: i_col, j_col, it, n, counts(ntypes), counts_l(ntypes), counts_g(ntypes)

    ! Global (i, j) of every member of every case
    member_columns = 0
    counts = 0
    do n = 0, nx * ny - 1
      it = case_of_column(n)
      counts(it) = counts(it) + 1
      member_columns(:,counts(it),it) = [mod(n, nx) + 1, n / nx + 1]
    end do

    ! Members of each case in the rows of the ranks before this one
    counts = 0
    do n = 0, j_offset * nx - 1
      it = case_of_column(n)
      counts(it) = counts(it) + 1
    end do
    do j_col = 1, ny_local
      do i_col = 1, nx
        it = case_of_column((j_offset + j_col - 1) * nx + i_col - 1)
        column_type(i_col,j_col) = it
        counts(it) = counts(it) + 1
        member_index(i_col,j_col) = counts(it)
      end do
    end do

    do it = 1, ntypes
      counts_l(it) = count(column_type == it)
    end do
    call MPI_Reduce(counts_l, counts_g, ntypes, MPI_INTEGER, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    if (my_rank == 0) then
      write(*,'(A,8I10)') '  Columns of each case :', counts_g
      write(*,'(A)') ''
      if (any(counts_g /= case_ncol)) then
        write(*,'(A)') 'ERROR: columns of each case differ from case_ncol'
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
      end if
    end if
  end subroutine set_column_types

  ! True if time t (s) is an output time: step 1, every output_freq steps, or
  ! the last step
  logical function is_output_time(t)
    real(wp), intent(in) :: t
    integer :: s

    s = nint(t / dt)
    is_output_time = abs(real(s, wp) * dt - t) <= 1.0e-6_wp * dt .and. s >= 1 .and. &
                     s <= nsteps .and. output_freq > 0
    if (is_output_time) is_output_time = mod(s, output_freq) == 0 .or. s == 1 .or. &
                                         s == nsteps
  end function is_output_time

  ! Column summaries of every member, gathered on rank 0 in msum_g
  ! (layout im_* of driver_io): paths of hydrometeor mass (g m-2) and number
  ! (m-2) and of vapour (kg m-2), the column change in theta since the start of
  ! the case, sum of rho*dz*(theta - starting theta) (K kg m-2), and surface
  ! precipitation (rate in the last step, mm h-1, and total, mm).
  subroutine reduce_member_summaries()
    integer  :: i_col, j_col, it, m, k_lev
    real(wp) :: mass

    msum_l = 0.0_wp
    do j_col = 1, ny_local
      do i_col = 1, nx
        it = column_type(i_col,j_col)
        m  = member_index(i_col,j_col)
        do k_lev = 1, nz
          mass = rho_3d(k_lev,i_col,j_col) * dz_3d(k_lev,i_col,j_col)   ! kg m-2
          msum_l(im_wp+1,m,it) = msum_l(im_wp+1,m,it) + mass * q1(k_lev,i_col,j_col)
          msum_l(im_wp+2,m,it) = msum_l(im_wp+2,m,it) + mass * q2(k_lev,i_col,j_col)
          msum_l(im_wp+3,m,it) = msum_l(im_wp+3,m,it) + mass * q6(k_lev,i_col,j_col)
          msum_l(im_wp+4,m,it) = msum_l(im_wp+4,m,it) + mass * q7(k_lev,i_col,j_col)
          msum_l(im_wp+5,m,it) = msum_l(im_wp+5,m,it) + mass * q8(k_lev,i_col,j_col)
          msum_l(im_np+1,m,it) = msum_l(im_np+1,m,it) + mass * q3(k_lev,i_col,j_col)
          msum_l(im_np+2,m,it) = msum_l(im_np+2,m,it) + mass * q4(k_lev,i_col,j_col)
          msum_l(im_np+3,m,it) = msum_l(im_np+3,m,it) + mass * q9(k_lev,i_col,j_col)
          msum_l(im_np+4,m,it) = msum_l(im_np+4,m,it) + mass * q10(k_lev,i_col,j_col)
          msum_l(im_np+5,m,it) = msum_l(im_np+5,m,it) + mass * q11(k_lev,i_col,j_col)
          msum_l(im_vp,m,it)   = msum_l(im_vp,m,it)   + mass * qv(k_lev,i_col,j_col)
          msum_l(im_thp,m,it)  = msum_l(im_thp,m,it)  + &
                                 mass * (theta(k_lev,i_col,j_col) - case_theta(k_lev,it))
        end do
        msum_l(im_wp+1:im_wp+5,m,it) = msum_l(im_wp+1:im_wp+5,m,it) * 1.0e3_wp  ! g m-2
        msum_l(im_pr,m,it) = sfc_precip_rate(i_col,j_col) * 3600.0_wp           ! mm h-1
        msum_l(im_pt,m,it) = sfc_precip_total(i_col,j_col)                      ! mm
      end do
    end do
    ! Each member lives on one rank and is zero on the others, so the sum is
    ! exact
    call MPI_Reduce(msum_l, msum_g, size(msum_l), mpi_wp, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
  end subroutine reduce_member_summaries

  ! Full profiles of every member, if record_time is one of member_profile_times.
  ! One case at a time, so rank 0 holds at most one case of profiles.
  subroutine write_member_profiles(record_time)
    real(wp), intent(in) :: record_time
    integer :: ip, l, it, i_col, j_col

    ip = 0
    do l = 1, n_prof_times
      if (abs(member_profile_times(l) - record_time) <= 0.5_wp * dt) ip = l
    end do
    if (ip == 0) return

    do it = 1, ntypes
      mprof_l = 0.0_wp
      do j_col = 1, ny_local
        do i_col = 1, nx
          if (column_type(i_col,j_col) /= it) cycle
          call get_column(i_col, j_col, column_prof)
          mprof_l(:,:,member_index(i_col,j_col)) = column_prof(:,1:n_prof_fields)
        end do
      end do
      call MPI_Reduce(mprof_l, mprof_g, size(mprof_l), mpi_wp, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
      if (my_rank == 0) call io_write_member_profile(ip, record_time, it, mprof_g)

      ! CASIM's process rates in the last step
      if (process_rate_output) then
        pprof_l = 0.0_wp
        do j_col = 1, ny_local
          do i_col = 1, nx
            if (column_type(i_col,j_col) /= it) cycle
            call procs_get_column(i_col, j_col, proc_col)
            pprof_l(:,:,member_index(i_col,j_col)) = proc_col
          end do
        end do
        call MPI_Reduce(pprof_l, pprof_g, size(pprof_l), mpi_wp, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
        if (my_rank == 0) call io_write_member_process_profile(ip, it, pprof_g)
      end if
    end do
  end subroutine write_member_profiles

  ! Column total of every process since the start, for every member, gathered
  ! on rank 0 in ptot_g.  Stops the run if CASIM filled none of its process
  ! diagnostics although cloud has formed: a CASIM build that does not fill
  ! them would otherwise give zeros that look real.
  subroutine reduce_member_process_totals()
    integer :: i_col, j_col, flags_l(4), flags_g(4)

    ptot_l = 0.0_wp
    do j_col = 1, ny_local
      do i_col = 1, nx
        ptot_l(:,member_index(i_col,j_col),column_type(i_col,j_col)) = proc_total(:,i_col,j_col)
      end do
    end do
    call MPI_Reduce(ptot_l, ptot_g, size(ptot_l), mpi_wp, MPI_SUM, 0, MPI_COMM_WORLD, ierr)

    flags_l(1) = merge(1, 0, any(q1 > 0.0_wp))           ! cloud somewhere
    flags_l(2) = merge(1, 0, any(proc_total /= 0.0_wp))  ! some process rate
    flags_l(3) = merge(1, 0, any(proc_total(ip_psedr,:,:) /= 0.0_wp))  ! rain sediments
    flags_l(4) = merge(1, 0, any(proc_total(ip_nsedr,:,:) /= 0.0_wp))  ! nsedr filled
    call MPI_Reduce(flags_l, flags_g, 4, MPI_INTEGER, MPI_MAX, 0, MPI_COMM_WORLD, ierr)
    if (my_rank == 0 .and. flags_g(1) == 1 .and. flags_g(2) == 0) then
      write(*,'(A)') 'ERROR: process_rate_output: cloud has formed but CASIM filled none ' // &
        'of its process-rate diagnostics; this CASIM build does not provide them'
      call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    end if
    ! Rain sediments but its number sedimentation rate is never filled: the
    ! sedimentation diagnostics are not those this driver expects.
    if (my_rank == 0 .and. rain_params%l_2m .and. flags_g(3) == 1 .and. flags_g(4) == 0) then
      write(*,'(A)') 'ERROR: process_rate_output: rain sediments but nsedr is never ' // &
        'filled; build the driver with the CASIM source described in README.md'
      call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    end if
  end subroutine reduce_member_process_totals

  ! Give every column the starting state of its case, and the ensemble
  ! members their small changes.
  subroutine set_case_state()
    integer :: i_col, j_col, it

    do j_col = 1, ny_local
      do i_col = 1, nx
        it = column_type(i_col,j_col)
        theta(:,i_col,j_col) = case_theta(:,it)
        qv(:,i_col,j_col)    = case_qv(:,it)
        q1(:,i_col,j_col)    = case_q(:,1,it)
        q2(:,i_col,j_col)    = case_q(:,2,it)
        q3(:,i_col,j_col)    = case_q(:,3,it)
        q4(:,i_col,j_col)    = case_q(:,4,it)
        q5(:,i_col,j_col)    = case_q(:,5,it)
        q6(:,i_col,j_col)    = case_q(:,6,it)
        q7(:,i_col,j_col)    = case_q(:,7,it)
        q8(:,i_col,j_col)    = case_q(:,8,it)
        q9(:,i_col,j_col)    = case_q(:,9,it)
        q10(:,i_col,j_col)   = case_q(:,10,it)
        q11(:,i_col,j_col)   = case_q(:,11,it)
        q12(:,i_col,j_col)   = case_q(:,12,it)
        q13(:,i_col,j_col)   = case_q(:,13,it)

        exner_3d(:,i_col,j_col)    = case_exner(:,it)
        pressure_3d(:,i_col,j_col) = case_p(:,it)
        rho_3d(:,i_col,j_col)      = case_rho(:,it)
        dz_3d(:,i_col,j_col)       = dz_1d(:)
        w(:,i_col,j_col)           = 0.0_wp

        cfliq(:,i_col,j_col)  = merge(1.0_wp, 0.0_wp, case_q(:,1,it) > 0.0_wp)
        cfrain(:,i_col,j_col) = merge(1.0_wp, 0.0_wp, case_q(:,2,it) > 0.0_wp)
        cfice(:,i_col,j_col)  = merge(1.0_wp, 0.0_wp, case_q(:,6,it) > 0.0_wp)
        cfsnow(:,i_col,j_col) = merge(1.0_wp, 0.0_wp, case_q(:,7,it) > 0.0_wp)
        cfgr(:,i_col,j_col)   = merge(1.0_wp, 0.0_wp, case_q(:,8,it) > 0.0_wp)

        if (aerosol_option > 0) then
          a1(:,i_col,j_col)  = case_a(:,1,it)
          a2(:,i_col,j_col)  = case_a(:,2,it)
          a3(:,i_col,j_col)  = case_a(:,3,it)
          a4(:,i_col,j_col)  = case_a(:,4,it)
          a5(:,i_col,j_col)  = case_a(:,5,it)
          a6(:,i_col,j_col)  = case_a(:,6,it)
          a7(:,i_col,j_col)  = case_a(:,7,it)
          a8(:,i_col,j_col)  = case_a(:,8,it)
          a9(:,i_col,j_col)  = case_a(:,9,it)
          a10(:,i_col,j_col) = case_a(:,10,it)
          a11(:,i_col,j_col) = case_a(:,11,it)
          a12(:,i_col,j_col) = case_a(:,12,it)
          a13(:,i_col,j_col) = case_a(:,13,it)
          a14(:,i_col,j_col) = case_a(:,14,it)
          a15(:,i_col,j_col) = case_a(:,15,it)
          a16(:,i_col,j_col) = case_a(:,16,it)
          a17(:,i_col,j_col) = case_a(:,17,it)
          a18(:,i_col,j_col) = case_a(:,18,it)
          a19(:,i_col,j_col) = case_a(:,19,it)
          a20(:,i_col,j_col) = case_a(:,20,it)
        end if

        if (l_ens) call perturb_column(i_col, j_col, it)
        ! The air flowing in below is this column's own lowest level, nudge
        ! included: otherwise every member of a case would draw the same air
        ! and lose its nudge wherever the updraft has replaced the air
        inflow_th(i_col,j_col) = theta(1,i_col,j_col)
        inflow_qv(i_col,j_col) = qv(1,i_col,j_col)
      end do
    end do
  end subroutine set_case_state

end program casim_driver
