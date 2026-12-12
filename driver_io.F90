! NetCDF output of the CASIM driver, written by rank 0
!
! At every output time: domain-mean water paths, domain statistics of every
! state and tendency field (minimum, maximum, sum, sum of squares), the
! profiles of global column (1, 1) and of the first column of each case, and
! the column summaries of every member.  Optionally, full member profiles at
! chosen times and CASIM's process rates.  The run settings are stored as
! global attributes.  README.md lists the variables and their units.
module driver_io

  use netcdf
  use variable_precision, only: wp

  implicit none
  private
  public :: io_create, io_write_step, io_write_types, io_write_timing
  public :: io_close
  public :: nprof_g, ip_ts, ip_tt, ip_qs, ip_qt, ip_as, ip_at, ip_cf
  public :: io_add_members, io_write_member_summaries, io_write_member_profile
  public :: io_write_member_process_totals, io_write_member_process_profile
  public :: io_put_global_real
  public :: nmsum_g, im_wp, im_np, im_vp, im_thp, im_pr, im_pt

  integer, parameter :: nq_g      = 13
  integer, parameter :: naero_g   = 20
  integer, parameter :: natend_g  = 17
  integer, parameter :: nthermo_g = 2
  integer, parameter :: ncf_g     = 5
  integer, parameter :: nstat_g   = 4
  integer, parameter :: npath_g   = 5

  ! All profiles of one column packed into one (nz, nprof_g) array, in this
  ! order: thermodynamic state, thermodynamic tendency, q state, q tendency,
  ! aerosol state, aerosol tendency, cloud fraction.  ip_* is the offset of each.
  integer, parameter :: ip_ts   = 0
  integer, parameter :: ip_tt   = ip_ts + nthermo_g
  integer, parameter :: ip_qs   = ip_tt + nthermo_g
  integer, parameter :: ip_qt   = ip_qs + nq_g
  integer, parameter :: ip_as   = ip_qt + nq_g
  integer, parameter :: ip_at   = ip_as + naero_g
  integer, parameter :: ip_cf   = ip_at + natend_g
  integer, parameter :: nprof_g = ip_cf + ncf_g

  ! Column summaries of one member, packed in this order: mass paths of cloud,
  ! rain, ice, snow, graupel (im_wp+1..+5, g m-2); number paths of the same
  ! (im_np+1..+5, m-2); vapour path (im_vp, kg m-2); column change in theta
  ! (im_thp, K kg m-2); surface precipitation rate (im_pr, mm h-1) and total
  ! (im_pt, mm).
  integer, parameter :: im_wp   = 0
  integer, parameter :: im_np   = im_wp + npath_g
  integer, parameter :: im_vp   = im_np + npath_g + 1
  integer, parameter :: im_thp  = im_vp + 1
  integer, parameter :: im_pr   = im_thp + 1
  integer, parameter :: im_pt   = im_pr + 1
  integer, parameter :: nmsum_g = im_pt

  integer :: ncid_g = -1
  integer :: nrec_g = 0
  integer :: nz_g   = 0
  integer :: ntype_g = 0     ! number of cases (column types)

  integer :: vid_time, vid_cwp, vid_rwp, vid_qc, vid_qr
  integer :: vid_water_path, vid_thermo_state, vid_thermo_tendency
  integer :: vid_q_state, vid_q_tendency
  integer :: vid_aerosol_state, vid_aerosol_tendency, vid_cloud_fraction
  integer :: vid_thermo_state_stats, vid_thermo_tendency_stats
  integer :: vid_q_state_stats, vid_q_tendency_stats
  integer :: vid_aerosol_state_stats, vid_aerosol_tendency_stats
  integer :: vid_thermo_state_types, vid_thermo_tendency_types
  integer :: vid_q_state_types, vid_q_tendency_types
  integer :: vid_aerosol_state_types, vid_aerosol_tendency_types
  integer :: vid_cloud_fraction_types, vid_type_column, vid_type_differing

  ! Members: dimensions kept from io_create, sizes, and the
  ! number of members of each case (later members of a smaller case are fill)
  integer :: dim_nz_g, dim_time_g, dim_path_g, dim_type_g, dim_index_g
  integer :: nmem_g = 0, nprof_t_g = 0, nprof_f_g = 0
  integer, allocatable :: mcount_g(:)
  integer :: vid_mem_count, vid_mem_column, vid_mem_wp, vid_mem_np, vid_mem_vp
  integer :: vid_mem_thp, vid_mem_pr, vid_mem_pt, vid_mem_prof, vid_mem_prof_time
  integer :: nproc_g = 0, vid_mem_ptot, vid_mem_pprof

contains

  subroutine chk(stat, where)
    integer,          intent(in) :: stat
    character(len=*), intent(in) :: where

    if (stat /= NF90_NOERR) then
      write(*,'(A,A,A,A)') 'NetCDF error [', trim(where), ']: ', &
                            trim(nf90_strerror(stat))
      stop 1
    end if
  end subroutine chk

  ! type_columns(2, ntypes): global (i, j) of the column written for each case
  ! (0 if none); type_names: the case names in order, comma separated.
  ! ens_rel(2) (relative nudge in theta and qv) and ens_seed are given only for
  ! an ensemble.
  subroutine io_create(filename, nx, ny, nz, z_c, mphys_option, aerosol_option, &
                       iopt_act, process_level, mpi_ranks, dt, nsteps, &
                       output_freq, aerosol_indices, type_columns, type_names, &
                       ens_rel, ens_seed)
    character(len=*), intent(in) :: filename
    integer,          intent(in) :: nx, ny, nz, mphys_option, aerosol_option
    integer,          intent(in) :: iopt_act, process_level, mpi_ranks
    integer,          intent(in) :: nsteps, output_freq
    real(wp),         intent(in) :: z_c(nz), dt
    integer,          intent(in) :: aerosol_indices(:)
    integer,          intent(in) :: type_columns(:,:)
    character(len=*), intent(in) :: type_names
    real(wp),         intent(in), optional :: ens_rel(:)
    integer,          intent(in), optional :: ens_seed

    integer :: dim_nz, dim_time, dim_q, dim_aero, dim_atend
    integer :: dim_thermo, dim_cf, dim_stat, dim_path, vid_z
    integer :: dim_type, dim_index
    integer :: dimids1(1), dimids2(2), dimids3(3), dimids4(4)

    nz_g   = nz
    nrec_g = 0
    ntype_g = size(type_columns, 2)

    call chk(nf90_create(trim(filename), ior(NF90_CLOBBER, NF90_NETCDF4), ncid_g), &
             'create ' // trim(filename))

    call chk(nf90_def_dim(ncid_g, 'nz', nz, dim_nz), 'def_dim nz')
    call chk(nf90_def_dim(ncid_g, 'time', NF90_UNLIMITED, dim_time), 'def_dim time')
    call chk(nf90_def_dim(ncid_g, 'q_field', nq_g, dim_q), 'def_dim q_field')
    call chk(nf90_def_dim(ncid_g, 'aerosol_field', naero_g, dim_aero), 'def_dim aerosol_field')
    call chk(nf90_def_dim(ncid_g, 'aerosol_tendency_field', natend_g, dim_atend), &
             'def_dim aerosol_tendency_field')
    call chk(nf90_def_dim(ncid_g, 'thermodynamic_field', nthermo_g, dim_thermo), &
             'def_dim thermodynamic_field')
    call chk(nf90_def_dim(ncid_g, 'cloud_fraction_field', ncf_g, dim_cf), &
             'def_dim cloud_fraction_field')
    call chk(nf90_def_dim(ncid_g, 'statistic', nstat_g, dim_stat), 'def_dim statistic')
    call chk(nf90_def_dim(ncid_g, 'water_path_field', npath_g, dim_path), &
             'def_dim water_path_field')
    dim_nz_g   = dim_nz
    dim_time_g = dim_time
    dim_path_g = dim_path

    ! Always pass named dimension arrays. Some Cray NetCDF-Fortran module
    ! builds resolve scalar DIMID arguments to the wrong generic interface,
    ! which can surface as the misleading NC_EBADNAME error.
    dimids1 = [dim_nz]
    call chk(nf90_def_var(ncid_g, 'z', NF90_DOUBLE, dimids1, vid_z), 'def_var z')
    dimids1 = [dim_time]
    call chk(nf90_def_var(ncid_g, 'time', NF90_DOUBLE, dimids1, vid_time), 'def_var time')
    call chk(nf90_def_var(ncid_g, 'cwp', NF90_DOUBLE, dimids1, vid_cwp), 'def_var cwp')
    call chk(nf90_def_var(ncid_g, 'rwp', NF90_DOUBLE, dimids1, vid_rwp), 'def_var rwp')

    dimids2 = [dim_nz, dim_time]
    call chk(nf90_def_var(ncid_g, 'qc', NF90_DOUBLE, dimids2, vid_qc), 'def_var qc')
    call chk(nf90_def_var(ncid_g, 'qr', NF90_DOUBLE, dimids2, vid_qr), 'def_var qr')

    dimids2 = [dim_path, dim_time]
    call chk(nf90_def_var(ncid_g, 'hydrometeor_water_path', NF90_DOUBLE, dimids2, &
                          vid_water_path), 'def_var hydrometeor_water_path')

    dimids3 = [dim_nz, dim_thermo, dim_time]
    call chk(nf90_def_var(ncid_g, 'thermodynamic_state', NF90_DOUBLE, dimids3, &
                          vid_thermo_state), 'def_var thermodynamic_state')
    call chk(nf90_def_var(ncid_g, 'thermodynamic_tendency', NF90_DOUBLE, dimids3, &
                          vid_thermo_tendency), 'def_var thermodynamic_tendency')

    dimids3 = [dim_nz, dim_q, dim_time]
    call chk(nf90_def_var(ncid_g, 'q_state', NF90_DOUBLE, dimids3, vid_q_state), &
             'def_var q_state')
    call chk(nf90_def_var(ncid_g, 'q_tendency', NF90_DOUBLE, dimids3, vid_q_tendency), &
             'def_var q_tendency')

    dimids3 = [dim_nz, dim_aero, dim_time]
    call chk(nf90_def_var(ncid_g, 'aerosol_state', NF90_DOUBLE, dimids3, &
                          vid_aerosol_state), 'def_var aerosol_state')
    dimids3 = [dim_nz, dim_atend, dim_time]
    call chk(nf90_def_var(ncid_g, 'aerosol_tendency', NF90_DOUBLE, dimids3, &
                          vid_aerosol_tendency), 'def_var aerosol_tendency')

    dimids3 = [dim_nz, dim_cf, dim_time]
    call chk(nf90_def_var(ncid_g, 'cloud_fraction', NF90_DOUBLE, dimids3, &
                          vid_cloud_fraction), 'def_var cloud_fraction')

    dimids3 = [dim_stat, dim_thermo, dim_time]
    call chk(nf90_def_var(ncid_g, 'thermodynamic_state_stats', NF90_DOUBLE, dimids3, &
                          vid_thermo_state_stats), 'def_var thermodynamic_state_stats')
    call chk(nf90_def_var(ncid_g, 'thermodynamic_tendency_stats', NF90_DOUBLE, dimids3, &
                          vid_thermo_tendency_stats), 'def_var thermodynamic_tendency_stats')

    dimids3 = [dim_stat, dim_q, dim_time]
    call chk(nf90_def_var(ncid_g, 'q_state_stats', NF90_DOUBLE, dimids3, &
                          vid_q_state_stats), 'def_var q_state_stats')
    call chk(nf90_def_var(ncid_g, 'q_tendency_stats', NF90_DOUBLE, dimids3, &
                          vid_q_tendency_stats), 'def_var q_tendency_stats')

    dimids3 = [dim_stat, dim_aero, dim_time]
    call chk(nf90_def_var(ncid_g, 'aerosol_state_stats', NF90_DOUBLE, dimids3, &
                          vid_aerosol_state_stats), 'def_var aerosol_state_stats')
    dimids3 = [dim_stat, dim_atend, dim_time]
    call chk(nf90_def_var(ncid_g, 'aerosol_tendency_stats', NF90_DOUBLE, dimids3, &
                          vid_aerosol_tendency_stats), 'def_var aerosol_tendency_stats')

    ! Profiles of the first column of each case (the reference member).
    ! type_columns_differing counts, at each output, the values where the
    ! columns of a case differ (all of them in an ensemble).
    call chk(nf90_def_dim(ncid_g, 'column_type', ntype_g, dim_type), 'def_dim column_type')
    call chk(nf90_def_dim(ncid_g, 'column_index', 2, dim_index), 'def_dim column_index')
    dim_type_g  = dim_type
    dim_index_g = dim_index

    dimids2 = [dim_index, dim_type]
    call chk(nf90_def_var(ncid_g, 'type_column', NF90_INT, dimids2, vid_type_column), &
             'def_var type_column')
    dimids2 = [dim_type, dim_time]
    call chk(nf90_def_var(ncid_g, 'type_columns_differing', NF90_INT, dimids2, &
                          vid_type_differing), 'def_var type_columns_differing')

    dimids4 = [dim_nz, dim_thermo, dim_type, dim_time]
    call chk(nf90_def_var(ncid_g, 'thermodynamic_state_types', NF90_DOUBLE, dimids4, &
                          vid_thermo_state_types), 'def_var thermodynamic_state_types')
    call chk(nf90_def_var(ncid_g, 'thermodynamic_tendency_types', NF90_DOUBLE, dimids4, &
                          vid_thermo_tendency_types), 'def_var thermodynamic_tendency_types')
    dimids4 = [dim_nz, dim_q, dim_type, dim_time]
    call chk(nf90_def_var(ncid_g, 'q_state_types', NF90_DOUBLE, dimids4, &
                          vid_q_state_types), 'def_var q_state_types')
    call chk(nf90_def_var(ncid_g, 'q_tendency_types', NF90_DOUBLE, dimids4, &
                          vid_q_tendency_types), 'def_var q_tendency_types')
    dimids4 = [dim_nz, dim_aero, dim_type, dim_time]
    call chk(nf90_def_var(ncid_g, 'aerosol_state_types', NF90_DOUBLE, dimids4, &
                          vid_aerosol_state_types), 'def_var aerosol_state_types')
    dimids4 = [dim_nz, dim_atend, dim_type, dim_time]
    call chk(nf90_def_var(ncid_g, 'aerosol_tendency_types', NF90_DOUBLE, dimids4, &
                          vid_aerosol_tendency_types), 'def_var aerosol_tendency_types')
    dimids4 = [dim_nz, dim_cf, dim_type, dim_time]
    call chk(nf90_def_var(ncid_g, 'cloud_fraction_types', NF90_DOUBLE, dimids4, &
                          vid_cloud_fraction_types), 'def_var cloud_fraction_types')

    call chk(nf90_put_att(ncid_g, vid_type_column, 'long_name', &
             'global (i,j) of the column written for each column type; 0 if rank 0 has none'), &
             'att type_column name')
    call chk(nf90_put_att(ncid_g, vid_type_column, 'type_order', type_names), &
             'att type_column order')
    call chk(nf90_put_att(ncid_g, vid_type_differing, 'long_name', &
             'number of (level, field) values, over the whole domain, where the columns ' // &
             'of this type are not all identical; 0 means the type profile holds every ' // &
             'column of the type; -1 if the domain has no column of this type'), &
             'att type_columns_differing name')

    ! Ensemble in one run: the relative nudges (the members themselves are
    ! written by io_add_members)
    if (present(ens_rel)) then
      call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'ensemble_theta_rel', ens_rel(1)), &
               'global ensemble theta')
      call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'ensemble_qv_rel', ens_rel(2)), &
               'global ensemble qv')
      if (present(ens_seed)) &
        call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'ensemble_seed', ens_seed), &
                 'global ensemble seed')
    end if

    call chk(nf90_put_att(ncid_g, vid_z, 'long_name', 'cell-centre height'), 'att z name')
    call chk(nf90_put_att(ncid_g, vid_z, 'units', 'm'), 'att z units')
    call chk(nf90_put_att(ncid_g, vid_time, 'long_name', 'elapsed simulation time'), 'att time name')
    call chk(nf90_put_att(ncid_g, vid_time, 'units', 's'), 'att time units')

    call chk(nf90_put_att(ncid_g, vid_cwp, 'long_name', 'domain-mean cloud water path'), 'att cwp name')
    call chk(nf90_put_att(ncid_g, vid_cwp, 'units', 'g m-2'), 'att cwp units')
    call chk(nf90_put_att(ncid_g, vid_rwp, 'long_name', 'domain-mean rain water path'), 'att rwp name')
    call chk(nf90_put_att(ncid_g, vid_rwp, 'units', 'g m-2'), 'att rwp units')
    call chk(nf90_put_att(ncid_g, vid_qc, 'long_name', &
             'cloud liquid mixing ratio in representative global column (1,1)'), 'att qc name')
    call chk(nf90_put_att(ncid_g, vid_qc, 'units', 'kg kg-1'), 'att qc units')
    call chk(nf90_put_att(ncid_g, vid_qr, 'long_name', &
             'rain mixing ratio in representative global column (1,1)'), 'att qr name')
    call chk(nf90_put_att(ncid_g, vid_qr, 'units', 'kg kg-1'), 'att qr units')

    call chk(nf90_put_att(ncid_g, vid_water_path, 'field_order', &
             'cloud,rain,ice,snow,graupel'), 'att water path order')
    call chk(nf90_put_att(ncid_g, vid_water_path, 'units', 'g m-2'), 'att water path units')
    call chk(nf90_put_att(ncid_g, vid_thermo_state, 'field_order', 'qv,theta'), &
             'att thermo state order')
    call chk(nf90_put_att(ncid_g, vid_thermo_tendency, 'field_order', 'dqv,dtheta'), &
             'att thermo tendency order')
    call chk(nf90_put_att(ncid_g, vid_q_state, 'field_order', &
             'q1,q2,q3,q4,q5,q6,q7,q8,q9,q10,q11,q12,q13'), 'att q state order')
    call chk(nf90_put_att(ncid_g, vid_q_tendency, 'field_order', &
             'dq1,dq2,dq3,dq4,dq5,dq6,dq7,dq8,dq9,dq10,dq11,dq12,dq13'), &
             'att q tendency order')
    call chk(nf90_put_att(ncid_g, vid_q_state, 'mass_field_mapping', &
             'q1=cloud,q2=rain,q6=ice,q7=snow,q8=graupel'), 'att q mass mapping')
    call chk(nf90_put_att(ncid_g, vid_q_state, 'number_field_mapping', &
             'q3=cloud,q4=rain,q9=ice,q10=snow,q11=graupel'), 'att q number mapping')
    call chk(nf90_put_att(ncid_g, vid_aerosol_state, 'field_order', &
             'a1,a2,a3,a4,a5,a6,a7,a8,a9,a10,a11,a12,a13,a14,a15,a16,a17,a18,a19,a20'), &
             'att aerosol state order')
    call chk(nf90_put_att(ncid_g, vid_aerosol_tendency, 'field_order', &
             'da1,da2,da3,da4,da5,da6,da7,da8,da9,da10,da11,da12,da13,da14,da15,da16,da17'), &
             'att aerosol tendency order')
    call chk(nf90_put_att(ncid_g, vid_cloud_fraction, 'field_order', &
             'liquid,rain,ice,snow,graupel'), 'att cloud fraction order')
    call chk(nf90_put_att(ncid_g, vid_thermo_state_stats, 'statistic_order', &
             'minimum,maximum,sum,sum_of_squares'), 'att statistic order')
    call chk(nf90_put_att(ncid_g, vid_q_state_stats, 'statistic_order', &
             'minimum,maximum,sum,sum_of_squares'), 'att q statistic order')
    call chk(nf90_put_att(ncid_g, vid_aerosol_state_stats, 'statistic_order', &
             'minimum,maximum,sum,sum_of_squares'), 'att aerosol statistic order')

    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'source', &
             'CASIM standalone validation driver'), 'global source')
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'validation_format_version', 1), &
             'global validation format')
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'nx', nx), 'global nx')
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'ny', ny), 'global ny')
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'nz', nz), 'global nz')
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'nsteps', nsteps), 'global nsteps')
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'output_frequency_steps', output_freq), &
             'global output frequency')
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'mphys_option', mphys_option), 'global mphys option')
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'aerosol_option', aerosol_option), &
             'global aerosol option')
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'iopt_act', iopt_act), 'global activation option')
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'process_level', process_level), &
             'global process level')
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'mpi_ranks', mpi_ranks), 'global MPI ranks')
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'timestep_s', dt), 'global timestep')
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'aerosol_index_order', &
             'i_am1,i_an1,i_am2,i_an2,i_am3,i_an3,i_am4,i_am5,i_am6,i_an6,' // &
             'i_am7,i_am8,i_am9,i_am10,i_an10,i_an11,i_an12,i_ak1,i_ak2,i_ak3'), &
             'global aerosol index order')
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'aerosol_indices', aerosol_indices), &
             'global aerosol indices')
    ! Always 'OpenMP CPU' in this driver, as in the archived runs
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'build_mode', 'OpenMP CPU'), 'global build mode')

    call chk(nf90_enddef(ncid_g), 'enddef')
    call chk(nf90_put_var(ncid_g, vid_z, z_c), 'put z')
    call chk(nf90_put_var(ncid_g, vid_type_column, type_columns), 'put type_column')

    write(*,'(A,A)') '  NetCDF output -> ', trim(filename)
  end subroutine io_create

  subroutine io_write_step(time, water_path, thermo_state, thermo_tendency, &
                           q_state, q_tendency, aerosol_state, aerosol_tendency, &
                           cloud_fraction, thermo_state_stats, thermo_tendency_stats, &
                           q_state_stats, q_tendency_stats, aerosol_state_stats, &
                           aerosol_tendency_stats)
    real(wp), intent(in) :: time
    real(wp), intent(in) :: water_path(npath_g)
    real(wp), intent(in) :: thermo_state(nz_g,nthermo_g)
    real(wp), intent(in) :: thermo_tendency(nz_g,nthermo_g)
    real(wp), intent(in) :: q_state(nz_g,nq_g), q_tendency(nz_g,nq_g)
    real(wp), intent(in) :: aerosol_state(nz_g,naero_g)
    real(wp), intent(in) :: aerosol_tendency(nz_g,natend_g)
    real(wp), intent(in) :: cloud_fraction(nz_g,ncf_g)
    real(wp), intent(in) :: thermo_state_stats(nstat_g,nthermo_g)
    real(wp), intent(in) :: thermo_tendency_stats(nstat_g,nthermo_g)
    real(wp), intent(in) :: q_state_stats(nstat_g,nq_g)
    real(wp), intent(in) :: q_tendency_stats(nstat_g,nq_g)
    real(wp), intent(in) :: aerosol_state_stats(nstat_g,naero_g)
    real(wp), intent(in) :: aerosol_tendency_stats(nstat_g,natend_g)

    integer :: rec

    nrec_g = nrec_g + 1
    rec = nrec_g

    call chk(nf90_put_var(ncid_g, vid_time, time, start=[rec]), 'put time')
    call chk(nf90_put_var(ncid_g, vid_cwp, water_path(1), start=[rec]), 'put cwp')
    call chk(nf90_put_var(ncid_g, vid_rwp, water_path(2), start=[rec]), 'put rwp')
    call chk(nf90_put_var(ncid_g, vid_qc, q_state(:,1), start=[1,rec], count=[nz_g,1]), 'put qc')
    call chk(nf90_put_var(ncid_g, vid_qr, q_state(:,2), start=[1,rec], count=[nz_g,1]), 'put qr')
    call chk(nf90_put_var(ncid_g, vid_water_path, water_path, &
                          start=[1,rec], count=[npath_g,1]), 'put water paths')

    call chk(nf90_put_var(ncid_g, vid_thermo_state, thermo_state, &
                          start=[1,1,rec], count=[nz_g,nthermo_g,1]), 'put thermo state')
    call chk(nf90_put_var(ncid_g, vid_thermo_tendency, thermo_tendency, &
                          start=[1,1,rec], count=[nz_g,nthermo_g,1]), 'put thermo tendency')
    call chk(nf90_put_var(ncid_g, vid_q_state, q_state, &
                          start=[1,1,rec], count=[nz_g,nq_g,1]), 'put q state')
    call chk(nf90_put_var(ncid_g, vid_q_tendency, q_tendency, &
                          start=[1,1,rec], count=[nz_g,nq_g,1]), 'put q tendency')
    call chk(nf90_put_var(ncid_g, vid_aerosol_state, aerosol_state, &
                          start=[1,1,rec], count=[nz_g,naero_g,1]), 'put aerosol state')
    call chk(nf90_put_var(ncid_g, vid_aerosol_tendency, aerosol_tendency, &
                          start=[1,1,rec], count=[nz_g,natend_g,1]), 'put aerosol tendency')
    call chk(nf90_put_var(ncid_g, vid_cloud_fraction, cloud_fraction, &
                          start=[1,1,rec], count=[nz_g,ncf_g,1]), 'put cloud fraction')

    call chk(nf90_put_var(ncid_g, vid_thermo_state_stats, thermo_state_stats, &
                          start=[1,1,rec], count=[nstat_g,nthermo_g,1]), 'put thermo state stats')
    call chk(nf90_put_var(ncid_g, vid_thermo_tendency_stats, thermo_tendency_stats, &
                          start=[1,1,rec], count=[nstat_g,nthermo_g,1]), 'put thermo tendency stats')
    call chk(nf90_put_var(ncid_g, vid_q_state_stats, q_state_stats, &
                          start=[1,1,rec], count=[nstat_g,nq_g,1]), 'put q state stats')
    call chk(nf90_put_var(ncid_g, vid_q_tendency_stats, q_tendency_stats, &
                          start=[1,1,rec], count=[nstat_g,nq_g,1]), 'put q tendency stats')
    call chk(nf90_put_var(ncid_g, vid_aerosol_state_stats, aerosol_state_stats, &
                          start=[1,1,rec], count=[nstat_g,naero_g,1]), 'put aerosol state stats')
    call chk(nf90_put_var(ncid_g, vid_aerosol_tendency_stats, aerosol_tendency_stats, &
                          start=[1,1,rec], count=[nstat_g,natend_g,1]), 'put aerosol tendency stats')
  end subroutine io_write_step

  ! Profiles of the first column of each case into the record just written by
  ! io_write_step.  prof_types(nz, nprof_g, ntypes) is packed as set by ip_*.
  subroutine io_write_types(prof_types, ndiffer)
    real(wp), intent(in) :: prof_types(:,:,:)
    integer,  intent(in) :: ndiffer(:)

    integer :: rec, nt

    rec = nrec_g
    nt  = ntype_g

    call chk(nf90_put_var(ncid_g, vid_type_differing, ndiffer, &
                          start=[1,rec], count=[nt,1]), 'put type_columns_differing')
    call chk(nf90_put_var(ncid_g, vid_thermo_state_types, &
                          prof_types(:,ip_ts+1:ip_ts+nthermo_g,:), &
                          start=[1,1,1,rec], count=[nz_g,nthermo_g,nt,1]), 'put thermo state types')
    call chk(nf90_put_var(ncid_g, vid_thermo_tendency_types, &
                          prof_types(:,ip_tt+1:ip_tt+nthermo_g,:), &
                          start=[1,1,1,rec], count=[nz_g,nthermo_g,nt,1]), 'put thermo tendency types')
    call chk(nf90_put_var(ncid_g, vid_q_state_types, &
                          prof_types(:,ip_qs+1:ip_qs+nq_g,:), &
                          start=[1,1,1,rec], count=[nz_g,nq_g,nt,1]), 'put q state types')
    call chk(nf90_put_var(ncid_g, vid_q_tendency_types, &
                          prof_types(:,ip_qt+1:ip_qt+nq_g,:), &
                          start=[1,1,1,rec], count=[nz_g,nq_g,nt,1]), 'put q tendency types')
    call chk(nf90_put_var(ncid_g, vid_aerosol_state_types, &
                          prof_types(:,ip_as+1:ip_as+naero_g,:), &
                          start=[1,1,1,rec], count=[nz_g,naero_g,nt,1]), 'put aerosol state types')
    call chk(nf90_put_var(ncid_g, vid_aerosol_tendency_types, &
                          prof_types(:,ip_at+1:ip_at+natend_g,:), &
                          start=[1,1,1,rec], count=[nz_g,natend_g,nt,1]), 'put aerosol tendency types')
    call chk(nf90_put_var(ncid_g, vid_cloud_fraction_types, &
                          prof_types(:,ip_cf+1:ip_cf+ncf_g,:), &
                          start=[1,1,1,rec], count=[nz_g,ncf_g,nt,1]), 'put cloud fraction types')
  end subroutine io_write_types

  ! Members, after io_create.  member_count
  ! (ntypes): members of each case; member_columns(2, nmem, ntypes): global
  ! (i, j) of each member.  Full profiles of every member are written at the
  ! prof_times (s), nprof_fields packed fields each (the first nprof_fields of
  ! the order set by ip_*); none if prof_times is empty.  With nproc and
  ! proc_names (comma separated): CASIM's process rates, as column totals
  ! since the start at every output time and as profiles at the prof_times.
  subroutine io_add_members(member_count, member_columns, nprof_fields, prof_times, &
                            nproc, proc_names, sed_substeps)
    integer,  intent(in) :: member_count(:), member_columns(:,:,:), nprof_fields
    real(wp), intent(in) :: prof_times(:)
    integer,          intent(in), optional :: nproc
    character(len=*), intent(in), optional :: proc_names
    integer,          intent(in), optional :: sed_substeps

    integer :: dim_mem, dim_pt, dim_pf, dim_proc
    integer :: dimids1(1), dimids3(3), dimids4(4), dimids5(5)

    nmem_g    = size(member_columns, 2)
    nprof_t_g = size(prof_times)
    nprof_f_g = nprof_fields
    allocate(mcount_g(ntype_g))
    mcount_g = member_count

    call chk(nf90_redef(ncid_g), 'redef for members')
    call chk(nf90_def_dim(ncid_g, 'member', nmem_g, dim_mem), 'def_dim member')

    dimids1 = [dim_type_g]
    call chk(nf90_def_var(ncid_g, 'member_count', NF90_INT, dimids1, vid_mem_count), &
             'def_var member_count')
    dimids3 = [dim_index_g, dim_mem, dim_type_g]
    call chk(nf90_def_var(ncid_g, 'member_column', NF90_INT, dimids3, vid_mem_column), &
             'def_var member_column')

    dimids4 = [dim_path_g, dim_mem, dim_type_g, dim_time_g]
    call chk(nf90_def_var(ncid_g, 'member_water_path', NF90_DOUBLE, dimids4, vid_mem_wp), &
             'def_var member_water_path')
    call chk(nf90_def_var(ncid_g, 'member_number_path', NF90_DOUBLE, dimids4, vid_mem_np), &
             'def_var member_number_path')
    dimids3 = [dim_mem, dim_type_g, dim_time_g]
    call chk(nf90_def_var(ncid_g, 'member_vapour_path', NF90_DOUBLE, dimids3, vid_mem_vp), &
             'def_var member_vapour_path')
    call chk(nf90_def_var(ncid_g, 'member_theta_change_path', NF90_DOUBLE, dimids3, &
                          vid_mem_thp), 'def_var member_theta_change_path')
    call chk(nf90_def_var(ncid_g, 'member_surface_precip_rate', NF90_DOUBLE, dimids3, &
                          vid_mem_pr), 'def_var member_surface_precip_rate')
    call chk(nf90_def_var(ncid_g, 'member_surface_precip', NF90_DOUBLE, dimids3, &
                          vid_mem_pt), 'def_var member_surface_precip')

    call chk(nf90_put_att(ncid_g, vid_mem_count, 'long_name', &
             'members (columns) of each case; member 1 is the reference column, ' // &
             'which has no nudge'), 'att member_count')
    call chk(nf90_put_att(ncid_g, vid_mem_column, 'long_name', &
             'global (i,j) of each member; 0 past member_count'), 'att member_column')
    call chk(nf90_put_att(ncid_g, vid_mem_wp, 'long_name', &
             'column mass path of each hydrometeor, sum of rho*dz*q'), 'att member_water_path')
    call chk(nf90_put_att(ncid_g, vid_mem_wp, 'field_order', &
             'cloud,rain,ice,snow,graupel'), 'att member_water_path order')
    call chk(nf90_put_att(ncid_g, vid_mem_wp, 'units', 'g m-2'), 'att member_water_path units')
    call chk(nf90_put_att(ncid_g, vid_mem_np, 'long_name', &
             'column number path of each hydrometeor, sum of rho*dz*N'), 'att member_number_path')
    call chk(nf90_put_att(ncid_g, vid_mem_np, 'field_order', &
             'cloud,rain,ice,snow,graupel'), 'att member_number_path order')
    call chk(nf90_put_att(ncid_g, vid_mem_np, 'units', 'm-2'), 'att member_number_path units')
    call chk(nf90_put_att(ncid_g, vid_mem_vp, 'long_name', &
             'column water vapour path, sum of rho*dz*qv'), 'att member_vapour_path')
    call chk(nf90_put_att(ncid_g, vid_mem_vp, 'units', 'kg m-2'), 'att member_vapour_path units')
    call chk(nf90_put_att(ncid_g, vid_mem_thp, 'long_name', &
             'column change in theta since the start, sum of rho*dz*(theta - starting ' // &
             'theta of the case)'), 'att member_theta_change_path')
    call chk(nf90_put_att(ncid_g, vid_mem_thp, 'units', 'K kg m-2'), &
             'att member_theta_change_path units')
    call chk(nf90_put_att(ncid_g, vid_mem_pr, 'long_name', &
             'surface precipitation rate in the last step, all hydrometeors, from ' // &
             'the column water budget of the CASIM tendencies'), 'att member_surface_precip_rate')
    call chk(nf90_put_att(ncid_g, vid_mem_pr, 'units', 'mm h-1'), &
             'att member_surface_precip_rate units')
    call chk(nf90_put_att(ncid_g, vid_mem_pt, 'long_name', &
             'surface precipitation since the start, all hydrometeors'), &
             'att member_surface_precip')
    call chk(nf90_put_att(ncid_g, vid_mem_pt, 'units', 'mm'), 'att member_surface_precip units')

    if (nprof_t_g > 0) then
      call chk(nf90_def_dim(ncid_g, 'profile_time', nprof_t_g, dim_pt), 'def_dim profile_time')
      call chk(nf90_def_dim(ncid_g, 'member_profile_field', nprof_f_g, dim_pf), &
               'def_dim member_profile_field')
      dimids1 = [dim_pt]
      call chk(nf90_def_var(ncid_g, 'member_profile_time', NF90_DOUBLE, dimids1, &
                            vid_mem_prof_time), 'def_var member_profile_time')
      ! Lossless compression: many values are zero (above cloud, ice below the
      ! freezing level), and the precision must be kept in full
      dimids5 = [dim_nz_g, dim_pf, dim_mem, dim_type_g, dim_pt]
      call chk(nf90_def_var(ncid_g, 'member_profile', NF90_DOUBLE, dimids5, vid_mem_prof, &
                            chunksizes=[nz_g, nprof_f_g, nmem_g, 1, 1], &
                            shuffle=.true., deflate_level=1), 'def_var member_profile')
      call chk(nf90_put_att(ncid_g, vid_mem_prof_time, 'units', 's'), &
               'att member_profile_time units')
      call chk(nf90_put_att(ncid_g, vid_mem_prof, 'long_name', &
               'profiles of every member: state and CASIM tendency (per s)'), &
               'att member_profile')
      call chk(nf90_put_att(ncid_g, vid_mem_prof, 'field_order', &
               trim(profile_field_names(nprof_f_g))), 'att member_profile order')
    end if

    ! CASIM's process rates (its own diagnostics, single precision)
    nproc_g = 0
    if (present(nproc) .and. present(proc_names)) nproc_g = nproc
    if (nproc_g > 0) then
      call chk(nf90_def_dim(ncid_g, 'process', nproc_g, dim_proc), 'def_dim process')
      dimids4 = [dim_proc, dim_mem, dim_type_g, dim_time_g]
      call chk(nf90_def_var(ncid_g, 'member_process_total', NF90_DOUBLE, dimids4, &
                            vid_mem_ptot, chunksizes=[nproc_g, nmem_g, ntype_g, 1], &
                            shuffle=.true., deflate_level=1), 'def_var member_process_total')
      call chk(nf90_put_att(ncid_g, vid_mem_ptot, 'long_name', &
               'column total of each CASIM process since the start, sum over steps of ' // &
               'dt*rho*dz*rate'), 'att member_process_total')
      call chk(nf90_put_att(ncid_g, vid_mem_ptot, 'units', &
               'kg m-2 for p* (mass), m-2 for n* (number)'), 'att member_process_total units')
      call chk(nf90_put_att(ncid_g, vid_mem_ptot, 'process_order', proc_names), &
               'att member_process_total order')
      if (nprof_t_g > 0) then
        dimids5 = [dim_nz_g, dim_proc, dim_mem, dim_type_g, dim_pt]
        call chk(nf90_def_var(ncid_g, 'member_process_profile', NF90_FLOAT, dimids5, &
                              vid_mem_pprof, chunksizes=[nz_g, nproc_g, nmem_g, 1, 1], &
                              shuffle=.true., deflate_level=1), 'def_var member_process_profile')
        call chk(nf90_put_att(ncid_g, vid_mem_pprof, 'long_name', &
                 'rate of each CASIM process in the last step, as CASIM stores it ' // &
                 '(single precision)'), 'att member_process_profile')
        call chk(nf90_put_att(ncid_g, vid_mem_pprof, 'units', &
                 'kg kg-1 s-1 for p* (mass), kg-1 s-1 for n* (number)'), &
                 'att member_process_profile units')
        call chk(nf90_put_att(ncid_g, vid_mem_pprof, 'process_order', proc_names), &
                 'att member_process_profile order')
      end if
      call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'process_note', &
               'Process rates are CASIM''s own diagnostics (generic_diagnostic_variables, ' // &
               'see its header for the names); CASIM stores them in single precision. ' // &
               'The sedimentation rates psed* and nsed* are means over CASIM''s ' // &
               'sedimentation substeps (process_sedimentation_substeps).'), &
               'global process note')
      if (present(sed_substeps)) &
        call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'process_sedimentation_substeps', &
                 sed_substeps), 'global sedimentation substeps')
    end if

    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'member_note', &
             'Each column of a case is one ensemble member. Members are numbered in ' // &
             'the order of their global column number; member 1 is the reference ' // &
             'column of its case, which has no nudge.'), 'global member note')
    call chk(nf90_enddef(ncid_g), 'enddef after members')

    call chk(nf90_put_var(ncid_g, vid_mem_count, member_count), 'put member_count')
    call chk(nf90_put_var(ncid_g, vid_mem_column, member_columns), 'put member_column')
    if (nprof_t_g > 0) &
      call chk(nf90_put_var(ncid_g, vid_mem_prof_time, prof_times), 'put member_profile_time')
  end subroutine io_add_members

  ! Names of the first n packed profile fields, comma separated
  function profile_field_names(n) result(names)
    integer, intent(in) :: n
    character(len=1024) :: names
    character(len=16)   :: field(nprof_g)
    integer :: l

    field(ip_ts+1) = 'qv'
    field(ip_ts+2) = 'theta'
    field(ip_tt+1) = 'dqv'
    field(ip_tt+2) = 'dtheta'
    do l = 1, nq_g
      write(field(ip_qs+l), '(A,I0)') 'q', l
      write(field(ip_qt+l), '(A,I0)') 'dq', l
    end do
    do l = 1, naero_g
      write(field(ip_as+l), '(A,I0)') 'a', l
    end do
    do l = 1, natend_g
      write(field(ip_at+l), '(A,I0)') 'da', l
    end do
    field(ip_cf+1:ip_cf+ncf_g) = ['cf_liquid ', 'cf_rain   ', 'cf_ice    ', 'cf_snow   ', &
                                  'cf_graupel']
    names = trim(field(1))
    do l = 2, n
      names = trim(names) // ',' // trim(field(l))
    end do
  end function profile_field_names

  ! Column summaries of every member into the record just written by
  ! io_write_step.  msum(nmsum_g, nmem, ntypes), layout im_*.  Members past
  ! member_count of a case are written as fill values.
  subroutine io_write_member_summaries(msum)
    real(wp), intent(in) :: msum(:,:,:)

    real(wp) :: s(nmsum_g, nmem_g, ntype_g)
    integer  :: rec, it

    if (nmem_g == 0) return
    rec = nrec_g
    s = msum
    do it = 1, ntype_g
      s(:, mcount_g(it)+1:, it) = NF90_FILL_DOUBLE
    end do

    call chk(nf90_put_var(ncid_g, vid_mem_wp, s(im_wp+1:im_wp+npath_g,:,:), &
             start=[1,1,1,rec], count=[npath_g,nmem_g,ntype_g,1]), 'put member_water_path')
    call chk(nf90_put_var(ncid_g, vid_mem_np, s(im_np+1:im_np+npath_g,:,:), &
             start=[1,1,1,rec], count=[npath_g,nmem_g,ntype_g,1]), 'put member_number_path')
    call chk(nf90_put_var(ncid_g, vid_mem_vp, s(im_vp,:,:), &
             start=[1,1,rec], count=[nmem_g,ntype_g,1]), 'put member_vapour_path')
    call chk(nf90_put_var(ncid_g, vid_mem_thp, s(im_thp,:,:), &
             start=[1,1,rec], count=[nmem_g,ntype_g,1]), 'put member_theta_change_path')
    call chk(nf90_put_var(ncid_g, vid_mem_pr, s(im_pr,:,:), &
             start=[1,1,rec], count=[nmem_g,ntype_g,1]), 'put member_surface_precip_rate')
    call chk(nf90_put_var(ncid_g, vid_mem_pt, s(im_pt,:,:), &
             start=[1,1,rec], count=[nmem_g,ntype_g,1]), 'put member_surface_precip')
  end subroutine io_write_member_summaries

  ! Full profiles of every member of case itype at profile time number ip.
  ! prof(nz, nprof_f_g, nmem); members past member_count are written as fill.
  subroutine io_write_member_profile(ip, time, itype, prof)
    integer,  intent(in) :: ip, itype
    real(wp), intent(in) :: time, prof(:,:,:)

    real(wp), allocatable :: p(:,:,:)

    if (nprof_t_g == 0) return
    p = prof
    p(:,:,mcount_g(itype)+1:) = NF90_FILL_DOUBLE
    call chk(nf90_put_var(ncid_g, vid_mem_prof_time, time, start=[ip]), &
             'put member_profile_time')
    call chk(nf90_put_var(ncid_g, vid_mem_prof, p, start=[1,1,1,itype,ip], &
             count=[nz_g,nprof_f_g,nmem_g,1,1]), 'put member_profile')
  end subroutine io_write_member_profile

  ! Column totals of every process for every member into the record just
  ! written by io_write_step.  ptot(nproc, nmem, ntypes); members past
  ! member_count are written as fill.
  subroutine io_write_member_process_totals(ptot)
    real(wp), intent(in) :: ptot(:,:,:)

    real(wp), allocatable :: p(:,:,:)
    integer :: it

    if (nproc_g == 0) return
    p = ptot
    do it = 1, ntype_g
      p(:, mcount_g(it)+1:, it) = NF90_FILL_DOUBLE
    end do
    call chk(nf90_put_var(ncid_g, vid_mem_ptot, p, start=[1,1,1,nrec_g], &
             count=[nproc_g,nmem_g,ntype_g,1]), 'put member_process_total')
  end subroutine io_write_member_process_totals

  ! Process-rate profiles of every member of case itype at profile time
  ! number ip, prof(nz, nproc, nmem), written in single precision (as CASIM
  ! stores them); members past member_count are written as fill.
  subroutine io_write_member_process_profile(ip, itype, prof)
    integer,  intent(in) :: ip, itype
    real(wp), intent(in) :: prof(:,:,:)

    real, allocatable :: p(:,:,:)

    if (nproc_g == 0 .or. nprof_t_g == 0) return
    p = real(prof)
    p(:,:,mcount_g(itype)+1:) = NF90_FILL_REAL
    call chk(nf90_put_var(ncid_g, vid_mem_pprof, p, start=[1,1,1,itype,ip], &
             count=[nz_g,nproc_g,nmem_g,1,1]), 'put member_process_profile')
  end subroutine io_write_member_process_profile

  ! A global attribute holding one real value (e.g. a CASIM setting)
  subroutine io_put_global_real(name, value)
    character(len=*), intent(in) :: name
    real(wp),         intent(in) :: value

    call chk(nf90_redef(ncid_g), 'redef for ' // name)
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, name, value), 'global ' // name)
    call chk(nf90_enddef(ncid_g), 'enddef after ' // name)
  end subroutine io_put_global_real

  subroutine io_write_timing(t_total_s, t_casim_s, nsteps)
    real(wp), intent(in) :: t_total_s, t_casim_s
    integer,  intent(in) :: nsteps

    call chk(nf90_redef(ncid_g), 'redef for timing')
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'wall_time_total_s', t_total_s), 'att total time')
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'wall_time_casim_s', t_casim_s), 'att CASIM time')
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'wall_time_perstep_s', t_casim_s/nsteps), &
             'att per-step time')
    call chk(nf90_put_att(ncid_g, NF90_GLOBAL, 'casim_fraction_pct', &
             100.0_wp*t_casim_s/t_total_s), 'att CASIM fraction')
    call chk(nf90_enddef(ncid_g), 'enddef after timing')
  end subroutine io_write_timing

  subroutine io_close()
    if (ncid_g >= 0) then
      call chk(nf90_close(ncid_g), 'close')
      ncid_g = -1
      write(*,'(A)') '  NetCDF output file closed.'
    end if
  end subroutine io_close

end module driver_io
