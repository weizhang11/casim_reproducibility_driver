! =============================================================================
! CASIM driver: case columns lifted by a prescribed updraft
!
! Each column type is a published single-column case (initial potential
! temperature and water vapour as functions of height), read from its own
! namelist file &case_nml.  All cases share one stretched vertical grid.
! The columns are lifted by a prescribed updraft, as in the 1-D cases of the
! Kinematic Driver (KiD; Shipway and Hill 2012, QJRMS 138, 2196-2211):
!
!   w(z,t) = w_max * S(z) * sin(pi t / w_t1)   for 0 < t < w_t1, else 0
!
! with S(z) = 1 up to w_ztop, falling to 0 as cos**2 over w_dz_taper above it.
! Every field the microphysics carries (theta, vapour, hydrometeors, aerosol)
! is moved upward by first-order upwind advection; the value flowing in at the
! bottom is the starting value of the lowest level.  Upwind advection with a
! Courant number of at most one is monotone and keeps every field positive.
!
! Above the last level given for a case the air is dry (no vapour) and theta
! increases at dthetadz_above.  The updraft is set to stop below that height,
! so nothing happens there.
! =============================================================================
module driver_cases

  use variable_precision, only: wp

  implicit none
  private
  public :: max_cases, case_t, read_case, count_grid_levels, build_grid, &
            case_profiles, hydrostatic, updraft_shape, updraft_time_factor, &
            upwind_column

  integer, parameter :: max_cases = 8
  integer, parameter :: max_in    = 400

  ! Physical constants (SI units)
  real(wp), parameter :: grav = 9.80665_wp
  real(wp), parameter :: Rd   = 287.058_wp
  real(wp), parameter :: cp   = 1005.0_wp
  real(wp), parameter :: p00  = 100000.0_wp
  real(wp), parameter :: pi   = 3.14159265358979323846_wp

  type :: case_t
    character(len=32)  :: name   = ''
    character(len=256) :: source = ''
    real(wp) :: p_sfc = 100000.0_wp            ! surface pressure (Pa)
    integer  :: n_in = 0                       ! levels given
    real(wp) :: z_in(max_in)     = 0.0_wp      ! height (m), increasing, first <= lowest level
    real(wp) :: theta_in(max_in) = 0.0_wp      ! potential temperature (K)
    real(wp) :: qv_in(max_in)    = 0.0_wp      ! water vapour mixing ratio (kg/kg)
    real(wp) :: dthetadz_above = 4.0e-3_wp     ! theta gradient above the last level (K/m)
    real(wp) :: w_max      = 0.0_wp            ! peak updraft (m/s)
    real(wp) :: w_t1       = 600.0_wp          ! length of the updraft pulse (s)
    real(wp) :: w_ztop     = 0.0_wp            ! top of the full updraft (m)
    real(wp) :: w_dz_taper = 500.0_wp          ! depth over which it falls to zero (m)
    ! Aerosol number concentrations (/m3); negative: the driver's default
    real(wp) :: aitken_N = -1.0_wp, accum_N = -1.0_wp
    real(wp) :: coarse_N = -1.0_wp, dust_N  = -1.0_wp
  end type case_t

contains

  ! Read one case from the namelist &case_nml in file `filename`.
  ! ierr /= 0 and msg say what is wrong.
  subroutine read_case(filename, c, ierr, msg)
    character(len=*),   intent(in)  :: filename
    type(case_t),       intent(out) :: c
    integer,            intent(out) :: ierr
    character(len=*),   intent(out) :: msg

    real(wp), parameter :: unset = -1.0e30_wp
    character(len=32)  :: name
    character(len=256) :: source
    real(wp) :: p_sfc, z_in(max_in), theta_in(max_in), qv_in(max_in)
    real(wp) :: dthetadz_above, w_max, w_t1, w_ztop, w_dz_taper
    real(wp) :: aitken_N, accum_N, coarse_N, dust_N
    integer  :: unit, ios, n, k
    character(len=200) :: iomsg_text

    namelist /case_nml/ name, source, p_sfc, z_in, theta_in, qv_in,       &
                        dthetadz_above, w_max, w_t1, w_ztop, w_dz_taper,  &
                        aitken_N, accum_N, coarse_N, dust_N

    name = c%name;  source = c%source;  p_sfc = c%p_sfc
    z_in = unset;  theta_in = unset;  qv_in = unset
    dthetadz_above = c%dthetadz_above
    w_max = c%w_max;  w_t1 = c%w_t1;  w_ztop = c%w_ztop;  w_dz_taper = c%w_dz_taper
    aitken_N = c%aitken_N;  accum_N = c%accum_N
    coarse_N = c%coarse_N;  dust_N  = c%dust_N
    ierr = 0;  msg = ''

    open(newunit=unit, file=trim(filename), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      ierr = 1;  msg = 'cannot open ' // trim(filename);  return
    end if
    read(unit, nml=case_nml, iostat=ios, iomsg=iomsg_text)
    close(unit)
    if (ios /= 0) then
      ierr = 2;  msg = 'cannot read &case_nml in ' // trim(filename) // ': ' // &
                       trim(iomsg_text);  return
    end if

    n = count(z_in > unset)
    if (n < 2) then
      ierr = 3;  msg = 'fewer than two levels in ' // trim(filename);  return
    end if
    if (any(z_in(n+1:) > unset) .or. any(theta_in(1:n) <= unset) .or.        &
        any(qv_in(1:n) <= unset) .or. any(theta_in(n+1:) > unset) .or.        &
        any(qv_in(n+1:) > unset)) then
      ierr = 4;  msg = 'z_in, theta_in and qv_in must have the same length in ' &
                       // trim(filename);  return
    end if
    do k = 2, n
      if (z_in(k) <= z_in(k-1)) then
        ierr = 5;  msg = 'z_in must increase in ' // trim(filename);  return
      end if
    end do
    if (any(theta_in(1:n) <= 0.0_wp) .or. any(qv_in(1:n) < 0.0_wp)) then
      ierr = 6;  msg = 'theta_in must be positive and qv_in not negative in ' &
                       // trim(filename);  return
    end if
    if (w_max < 0.0_wp .or. w_t1 <= 0.0_wp .or. w_dz_taper < 0.0_wp) then
      ierr = 7;  msg = 'w_max and w_dz_taper must not be negative, w_t1 must be ' // &
                       'positive in ' &
                       // trim(filename);  return
    end if

    c%name = name;  c%source = source;  c%p_sfc = p_sfc;  c%n_in = n
    c%z_in = 0.0_wp;  c%theta_in = 0.0_wp;  c%qv_in = 0.0_wp
    c%z_in(1:n) = z_in(1:n);  c%theta_in(1:n) = theta_in(1:n);  c%qv_in(1:n) = qv_in(1:n)
    c%dthetadz_above = dthetadz_above
    c%w_max = w_max;  c%w_t1 = w_t1;  c%w_ztop = w_ztop;  c%w_dz_taper = w_dz_taper
    c%aitken_N = aitken_N;  c%accum_N = accum_N
    c%coarse_N = coarse_N;  c%dust_N  = dust_N
  end subroutine read_case

  ! Layer thickness at height z_bottom: dz_low up to z_low, then growing
  ! linearly with height to dz_top at z_top.
  real(wp) function layer_thickness(z_bottom, z_top, dz_low, z_low, dz_top)
    real(wp), intent(in) :: z_bottom, z_top, dz_low, z_low, dz_top

    if (z_bottom < z_low .or. z_top <= z_low) then
      layer_thickness = dz_low
    else
      layer_thickness = dz_low + (dz_top - dz_low) * &
                        min(1.0_wp, (z_bottom - z_low) / (z_top - z_low))
    end if
  end function layer_thickness

  integer function count_grid_levels(z_top, dz_low, z_low, dz_top)
    real(wp), intent(in) :: z_top, dz_low, z_low, dz_top
    real(wp) :: z

    count_grid_levels = 0
    z = 0.0_wp
    do while (z < z_top - 1.0e-6_wp)
      z = z + layer_thickness(z, z_top, dz_low, z_low, dz_top)
      count_grid_levels = count_grid_levels + 1
    end do
  end function count_grid_levels

  ! Cell-centre heights z_c and layer thicknesses dz of the stretched grid
  subroutine build_grid(nz, z_top, dz_low, z_low, dz_top, z_c, dz)
    integer,  intent(in)  :: nz
    real(wp), intent(in)  :: z_top, dz_low, z_low, dz_top
    real(wp), intent(out) :: z_c(nz), dz(nz)
    real(wp) :: z
    integer  :: k

    z = 0.0_wp
    do k = 1, nz
      dz(k)  = layer_thickness(z, z_top, dz_low, z_low, dz_top)
      z_c(k) = z + 0.5_wp * dz(k)
      z = z + dz(k)
    end do
  end subroutine build_grid

  ! Theta and vapour of case c at the heights z_c: linear between the levels
  ! given, and dry with theta growing at dthetadz_above above the last one.
  subroutine case_profiles(c, nz, z_c, theta, qv)
    type(case_t), intent(in)  :: c
    integer,      intent(in)  :: nz
    real(wp),     intent(in)  :: z_c(nz)
    real(wp),     intent(out) :: theta(nz), qv(nz)
    integer  :: k, m, n
    real(wp) :: f

    n = c%n_in
    do k = 1, nz
      if (z_c(k) <= c%z_in(1)) then
        theta(k) = c%theta_in(1)
        qv(k)    = c%qv_in(1)
      else if (z_c(k) >= c%z_in(n)) then
        theta(k) = c%theta_in(n) + c%dthetadz_above * (z_c(k) - c%z_in(n))
        qv(k)    = merge(c%qv_in(n), 0.0_wp, z_c(k) == c%z_in(n))
      else
        m = 1
        do while (c%z_in(m+1) < z_c(k))
          m = m + 1
        end do
        f = (z_c(k) - c%z_in(m)) / (c%z_in(m+1) - c%z_in(m))
        theta(k) = c%theta_in(m) + f * (c%theta_in(m+1) - c%theta_in(m))
        qv(k)    = c%qv_in(m)    + f * (c%qv_in(m+1)    - c%qv_in(m))
      end if
    end do
  end subroutine case_profiles

  ! Hydrostatic pressure, density and Exner function for the theta and
  ! vapour profiles, from the surface pressure, using virtual temperature.
  subroutine hydrostatic(nz, z_c, theta, qv, p_sfc, p, rho, exner)
    integer,  intent(in)  :: nz
    real(wp), intent(in)  :: z_c(nz), theta(nz), qv(nz), p_sfc
    real(wp), intent(out) :: p(nz), rho(nz), exner(nz)
    real(wp) :: Tv(nz), Tv_below, z_below, p_below
    integer  :: k, iter

    z_below = 0.0_wp
    p_below = p_sfc
    Tv_below = theta(1) * (p_sfc / p00)**(Rd / cp) * (1.0_wp + 0.61_wp * qv(1))
    do k = 1, nz
      Tv(k) = Tv_below
      do iter = 1, 4
        p(k)  = p_below * exp(-grav * (z_c(k) - z_below) / (Rd * 0.5_wp * (Tv_below + Tv(k))))
        Tv(k) = theta(k) * (p(k) / p00)**(Rd / cp) * (1.0_wp + 0.61_wp * qv(k))
      end do
      exner(k) = (p(k) / p00)**(Rd / cp)
      rho(k)   = p(k) / (Rd * Tv(k))
      z_below = z_c(k);  p_below = p(k);  Tv_below = Tv(k)
    end do
  end subroutine hydrostatic

  ! Height dependence S(z) of the updraft of case c, from 0 to 1
  real(wp) function updraft_shape(c, z)
    type(case_t), intent(in) :: c
    real(wp),     intent(in) :: z

    if (z <= c%w_ztop) then
      updraft_shape = 1.0_wp
    else if (z < c%w_ztop + c%w_dz_taper) then
      updraft_shape = cos(0.5_wp * pi * (z - c%w_ztop) / c%w_dz_taper)**2
    else
      updraft_shape = 0.0_wp
    end if
  end function updraft_shape

  ! Time dependence of the updraft of case c: one half sine pulse
  real(wp) function updraft_time_factor(c, t)
    type(case_t), intent(in) :: c
    real(wp),     intent(in) :: t

    if (t > 0.0_wp .and. t < c%w_t1) then
      updraft_time_factor = sin(pi * t / c%w_t1)
    else
      updraft_time_factor = 0.0_wp
    end if
  end function updraft_time_factor

  ! Move field q of one column upward by n_sub upwind steps of length dt_sub
  ! with the updraft w (>= 0).  dzc(k) is the distance between the centres of
  ! levels k-1 and k (for k = 1, the lowest layer thickness); q_in flows in at
  ! the bottom.  Going down the column lets the update use the old q(k-1).
  subroutine upwind_column(nz, n_sub, dt_sub, w, dzc, q, q_in)
    integer,  intent(in)    :: nz, n_sub
    real(wp), intent(in)    :: dt_sub, w(nz), dzc(nz), q_in
    real(wp), intent(inout) :: q(nz)
    integer :: k, isub

    do isub = 1, n_sub
      do k = nz, 2, -1
        q(k) = q(k) - (w(k) * dt_sub / dzc(k)) * (q(k) - q(k-1))
      end do
      q(1) = q(1) - (w(1) * dt_sub / dzc(1)) * (q(1) - q_in)
    end do
  end subroutine upwind_column

end module driver_cases
