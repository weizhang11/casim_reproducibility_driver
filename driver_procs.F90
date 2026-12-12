! Process rates from CASIM's own diagnostics
!
! CASIM keeps its process rates inside.  It hands them to the parent model
! through the diagnostics of generic_diagnostic_variables (casdiags), which
! the parent switches on: this module switches on every process-rate
! diagnostic and copies them out, column by column, for the driver's output.
!
! Names (see the header of generic_diagnostic_variables.F90): p* are mass
! rates (kg kg-1 s-1), n* number rates (kg-1 s-1), e.g. praut = rain
! autoconversion, pcond = condensation, psedr = rain sedimentation.  CASIM
! stores them as default REAL (single precision).  The list follows the flags
! from l_phomc to l_niics_i in generic_diagnostic_variables.F90 (CASIM
! 2026.07.1).  CASIM fills them after every call (gather_process_diagnostics
! in micro_main.F90); the sedimentation rates (psed*, nsed*) are means over
! its sedimentation substeps.  The driver stops if the rates stay empty
! although cloud forms, or if the rain-number sedimentation rate stays empty
! although rain sediments (ip_psedr, ip_nsedr).
module driver_procs

  use variable_precision,           only: wp
  use generic_diagnostic_variables, only: casdiags, allocate_diagnostic_space

  implicit none
  private
  public :: nproc_g, proc_names, procs_enable, procs_get_column, ip_psedr, ip_nsedr

  integer, parameter :: nproc_g = 67
  integer, parameter :: ip_psedr = 24, ip_nsedr = 40  ! positions in proc_names
  character(len=*), parameter :: proc_names = &
    'phomc,pinuc,pidep,psdep,piacw,psacw,psacr,pisub,pssub,pimlt,' // &
    'psmlt,psaut,psaci,praut,pracw,pracr,prevp,pgacw,pgacs,pgmlt,' // &
    'pgsub,psedi,pseds,psedr,psedg,psedl,pcond,phomr,nhomc,nhomr,' // &
    'nihal,ninuc,nsedi,nseds,nsedg,nraut,nsedl,nracw,nracr,nsedr,' // &
    'nrevp,nisub,nssub,nsaut,nsaci,ngacs,ngsub,niacw,nsacw,nsacr,' // &
    'nimlt,nsmlt,ngacw,ngmlt,pihal,praci_g,praci_r,praci_i,' // &
    'nraci_g,nraci_r,nraci_i,pidps,nidps,pgaci,ngaci,niics_s,' // &
    'niics_i'

contains

  ! Switch on every process-rate diagnostic and let CASIM allocate them for
  ! the local columns.  Call once, after mphys_init.
  subroutine procs_enable(i_start, i_end, j_start, j_end, k_start, k_end)
    integer, intent(in) :: i_start, i_end, j_start, j_end, k_start, k_end

    casdiags % l_process_rates = .true.
    casdiags % l_phomc = .true.
    casdiags % l_pinuc = .true.
    casdiags % l_pidep = .true.
    casdiags % l_psdep = .true.
    casdiags % l_piacw = .true.
    casdiags % l_psacw = .true.
    casdiags % l_psacr = .true.
    casdiags % l_pisub = .true.
    casdiags % l_pssub = .true.
    casdiags % l_pimlt = .true.
    casdiags % l_psmlt = .true.
    casdiags % l_psaut = .true.
    casdiags % l_psaci = .true.
    casdiags % l_praut = .true.
    casdiags % l_pracw = .true.
    casdiags % l_pracr = .true.
    casdiags % l_prevp = .true.
    casdiags % l_pgacw = .true.
    casdiags % l_pgacs = .true.
    casdiags % l_pgmlt = .true.
    casdiags % l_pgsub = .true.
    casdiags % l_psedi = .true.
    casdiags % l_pseds = .true.
    casdiags % l_psedr = .true.
    casdiags % l_psedg = .true.
    casdiags % l_psedl = .true.
    casdiags % l_pcond = .true.
    casdiags % l_phomr = .true.
    casdiags % l_nhomc = .true.
    casdiags % l_nhomr = .true.
    casdiags % l_nihal = .true.
    casdiags % l_ninuc = .true.
    casdiags % l_nsedi = .true.
    casdiags % l_nseds = .true.
    casdiags % l_nsedg = .true.
    casdiags % l_nraut = .true.
    casdiags % l_nsedl = .true.
    casdiags % l_nracw = .true.
    casdiags % l_nracr = .true.
    casdiags % l_nsedr = .true.
    casdiags % l_nrevp = .true.
    casdiags % l_nisub = .true.
    casdiags % l_nssub = .true.
    casdiags % l_nsaut = .true.
    casdiags % l_nsaci = .true.
    casdiags % l_ngacs = .true.
    casdiags % l_ngsub = .true.
    casdiags % l_niacw = .true.
    casdiags % l_nsacw = .true.
    casdiags % l_nsacr = .true.
    casdiags % l_nimlt = .true.
    casdiags % l_nsmlt = .true.
    casdiags % l_ngacw = .true.
    casdiags % l_ngmlt = .true.
    casdiags % l_pihal = .true.
    casdiags % l_praci_g = .true.
    casdiags % l_praci_r = .true.
    casdiags % l_praci_i = .true.
    casdiags % l_nraci_g = .true.
    casdiags % l_nraci_r = .true.
    casdiags % l_nraci_i = .true.
    casdiags % l_pidps = .true.
    casdiags % l_nidps = .true.
    casdiags % l_pgaci = .true.
    casdiags % l_ngaci = .true.
    casdiags % l_niics_s = .true.
    casdiags % l_niics_i = .true.
    call allocate_diagnostic_space(i_start, i_end, j_start, j_end, k_start, k_end)
  end subroutine procs_enable

  ! Every process rate of local column (i, j), rates(nz, nproc_g), in the
  ! order of proc_names
  subroutine procs_get_column(i, j, rates)
    integer,  intent(in)  :: i, j
    real(wp), intent(out) :: rates(:,:)

    rates(:,1) = real(casdiags % phomc(i, j, :), wp)
    rates(:,2) = real(casdiags % pinuc(i, j, :), wp)
    rates(:,3) = real(casdiags % pidep(i, j, :), wp)
    rates(:,4) = real(casdiags % psdep(i, j, :), wp)
    rates(:,5) = real(casdiags % piacw(i, j, :), wp)
    rates(:,6) = real(casdiags % psacw(i, j, :), wp)
    rates(:,7) = real(casdiags % psacr(i, j, :), wp)
    rates(:,8) = real(casdiags % pisub(i, j, :), wp)
    rates(:,9) = real(casdiags % pssub(i, j, :), wp)
    rates(:,10) = real(casdiags % pimlt(i, j, :), wp)
    rates(:,11) = real(casdiags % psmlt(i, j, :), wp)
    rates(:,12) = real(casdiags % psaut(i, j, :), wp)
    rates(:,13) = real(casdiags % psaci(i, j, :), wp)
    rates(:,14) = real(casdiags % praut(i, j, :), wp)
    rates(:,15) = real(casdiags % pracw(i, j, :), wp)
    rates(:,16) = real(casdiags % pracr(i, j, :), wp)
    rates(:,17) = real(casdiags % prevp(i, j, :), wp)
    rates(:,18) = real(casdiags % pgacw(i, j, :), wp)
    rates(:,19) = real(casdiags % pgacs(i, j, :), wp)
    rates(:,20) = real(casdiags % pgmlt(i, j, :), wp)
    rates(:,21) = real(casdiags % pgsub(i, j, :), wp)
    rates(:,22) = real(casdiags % psedi(i, j, :), wp)
    rates(:,23) = real(casdiags % pseds(i, j, :), wp)
    rates(:,24) = real(casdiags % psedr(i, j, :), wp)
    rates(:,25) = real(casdiags % psedg(i, j, :), wp)
    rates(:,26) = real(casdiags % psedl(i, j, :), wp)
    rates(:,27) = real(casdiags % pcond(i, j, :), wp)
    rates(:,28) = real(casdiags % phomr(i, j, :), wp)
    rates(:,29) = real(casdiags % nhomc(i, j, :), wp)
    rates(:,30) = real(casdiags % nhomr(i, j, :), wp)
    rates(:,31) = real(casdiags % nihal(i, j, :), wp)
    rates(:,32) = real(casdiags % ninuc(i, j, :), wp)
    rates(:,33) = real(casdiags % nsedi(i, j, :), wp)
    rates(:,34) = real(casdiags % nseds(i, j, :), wp)
    rates(:,35) = real(casdiags % nsedg(i, j, :), wp)
    rates(:,36) = real(casdiags % nraut(i, j, :), wp)
    rates(:,37) = real(casdiags % nsedl(i, j, :), wp)
    rates(:,38) = real(casdiags % nracw(i, j, :), wp)
    rates(:,39) = real(casdiags % nracr(i, j, :), wp)
    rates(:,40) = real(casdiags % nsedr(i, j, :), wp)
    rates(:,41) = real(casdiags % nrevp(i, j, :), wp)
    rates(:,42) = real(casdiags % nisub(i, j, :), wp)
    rates(:,43) = real(casdiags % nssub(i, j, :), wp)
    rates(:,44) = real(casdiags % nsaut(i, j, :), wp)
    rates(:,45) = real(casdiags % nsaci(i, j, :), wp)
    rates(:,46) = real(casdiags % ngacs(i, j, :), wp)
    rates(:,47) = real(casdiags % ngsub(i, j, :), wp)
    rates(:,48) = real(casdiags % niacw(i, j, :), wp)
    rates(:,49) = real(casdiags % nsacw(i, j, :), wp)
    rates(:,50) = real(casdiags % nsacr(i, j, :), wp)
    rates(:,51) = real(casdiags % nimlt(i, j, :), wp)
    rates(:,52) = real(casdiags % nsmlt(i, j, :), wp)
    rates(:,53) = real(casdiags % ngacw(i, j, :), wp)
    rates(:,54) = real(casdiags % ngmlt(i, j, :), wp)
    rates(:,55) = real(casdiags % pihal(i, j, :), wp)
    rates(:,56) = real(casdiags % praci_g(i, j, :), wp)
    rates(:,57) = real(casdiags % praci_r(i, j, :), wp)
    rates(:,58) = real(casdiags % praci_i(i, j, :), wp)
    rates(:,59) = real(casdiags % nraci_g(i, j, :), wp)
    rates(:,60) = real(casdiags % nraci_r(i, j, :), wp)
    rates(:,61) = real(casdiags % nraci_i(i, j, :), wp)
    rates(:,62) = real(casdiags % pidps(i, j, :), wp)
    rates(:,63) = real(casdiags % nidps(i, j, :), wp)
    rates(:,64) = real(casdiags % pgaci(i, j, :), wp)
    rates(:,65) = real(casdiags % ngaci(i, j, :), wp)
    rates(:,66) = real(casdiags % niics_s(i, j, :), wp)
    rates(:,67) = real(casdiags % niics_i(i, j, :), wp)
  end subroutine procs_get_column

end module driver_procs
