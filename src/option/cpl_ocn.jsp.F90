module cpl_ocn

! --- information -----------------------------------------------------
!
!  Coupling hooks for COCO, implemented with jsp (NICAM/Coupler/jsp,
!  jsp_coco.f90) on top of jcup.  Selected by "cpl_ocn.jsp" in SRCOPT;
!  replaces the dummy shared/cpl_ocn.F90.  Requires OPT_CPL, and the
!  coupler .mod files / libraries given through OPTCPL / LIBCPL.
!
!  This is the only file of COCO that refers to jsp/jcup.
!  jsp is used unmodified.  Since jsp_o_get_data copies a buffer shared
!  by all variables even on steps without receive, cpl_ocn_get calls it
!  only on receive steps, determined here (see is_recv_step).
!
!  Units: jsp's interpolation (jsp_interpolation_nicoco) converts
!  between NICAM (SI) and COCO (cgs, degC, cm), flips the sign of the
!  momentum flux, and rotates vectors between eastward/northward and
!  the COCO grid directions (the momentum flux to the COCO grid, the
!  surface current OUO/OVO from it), with the grid angle of the COCO
!  grid file (coco_grid_file); fields are put/got here in COCO units
!  and COCO grid directions.
!
!  Public interface (identical to shared/cpl_ocn.F90):
!
!    cpl_ocn_init_comm(comm_ocn)  jcup initialization; returns the
!                                 communicator of the ocean component
!    cpl_ocn_setup(tstrt, dt)     time, grid, variables, mapping tables
!    cpl_ocn_step(tt, dt)         record the coupling time of this step
!                                 (tt is the time at the END of the step);
!                                 the jcup time is set by the first get
!                                 of the step (see cpl_ocn_sync)
!    cpl_ocn_finalize(tt)         end of coupling (MPI is finalized by
!                                 COCO's parfin, not here)
!    cpl_ocn_put(name, field)     send a 2-D field of nxydim (with halo)
!    cpl_ocn_get(name, field, orecv)
!                                 receive a 2-D field.  orecv tells whether
!                                 data arrived at this step; if not, field
!                                 is untouched.  Only the interior
!                                 (istr:iend, jstr:jend) is overwritten,
!                                 the halo is left to the caller.
!                                 Call put/get at most once per step;
!                                 put the initial state once before the
!                                 first get, then get before put.
!    cpl_ocn_nstep                number of cpl_ocn_step calls so far
!    cpl_ocn_o2a2nd               .true.: the slopes below have to be put, too
!                                 (set in cpl_ocn_setup)   !O2A2ND
!
!  Field names are those defined in jsp_o_def_data:
!    put : OSST OUO OVO OA OHI OHSN OTICE OTSI
!          OSSTI OSSTJ OUOI OUOJ OVOI OVOJ   !O2A2ND: only if o2a_second_order_file
!            is given in &COUPLINGPARAM; limited differences of OSST, OUO, OVO
!            per grid index (i, j), computed in sfcng.CPL
!    get : TAIX TAIY TAOX TAOY TQAI TQIO TQAO TSWA
!          TWSB TWEV TPRC TSNW TROF TSOF TTSI
!
!  Namelist (in PARAMET):
!    &nmcpl ccplcnf = 'nhm_driver.cnf', ccplrsti = '', ccplrsto = '' /
!      ccplcnf : file holding &COUPLINGPARAM (coupling_interval, mapping
!                table files, COCO grid file, ...), read by jsp.  Use the
!                same values as the NICAM side.
!      ccplrsti: coupler restart file to read  ('' : none)
!      ccplrsto: coupler restart file to write ('' : none)
!                (one file per rank: <name>.peNNNNNN)
!
!  Coupler restart: jcup averages the fields put every step over the
!  coupling interval, and sends the average at the next coupling time.
!  cpl_ocn_finalize writes the averages to be sent at the end time
!  (taken from the jcup send buffer just before the final exchange) to
!  ccplrsto.  A run started with ccplrsti puts them, instead of the
!  initial state, at the first put of each field, so that NICAM receives
!  at the restart time what it would have received in a continuous run.
!  NICAM does the same with its restart file (cpl_* in restart_all).
!  The end time of the previous run must be a coupling time.
!
! ---------------------------------------------------------------------

  use jsp_coco, only: &
    & jsp_o_init, jsp_o_get_my_mpi, &
    & jsp_o_init_time, jsp_o_set_time, &
    & jsp_o_init_grid, jsp_o_def_data, &
    & jsp_o_init_interpolation_a2o, jsp_o_init_interpolation_o2a, &
    & jsp_o_put_data_1, jsp_o_get_data, &
    & jsp_o_finish, &
    & jsp_o_is_o2a_2nd   !O2A2ND
  use jsp_coupling_base, only: get_coupling_interval
  use cupclim_components, only: OCEAN_COMP, NICAM_COMP
  use cupclim_interpolation, only: CUPCLIM_interpolation_setup
  use zocdim, only: nxydim, mpi_comm_ogcm
  !use cio_ocn, only: cio_ocn_init, cio_ocn_finalize
  use, intrinsic :: ieee_exceptions, only: &
    & ieee_usual, ieee_get_halting_mode, ieee_set_halting_mode

  implicit none
  private

  public :: cpl_ocn_init_comm
  public :: cpl_ocn_setup
  public :: cpl_ocn_step
  public :: cpl_ocn_finalize
  public :: cpl_ocn_put
  public :: cpl_ocn_get

  integer, public, protected :: cpl_ocn_nstep = 0
  logical, public, protected :: cpl_ocn_o2a2nd = .false.   !O2A2ND

  logical, save :: osetup = .false.
  logical, save :: ohalt(size(ieee_usual))   !! saved FP halting modes
  real(8), save :: tstrt0 = 0.0d0   !! start time given to jcup_init_time
  real(8), save :: tstep0 = 0.0d0   !! start time of the current step
  real(8), save :: dtstep = 0.0d0   !! time step
  logical, save :: otpend = .false. !! jcup time of this step not yet set
  logical, save :: osync1 = .false. !! jcup time has been set at least once
  integer, save :: icpl   = 0       !! coupling interval [s]
  integer, save :: irankc = 0       !! rank in the ocean component
  character(len=256), save :: ccplrsti = ''  !! coupler restart input  ('' : none)
  character(len=256), save :: ccplrsto = ''  !! coupler restart output ('' : none)

  !! fields sent to NICAM (see jsp_o_def_data)
  !O2A2ND: the last 6 (nsend0+1:nsendx) are sent only with cpl_ocn_o2a2nd
  integer, parameter :: nsend0 = 8, nsendx = 14
  integer, save :: nsend = nsend0   !! number of the fields in use
  character(len=5), parameter :: csend(nsendx) = &
    & (/ 'OSST ', 'OUO  ', 'OVO  ', 'OA   ', 'OHI  ', 'OHSN ', 'OTICE', 'OTSI ', &
    &    'OSSTI', 'OSSTJ', 'OUOI ', 'OUOJ ', 'OVOI ', 'OVOJ ' /)
  !! restart run: averages to be put at the first put of each field
  logical, save :: orstin = .false.
  logical, save :: oputini(nsendx) = .false.
  real(8), allocatable, save :: rstput(:,:)   !! (nxydim, nsend)

contains

  subroutine cpl_ocn_init_comm(comm_ocn)
    use ufile, only: rewnml, cstnml
    implicit none
    integer, intent(out) :: comm_ocn

    character(len=256) :: ccplcnf = 'nhm_driver.cnf'
    namelist /nmcpl/ ccplcnf, ccplrsti, ccplrsto
    integer :: ifpar, jfpar, istat
    integer :: igroup, isize, irank

    call rewnml(ifpar, jfpar)
    read (ifpar, nmcpl, iostat=istat)
    call cstnml(jfpar, __FILE__, __LINE__ -1, istat)

    call fpe_off
    call jsp_o_init(trim(ccplcnf))
    call jsp_o_get_my_mpi(comm_ocn, igroup, isize, irank)
    call fpe_on
    irankc = irank

  end subroutine cpl_ocn_init_comm

  subroutine cpl_ocn_setup(tstrt, dt)
    use zocdim, only: &
      &    nx,     ny,   istr,   jstr,  nxdim,  nydim, &
      &   nxg,    nyg,    nic, inodes, jnodes, &
      & irank,  jrank, nprocs
    implicit none
    real(8), intent(in) :: tstrt, dt

    ! jsp_coco assumes a halo of 2 (jsp_o_cal_my_area: is = js = 3)
    if (istr /= 3 .or. jstr /= 3) then
       call cpl_abort('jsp requires istr = jstr = 3')
    end if
    ! every rank of the ocean component must own a sub-domain
    if (nprocs /= inodes*jnodes) then
       call cpl_abort('NPROCS of the ocean component must equal INODES*JNODES')
    end if
    ! jcup works with integer seconds
    if (dt /= aint(dt)) then
       call cpl_abort('time step must be an integer number of seconds')
    end if
    ! Fields put every step are time-averaged by jcup over the coupling
    ! interval (RECV_MODE="AVR", weight dt/interval); exchanges happen
    ! only when the interval is a multiple of the time step.
    if (get_coupling_interval() <= 0) then
       call cpl_abort('coupling_interval is not set in COUPLINGPARAM')
    end if
    if (mod(get_coupling_interval(), nint(dt)) /= 0) then
       call cpl_abort('coupling_interval must be a multiple of the time step')
    end if

    !O2A2ND
    cpl_ocn_o2a2nd = jsp_o_is_o2a_2nd()
    if (cpl_ocn_o2a2nd) nsend = nsendx
    if (irankc == 0) write(*, *) '### cpl_ocn(jsp): o2a 2nd order (slopes of OSST, OUO, OVO are sent) = ', &
      &                          cpl_ocn_o2a2nd

    call fpe_off
    call jsp_o_init_time(tstrt)
    call jsp_o_init_grid( &
      &     nx,     ny,  irank,  jrank, inodes, jnodes, &
      &   istr,   jstr,  nxdim,  nydim,    nxg,    nyg, nic )
    call jsp_o_def_data
    ! register the interpolation routine called by jcup on this
    ! component (jcup_interpolation: interpolate_data), as NICAM does
    ! in CPL_interpolation_setup; without it jcup calls a null pointer
    call CUPCLIM_interpolation_setup
    call jsp_o_init_interpolation_a2o
    call jsp_o_init_interpolation_o2a
    call fpe_on
    tstrt0 = tstrt
    icpl   = get_coupling_interval()
    osetup = .true.

    if (len_trim(ccplrsti) > 0) call read_restart

    ! ocean IO server (cocoio), if it is running (cio_ocn.jsp)
    !call cio_ocn_init(mpi_comm_ogcm)

  end subroutine cpl_ocn_setup

  subroutine read_restart
    ! read the averages written by write_restart of the previous run
    implicit none
    character(len=300) :: cfile
    character(len=16)  :: cname
    integer :: iu, istat, n, m
    real(8), allocatable :: skip(:)   !O2A2ND

    allocate(rstput(nxydim, nsend))
    rstput(:,:) = 0.0d0
    call rst_fname(ccplrsti, cfile)
    open(newunit=iu, file=trim(cfile), form='unformatted', access='sequential', &
      &  status='old', action='read', iostat=istat)
    if (istat /= 0) call cpl_abort('cannot open coupler restart file: '//trim(cfile))
    !O2A2ND: the file may have 8 or 14 fields (written without / with cpl_ocn_o2a2nd)
    do m = 1, nsendx
       read(iu, iostat=istat) cname
       if (istat < 0 .and. m > nsend0) exit   ! end of file
       if (istat /= 0) call cpl_abort('read error in coupler restart file: '//trim(cfile))
       n = isend(cname)
       if (n == 0) call cpl_abort('unknown field in coupler restart file: '//trim(cname))
       if (n > nsend) then
          ! slopes of a run with o2a_second_order_file, not used in this run
          if (.not. allocated(skip)) allocate(skip(nxydim))
          read(iu, iostat=istat) skip
       else
          read(iu, iostat=istat) rstput(:,n)
          oputini(n) = .true.
       end if
       if (istat /= 0) call cpl_abort('read error in coupler restart file: '//trim(cfile))
    end do
    close(iu)
    if (.not. all(oputini(1:nsend0))) call cpl_abort('missing field in coupler restart file: '//trim(cfile))
    if (.not. all(oputini(1:nsend))) then
       ! restart file of a run without o2a_second_order_file: the slopes of the first coupling
       ! interval are 0 (1st order), consistent with the averages of the fields in the file
       if (irankc == 0) write(*, *) '### cpl_ocn(jsp): no slopes in the coupler restart file;', &
         &                          ' the first coupling interval is 1st order (O2A2ND)'
       oputini(nsend0+1:nsend) = .true.   ! rstput is 0
    end if
    orstin = .true.

  end subroutine read_restart

  subroutine write_restart(tt)
    ! write the averages that jcup sends to NICAM at tt (the end time):
    ! they are in the jcup send buffer at tt until the final exchange
    use jcup_comp,   only: get_comp_id_from_name
    use jcup_config, only: is_mean_data, get_send_data_id
    use jcup_time,   only: time_type
    use jcup_buffer, only: get_send_data
    use zocdim,      only: nx, ny, istr, jstr, nxdim
    implicit none
    real(8), intent(in) :: tt

    type(time_type) :: time
    integer(8) :: isec
    integer :: my_comp, recv_comp, idata, iu, istat, n, i, j, ic
    character(len=300) :: cfile
    character(len=16)  :: cname
    real(8), allocatable :: data1d(:), field(:)

    isec = nint(tt - tstrt0, kind=8)
    if (isec <= 0 .or. mod(isec, int(icpl, kind=8)) /= 0) then
       write(*, *) '### cpl_ocn(jsp): end time is not a coupling time;', &
         &         ' coupler restart file is not written'
       return
    end if

    my_comp   = get_comp_id_from_name(OCEAN_COMP)
    recv_comp = get_comp_id_from_name(NICAM_COMP)
    ! the averaged data are stored at the next exchange time (seconds from the start)
    time%ss = isec

    allocate(data1d(nx*ny), field(nxydim))
    call rst_fname(ccplrsto, cfile)
    open(newunit=iu, file=trim(cfile), form='unformatted', access='sequential', &
      &  status='replace', action='write', iostat=istat)
    if (istat /= 0) call cpl_abort('cannot open coupler restart file: '//trim(cfile))
    do n = 1, nsend
       if (.not. is_mean_data(my_comp, trim(csend(n)))) then
          call cpl_abort('field is not averaged by jcup: '//trim(csend(n)))
       end if
       idata = get_send_data_id(recv_comp, trim(csend(n)), .true.)
       call fpe_off
       call get_send_data(data1d, time, my_comp, idata, trim(csend(n)))
       call fpe_on
       ! unpack as jsp_o_put_data_1 packs (interior, i fastest)
       field(:) = 0.0d0
       ic = 0
       do j = jstr, jstr+ny-1
          do i = istr, istr+nx-1
             ic = ic + 1
             field((j-1)*nxdim+i) = data1d(ic)
          end do
       end do
       cname = csend(n)
       write(iu) cname
       write(iu) field
    end do
    close(iu)
    deallocate(data1d, field)

  end subroutine write_restart

  subroutine rst_fname(cbase, cfile)
    implicit none
    character(len=*), intent(in)  :: cbase
    character(len=*), intent(out) :: cfile
    write(cfile, '(a,a,i6.6)') trim(cbase), '.pe', irankc
  end subroutine rst_fname

  integer function isend(name)
    implicit none
    character(len=*), intent(in) :: name
    integer :: n
    isend = 0
    do n = 1, nsendx
       if (trim(csend(n)) == trim(name)) then
          isend = n
          return
       end if
    end do
  end function isend

  subroutine cpl_ocn_step(tt, dt)
    implicit none
    real(8), intent(in) :: tt, dt

    ! The jcup time (jsp_o_set_time, which also performs the exchange)
    ! is set lazily by the first get (or a put after the first step) of
    ! this step, so that the initial state can be put before the first
    ! exchange, as NICAM does (nicam_to_coco before its main loop):
    !   put(initial) -> [set_time -> get -> ... -> put] every step
    if (otpend) call cpl_ocn_sync   ! previous step had no exchange
    cpl_ocn_nstep = cpl_ocn_nstep + 1
    ! jcup takes the time at the beginning of the step
    tstep0 = tt - dt
    dtstep = dt
    otpend = .true.

  end subroutine cpl_ocn_step

  subroutine cpl_ocn_sync
    implicit none

    if (otpend) then
       call fpe_off
       call jsp_o_set_time(tstep0, dtstep)
       call fpe_on
       otpend = .false.
       osync1 = .true.
    end if

  end subroutine cpl_ocn_sync

  subroutine cpl_ocn_finalize(tt)
    implicit none
    real(8), intent(in) :: tt

    !call cio_ocn_finalize
    if (otpend) call cpl_ocn_sync
    ! averages to be sent at the end time, before the final exchange
    if (len_trim(ccplrsto) > 0) call write_restart(tt)
    call fpe_off
    ! final exchange at the end time: NICAM calls CPL_sync(TIME_CTIME)
    ! once more after its last step (prg_driver), so the ocean must also
    ! set the jcup time to the end time before jcup_coupling_end
    call jsp_o_set_time(tt, dtstep)
    call jsp_o_finish(tt)
    call fpe_on

  end subroutine cpl_ocn_finalize

  subroutine cpl_ocn_put(name, field)
    implicit none
    character(len=*), intent(in) :: name
    real(8),          intent(in) :: field(nxydim)
    integer :: n

    if (.not. osetup) call cpl_abort('cpl_ocn_put called before cpl_ocn_setup: '//name)
    ! before the first exchange, puts give the initial state;
    ! afterwards they belong to the interval after this step's time
    if (osync1) call cpl_ocn_sync
    if (orstin .and. .not. osync1) then
       ! restart run: put the averages of the previous run as the initial state
       n = isend(name)
       if (n > 0) then
          if (oputini(n)) then
             call fpe_off
             call jsp_o_put_data_1(rstput(:,n), name)
             call fpe_on
             oputini(n) = .false.
             return
          end if
       end if
    end if
    call fpe_off
    call jsp_o_put_data_1(field, name)
    call fpe_on

  end subroutine cpl_ocn_put

  subroutine cpl_ocn_get(name, field, orecv)
    implicit none
    character(len=*), intent(in)    :: name
    real(8),          intent(inout) :: field(nxydim)
    logical,          intent(out)   :: orecv

    if (.not. osetup) call cpl_abort('cpl_ocn_get called before cpl_ocn_setup: '//name)
    if (cpl_ocn_nstep == 0) call cpl_abort('cpl_ocn_get called before cpl_ocn_step: '//name)
    call cpl_ocn_sync
    ! field is left untouched unless data are received at this step
    orecv = is_recv_step()
    if (orecv) then
       call fpe_off
       call jsp_o_get_data(field, name)
       call fpe_on
    end if

  end subroutine cpl_ocn_get

  logical function is_recv_step()

    ! Mirrors jcup's rule for jcup_get_data with time_lag /= 0
    ! (nicam/Coupler/jcup/src):
    !  - jcup_set_time(t, dt) leaves before_time = t, current_time = t+dt
    !    (jcup_interface.f90, jcup_set_date_time_int)
    !  - jcup_get_data receives when mod(before_time - start_time,
    !    interval) == 0 (jcup_config.f90 is_get_step_data ->
    !    jcup_time.f90 is_before_exchange_step)
    ! i.e. on the first step of every coupling interval, counted from
    ! the time given to jcup_init_time.

    implicit none
    integer(8) :: isec

    isec = nint(tstep0 - tstrt0, kind=8)
    is_recv_step = (mod(isec, int(icpl, kind=8)) == 0)

  end function is_recv_step

  subroutine fpe_off
    ! The coupler libraries (built e.g. with -O3 -xCORE-AVX512) may raise
    ! IEEE exceptions in masked-out SIMD lanes (seen as 0/0 in the TTSI
    ! interpolation of jsp_interpolation_nicoco), which is harmless when
    ! exceptions do not halt, as in NICAM.  COCO is usually built with
    ! -fpe0, so halting is switched off only while jsp/jcup runs.
    implicit none
    call ieee_get_halting_mode(ieee_usual, ohalt)
    call ieee_set_halting_mode(ieee_usual, .false.)
  end subroutine fpe_off

  subroutine fpe_on
    implicit none
    call ieee_set_halting_mode(ieee_usual, ohalt)
  end subroutine fpe_on

  subroutine cpl_abort(msg)
    implicit none
#include "mpif.h"
    character(len=*), intent(in) :: msg
    integer :: ierr

    write(*, *) '### cpl_ocn(jsp): ', msg
    call mpi_abort(mpi_comm_world, 1, ierr)

  end subroutine cpl_abort

end module cpl_ocn

! *********************************************************************

subroutine css2yh(idate, dsec)

! --- information -----------------------------------------------------
!
!  jsp_coco.f90 calls CSS2YH as an external procedure, while COCO
!  provides it as a module procedure of ucaln.  This bridges the two
!  so that jsp uses COCO's calendar.
!
! ---------------------------------------------------------------------

  use ucaln, only: ucaln_css2yh => css2yh
  implicit none
  integer(4), intent(inout) :: idate(6)
  real(8),    intent(in)    :: dsec

  call ucaln_css2yh(idate, dsec)

end subroutine css2yh
