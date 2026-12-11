module sfcng

! --- information -----------------------------------------------------
!
!  Surface fluxes received from an atmosphere model through cpl_ocn
!  (coupled run).  Selected by "sfcng.CPL" in SRCOPT, together with a
!  coupler variant of cpl_ocn (e.g. "cpl_ocn.jsp") and -DOPT_CPL.
!
!  The bulk formulae are evaluated on the atmosphere side, so this
!  file contains only the exchange and the conversion to the
!  conventions that COCO expects from sfcflx.  It is NOT a copy of an
!  upstream sfcng; only the interface of sfcflx and the conventions
!  listed below are taken from upstream.  When upstream changes the
!  files below, check that the interface and conventions still hold
!  (etc/check_cpl_base.sh does this using the CPL-BASE lines).
!
!  CPL-BASE: option/sfcng.JRA.direct.F90      b771b1f50230642cf04978d966351fa4fac56a52
!  CPL-BASE: depend.icedcoco/sfcng.F90        b771b1f50230642cf04978d966351fa4fac56a52
!  CPL-BASE: depend.icedcoco/aocea.F90        b771b1f50230642cf04978d966351fa4fac56a52
!  CPL-BASE: depend.icedcoco/iptmp.F90        b771b1f50230642cf04978d966351fa4fac56a52
!  CPL-BASE: depend.icedcoco/ifhea.F90        b771b1f50230642cf04978d966351fa4fac56a52
!  CPL-BASE: depend.icedcoco/ifwtr.F90        b771b1f50230642cf04978d966351fa4fac56a52
!
!  Conventions of the sfcflx outputs (cgs, upward heat flux positive):
!    qao            non-SW heat flux, per unit open-water area
!                   (= gfluxs + swdn in sfcng.JRA.direct; weighted by
!                   a(0) later in icetmp)
!    qai, qii       per unit ice area of each category (weighted by
!                   a(k) in icetmp); qai: atmosphere-ice surface flux,
!                   qii: conduction from the ice interior to the top
!    qio            ice interior - ocean flux (computed here as in
!                   upstream, from the ocean state)
!    swabs          SW absorbed by the ocean, grid mean
!    wev, wsb(k)    evaporation / sublimation [cm/s], grid mean
!    prec, snow, roff, soff   [cm/s], downward positive, grid mean
!    tauaox/y       stress on open water, per unit area, U points
!    tauaix/y       stress on sea ice,   per unit area, U points
!    tsi(k)         ice surface temperature [degC]
!
!  Fields from the atmosphere (already in COCO units via the coupler,
!  on T points, grid mean unless noted):
!    TQAO  non-SW heat flux over open water   -> qao  = TQAO / a(0)
!    TQAI  atmosphere-ice surface heat flux   -> qai  = TQAI / aice
!    TQIO  conduction through the ice         -> qii  = TQIO / aice
!    TSWA  net SW                              -> swabs
!    TWEV  evaporation                         -> wev
!    TWSB  sublimation                         -> wsb(k) = TWSB*a(k)/aice
!    TPRC, TSNW, TROF, TSOF                    -> prec, snow, roff, soff
!    TAOX/Y, TAIX/Y  stress per unit area      -> 4-point mean to U
!    TTSI  ice surface temperature [degC]     -> tsi(k), k = 1..nic
!  where aice = sum_k a(k).  The atmosphere has a single ice category,
!  so the same per-area flux is given to all categories (default).
!  With ocatflx = .true. (!ICECATFLX), the ice-area mean conductive flux
!  qii is redistributed to the categories in proportion to the
!  conductance of each category, ck(k) = 1 / (hi(k)/cdi + hsn(k)/cds)
!  (thickness limited below by catfhmin), and qai(k) = qii(k) + (mean
!  qai - mean qii), i.e. the surface residual qai - qii is the same for
!  all categories.  sum_k a(k)*qii(k) and sum_k a(k)*qai(k) are kept.
!  With aolim < 1 (!AOLIM), where 0 < a(0) < 1 - aolim, the open-water
!  heat flux is divided by 1 - aolim instead of a(0), i.e. qao is at
!  most TQAO/(1 - aolim); the rest of TQAO is added to the ice-area mean
!  qai and qii (the surface residual qai - qii is unchanged), so that it
!  is conducted through the ice.  The grid-mean heat flux is kept.
!  Where one
!  surface type is absent in COCO (fraction <= epsa) its grid-mean
!  heat / water flux is given to the other one, so that the received
!  grid-mean fluxes are conserved.
!
!  Fields sent to the atmosphere (COCO units; converted by the coupler):
!    OSST  t(kstr,1) [degC]
!    OUO/OVO  surface current at T points, in the directions of the
!             model grid [cm/s]; rotated to eastward/northward by the
!             coupler (jsp_interpolation_nicoco), with the same angle as
!             the momentum flux
!    OA    aice                   OHI/OHSN sum_k a(k)*hi/hsn [cm], grid mean
!    OTICE, OTSI  ice-area mean ti / tsi [degC]
!
!  Not provided by the atmosphere:
!    ptop  constant (pref, namelist)
!    ssfc  (OPT_SRST) from the boundary data, item nssfc of tmintp
!          (10 for utint, 11 for utint.JRA.direct); nssfc <= 0
!          (default) sets ssfc to the model SSS (no restoring)
!    dfdu, dfbc  zero (dummy, as upstream)
!    TISI (CMIP diagnostic) is not output.
!
!  Namelist:
!    &nmsfcpl epsa = 1.d-6, pref = 1.d5, nssfc = 0,
!             ocatflx = .true., catfhmin = 10.d0 [cm],
!             aolim = 0.9d0 (1: no limit),
!             (!ICEDEF: defaults since 2026-11-23; ocatflx = .false., aolim = 1.d0
!              gives the results of the earlier experiments)
!             osoff2roff = .false., osoffmelt = .false. /
!    osoff2roff = .true. (!SOFF2ROFF): the solid runoff TSOF is added to the
!             liquid runoff (roff = roff + soff, soff = 0), i.e. it enters the
!             ocean as fresh water without the latent heat of melting, as with
!             the JRA forcing (sfcng.JRA.direct, soff = 0).  By default soff is
!             added to the snowfall in ifwtr (snow on the ice, or fresh water
!             with the latent heat over open water).
!    osoffmelt = .true. (!SOFFMELT): as osoff2roff, and the latent heat of
!             melting rhoo*hfus*soff is taken from the ocean, as in CESM
!             (POP/MOM6) and the OMIP protocol: it is added to the grid-mean
!             heat loss of the open water (TQAO), or, where there is no open
!             water (a(0) <= epsa), to the ice (qai and qii, conducted
!             through the ice).  With the ocean at the freezing point the
!             heat loss forms new ice (frazil) or basal ice growth.
!    &nmosmt  itr = 0   (!SOFFSMT) number of passes of a 9-point filter
!             applied to the liquid and solid runoff (roff, soff).  Each
!             ocean T point distributes its mass q*area to itself and its
!             ocean neighbours (3x3) in proportion to their cell areas, so
!             land receives nothing and the global sums of roff*area and
!             soff*area are kept.  A uniform q stays uniform away from land.
!             itr_roff, itr_soff = -1: passes for roff / soff (< 0: itr)
!    &nmislt  si  (shared with the sea-ice routines)
!
! ---------------------------------------------------------------------

  use zocdim, only: &
    &     nxdim,  nydim, nxydim,  nzdim,  ntdim,    nic, &
    &      kstr,  ijstr,  ijend, &
    &        le,     lw,     ln,     ls,    lne,    lsw
  use zocphy, only: &
    &    kelvin,    cdi,   dtds,  tmelt, &
    &       cds, &  !ICECATFLX
    &      rhoo,   hfus   !SOFFMELT

  implicit none
#include "coco.h"
  private

  public :: sfcflx
#ifdef OPT_BODY
#error "sfcng.CPL does not support OPT_BODY"
#endif

  real(8), parameter :: factm = 1.0d+1   !! N/m^2 (Pa) -> dyn/cm^2

  ! namelist nmsfcpl
  real(8), save :: epsa  = 1.0d-6   !! minimum fraction of a surface type
  real(8), save :: pref  = 1.0d+5   !! surface pressure for ptop [Pa]
  integer, save :: nssfc = 0        !! tmintp item of SSS for restoring (<= 0: none)
  !ICECATFLX: redistribution of the conductive flux to the ice categories
  logical, save :: ocatflx  = .true.   !! .true.: redistribute qii (and qai) to the categories (!ICEDEF: default .true.)
  real(8), save :: catfhmin = 10.0d0   !! lower limit of the thickness for the conductance [cm]
  logical, save :: ocatchk  = .true.   !! check of the grid-mean conservation (first exchange only)
  !AOLIM: the open-water flux is divided by max(a(0), 1 - aolim) (aolim >= 1: no limit)
  real(8), save :: aolim    = 0.9d0   !ICEDEF: default 0.9 (was 1.0 = no limit)
  real(8), save :: raolim   = 0.0d0   !! 1 / (1 - aolim) for aolim < 1 (set at the first call)
  !SOFF2ROFF: .true.: solid runoff is given to the ocean as liquid runoff (no latent heat)
  logical, save :: osoff2roff = .false.
  !SOFFMELT: .true.: as osoff2roff, and the latent heat of melting is taken from the ocean
  logical, save :: osoffmelt = .false.
  !CPLCHK: .true.: write the global sums of the received water fluxes * ocean cell area at each receive
  logical, save :: ocplchk = .false.
  real(8), save, allocatable :: chkarea(:)
  ! namelist nmislt
  real(8), save :: si = 5.0d0       !! sea-ice salinity (psu)

  namelist /nmsfcpl/ epsa, pref, nssfc, ocatflx, catfhmin, aolim, osoff2roff, &
    &                osoffmelt, ocplchk

  !SOFFSMT: smoothing of the solid runoff
  integer, save :: itr = 0               !! passes of the 9-point filter on roff and soff (0: none)
  integer, save :: itr_roff = -1         !! passes for roff (< 0: itr)
  integer, save :: itr_soff = -1         !! passes for soff (< 0: itr)
  integer, save :: nsmt_roff = 0, nsmt_soff = 0   !! passes used
  namelist /nmosmt/ itr, itr_roff, itr_soff
  logical, save :: osmtini = .true.      !! setup of the filter weights not done yet
  logical, save :: osmtchk = .true.      !! conservation check not written yet (roff, soff)
  real(8), save, allocatable :: smtarea(:), smtrw(:)
  namelist /nmislt/  si

  ! received fields
  integer, parameter :: nrcv = 15
  integer, parameter :: &
    & itaix =  1, itaiy =  2, itaox =  3, itaoy =  4, &
    & itqai =  5, itqio =  6, itqao =  7, itswa =  8, &
    & itwsb =  9, itwev = 10, itprc = 11, itsnw = 12, &
    & itrof = 13, itsof = 14, ittsi = 15
  character(len=4), parameter :: crcv(nrcv) = (/ &
    & 'TAIX', 'TAIY', 'TAOX', 'TAOY', &
    & 'TQAI', 'TQIO', 'TQAO', 'TSWA', &
    & 'TWSB', 'TWEV', 'TPRC', 'TSNW', &
    & 'TROF', 'TSOF', 'TTSI' /)

  !O2A2ND: ocean mask at T points with the halo (set at the first call of o2a_slopes)
  real(8), save, allocatable :: o2amsk(:)

  real(8), save :: rcv(nxydim, nrcv) = 0.0d0
  logical, save :: orcvd = .false.   !! received at least once
  logical, save :: oput0 = .false.   !! initial state has been put
  integer, save :: nstpx = -1        !! step of the last exchange
  real(8), save :: tmi
  logical, save :: ofirst = .true.

contains

! *********************************************************************

  subroutine sfcflx( &
    &                   qao,    qai,    qii,    qio,  swabs,    tsi, &
    &                   wev,    wsb, &
    &                  prec,   snow,   roff,   soff, &
    &                tauaix, tauaiy, tauaox, tauaoy, &
    &                    ft,   ptop,   ssfc, &
    &                  dfdu,   dfbc, &
    &                     t,      a,     hi,     ti,    hsn, &
    &                    as,    vmp,   frmp, &
    &                     u,      v )

    use cpl_ocn, only: cpl_ocn_nstep
    use ufile
    use ucloc
    use bshft
#ifdef OPT_SRST
    use utint, only: tmintp
#endif
    implicit none

    real(8), intent(in)    ::      t(nxydim, nzdim, ntdim)
    real(8), intent(in)    ::      a(nxydim, 0:nic)
    real(8), intent(in)    ::     hi(nxydim, 0:nic),    hsn(nxydim, 0:nic)
    real(8), intent(in)    ::     ti(nxydim, 0:nic)
    real(8), intent(in)    ::     as(nxydim, 0:nic),    vmp(nxydim, 0:nic)
    real(8), intent(in)    ::   frmp(nxydim, 0:nic)
    real(8), intent(in)    ::      u(nxydim, nzdim),      v(nxydim, nzdim)

    real(8), intent(out)   ::    wev(nxydim),    wsb(nxydim, nic)
    real(8), intent(out)   ::   prec(nxydim),   snow(nxydim)
    real(8), intent(out)   ::   roff(nxydim),   soff(nxydim)
    real(8), intent(out)   :: tauaix(nxydim), tauaiy(nxydim)
    real(8), intent(out)   :: tauaox(nxydim), tauaoy(nxydim)
    real(8), intent(out)   ::    qai(nxydim, nic),    qio(nxydim, nic)
    real(8), intent(out)   ::    qii(nxydim, nic)
    real(8), intent(out)   ::    qao(nxydim),  swabs(nxydim)
    real(8), intent(inout) ::    tsi(nxydim, 0:nic)
    real(8), intent(out)   ::     ft(nxydim, ntdim)
    real(8), intent(out)   ::   ptop(nxydim)
    real(8), intent(out)   ::   ssfc(nxydim)
    real(8), intent(out)   ::   dfdu(nxydim),   dfbc(nxydim)

    real(8) :: aice, ra0, rai, qtoi, qtoo
    real(8) :: ck(nic), ckm, errc, errmax, rmax  !ICECATFLX
    integer :: npts                               !ICECATFLX
    real(8) :: qtio, a0eff, qmove                 !AOLIM
    integer :: nlim                               !AOLIM
    real(8) :: qmelt(nxydim)                      !SOFFMELT: melting heat of soff [erg/cm2/s]
    integer :: ij, l
    integer :: ifpar, jfpar, istat

    call clcstr('SFCFLX')

    if (ofirst) then
       call rewnml(ifpar, jfpar)
       write(jfpar, *) '*** sfcflx (coupled: sfcng.CPL) ***'
       READ_NAMELIST( nmislt  )
       READ_NAMELIST( nmsfcpl )
       !AOLIM: the reciprocal is computed here, not in the loop (no 1/0 for aolim = 1)
       if (aolim < 1.0d0) raolim = 1.0d0 / (1.0d0 - aolim)
       READ_NAMELIST( nmosmt )   !SOFFSMT
       nsmt_roff = itr
       nsmt_soff = itr
       if (itr_roff >= 0) nsmt_roff = itr_roff
       if (itr_soff >= 0) nsmt_soff = itr_soff
       write(jfpar, '(a,2i6)') ' *** [SOFFSMT] passes of the filter on roff, soff: ', &
         &                     nsmt_roff, nsmt_soff
       if (ocplchk) write(jfpar, '(a)') &   !CPLCHK
         & ' *** [CPLCHK] step, ocean area [cm2], sum of flux*area of TWSB, TWEV, TPRC, TSNW, TROF, TSOF [cm3/s]'
       if (osoffmelt) write(jfpar, '(a)') &
         & ' *** [SOFFMELT] solid runoff -> liquid runoff, latent heat taken from the ocean'
       if (ntdim > 2) then
          call stop_cpl('passive tracers (ntdim > 2) are not supported')
       end if
       tmi = dtds * si
       ofirst = .false.
    end if

! *** exchange with the atmosphere (once per time step) ***

    if (cpl_ocn_nstep /= nstpx) then
       call exchange( &
         &              t,      a,     hi,     ti,    hsn,    tsi, &
         &              u,      v )
       nstpx = cpl_ocn_nstep
    end if
    if (.not. orcvd) then
       call stop_cpl('no data have been received from the atmosphere')
    end if

! *** wind stress: T points -> U points ***

    do ij = ijstr, ijend
       tauaox(ij) = 0.25d0 * ( rcv(ij,    itaox) + rcv(ij+le,  itaox) &
         &                   + rcv(ij+ln, itaox) + rcv(ij+lne, itaox) )
       tauaoy(ij) = 0.25d0 * ( rcv(ij,    itaoy) + rcv(ij+le,  itaoy) &
         &                   + rcv(ij+ln, itaoy) + rcv(ij+lne, itaoy) )
       tauaix(ij) = 0.25d0 * ( rcv(ij,    itaix) + rcv(ij+le,  itaix) &
         &                   + rcv(ij+ln, itaix) + rcv(ij+lne, itaix) )
       tauaiy(ij) = 0.25d0 * ( rcv(ij,    itaiy) + rcv(ij+le,  itaiy) &
         &                   + rcv(ij+ln, itaiy) + rcv(ij+lne, itaiy) )
    end do
    call shift_pack_begin
    call shift2( tauaox, tauaoy, nxdim, nydim, 1, -1.0d0, -1, -1)
    call shift2( tauaix, tauaiy, nxdim, nydim, 1, -1.0d0, -1, -1)
    call shift_pack_end
    call shift_unpack(tauaox, 1)
    call shift_unpack(tauaoy, 2)
    call shift_unpack(tauaix, 3)
    call shift_unpack(tauaiy, 4)

! *** runoff (before the heat loop: !SOFFMELT needs the smoothed soff) ***

    do ij = 1, nxydim
       roff(ij) = rcv(ij, itrof)
       soff(ij) = rcv(ij, itsof)
    end do

    !SOFFSMT: spread the liquid and solid runoff
    if (nsmt_roff > 0 .or. nsmt_soff > 0) &
      & call smooth_runoff(roff, soff, nsmt_roff, nsmt_soff)

    !SOFFMELT: latent heat of melting of the solid runoff, taken from the ocean
    qmelt(:) = 0.0d0
    if (osoffmelt) then
       do ij = 1, nxydim
          qmelt(ij) = rhoo * hfus * soff(ij)
       end do
    end if

    !SOFF2ROFF, SOFFMELT: the solid runoff enters the ocean as liquid runoff
    if (osoff2roff .or. osoffmelt) then
       do ij = 1, nxydim
          roff(ij) = roff(ij) + soff(ij)
          soff(ij) = 0.0d0
       end do
    end if

! *** heat, water and ice surface temperature ***

    do ij = 1, nxydim
       aice = 1.0d0 - a(ij, 0)

       ! grid-mean heat fluxes to open water (qtoo) and to ice (qtoi);
       ! a surface type absent in COCO hands its flux to the other one
       qtoo = rcv(ij, itqao)
       qtoi = rcv(ij, itqai)
       if (aice <= epsa) then
          qtoo = qtoo + qtoi
          qtoi = 0.0d0
       else if (a(ij, 0) <= epsa) then
          qtoi = qtoi + qtoo
          qtoo = 0.0d0
       end if
       qtio = rcv(ij, itqio)
       !SOFFMELT: the melting heat is a heat loss of the ocean: to the open
       !          water, or conducted through the ice where there is none
       if (a(ij, 0) > epsa .or. aice <= epsa) then
          qtoo = qtoo + qmelt(ij)
       else
          qtoi = qtoi + qmelt(ij)
          qtio = qtio + qmelt(ij)
       end if
       !AOLIM: move the part of the open-water flux over the missing open water
       !       (1 - aolim - a(0)) to the ice; added to both qai and qii
       if (aolim < 1.0d0 .and. a(ij, 0) > epsa .and. aice > epsa) then
          a0eff = 1.0d0 - aolim
          if (a(ij, 0) < a0eff) then
             ! no division here: the compiler may evaluate it outside the if
             qmove = qtoo * (1.0d0 - a(ij, 0) * raolim)
             qtoo  = qtoo - qmove
             qtoi  = qtoi + qmove
             qtio  = qtio + qmove
          end if
       end if
       if (a(ij, 0) > epsa) then
          ra0 = 1.0d0 / a(ij, 0)
       else
          ra0 = 0.0d0
       end if
       if (aice > epsa) then
          rai = 1.0d0 / aice
       else
          rai = 0.0d0
       end if

       qao(ij)   = qtoo * ra0
       swabs(ij) = rcv(ij, itswa)

       wev(ij)  = rcv(ij, itwev)
       if (aice <= epsa) wev(ij) = wev(ij) + rcv(ij, itwsb)
       prec(ij) = rcv(ij, itprc)
       snow(ij) = rcv(ij, itsnw)

       do l = 1, nic
          qai(ij, l) = qtoi * rai
          qii(ij, l) = qtio * rai   !AOLIM: qtio = TQIO (+ the moved flux)
          wsb(ij, l) = rcv(ij, itwsb) * a(ij, l) * rai
          if (hi(ij, l) > 0.0d0) then
             qio(ij, l) = (t(ij, kstr, 1) - ti(ij, l)) * &
               &          cdi / hi(ij, l) * 2.0d0
          else
             qio(ij, l) = 0.0d0
          end if
          if (aice > epsa) then
             tsi(ij, l) = min(rcv(ij, ittsi), tmelt + tmi - kelvin)
          end if
       end do

       !ICECATFLX: qii(l) proportional to the conductance of category l,
       !           the same surface residual qai - qii for all categories
       if (ocatflx .and. aice > epsa) then
          ckm = 0.0d0
          do l = 1, nic
             ck(l) = 1.0d0 / max(hi(ij, l) / cdi + hsn(ij, l) / cds, catfhmin / cdi)
             ckm = ckm + a(ij, l) * ck(l)
          end do
          ckm = ckm * rai
          do l = 1, nic
             qii(ij, l) = qtio * rai * ck(l) / ckm
             qai(ij, l) = qii(ij, l) + (qtoi - qtio) * rai
          end do
       end if
    end do

    !ICECATFLX: check that the grid means are kept (once)
    if ((ocatflx .or. aolim < 1.0d0 .or. osoffmelt) .and. ocatchk) then
       errmax = 0.0d0
       rmax = 0.0d0
       npts = 0
       nlim = 0
       do ij = ijstr, ijend
          aice = 1.0d0 - a(ij, 0)
          if (aice <= epsa .or. a(ij, 0) <= epsa) cycle
          ! total heat: open water + ice
          errc = abs(sum(a(ij, 1:nic) * qai(ij, 1:nic)) + a(ij, 0) * qao(ij) &
            &        - rcv(ij, itqai) - rcv(ij, itqao) - qmelt(ij))   !SOFFMELT
          errmax = max(errmax, errc / max(abs(rcv(ij, itqai) + rcv(ij, itqao)), 1.0d0))
          ! surface residual of the ice: sum a*(qai - qii) = TQAI - TQIO
          errc = abs(sum(a(ij, 1:nic) * (qai(ij, 1:nic) - qii(ij, 1:nic))) &
            &        - rcv(ij, itqai) + rcv(ij, itqio))
          errmax = max(errmax, errc / max(abs(rcv(ij, itqai) - rcv(ij, itqio)), 1.0d0))
          if (a(ij, 0) < 1.0d0 - aolim) nlim = nlim + 1
          if (abs(rcv(ij, itqio)) > 0.0d0) then
             npts = npts + 1
             rmax = max(rmax, maxval(qii(ij, 1:nic), mask=a(ij, 1:nic) > 0.0d0) &
               &              / (rcv(ij, itqio) / aice))
          end if
       end do
       ! write once, at the first exchange with nonzero conductive fluxes
       if (npts > 0) then
          call rewnml(ifpar, jfpar)
          write(jfpar, '(a,es12.4,a,i8,a,f8.3,a,i8)') &
            & ' *** [ICECATFLX/AOLIM] max relative error of the grid-mean heat and ice surface residual: ', &
            & errmax, ', points: ', npts, ', max qii(k)/TQIO*aice: ', rmax, &
            & ', points limited by aolim: ', nlim
          ocatchk = .false.
       end if
    end if

! *** quantities not provided by the atmosphere ***

    ptop(:) = pref * factm
    dfdu(:) = 0.0d0
    dfbc(:) = 0.0d0
    ft(:, :) = 0.0d0   ! ft(:,1:2) are set in the sea-ice routines

    ssfc(:) = 0.0d0
#ifdef OPT_SRST
    if (nssfc > 0) then
       call tmintp( ssfc, nssfc )
    else
       ssfc(:) = t(:, kstr, 2)
    end if
#endif

    call clcend('SFCFLX')

  end subroutine sfcflx

! *********************************************************************

  subroutine exchange( &
    &                   t,      a,     hi,     ti,    hsn,    tsi, &
    &                   u,      v )

    use cpl_ocn, only: cpl_ocn_put, cpl_ocn_get, &
      &                cpl_ocn_o2a2nd   !O2A2ND
    use ufile
    use bshft
    implicit none

    real(8), intent(in) ::   t(nxydim, nzdim, ntdim)
    real(8), intent(in) ::   a(nxydim, 0:nic),   hi(nxydim, 0:nic)
    real(8), intent(in) ::  ti(nxydim, 0:nic),  hsn(nxydim, 0:nic)
    real(8), intent(in) :: tsi(nxydim, 0:nic)
    real(8), intent(in) ::   u(nxydim, nzdim),    v(nxydim, nzdim)

    real(8) :: work(nxydim, 8)
    real(8), allocatable :: slp(:, :)   !O2A2ND
    real(8) :: aice
    logical :: orecv(nrcv)
    integer :: ij, l, n

! --- ocean state -> atmosphere ---
!     The initial state is put once before the first get (i.e. before
!     the first exchange, see cpl_ocn); afterwards: get, then put.

    work(:, :) = 0.0d0
    do ij = 1, nxydim
       work(ij, 1) = t(ij, kstr, 1)                         ! OSST
       aice = 0.0d0
       do l = 1, nic
          aice = aice + a(ij, l)
          work(ij, 4) = work(ij, 4) + a(ij, l) * hi (ij, l) ! OHI
          work(ij, 5) = work(ij, 5) + a(ij, l) * hsn(ij, l) ! OHSN
          work(ij, 6) = work(ij, 6) + a(ij, l) * ti (ij, l) ! OTICE
          work(ij, 7) = work(ij, 7) + a(ij, l) * tsi(ij, l) ! OTSI
       end do
       work(ij, 3) = aice                                   ! OA
       if (aice > epsa) then
          work(ij, 6) = work(ij, 6) / aice
          work(ij, 7) = work(ij, 7) / aice
       else
          work(ij, 6) = tmi    ! melting point of sea ice [degC]
          work(ij, 7) = tmi
       end if
    end do
    do ij = ijstr, ijend                                    ! OUO, OVO
       ! U points -> T point, in the model grid directions
       work(ij, 2) = 0.25d0 * ( u(ij,    kstr) + u(ij+lw,  kstr) &
         &                    + u(ij+ls, kstr) + u(ij+lsw, kstr) )
       work(ij, 8) = 0.25d0 * ( v(ij,    kstr) + v(ij+lw,  kstr) &
         &                    + v(ij+ls, kstr) + v(ij+lsw, kstr) )
    end do
    if (cpl_ocn_o2a2nd) then   !O2A2ND: slopes of OSST, OUO, OVO (the halo of work(:, 1, 2, 8) is updated)
       allocate(slp(nxydim, 6))
       call o2a_slopes(work(:, 1), work(:, 2), work(:, 8), slp)
    end if
    if (.not. oput0) then
       call put_state
       oput0 = .true.
    end if

! --- atmosphere -> fluxes (kept until the next receive) ---

    do n = 1, nrcv
       call cpl_ocn_get(crcv(n), rcv(:, n), orecv(n))
    end do
    call put_state
    if (any(orecv)) then
       if (.not. all(orecv)) then
          call stop_cpl('only part of the fields were received')
       end if
       orcvd = .true.
       ! halo
       call shift2(rcv(:, itaix), rcv(:, itaiy), nxdim, nydim, 1, -1.0d0, 0, 0)
       call shift2(rcv(:, itaox), rcv(:, itaoy), nxdim, nydim, 1, -1.0d0, 0, 0)
       do n = itqai, nrcv
          call shift1(rcv(:, n), nxdim, nydim, 1, 1.0d0, 0, 0)
       end do
       if (ocplchk) call cplchk_recv   !CPLCHK
    end if

  contains

    subroutine put_state
      call cpl_ocn_put('OSST',  work(:, 1))
      call cpl_ocn_put('OUO',   work(:, 2))
      call cpl_ocn_put('OVO',   work(:, 8))
      call cpl_ocn_put('OA',    work(:, 3))
      call cpl_ocn_put('OHI',   work(:, 4))
      call cpl_ocn_put('OHSN',  work(:, 5))
      call cpl_ocn_put('OTICE', work(:, 6))
      call cpl_ocn_put('OTSI',  work(:, 7))
      if (cpl_ocn_o2a2nd) then   !O2A2ND
         call cpl_ocn_put('OSSTI', slp(:, 1))
         call cpl_ocn_put('OSSTJ', slp(:, 2))
         call cpl_ocn_put('OUOI',  slp(:, 3))
         call cpl_ocn_put('OUOJ',  slp(:, 4))
         call cpl_ocn_put('OVOI',  slp(:, 5))
         call cpl_ocn_put('OVOJ',  slp(:, 6))
      end if
    end subroutine put_state

  end subroutine exchange

! *********************************************************************

  !O2A2ND: limited differences of OSST, OUO, OVO per grid index (i, j) for the 2nd-order
  !        interpolation COCO -> NICAM (o2a_second_order_file of &COUPLINGPARAM; jsp
  !        interpolates f + slp_i*xi + slp_j*eta, where (xi, eta) in [-1/2, 1/2]^2 is
  !        the position in the cell in index space).
  !        Difference: centred if both neighbours are ocean, one-sided if one is, 0 if none.
  !        Limiter (Barth-Jespersen): the values at the 4 corners of the cell stay within the
  !        minimum and maximum of the cell and its ocean neighbours (W, E, S, N), so every
  !        value interpolated to NICAM stays within the range of the COCO values.
  !        The halo of f1..f3 is updated here (f2, f3: components along the grid, sign
  !        changed across the fold of the tripolar grid).
  subroutine o2a_slopes(f1, f2, f3, slp)
    use zocdim, only: istr, iend, jstr, jend
    use zocmsk, only: amskt
    use bshft
    implicit none
    real(8), intent(inout) :: f1(nxydim), f2(nxydim), f3(nxydim)
    real(8), intent(out)   :: slp(nxydim, 6)
    integer :: i, j, ij

    if (.not. allocated(o2amsk)) then
       allocate(o2amsk(nxydim))
       o2amsk(:) = 0.0d0
       do j = jstr, jend
          do i = istr, iend
             ij = i + (j - 1) * nxdim
             if (amskt(ij, kstr) > 0.0d0) o2amsk(ij) = 1.0d0
          end do
       end do
       call shift1(o2amsk, nxdim, nydim, 1, 1.0d0, 0, 0)
    end if

    call shift1(f1, nxdim, nydim, 1, 1.0d0, 0, 0)
    call shift2(f2, f3, nxdim, nydim, 1, -1.0d0, 0, 0)
    slp(:, :) = 0.0d0
    call limited_slope(f1, slp(:, 1), slp(:, 2))
    call limited_slope(f2, slp(:, 3), slp(:, 4))
    call limited_slope(f3, slp(:, 5), slp(:, 6))

  contains

    subroutine limited_slope(f, si, sj)
      real(8), intent(in)    :: f(nxydim)
      real(8), intent(inout) :: si(nxydim), sj(nxydim)
      real(8) :: fc, me, mw, mn, ms, di, dj, fmax, fmin, dmax, phi
      integer :: i, j, ij

      do j = jstr, jend
         do i = istr, iend
            ij = i + (j - 1) * nxdim
            if (o2amsk(ij) <= 0.0d0) cycle
            fc = f(ij)
            me = o2amsk(ij+le)
            mw = o2amsk(ij+lw)
            mn = o2amsk(ij+ln)
            ms = o2amsk(ij+ls)
            di = me * (f(ij+le) - fc) + mw * (fc - f(ij+lw))
            dj = mn * (f(ij+ln) - fc) + ms * (fc - f(ij+ls))
            if (me + mw > 1.5d0) di = 0.5d0 * di
            if (mn + ms > 1.5d0) dj = 0.5d0 * dj
            fmax = fc
            fmin = fc
            if (me > 0.5d0) then
               fmax = max(fmax, f(ij+le))
               fmin = min(fmin, f(ij+le))
            end if
            if (mw > 0.5d0) then
               fmax = max(fmax, f(ij+lw))
               fmin = min(fmin, f(ij+lw))
            end if
            if (mn > 0.5d0) then
               fmax = max(fmax, f(ij+ln))
               fmin = min(fmin, f(ij+ln))
            end if
            if (ms > 0.5d0) then
               fmax = max(fmax, f(ij+ls))
               fmin = min(fmin, f(ij+ls))
            end if
            ! largest excursion of the linear function in the cell (at a corner)
            dmax = 0.5d0 * (abs(di) + abs(dj))
            phi  = min(1.0d0, min(fmax - fc, fc - fmin) / max(dmax, 1.0d-30))
            si(ij) = phi * di
            sj(ij) = phi * dj
         end do
      end do

    end subroutine limited_slope

  end subroutine o2a_slopes

! *********************************************************************

  !SOFFSMT: 9-point filter applied n1, n2 times to q1, q2 (grid-mean fluxes at
  !         T points, roff and soff).  Each ocean point distributes q*area to the
  !         ocean points of its 3x3 stencil in proportion to their areas; mass
  !         q*area is moved only between ocean T points, so the global sum of
  !         q*area over the ocean is kept.  One shift2 (halo exchange) per pass
  subroutine smooth_runoff(q1, q2, n1, n2)
    use zocdim, only: istr, iend, jstr, jend, lnw, lse, mpi_comm_ogcm
    use zocgrd, only: dx, dy, hxt, hyt
    use zocmsk, only: amskt
    use ufile
    use bshft
    implicit none
#include "mpif.h"
    real(8), intent(inout) :: q1(nxydim), q2(nxydim)
    integer, intent(in)    :: n1, n2   !! passes for q1, q2
    real(8) :: sq1(nxydim), sq2(nxydim), qn1(nxydim), qn2(nxydim), wsum
    real(8) :: ahalo(nxydim)
    real(8) :: lsum(4), gsum(4), lmax(4), gmax(4)
    integer :: i, j, ij, it, ierr, ifpar, jfpar

    if (osmtini) then
       allocate(smtarea(nxydim), smtrw(nxydim))
       smtarea(:) = 0.0d0
       smtrw(:)   = 0.0d0
       ! ocean cell area (0 on land), with the halo
       do j = jstr, jend
          do i = istr, iend
             ij = i + (j - 1) * nxdim
             if (amskt(ij, kstr) <= 0.0d0) cycle
             smtarea(ij) = dx * dy(ij) * hxt(ij) * hyt(ij)
          end do
       end do
       ahalo(:) = smtarea(:)
       call shift1(ahalo, nxdim, nydim, 1, 1.0d0, 0, 0)
       ! 1 / (sum of the ocean areas in the 3x3 stencil)
       do j = jstr, jend
          do i = istr, iend
             ij = i + (j - 1) * nxdim
             if (smtarea(ij) <= 0.0d0) cycle
             wsum = ahalo(ij) + ahalo(ij+le) + ahalo(ij+lw) + ahalo(ij+ln) + ahalo(ij+ls) &
               &  + ahalo(ij+lne) + ahalo(ij+lnw) + ahalo(ij+lse) + ahalo(ij+lsw)
             smtrw(ij) = 1.0d0 / wsum   ! wsum >= own area at an ocean point
          end do
       end do
       osmtini = .false.
    end if

    lsum(:) = 0.0d0
    lmax(:) = 0.0d0
    do j = jstr, jend
       do i = istr, iend
          ij = i + (j - 1) * nxdim
          lsum(1) = lsum(1) + q1(ij) * smtarea(ij)
          lsum(3) = lsum(3) + q2(ij) * smtarea(ij)
          if (smtarea(ij) > 0.0d0) then
             lmax(1) = max(lmax(1), abs(q1(ij)))
             lmax(3) = max(lmax(3), abs(q2(ij)))
          end if
       end do
    end do

    do it = 1, max(n1, n2)
       ! mass per unit weight of each ocean source point (0 on land)
       sq1(:) = 0.0d0
       sq2(:) = 0.0d0
       do j = jstr, jend
          do i = istr, iend
             ij = i + (j - 1) * nxdim
             sq1(ij) = q1(ij) * smtarea(ij) * smtrw(ij)
             sq2(ij) = q2(ij) * smtarea(ij) * smtrw(ij)
          end do
       end do
       call shift2(sq1, sq2, nxdim, nydim, 1, 1.0d0, 0, 0)
       ! gather at each ocean target point
       qn1(:) = q1(:)
       qn2(:) = q2(:)
       do j = jstr, jend
          do i = istr, iend
             ij = i + (j - 1) * nxdim
             if (smtarea(ij) <= 0.0d0) cycle
             ! received mass / own area = sum over the stencil of mass/(stencil area)
             qn1(ij) = sq1(ij) + sq1(ij+le) + sq1(ij+lw) + sq1(ij+ln) + sq1(ij+ls) &
               &     + sq1(ij+lne) + sq1(ij+lnw) + sq1(ij+lse) + sq1(ij+lsw)
             qn2(ij) = sq2(ij) + sq2(ij+le) + sq2(ij+lw) + sq2(ij+ln) + sq2(ij+ls) &
               &     + sq2(ij+lne) + sq2(ij+lnw) + sq2(ij+lse) + sq2(ij+lsw)
          end do
       end do
       if (it <= n1) q1(:) = qn1(:)
       if (it <= n2) q2(:) = qn2(:)
    end do
    call shift2(q1, q2, nxdim, nydim, 1, 1.0d0, 0, 0)

    if (osmtchk) then
       do j = jstr, jend
          do i = istr, iend
             ij = i + (j - 1) * nxdim
             lsum(2) = lsum(2) + q1(ij) * smtarea(ij)
             lsum(4) = lsum(4) + q2(ij) * smtarea(ij)
             if (smtarea(ij) > 0.0d0) then
                lmax(2) = max(lmax(2), abs(q1(ij)))
                lmax(4) = max(lmax(4), abs(q2(ij)))
             end if
          end do
       end do
       call mpi_allreduce(lsum, gsum, 4, mpi_real8, mpi_sum, mpi_comm_ogcm, ierr)
       call mpi_allreduce(lmax, gmax, 4, mpi_real8, mpi_max, mpi_comm_ogcm, ierr)
       if (gsum(1) /= 0.0d0 .and. gsum(3) /= 0.0d0) then
          call rewnml(ifpar, jfpar)
          write(jfpar, '(a,i3,a,2es14.6,a,es10.2,a,2es11.3)') &
            & ' *** [SOFFSMT] itr = ', n1, ', ROFF global sum*area before/after [cm3/s]: ', &
            & gsum(1), gsum(2), ', relative error: ', abs(gsum(2) - gsum(1)) / abs(gsum(1)), &
            & ', max before/after [cm/s]: ', gmax(1), gmax(2)
          write(jfpar, '(a,i3,a,2es14.6,a,es10.2,a,2es11.3)') &
            & ' *** [SOFFSMT] itr = ', n2, ', SOFF global sum*area before/after [cm3/s]: ', &
            & gsum(3), gsum(4), ', relative error: ', abs(gsum(4) - gsum(3)) / abs(gsum(3)), &
            & ', max before/after [cm/s]: ', gmax(3), gmax(4)
          osmtchk = .false.
       end if
    end if
  end subroutine smooth_runoff

! *********************************************************************
!CPLCHK: global sums of the received water fluxes * ocean cell area [cm3/s], to be
!        compared with what NICAM gives (NICAM: &NM_OCEAN_COCO OCN_CPLCHK=.true., msg '[CPLCHK]')

  subroutine cplchk_recv
    use zocdim, only: istr, iend, jstr, jend, mpi_comm_ogcm
    use zocgrd, only: dx, dy, hxt, hyt
    use zocmsk, only: amskt
    use cpl_ocn, only: cpl_ocn_nstep
    use ufile
    implicit none
#include "mpif.h"
    real(8) :: lsum(7), gsum(7)
    integer :: i, j, ij, n, ierr, ifpar, jfpar

    if (.not. allocated(chkarea)) then
       allocate(chkarea(nxydim))
       chkarea(:) = 0.0d0
       ! ocean cell area (0 on land and in the halo)
       do j = jstr, jend
          do i = istr, iend
             ij = i + (j - 1) * nxdim
             if (amskt(ij, kstr) <= 0.0d0) cycle
             chkarea(ij) = dx * dy(ij) * hxt(ij) * hyt(ij)
          end do
       end do
    end if

    lsum(:) = 0.0d0
    do ij = 1, nxydim
       lsum(1) = lsum(1) + chkarea(ij)
    end do
    do n = itwsb, itsof
       do ij = 1, nxydim
          lsum(n-itwsb+2) = lsum(n-itwsb+2) + rcv(ij, n) * chkarea(ij)
       end do
    end do
    call mpi_allreduce(lsum, gsum, 7, mpi_real8, mpi_sum, mpi_comm_ogcm, ierr)
    call rewnml(ifpar, jfpar)
    ! step, ocean area [cm2], TWSB, TWEV, TPRC, TSNW, TROF, TSOF [cm3/s]
    write(jfpar, '(a,i10,7es25.16e3)') ' *** [CPLCHK] ', cpl_ocn_nstep, gsum(:)
  end subroutine cplchk_recv

  subroutine stop_cpl(msg)
    implicit none
#include "mpif.h"
    character(len=*), intent(in) :: msg
    integer :: ierr
    write(*, *) '### sfcng.CPL: ', msg
    call mpi_abort(mpi_comm_world, 1, ierr)
  end subroutine stop_cpl

end module sfcng
