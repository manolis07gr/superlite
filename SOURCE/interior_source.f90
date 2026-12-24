!This file is part of SuperLite. SuperLite is released under the terms of the GNU GPLv3, see COPYING.
!Copyright (c) 2023 Gururaj A. Wagle.  All rights reserved.
subroutine interior_source!(it)

  use randommod
  use sourcemod
  use miscmod
  use groupmod
  use gridmod
  use totalsmod
  use particlemod
  use physconstmod
  use inputparmod
  use countersmod
  use nltextrmod
  use fluxmod, only:flx_lemt,flx_cellem
  use nxemitmod, only:nx_linees,nx_ilem
  use shockciemod, only:shc_on,shc_sample,shc_tmin,shc_tmax
  use xraysrcmod, only:xs_on,xs_px,xs_sample,xs_q

  implicit none
  ! integer, intent(in) :: it !experimental iterative approach
!##################################################
!This subroutine instantiates new volume (cell) particle properties.
!Composed of thermal source particle loop.
!##################################################
  integer :: i,j,k,ipart,ivac,ig,ii,iig
  integer :: nhere,iimpi,nemit
  integer*8,allocatable :: nvacantall(:)
  real*8 :: pwr
  real*8 :: r1, r2, r3, uul, uur, uumax, wxr, qxr
  real*8 :: om0, mu0, x0, ep0, wl0, mues, wtb, wsh
  real*8 :: denom2,x1,x2
!-- neighbor emit values (for source tilting)
  integer :: icnb(6)
!-- jrad for sampling !experimental iterative approach
  ! real*8,dimension(grd_ncell) :: jradsum
  ! real*8,dimension(grp_ng) :: wlm,dwl
!
  real*8 :: emitprob(grp_ng)
  real*8 :: tradinv
  logical :: lrad
!-- lumg source: emission with the local emissivity (macro-atom with NLTE H)
  integer :: kind,idx,ntry
  real*8 :: wlc,thelp
  logical :: lxr,lrel,lnt
  type(packet),pointer :: ptcl
!-- statement functions
  integer :: l
  real*8 :: dx
  dx(l) = grd_xarr(l+1) - grd_xarr(l)

!-- shortcut
  pwr = in_srcepwr

  x1=grp_wlinv(grp_ng+1)
  x2=grp_wlinv(1)

  allocate(nvacantall(size(src_nvacantall)))

!-- Thermal volume particle instantiation: loop
  ! jradsum = 0.d0 !experimental iterative approach
  ! do i=1,grp_ng
  !   dwl(i) = grp_wl(i+1) - grp_wl(i)
  !   wlm(i) = 0.5d0*(grp_wl(i+1) + grp_wl(i))
  ! enddo !i
  ipart = src_nsurf
  iimpi = -1
  nvacantall = src_nvacantall
  do k=1,grd_nz
  do j=1,grd_ny
  do i=1,grd_nx
     l = grd_icell(i,j,k)
     ! jradsum(l) = pc_c*sum(grd_jrad(:,l)*dwl(:)/wlm(:)**2) !experimental iterative approach
     call sourcenumbers_roundrobin_limit(iimpi,nvacantall, &
        grd_emit(l)**pwr,grd_nvol(l),nemit,nhere)
     if(nhere<1) cycle
!-- integrate planck function over each group
     tradinv = 1d0/grd_radtemp(l)
     if(tradinv/=tradinv) stop "initial_particles: tradinv NaN"
     call specintv(tradinv,grp_ng,emitprob)
!-- use this instead of blackbody distribution for emissivity based wavelength distribution (experimental)
     ! emitprob = emitprob + (grd_emiss(:,l)*dwl*pc_c/wlm**2) &
     !              /sum(grd_emiss(:,l)*dwl*pc_c/wlm**2)
     emitprob = emitprob/sum(emitprob)

!
!-- neighbors
     icnb(1) = grd_icell(max(i-1,1),j,k)      !left neighbor
     icnb(2) = grd_icell(min(i+1,grd_nx),j,k) !right neighbor
     icnb(3) = grd_icell(i,max(j-1,1),k)      !left neighbor
     icnb(4) = grd_icell(i,min(j+1,grd_ny),k) !right neighbor
     icnb(5) = grd_icell(i,j,max(k-1,1))      !left neighbor
     icnb(6) = grd_icell(i,j,min(k+1,grd_nz)) !right neighbor
!
!
  do ii=1,nhere
     ipart = ipart + 1
     ivac = src_ivacant(ipart)
     ptcl => prt_particles(ivac)
     ptcl%est = 0

!-- setting particle index to not vacant
     prt_isvacant(ivac) = .false.

!-- lumg source: thermal energy of the gas, emitted isotropically from a
!-- uniform position in the cell with the local emissivity
     if(in_srctype=='lumg') then
!-- X-rays of wind shocks (xraysrcmod), their share of the cell's emission
!-- (drawn with probability q >= in_xray_q, weighted p/q, the others
!-- (1-p)/(1-q))
        lxr = .false.
        wxr = 1d0
        if(xs_on) then
           if(xs_px(l)>0d0) then
              qxr = max(xs_px(l),min(xs_q,0.5d0))
              call rnd_r(r1,rnd_state)
              lxr = r1<qxr
              if(lxr) then
                 wxr = xs_px(l)/qxr
              else
                 wxr = (1d0-xs_px(l))/(1d0-qxr)
              endif
           endif
        endif
!-- (the share in_lumg_rad of stored radiation released by diffusion, not
!-- deposited in the gas: a Planck spectrum at the cell's radiation
!-- temperature; te_update leaves it out of the heating)
        lrad = .false.
        if(.not.lxr .and. src_tsh(l)<=0d0 .and. in_lumg_rad>0d0) then
           call rnd_r(r1,rnd_state)
           lrad = r1<in_lumg_rad
        endif
        wtb = wxr
        if(lxr) then
           call rnd_r(r1,rnd_state)
           call rnd_r(r2,rnd_state)
           call rnd_r(r3,rnd_state)
           call xs_sample(l,r1,r2,r3,wlc)
           kind = em_line  !wavelength set
        elseif(lrad) then
           wlc = pc_h*pc_c/(planck_x(rnd_state)*pc_kb*grd_radtemp(l))
           kind = em_line  !wavelength set
        elseif(src_tsh(l)>0d0) then
!-- shock cell: radiatively cooling post-shock gas, T uniform between the gas
!-- temperature and the post-shock temperature; the CIE spectrum at T
!-- (shockciemod) within its table, bremsstrahlung shape otherwise
           call rnd_r(r1,rnd_state)
           thelp = 1d0/grd_tempinv(l)
           thelp = thelp + r1*max(0d0,min(src_tsh(l),in_shock_tmax) - thelp)
           call rnd_r(r1,rnd_state)
           if(shc_on .and. thelp>=shc_tmin() .and. thelp<=shc_tmax()) then
              call rnd_r(r2,rnd_state)
              call rnd_r(r3,rnd_state)
              call shc_sample(l,thelp,r1,r2,r3,wlc,wsh)
!-- (in_shock_hfrac: the weight of the hard-band mixture)
              wtb = wtb*wsh
           else
              wlc = pc_h*pc_c/(-log(max(r1,1d-300))*pc_kb*thelp)
           endif
           kind = em_line  !not thermal: wavelength set
        elseif(nxt_on) then
!-- (time-dependent NLTE: the share nxt_prel released by the recombining gas
!-- activates the macro-atom in a state that empties)
           lrel = .false.
           if(nxt_dtinv>0d0) then
              if(nxt_prel(l)>0d0) then
                 call rnd_r(r1,rnd_state)
                 lrel = r1<nxt_prel(l)
              endif
           endif
!-- (the share in_nt_lumg deposited by fast electrons: heat, ionization or
!-- excitation by the Spencer-Fano shares of the cell)
           lnt = .false.
           if(.not.lrel .and. in_nt_lumg>0d0) then
              call rnd_r(r1,rnd_state)
              lnt = r1<in_nt_lumg/(1d0 - in_lumg_rad)
           endif
           if(lrel) then
              call nxt_activate_rel(l,rnd_state,kind,idx,wlc,wtb)
           elseif(lnt) then
              call nxt_nonthermal(l,rnd_state,kind,idx,wlc,wtb)
           else
              call nxt_kpacket(l,rnd_state,kind,idx,wlc,wtb)
!-- (in_lumg_thermal) an outcome through a macro-atom chain that ends in the
!-- thermal pool is drawn again: the source is the cell's emission
              ntry = 0
              do while(kind==em_kill .and. ntry<1000)
                 call nxt_kpacket(l,rnd_state,kind,idx,wlc,wtb)
                 ntry = ntry + 1
              enddo
              if(kind==em_kill) kind = em_thermal
           endif
!-- (a line photon scattered by an electron in its resonance zone; the
!-- direction is isotropic anyway)
           if(kind==em_line) call nx_linees(kind,idx,l,rnd_state,mues,wlc)
        else
           kind = em_thermal
        endif
        if(kind==em_thermal) then
           call rnd_r(r1,rnd_state)
           ig = emitgroup(r1,l)
           call rnd_r(r1,rnd_state)
           wlc = 1d0/((1d0-r1)*grp_wlinv(ig)+r1*grp_wlinv(ig+1))
        endif
        wlc = min(max(wlc,grp_wl(1)),grp_wl(grp_ng+1)*(1d0-1d-12))
        ptcl%wl = wlc
        if(src_tsh(l)>0d0 .or. lxr .or. lrad) then
           ptcl%em = 6
        elseif(nxt_on) then
           ptcl%em = nxt_emcode(kind,idx)
        else
           ptcl%em = 2
        endif
        ptcl%lem = 0
        if(nxt_on .and. ptcl%em/=6) ptcl%lem = nxt_emline(kind,idx)
        ptcl%icem = 0
        if(nxt_emloc(ptcl%em)) ptcl%icem = l
        ptcl%ilem = 0
        if(nxt_on .and. ptcl%em/=6) ptcl%ilem = nx_ilem(kind,idx,wlc)
        if(nxt_on .and. ptcl%em/=6 .and. nxt_esrates) then
           if(kind==em_lines) ptcl%est = 1
        endif
        ep0 = grd_emit(l)/dble(nemit)*wtb
        ptcl%e = ep0
        ptcl%e0 = ep0
!-- (SL_EMION) line emission of the source, per line
        if(ptcl%lem>0 .and. allocated(flx_lemt)) flx_lemt(ptcl%lem) = flx_lemt(ptcl%lem) + ep0
!-- (SL_CELLEM) the source's emission per cell (comoving)
        if(flx_cellem) then
           if(ptcl%em==6) then
              call nxt_cemit(l,0,1,ep0,wlc)
           else
              call nxt_cemit(l,kind,1,ep0,wlc)
           endif
        endif
        call rnd_r(r1,rnd_state)
        ptcl%mu = 1d0-2d0*r1
        call rnd_r(r1,rnd_state)
        ptcl%om = pc_pi2*r1
        call rnd_r(r1,rnd_state)
        ptcl%x = (r1*grd_xarr(i+1)**3+(1d0-r1)*grd_xarr(i)**3)**(1d0/3d0)
        ptcl%y = grd_yarr(1)
        ptcl%z = grd_zarr(1)
        cycle
     endif
!-- calculating wavelength
     denom2 = 0d0
     call rnd_r(r1,rnd_state)
     ! if(it>1) r1 = r1*jradsum(l) !experimental iterative approach
     do ig = 1, grp_ng
        iig = ig ! This is correct
        if (r1>=denom2.and.r1<denom2+emitprob(ig)) exit
        denom2 = denom2+emitprob(ig)
     enddo
!-- use this for experimental iterative approach
     ! do ig = 1, grp_ng
     !   iig = ig
     !   if(it==1) then
     !-- Blackbody
     !     if(r1>=denom2.and.r1<denom2 + specarr(ig)) exit
     !     denom2 = denom2 + specarr(ig)
     !   else
     !-- Jrad estimator for iteration
     !     if(r1>=denom2.and.r1<denom2 + &
     !      pc_c*grd_jrad(ig,l)*dwl(ig)/wlm(ig)**2) exit
     !      denom2 = denom2 + pc_c*grd_jrad(ig,l)*dwl(ig)/wlm(ig)**2
     !     endif
     ! enddo
     call rnd_r(r1,rnd_state)
     wl0 = 1d0/((1d0-r1)*grp_wlinv(iig)+r1*grp_wlinv(iig+1))
     ptcl%wl = wl0
!-- calculating particle energy
     ep0 = grd_emit(l)/dble(nemit)
     ptcl%e = ep0
     ptcl%e0 = ep0

!-- calculating direction cosine (comoving)
     call rnd_r(r1,rnd_state)
     mu0 = sqrt(r1) !for surface source
     ! mu0 = 1d0-2d0*r1 !for volume source
     ptcl%mu = mu0
!-- sampling azimuthal angle of direction
     call rnd_r(r1,rnd_state)
     om0 = pc_pi2*r1
     ptcl%om = om0

!
!-- x position:
     select case(grd_igeom)
!
!-- 1-D spherical
     case(11)
!-- source tilting in x
        r3 = 0d0
        r2 = 1d0
        uul = .5d0*(grd_emit(icnb(1)) + grd_emit(l))
        uur = .5d0*(grd_emit(icnb(2)) + grd_emit(l))
        uumax = max(uul,uur)
        uul = uul/uumax
        uur = uur/uumax
        do while (r2 > r3)
           call rnd_r(r1,rnd_state)
           x0 = (r1*grd_xarr(i+1)**3+(1.0-r1)*grd_xarr(i)**3)**(1.0/3.0)
           r3 = (x0-grd_xarr(i))/dx(i)
           r3 = r3*uur+(1.0-r3)*uul
           call rnd_r(r2,rnd_state)
        enddo
        ptcl%x = x0
     endselect
!-- y,z position
        ptcl%y = grd_yarr(1)
        ptcl%z = grd_zarr(1)

  enddo !ipart
!
  enddo !i
  enddo !j
  enddo !k
  if(ipart/=src_nnew) stop 'interior_source: n/=nnew'

  call counterreg(ct_npcreate, src_nnew)
!
contains
!
  function planck_x(st) result(x)
!-- h nu/kT of a photon of a Planck spectrum: x^3/(e^x - 1) = sum over l
!-- of x^3 e^(-l x), the term l with weight l^-4 (90/pi^4 normalized), then
!-- x a gamma(4) deviate over l (Carter & Cashwell 1975)
    type(rnd_t),intent(inout) :: st
    real*8 :: x,ra,rb,sm
    integer :: ll
    call rnd_r(ra,st)
    ra = ra*pc_pi**4/90d0
    sm = 0d0
    do ll=1,1000
       sm = sm + 1d0/dble(ll)**4
       if(sm >= ra) exit
    enddo
    call rnd_r(rb,st)
    x = rb
    call rnd_r(rb,st)
    x = x*rb
    call rnd_r(rb,st)
    x = x*rb
    call rnd_r(rb,st)
    x = x*rb
    x = -log(max(x,1d-300))/dble(min(ll,1000))
  end function planck_x
end subroutine interior_source
! vim: fdm=marker
