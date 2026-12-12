!This file is part of SuperLite. SuperLite is released under the terms of the GNU GPLv3, see COPYING.
!Copyright (c) 2023 Gururaj A. Wagle.  All rights reserved.
subroutine sourceenergy

  use gridmod
  use sourcemod
  use totalsmod
  use physconstmod
  use inputparmod
  use groupmod
  use nltextrmod, only:nxt_on,nxt_dtinv,nxt_release,nxt_erel,nxt_prel,nxt_kemis,nxt_tabs,nxt_pkill,nxt_fhot, &
       nxt_tsolve
  use xraysrcmod, only:xs_on,xs_pow,xs_px
  use mpimod, only:lmpi0
  implicit none
!##################################################
!This subroutine computes the distribution of source particles
!A fraction of the source particle number src_ns is given
!to each cell based on the amount of energy emitted by the cell.
!##################################################
  integer :: i
  real*8 :: help,emis,dr,wsum,psum,w,ta,ts,pesc,taus,tk,wlm,x
  real*8,allocatable :: taua(:),cap(:),pabs(:)
  logical,allocatable :: hot(:),thz(:)
  integer :: j
  real*8 :: r1,r2,r3,r4,r5
  real*8 :: excess,ehot,fsc
  real*8,save :: hnet = -1d0
  logical,save :: ltsset = .false.
  integer :: ig,k,ios
  ! real*8,dimension(grd_ncell) :: P_adia
  ! real*8,dimension(grp_ng) :: wlm,dwl

! Calculating fictitious emission energy per cell
!-- thermal source
  grd_emit = 0.d0
  if(in_srctype=='lumg') then
!-- energy injected where the luminosity of the input model grows outward
!-- (shock dissipation, cooling, diffusion from the interior); grd_lum(i) is
!-- L at the inner edge of cell i and in_L_bol the emergent luminosity.  The
!-- luminosity entering at the inner boundary is a boundary source.
     do i=1,grd_ncell-1
        grd_emit(i) = max(0d0, grd_lum(i+1) - grd_lum(i))
     enddo
     grd_emit(grd_ncell) = max(0d0, in_L_bol - grd_lum(grd_ncell))
!-- a difference of in_L_bol and the input's outer L below 1e-4 is rounding
!-- (it would heat the outermost, often near-empty cell)
     if(grd_emit(grd_ncell) < 1d-4*in_L_bol) grd_emit(grd_ncell) = 0d0
!-- (a larger difference is injected in the outermost cell: almost always an
!-- in_L_bol that was changed without rescaling the lum column)
     if(grd_emit(grd_ncell) > 1d-2*in_L_bol) then
        if(lmpi0) write(0,'(1x,a,f6.3,a)') &
           'sourceenergy: a share', grd_emit(grd_ncell)/in_L_bol, &
           ' of in_L_bol (above the lum column) goes into the outermost cell'
        if(.not.in_lumg_outer) stop 'sourceenergy: in_L_bol exceeds the lum column'// &
           ' (rescale the column, or set in_lumg_outer = t)'
     endif
     tot_esurf = max(0d0, grd_lum(1))
     help = sum(grd_emit) + tot_esurf
     if(help<=0d0) stop 'sourceenergy: lumg source needs a lum column'
     grd_emit = grd_emit*in_L_bol/help
     tot_esurf = tot_esurf*in_L_bol/help
!-- (in_lumg_thermal) T held fixed as in CMFGEN: each cell emits its thermal
!-- emissivity at its T (all k-packet channels: the LTE opacities, NLTE
!-- recombination, collisional cooling, lines in super-levels) times its
!-- clump volume, not normalized; the absorbed thermal energy is lost
!-- (nxt_kkill).  The inner boundary keeps the luminosity of the input model.
     if(in_lumg_thermal) then
!-- each cell emits its emissivity and every thermal absorption is lost
!-- (nxt_pkill = 1).  Cells from which this emission cannot escape get no
!-- packets: the emission-weighted escape probability through the cells
!-- outside, exp(-tau_eff) per group with tau_eff = sqrt(tau_a (tau_a +
!-- tau_es)) (absorption, electron scattering), below 1e-6 (they would only be
!-- absorbed, and their populations are held by local detailed balance).
        allocate(taua(grp_ng))
        taua = 0d0
        taus = 0d0
        do i=grd_ncell,1,-1
           dr = grd_xarr(i+1) - grd_xarr(i)
           emis = nxt_kemis(i)*grd_vol(i)*grd_fcl(i)
           wsum = 0d0
           psum = 0d0
           tk = 1d0/grd_tempinv(i)
           do ig=1,grp_ng
              wlm = sqrt(grp_wl(ig)*grp_wl(ig+1))
              x = pc_h*pc_c/(wlm*pc_kb*tk)
              w = 0d0
              if(x<700d0) w = (grp_wl(ig+1)-grp_wl(ig))/wlm**5/(exp(x)-1d0)*grd_capemit(ig,i)
              ta = taua(ig) + 0.5d0*grd_cap(ig,i)*dr
              ts = taus + 0.5d0*grd_sig(i)*dr
              wsum = wsum + w
              psum = psum + w*exp(-min(sqrt(ta*(ta+ts)),700d0))
           enddo
           pesc = 0d0
           if(wsum>0d0) pesc = psum/wsum
           grd_emit(i) = emis
           if(pesc<1d-6) grd_emit(i) = 0d0
           do ig=1,grp_ng
              taua(ig) = taua(ig) + grd_cap(ig,i)*dr
           enddo
           taus = taus + grd_sig(i)*dr
        enddo
        deallocate(taua)
        nxt_pkill = 1d0
        tot_esurf = 0d0
     endif
!-- (in_lumg_tkill) hybrid: cells at least in_lumg_tkill hot that are not
!-- thermalized (escape probability above 1e-6, as for in_lumg_thermal) lose
!-- their thermal absorption (T fixed as in CMFGEN: a hot thin layer cannot
!-- turn the flux that crosses it into its own hot spectrum) and inject their
!-- own share of the luminosity (their lumg injection, capped at their thermal
!-- emissivity) in their thermal spectrum; the absorption they lose (the tally
!-- of the last iteration, averaged with the earlier estimate) is injected by
!-- the other cells, so that the escaping luminosity stays L_bol.  Every other
!-- cell keeps the lumg injection, capped at its thermal emissivity, the
!-- excess going to the nearest cells inward with capacity left (the dense
!-- shell).  (Before: the hot cells emitted their full thermal emissivity and
!-- the others the rest of L_bol; in model A two thin 35-50 kK layers have
!-- 1.5 L_bol of emissivity, so they emitted everything, 23% more than L_bol
!-- escaped, and the spectrum was a 35-50 kK one: twice CMFGEN's 1000-2000 A,
!-- 10-15% too little in the optical.)
     if(in_lumg_tkill>0d0) then
        allocate(taua(grp_ng),cap(grd_ncell),hot(grd_ncell),thz(grd_ncell),pabs(grd_ncell))
        taua = 0d0
        taus = 0d0
        do i=grd_ncell,1,-1
           dr = grd_xarr(i+1) - grd_xarr(i)
           cap(i) = nxt_kemis(i)*grd_vol(i)*grd_fcl(i)
           tk = 1d0/grd_tempinv(i)
           wsum = 0d0
           psum = 0d0
           do ig=1,grp_ng
              wlm = sqrt(grp_wl(ig)*grp_wl(ig+1))
              x = pc_h*pc_c/(wlm*pc_kb*tk)
              w = 0d0
              if(x<700d0) w = (grp_wl(ig+1)-grp_wl(ig))/wlm**5/(exp(x)-1d0)*grd_capemit(ig,i)
              ta = taua(ig) + 0.5d0*grd_cap(ig,i)*dr
              ts = taus + 0.5d0*grd_sig(i)*dr
              wsum = wsum + w
              psum = psum + w*exp(-min(sqrt(ta*(ta+ts)),700d0))
           enddo
           pesc = 0d0
           if(wsum>0d0) pesc = psum/wsum
           hot(i) = tk>=in_lumg_tkill .and. pesc>=1d-6
           thz(i) = pesc<1d-6
           do ig=1,grp_ng
              taua(ig) = taua(ig) + grd_cap(ig,i)*dr
           enddo
           taus = taus + grd_sig(i)*dr
        enddo
        ehot = 0d0
        do i=1,grd_ncell
           if(hot(i)) ehot = ehot + nxt_tabs(i)
        enddo
!-- (no estimate yet, or none but the zero of the first iteration, whose
!-- tally is empty: take the tally itself)
!-- (a warm start takes the estimate of the run that wrote its state,
!-- output.lumg_hnet next to in_nltex_init: without it the first iteration
!-- of every restart injects too little)
        if(hnet<0d0 .and. trim(in_nltex_init)/='none') then
           k = index(in_nltex_init,'/',back=.true.)
           open(97,file=in_nltex_init(1:k)//'output.lumg_hnet',status='old',action='read',iostat=ios)
           if(ios==0) then
              read(97,*,iostat=ios) help
              if(ios==0 .and. help>0d0) hnet = help
              close(97)
              if(lmpi0 .and. hnet>0d0) write(6,'(1x,a,es10.3)') 'lumg hybrid: absorption lost of the warm start',hnet
           endif
        endif
        if(hnet<=0d0) then
           hnet = ehot
        elseif(ehot>0d0) then
!-- (the first iteration has no tally: keep the estimate)
           hnet = 0.5d0*(hnet + ehot)
        endif
        help = sum(grd_emit) + tot_esurf
        if(help>0d0) then
           fsc = (in_L_bol + max(hnet,0d0))/in_L_bol
           grd_emit = grd_emit*fsc
           tot_esurf = tot_esurf*fsc
        endif
        excess = 0d0
        do i=grd_ncell,1,-1
           if(hot(i)) then
              nxt_pkill(i) = 1d0
           else
              nxt_pkill(i) = 0d0
           endif
           grd_emit(i) = grd_emit(i) + excess
           excess = 0d0
           if(grd_emit(i)>cap(i)) then
              excess = grd_emit(i) - cap(i)
              grd_emit(i) = cap(i)
           endif
        enddo
!-- (what reaches the inner boundary stays in the innermost cell)
        if(excess>0d0) grd_emit(1) = grd_emit(1) + excess
!-- (in_lumg_tsolve_cut) the cells with T_e from the thermal balance,
!-- chosen once, at the input T: an injection, but below the cut share of
!-- their thermal emissivity
        if(in_lumg_tsolve_cut>0d0 .and. .not.ltsset) then
           ltsset = .true.
           do i=1,grd_ncell
              nxt_tsolve(i) = .not.hot(i) .and. .not.thz(i) .and. grd_emit(i)>0d0 .and. &
                   grd_emit(i)<in_lumg_tsolve_cut*cap(i)
           enddo
           if(lmpi0) then
              write(6,'(1x,a,i5,a)') 'lumg hybrid: T_e from the thermal balance in',count(nxt_tsolve), &
                   ' cells (in_lumg_tsolve_cut):'
              write(6,'(3x,20i5)') pack([(i,i=1,grd_ncell)],nxt_tsolve)
           endif
        endif
!-- (the share of their thermal emissivity the hot cells inject: their
!-- emission in the formal integral with in_fi_hotscale)
        nxt_fhot = 1d0
        do i=1,grd_ncell
           if(hot(i) .and. cap(i)>0d0) nxt_fhot(i) = min(grd_emit(i)/cap(i),1d0)
        enddo
!-- (in_fi_escale) every other cell that is not thermalized emits in the
!-- formal integral at most the power its thermal pool receives in the
!-- Monte Carlo, its injection plus its thermal absorption (the tally of
!-- the last iteration; in a formal-integral-only run, that of the run that
!-- wrote the warm start, output.lumg_power next to in_nltex_init): at the
!-- fixed T of the hydro model a thin layer hotter than its radiative
!-- equilibrium would otherwise emit more than the energy it has
        pabs = nxt_tabs
        if(all(pabs==0d0) .and. trim(in_nltex_init)/='none') then
           k = index(in_nltex_init,'/',back=.true.)
           open(97,file=in_nltex_init(1:k)//'output.lumg_power',status='old',action='read',iostat=ios)
           if(ios==0) then
              read(97,*,iostat=ios)
              do i=1,grd_ncell
                 read(97,*,iostat=ios) j,r1,r2,r3,r4,r5,pabs(i)
                 if(ios/=0) exit
              enddo
              close(97)
              if(ios/=0) pabs = 0d0
              if(lmpi0) write(6,'(1x,a,es10.3)') 'lumg hybrid: thermal absorption of the warm start',sum(pabs)
           endif
        endif
        if(in_fi_escale) then
           do i=1,grd_ncell
              if(hot(i) .or. thz(i) .or. cap(i)<=0d0) cycle
              nxt_fhot(i) = min((grd_emit(i)+pabs(i))/cap(i),1d0)
           enddo
        endif
        if(lmpi0) then
           open(97,file='output.lumg_power',status='replace',action='write')
           write(97,'(a)') '# cell  T[K]  hot thermalized  thermal emissivity, injection, thermal absorption [erg/s], f_fi'
           do i=1,grd_ncell
              write(97,'(i5,es12.4,2i3,3es13.5,f9.5)') i,1d0/grd_tempinv(i),merge(1,0,hot(i)),merge(1,0,thz(i)), &
                   cap(i),grd_emit(i),pabs(i),nxt_fhot(i)
           enddo
           close(97)
        endif
        if(lmpi0) then
           open(97,file='output.lumg_hnet',status='replace',action='write')
           write(97,'(es16.8)') hnet
           close(97)
        endif
        if(lmpi0) write(6,'(1x,a,i4,6(a,es10.3))') &
             'lumg hybrid: hot cells',count(hot),', their emissivity',sum(cap,mask=hot), &
             ', their injection',sum(grd_emit,mask=hot),', absorption lost (averaged)',hnet, &
             ', injected in all',sum(grd_emit)+tot_esurf,', L_bol',in_L_bol
        deallocate(taua,cap,hot,thz,pabs)
     endif
!-- time-dependent NLTE statistical equilibrium: the power released by the
!-- recombining gas (nxt_release) is emitted by macro-atom activation in the
!-- states that empty.  It is part of the injected energy (the hydro L(r)
!-- contains the energy the gas releases), added where it is larger; stored
!-- energy (ionizing gas) reduces the emission.  Shock cells keep theirs.
     if(nxt_on .and. nxt_dtinv>0d0) then
        call nxt_release(grd_ncell,grd_vol*grd_fcl)
        do i=1,grd_ncell
           if(src_tsh(i)>0d0) then
              nxt_prel(i) = 0d0
           elseif(nxt_erel(i)>=0d0) then
              grd_emit(i) = max(grd_emit(i),nxt_erel(i))
              if(grd_emit(i)>0d0) nxt_prel(i) = nxt_erel(i)/grd_emit(i)
           else
              grd_emit(i) = max(0d0,grd_emit(i) + nxt_erel(i))
              nxt_prel(i) = 0d0
           endif
        enddo
     endif
!-- X-ray emission of wind shocks (xraysrcmod): mechanical energy beyond
!-- the injected energy
     if(xs_on) then
        do i=1,grd_ncell
           help = grd_emit(i)
           grd_emit(i) = grd_emit(i) + xs_pow(i)
           xs_px(i) = 0d0
           if(grd_emit(i)>0d0) then
              xs_px(i) = xs_pow(i)/grd_emit(i)
              if(nxt_on .and. nxt_dtinv>0d0) nxt_prel(i) = nxt_prel(i)*help/grd_emit(i)
           endif
        enddo
     endif
     tot_sthermal = sum(grd_emit) + tot_esurf
     return
  endif
!-- surface source
  grd_emit = pc_pi*pc_c*grd_rcell**2*pc_acoef*grd_radtemp**4
!-- volume source (experimental)
  ! grd_emit = grd_vol*pc_acoef*grd_radtemp**4
!-- luminosity source (experimental)
  ! grd_emit = grd_lum !CAUTION:grd_emit can be >=0, will result in sampling problems
!-- emissivity source (experimental)
  ! do i=1,grp_ng
  !   dwl(i) = grp_wl(i+1) - grp_wl(i)
  !   wlm(i) = 0.5d0*(grp_wl(i+1) + grp_wl(i))
  ! enddo !i
  ! do i=1,grd_ncell-1
  !  grd_emit(i) = 4*pc_pi*grd_vol(i)*sum(grd_emiss(:,i)*dwl*pc_c/wlm**2)
!--  Fick's law (experimental)
  ! do i=1,grd_ncell-1
  !   grd_emit(i) = (-1.d0*pc_pi16*grd_rcell(i)**2/(3.d0*grd_capross(i)))* &
  !                 pc_acoef*pc_c*grd_radtemp(i)**3* &
  !                 (grd_radtemp(i+1)-grd_radtemp(i)) / &
  !                 (grd_rcell(i+1)-grd_rcell(i))
  ! enddo
!-- plus adiabatic compression/expansion source (experimental)
  ! P_adia = grd_natom * pc_kb / grd_tempinv
  ! grd_emit = grd_emit - P_adia*grd_divv

!-- renormalize source energy to the user input bolometric luminosity
  grd_emit = grd_emit / sum(grd_emit) * in_L_bol
  tot_sthermal = sum(grd_emit)

!-- inner boundary surface luminosity source (experimental)
  ! if(in_L_inner>0d0) tot_esurf = in_L_inner

end subroutine sourceenergy
! vim: fdm=marker
