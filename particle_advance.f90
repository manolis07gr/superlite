!This file is part of SuperLite. SuperLite is released under the terms of the GNU GPLv3, see COPYING.
!Copyright (c) 2023 Gururaj A. Wagle.  All rights reserved.
!See LANL_COPYING and LANL_README for details of LANL copyright assertion.
subroutine particle_advance

!$ use omp_lib
  use randommod
  use transportmod
  use miscmod
  use particlemod
  use totalsmod
  use groupmod
  use gridmod
  use bbsobmod, only:grd_capsc
  use physconstmod
  use inputparmod
  use timingmod
  use countersmod
  use fluxmod
  use sourcemod
  use nltexmod, only:nx_nmub,nx_mub
  use nltextrmod, only:nxt_pmcap,nxt_pmcapn
  use nltextrmod, only:nxt_cemit,nxt_cabs
  use nltextrmod, only:nxt_on,nxt_jbsum,nxt_jbcnt,nxt_jxsum,nxt_jlsum,nxt_jlosum,nxt_jlown,nxt_lgrp,nxt_static_tally,nxt_tabs, &
       nxt_jwsum,nxt_jwsq,nxt_window_tally,nxt_haem,nxt_haab,nxt_kha,nxt_efsum,nxt_efcnt,nxt_jmsum
  implicit none
!
!##################################################
  !This subroutine propagates all existing particles that are not vacant
  !during a time step.  Particles may generally undergo a physical interaction
  !with the gas, cross a spatial cell boundary, or escape as a flux particle.
  !DDMC and IMC particle events are being handled in separate subroutines.
!##################################################
  integer :: i
  integer :: npckt, nflux
  integer :: nstepddmc, nstepimc, nmethodswap
  real*8 :: help, tau
  integer :: ipart
  integer, pointer :: ig, ic
  integer, pointer :: ix, iy, iz
  real*8, pointer :: x,y,z, mu, e, e0, wl, om
  real*8 :: vx,vy,vz,help1,help2,vhelp1,vhelp2
  real*8 :: t0,t1
  real*8 :: labfact
!
  integer :: icold, igold, ixold, ierr, npdiv0
  logical :: limc
  real*8 :: eraddens, eamp
  real*8 :: jrad,jmub(nx_nmub)
  integer :: jbk
  real*8 :: jbval
  integer :: stk
  real*8 :: stl(4)
  real*8 :: swl(3)
!-- specint cache
  integer :: nstepmax, ndist(-3:7)
!
  type(packet),target :: ptcl
  type(packet2),target :: ptcl2
  type(grp_t_cache),target :: cache
  real*8,target :: specarr(grp_ng)
  integer*2,target :: glumps(grp_ng)
  logical*2,target :: llumps(grp_ng)
!
  type(rnd_t) :: rndstate
  integer,save :: iomp=0
!
!-- statement function
  integer :: l
  real*8 :: dx
  dx(l) = grd_xarr(l+1) - grd_xarr(l)
!
!-- init timers
  t_pckt_stat = (/1d30, 0d0, 0d0/) !min,mean,max
!
!-- energy tallies
  grd_tally = 0d0
  grd_jrad = 0.d0
  grd_eamp = 0d0

!-- optional grid tally
  if(in_io_dogrdtally) then
     grd_methodswap = 0
  endif

!-- Propagate all particles that are not considered vacant
  npckt = 0
  nflux = 0
  nstepddmc = 0
  nstepimc = 0
  nmethodswap = 0

  nstepmax = 0
  ndist = 0

!-- keep track of the number of particles in the particle array
  call counterreg(ct_nnonvacant,count(.not.prt_isvacant))

!$omp parallel default(none) &
!$omp shared(rnd_states,prt_npartmax,prt_isvacant,prt_particles, &
!$omp    grd_nx,grd_xarr,grd_ny,grd_yarr,grd_nz,grd_zarr,grd_icell, &
!$omp    grp_ng,grp_wl,grd_igeom,grd_sig,grd_cap,grd_capsc,grd_eamp, &
!$omp    trn_tauddmc,trn_taulump,trn_noampfact,trn_errorfatal, &
!$omp    grd_vxarr,grd_methodswap,t_pckt_stat,transport,diffusion, &
!$omp    in_puretran,in_io_dogrdtally,in_nomp,nxt_on,nxt_lgrp,nxt_kha,flx_emion,flx_labs,flx_lemt, &
!$omp    flx_cellem) &
!$omp private(ptcl,ptcl2,cache, &
!$omp    specarr,glumps,llumps, &
!$omp    x,y,z,mu,om,wl,e,e0,ix,iy,iz,ic,ig,icold,igold,ixold,limc, &
!$omp    vx,vy,vz,help1,help2,vhelp1,vhelp2, &
!$omp    i,t0,t1,help,tau,labfact,jrad,jmub, &
!$omp    rndstate,eraddens,eamp,ierr,iomp,jbk,jbval,stl,stk,swl) &
!$omp reduction(+:grd_tally,grd_jrad,nxt_jbsum,nxt_jbcnt,nxt_jxsum,nxt_jlsum,nxt_jlosum,nxt_jlown,nxt_jmsum, &
!$omp    nxt_jwsum,nxt_jwsq,nxt_haem,nxt_haab,nxt_efsum,nxt_efcnt, &
!$omp    tot_evelo,tot_eout,tot_sflux, &
!$omp    npckt,nflux, &
!$omp    nstepddmc,nstepimc,nmethodswap,ndist) &
!$omp reduction(max:nstepmax)

!-- thread id
!$ iomp = omp_get_thread_num()

!-- each thread uses its own rnd stream
  rndstate = rnd_states(iomp+1)

!$!-- thread timing
!$ if(.false.) then
      t0 = t_time() !serial version
!$ else
!$    t0 = omp_get_wtime()
!$ endif
!
!-- assigning pointers to corresponding particle properties
  x => ptcl%x
  y => ptcl%y
  z => ptcl%z
  mu => ptcl%mu
  om => ptcl%om
  wl => ptcl%wl
  e => ptcl%e
  e0 => ptcl%e0
!-- secondary particle properties
  ix => ptcl2%ix
  iy => ptcl2%iy
  iz => ptcl2%iz
  ic => ptcl2%ic
  ig => ptcl2%ig
!-- alloc
  cache%specarr => specarr
  cache%glumps => glumps
  cache%llumps => llumps
  cache%ic = 0

!$omp do schedule(static,1) !round-robin
  do ipart=1,prt_npartmax
     if(prt_isvacant(ipart)) cycle
!
!-- active particle
     ptcl = prt_particles(ipart) !copy properties out of array
     ptcl2%ipart = ipart
     npckt = npckt+1

!-- cell position
     ix = binsrch(x,grd_xarr,grd_nx+1,.false.)
     iy = binsrch(y,grd_yarr,grd_ny+1,.false.)
     iz = binsrch(z,grd_zarr,grd_nz+1,.false.)
!-- cell pointer
     ic = grd_icell(ix,iy,iz)

!-- group index
     ig = binsrch(wl,grp_wl,grp_ng+1,.false.) !co-moving frame
!-- (diagnostics: Halpha emitted by the source, nxt_haem)
     if(nxt_on .and. nxt_kha>0) then
        if(ptcl%ilem==nxt_kha) nxt_haem(ic) = nxt_haem(ic) + e
     endif
!
!-- determine particle type
     select case(grd_igeom)
     case(11)
        help = dx(ix)
     case default
        stop 'particle_advance: invalid igeom'
     endselect
!-- IMC or DDMC
     tau = (grd_sig(ic)+grd_cap(ig,ic)+grd_capsc(ig,ic))*help
     if(in_puretran .or. tau<trn_tauddmc) then
        ptcl2%itype = 1 !IMC
     else
        ptcl2%itype = 2 !DDMC
     endif
!-- interpolate velocity
!-- x
     vhelp1 = grd_vxarr(ix)
     vhelp2 = grd_vxarr(ix+1)
     help1 = grd_xarr(ix)
     help2 = grd_xarr(ix+1)
     vx = (vhelp1*(help2-x)+vhelp2*(x-help1))/(help2-help1)
!-- y
     vy = 0 ! 1-d sph
!-- z
     vz = 0 ! 1-d sph

!-- transform IMC particle into lab frame
     if(ptcl2%itype==1) then
        select case(grd_igeom)
        case(11) ! 1-d sph
           labfact = 1d0-vx*mu/pc_c
        endselect
!-- transform into lab frame
        wl = wl*labfact
        e = e/labfact
        e0 = e0/labfact
     endif

!-----------------------------------------------------------------------
!-- Advancing particle until interaction, or escape from domain
!Calling either diffusion or transport depending on particle type (ptcl2%itype)
     ptcl2%istep = 0
     ptcl2%npdiv = 0
     ptcl2%idist = 0
     ptcl2%stat = 'live'
     ptcl2%iline = 0
     ptcl2%ilside = 0
!-- (nxt_esrates: a source photon scattered out of a line core by an
!-- electron is tested against the line profiles on its first IMC step)
     ptcl2%kskip = 0
     ptcl2%estest = ptcl%est>0 .and. ptcl2%itype==1
     ptcl%est = 0

     do while (ptcl2%stat=='live')
        ptcl2%istep = ptcl2%istep + 1
        ptcl2%kem = 0
        ptcl2%kab = 0
        ptcl2%kfa = 0
        ptcl2%cap = 0
        ptcl2%ceo = 0
        icold = ic
        igold = ig
        ixold = ix
        limc = ptcl2%itype==1 .or. in_puretran
        if(limc) then
           nstepimc = nstepimc + 1
           npdiv0 = ptcl2%npdiv
           call transport(ptcl,ptcl2,vx,vy,vz,rndstate, &
                eraddens,eamp,jrad,tot_evelo,ierr,jbk,jbval,stl,stk,swl,jmub)
!-- (in_nltex_cdestmc: packets that reached the cap of diversions)
           if(npdiv0 < nxt_pmcap .and. ptcl2%npdiv >= nxt_pmcap) nxt_pmcapn = nxt_pmcapn + 1d0
!-- NLTE line resonance estimator
           if(jbk>0) then
              nxt_jbsum(jbk,icold) = nxt_jbsum(jbk,icold) + jbval
              nxt_jbcnt(jbk,icold) = nxt_jbcnt(jbk,icold) + 1d0
           endif
!-- (the static profiles of the lines of a slow cell, in_nltex_dopmc)
           if(stl(2)>0d0) call nxt_static_tally(icold,stl(1),stl(2),stk,stl(3),stl(4),nxt_jbsum,nxt_jbcnt)
!-- (the window estimator of the incident intensity, in_nltex_jbwin)
           if(swl(3)>0d0) call nxt_window_tally(icold,swl(1),swl(2),swl(3),nxt_jwsum,nxt_jwsq)
           if(ptcl2%itype/=1) then
              nmethodswap = nmethodswap + 1
              if(in_io_dogrdtally) grd_methodswap(icold) = grd_methodswap(icold) + 1
           endif
!-- tally eamp
           if(.not.trn_noampfact) grd_eamp(icold) = grd_eamp(icold) + eamp
        else
           nstepddmc = nstepddmc + 1
           ptcl2%iline = 0
           call diffusion(ptcl,ptcl2,vx,vy,vz,cache,rndstate, &
                eraddens,jrad,tot_evelo,ierr)
           if(ptcl2%itype==1) then
              nmethodswap = nmethodswap + 1
              if(in_io_dogrdtally) grd_methodswap(icold) = grd_methodswap(icold) + 1
           endif
        endif
!-- (in_lumg_thermal) the energy absorbed into the thermal pool on this step
        if(ptcl2%eth/=0d0) then
           nxt_tabs(icold) = nxt_tabs(icold) + ptcl2%eth
           ptcl2%eth = 0d0
        endif
!-- (the absorption in a line core after an electron scattering, nxt_esfar)
        if(ptcl2%kfa>0) then
           nxt_efsum(ptcl2%kfa,icold) = nxt_efsum(ptcl2%kfa,icold) + ptcl2%efa
           nxt_efcnt(ptcl2%kfa,icold) = nxt_efcnt(ptcl2%kfa,icold) + 1d0
        endif
!-- (SL_EMION: the line absorbed and the line re-emitted on this step)
        if(flx_emion) then
           if(ptcl2%kab>0) then
!$omp atomic
              flx_labs(ptcl2%kab) = flx_labs(ptcl2%kab) + ptcl2%eab
           endif
           if(ptcl2%kfa>0) then
!$omp atomic
              flx_labs(ptcl2%kfa) = flx_labs(ptcl2%kfa) + ptcl2%efa
           endif
           if(ptcl2%kem>0) then
!$omp atomic
              flx_lemt(ptcl2%kem) = flx_lemt(ptcl2%kem) + ptcl2%eem
           endif
        endif
!-- (SL_CELLEM: the absorption and the re-emission of this step in its cell)
        if(flx_cellem) then
           if(ptcl2%cap>0) call nxt_cabs(icold,ptcl2%cap,ptcl2%cae,ptcl2%caw)
           if(ptcl2%ceo>0) call nxt_cemit(icold,ptcl2%cek,ptcl2%ceo,ptcl2%cee,ptcl2%cew)
        endif
!-- (diagnostics: Halpha absorbed at its resonances and emitted by the macro-atom)
        if(nxt_kha>0) then
           if(ptcl2%kab==nxt_kha) nxt_haab(icold) = nxt_haab(icold) + ptcl2%eab
           if(ptcl2%kem==nxt_kha) nxt_haem(ptcl2%cem) = nxt_haem(ptcl2%cem) + ptcl2%eem
        endif
        i = max(-3,ptcl2%idist)
        ndist(i) = ndist(i) + 1
!-- tally rest
        grd_tally(icold) = grd_tally(icold) + eraddens
        if(.not.nxt_on) then
           grd_jrad(igold,icold) = grd_jrad(igold,icold) + jrad
        elseif(limc) then
           grd_jrad(igold,icold) = grd_jrad(igold,icold) + jrad
           nxt_jmsum(:,igold,icold) = nxt_jmsum(:,igold,icold) + jmub
!-- (radiation from elsewhere: outside the cell of the last emission that
!-- is part of the cell's source function; nxt_ldb)
           if(ptcl%icem/=icold) nxt_jxsum(igold,icold) = nxt_jxsum(igold,icold) + jrad
!-- (photons of a line still in its group, not incident on it: nxt_tally_finish)
           if(ptcl%ilem>0) then
              if(nxt_lgrp(ptcl%ilem)==igold) then
                 nxt_jlosum(igold,icold) = nxt_jlosum(igold,icold) + jrad
                 nxt_jlown(ptcl%ilem,icold) = nxt_jlown(ptcl%ilem,icold) + jrad
              endif
           endif
        elseif(grd_cap(igold,icold)*dx(ixold) >= trn_taulump) then
!-- (DDMC in the cell's group lump: shared among its groups by nxt_ldb)
           nxt_jlsum(icold) = nxt_jlsum(icold) + jrad
        else
           grd_jrad(igold,icold) = grd_jrad(igold,icold) + jrad
!-- (DDMC: isotropic)
           nxt_jmsum(:,igold,icold) = nxt_jmsum(:,igold,icold) + jrad*(nx_mub(1:nx_nmub) - nx_mub(0:nx_nmub-1))
        endif
!
!-- verify position
        if(ptcl2%itype==1 .and. ptcl2%stat=='live') then
           if(x>grd_xarr(ix+1) .or. x<grd_xarr(ix) .or. x/=x) then
              if(ierr==0) ierr = -99
              write(0,*) 'prt_adv: x not in cell', &
                 ix,x,grd_xarr(ix),grd_xarr(ix+1)
           endif
           if(y>grd_yarr(iy+1) .or. y<grd_yarr(iy) .or. y/=y) then
              if(ierr==0) ierr = -99
              write(0,*) 'prt_adv: y not in cell', &
                 iy,y,grd_yarr(iy),grd_yarr(iy+1)
           endif
           if(z>grd_zarr(iz+1) .or. z<grd_zarr(iz) .or. z/=z) then
              if(ierr==0) ierr = -99
              write(0,*) 'prt_adv: z not in cell', &
                 iz,z,grd_zarr(iz),grd_zarr(iz+1)
           endif
        endif

!-- check exit status
        if(ierr/=0) then !.or. ptcl2%istep>1000) then  !istep checker may cause issues in high-res simulations
           write(0,*) 'pa: ierr,ipart,istep,idist:',ierr,ptcl2%ipart,ptcl2%istep,ptcl2%idist
           write(0,*) 'dist:',ptcl2%dist
           write(0,*) 'taus,tauc:',grd_sig(ic)*help,grd_cap(ig,ic)*help
           write(0,*) 'ix,iy,iz,ic,ig:',ptcl2%ix,ptcl2%iy,ptcl2%iz,ptcl2%ic,ptcl2%ig
           write(0,*) 'x,y,z:',ptcl%x,ptcl%y,ptcl%z
           write(0,*) 'vx,vy,vz:',vx,vy,vz
           write(0,*) 'mu,om:',ptcl%mu,ptcl%om
           write(0,*)
           if(ierr>0) then
              if(trn_errorfatal) stop 'particle_advance: fatal transport error'
              ptcl2%stat = 'dead'
              exit
           endif
        endif
     enddo

!-- max step counter
     nstepmax = max(nstepmax,ptcl2%istep)


!-- mark particle slot occupied or vacant
     select case(ptcl2%stat)
     case('dead')
        prt_isvacant(ipart) = .true.
!
!-- outbound luminosity tally
     case('flux')
!-- register fresh flux particle (only once)
        nflux = nflux + 1
        tot_sflux = tot_sflux-e
        tot_eout = tot_eout+e
        ptcl%x = huge(help)  !-- mark particle as flux particle (stat is not saved in particle array)
!
!-- save particle properties
        prt_particles(ipart) = ptcl
!
    case default
       stop 'particle_advance: invalid particle status'
    end select

  enddo !ipart
!$omp end do nowait

! write(0,*) iomp,nstepmax, ndist

!-- save state
  rnd_states(iomp+1) = rndstate

!-- thread timing
!$ if(.false.) then
      t1 = t_time() !serial version
!$ else
!$    t1 = omp_get_wtime()
!$ endif

!$omp critical
  t1 = t1 - t0
  t_pckt_stat = (/min(t_pckt_stat(1),t1), t_pckt_stat(2)+t1/in_nomp, &
     max(t_pckt_stat(3),t1)/) !min,mean,max
!$omp end critical
!$omp end parallel

!-- print distance counters
! if(lmpi0) write(6,'(11(i6,"k"))',advance='no') ndist(-3:7)/1000

  call counterreg(ct_npactive, npckt)
  call counterreg(ct_npstepimc, nstepimc)
  call counterreg(ct_npstepddmc, nstepddmc)
  call counterreg(ct_npstepmax, nstepmax)
  call counterreg(ct_npmethswap, nmethodswap)
  call counterreg(ct_npflux, nflux)


end subroutine particle_advance
! vim: fdm=marker
