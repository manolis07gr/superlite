*This file is part of SuperLite. SuperLite is released under the terms of the GNU GPLv3, see COPYING.
*Copyright (c) 2023 Gururaj A. Wagle.  All rights reserved.
      subroutine physical_opacity_nlte!(it)
c     ---------------------------
c$    use omp_lib
      use physconstmod
      use inputparmod
      use ffxsmod
      use bfxsmod, only:bfxs,bfxs_inner,bfxs_kshell
      use bbxsmod, only:bb_xs,bb_nline
      use nltemod
      use ionsmod
      use gasmod
      use groupmod
      use miscmod
      use timingmod
      use mpimod
      use nlteatommod, only:nxa_nlv,nxa_lvel,nxa_el,nxa_lvc,nxa_lvs,
     &  nxa_lvphi,nxa_lvnu0,nxa_g1,nxa_sgm,nxa_lvcl,nxa_weights,
     &  nxa_sgo,nxa_lvion
      use nltextrmod, only:nxt_xloc,nxt_nelloc,nxt_neloc,gas_capnbf,
     &  nxt_isel,nxt_elz,nxt_ionzs,nxt_etop,gas_emnbf,nxt_bbext
      use nltextrmod, only:gas_capch,gas_topes,nxt_jg,nxt_have_mc,
     &  gas_topdi,
     &  nxt_ng,nxt_nug,nxt_dnug
      use nltextrmod, only:nxt_kfl,nxt_nfl,nxt_flel,nxt_flom,
     &  nxt_flek,gas_capfl
      use nlteatommod, only:nxa_ion,nxa_nion
      use nltedismod, only:nxd_on,nxd_cellx,nxd_weights,nxd_lvw,
     &  nxd_ga,nxd_gb,nxd_z,nxd_numin,nxd_gint
      use gridmod, only:grd_xarr,grd_vxarr
      use bbsobmod
      use rayleighmod, only:ray_groups
      use sourcemod, only:src_tsh
      implicit none
      ! integer,intent(in) :: it
************************************************************************
* compute NLTE bound-bound for H and LTE bound-bound for rest,
* bound-free, free-free opacities for all.
************************************************************************
      integer :: i,j
      real*8 :: wlinv
c-- timing
      real*8 :: t0,t1,t2,t3,t4
c-- subgridded wavelength
      integer :: ngsub
      real*8 :: wlsub(grp_ng*grp_ngs+1)
c-- helper arrays
      real*8 :: grndlev(gas_ncell,ion_iionmax-1,gas_nelem)
c-- ground states in Saha equilibrium with the next ion at T_e (bf emission)
      real*8 :: grndst(gas_ncell,ion_iionmax-1,gas_nelem)
      real*8 :: nedens,argx
      real*8 :: hckt(gas_ncell),tempinv(gas_ncell)
c-- h c/k T_ion: LTE excitation of the lines
      real*8 :: hckti(gas_ncell)
      real*8 :: hlparr(gas_ncell)
c-- nlte
      integer :: llw,lup,nlte_nlev,nlte_nlin,coll_nlin ! levels and lines
      real*8 :: g_llw,g_lup ! statistical weights
      real*8 :: Aul,Bul,Blu,Cul,Clu ! Einstein coefficients
      real*8 :: npop_llw,npop_lup
      real*8 :: x_coll,f_coll,gamma,gamma_d ! Electron-Impact Excitation (EIE)
      real*8 :: x_PI,f_PI,x_RR,f_RR ! Photo-ionization and radiative recombination
      real*8,allocatable :: gamma_PI(:),gamma_RR(:)
      real*8,allocatable :: rcoeff(:,:),rmatrix(:,:),rinv(:,:) !(nlte_nlev,nlte_nlev) !rate matrices
      real*8,allocatable :: npophelp(:),nrate(:) !nlte_nlev !excitation level population column matrices n, and dn/dt
      real*8,parameter :: fconst = pc_pi*pc_e**2/(pc_me*pc_c)
      real*8,parameter :: kb_ev = pc_kb / pc_ev
c-- output for debugging
      ! logical :: do_output = .false.
c-- ffxs
      real*8,parameter :: c1 = 4d0*pc_e**6/(3d0*pc_h*pc_me*pc_c**4)*
     &  sqrt(pc_pi2/(3*pc_me*pc_h*pc_c))
      real*8 :: gg,u,gff,help,z2
      real*8 :: rgg,ru,dgg,du
      integer :: iu,igg
c-- bfxs
      integer :: il,ig,igs,iigs,iz,ii,ie
      integer :: l,ll,iln
      logical :: dirty
      real*8 :: en,xs,wl
c-- Rayleigh scattering: subgroup boundaries [Hz] and mean cross-sections
      real*8 :: nusub(grp_ng*grp_ngs+1),rsub(grp_ng*grp_ngs)
c-- bbxs
      real*8 :: phi,ocggrnd,wl0,dwl
      real*8 :: expfac(gas_ncell)
      real*8 :: caphelp,emithelp
      real*8 :: wlm,B_nu,J_nu
      real*8,parameter :: ftpi4 = 15d0/pc_pi**4
c-- Sobolev (expansion) line opacity and line scattering
      real*8 :: kk,fq,eps
      real*8 :: qarr(bbs_nq,gas_ncell),qavg(gas_ncell),qmin(gas_ncell)
      real*8 :: qmax(gas_ncell),nearr(gas_ncell),warr(bbs_nq,gas_ncell)
      real*8,allocatable :: capsc(:,:) !(gas_ncell,grp_ng*grp_ngs)
c-- its Rayleigh part (gas_fray)
      real*8,allocatable :: capry(:,:) !(gas_ncell,grp_ng*grp_ngs)
c-- temporary cap array in the right order
      real*8,allocatable :: cap(:,:) !(gas_ncell,grp_ng*grp_ngs)
      real*8,allocatable :: capemit(:,:) !(gas_ncell,grp_ng*grp_ngs)
      real*8,allocatable :: emiss(:,:) !(gas_ncell,grp_ng*grp_ngs)
      real*8 :: capp(gas_ncell),capr(gas_ncell)
c-- thomson scattering
      real*8,parameter :: cthomson = 8d0*pc_pi*pc_e**4/(3d0*pc_me**2
     &  *pc_c**4)
c-- warn once
      logical :: lwarn
c-- NLTE hydrogen bound-free
      integer :: n
      real*8 :: nu,xstar,nl
      integer :: lv,iel,o,jion
c-- SL_OPACDUMP=cell,...: per subgroup below 1300 A of those cells, the
c-- absorption and emission opacity by component and the NLTE bound-free
c-- opacity and emissivity per ion (output.opacdump_<cell>)
      integer :: ndmp,dmpc(20),idm,ios
      character(256) :: dmpenv
      real*8,allocatable :: dmc(:,:,:),dme(:,:,:),dmel(:,:,:,:)
      real*8,allocatable :: cprev(:),eprev(:)
      real*8,allocatable :: capn(:),emn(:)
      real*8 :: nu1,nu2
c-- core-shell cross-sections of the NLTE ions and top states [cm^2]
      real*8,allocatable :: sinn(:,:)
c-- NLTE ions, lines to levels above the model atom: reference state
c-- (model level at or below the lower level, or the top state), its weight,
c-- and the excitation energy of the lower level above it [cm^-1]
      integer :: jst,k,jlv
c-- (in_te_ldiag, in_nltex_topemit, in_nltex_corent: the opacity of the
c-- channels of the LTE-opacity term, (cell,group,channel): 1 core shells
c-- of the NLTE ions, 2 of the top states, 3 LTE bound-free absorption,
c-- 4 its emission, 5 thermal share of the LTE lines; with
c-- in_nltex_coreheat 6 and 7 the dI/h nu shares of 1 and 2, the energy
c-- that the Auger stages store, not heat)
      real*8,allocatable :: chs(:,:,:)
      logical :: lch
c-- (in_nltex_coreheat) dI [eV] of the core-shell photoionization of each
c-- NLTE ion and top state (as sinn), the number of top states without
c-- data.ion energies for it (dI = 0), the overflow fallbacks of the
c-- re-emission scales (stp = 1)
      real*8,allocatable :: dicore(:)
      integer :: ndimiss,nstpg,ncapg
      real*8 :: fdi
c-- (in_nltex_kfluor) K-shell opacity times omega_K E_Ka/h nu of the
c-- NLTE ions and top states (as sinn), and the fluorescence index of
c-- each NLTE element (0: Z < 20)
      real*8,allocatable :: skn(:,:)
      integer,allocatable :: kfel(:)
      integer :: kf
      real*8 :: sa,sb,bgv,hktn,stp,cmx
      integer :: lg
      real*8 :: eup,boltz,gref,dchi,elv,ethr,wcl
      real*8 :: nuc,dm,dh,dhs,dsp
      real*8,allocatable :: pdis(:,:)
c-- share of each NLTE level in its state (super-levels) per cell
      real*8,allocatable :: wlv(:,:)
      real*8 :: expfe(gas_ncell)
      ! character(40) :: fname
c-- temporary population arrays
      type level_populations
        real*8,allocatable :: n(:) !nlev
      end type level_populations
      type(level_populations),allocatable :: npop(:,:,:)
c
c-- subgroups
      ngsub = grp_ng*grp_ngs
c-- shares of the NLTE levels in their states at T_e (level dissolution:
c-- with the occupation probabilities of the cell, pdis)
      allocate(wlv(max(nxa_nlv,1),gas_ncell),pdis(3,gas_ncell))
      wlv = 1d0
      pdis = 0d0
      if(in_nltex) then
       do i=1,gas_ncell
        if(gas_mass(i)<=0d0) cycle
        if(nxd_on) call nxd_cellx(nxt_neloc(i),nxt_nelloc(:,i),
     &    nxt_xloc(:,i),gas_temp(i),pdis(:,i))
        call nxd_weights(gas_temp(i),pdis(:,i),wlv(:,i))
       enddo
      endif
c
c
c-- initialize
      allocate(cap(gas_ncell,ngsub))
      cap = 0d0
      allocate(capemit(gas_ncell,ngsub)) !"emission opacity"
      capemit = 0d0
      allocate(emiss(gas_ncell,ngsub)) !emissivity
      emiss = 0d0
      allocate(capsc(gas_ncell,ngsub)) !line scattering
      capsc = 0d0
      allocate(capry(gas_ncell,ngsub)) !Rayleigh scattering
      lch = in_nltex .and. (in_te_ldiag .or. in_nltex_corent .or.
     &  in_nltex_topemit/='none' .or. in_nltex_coreheat)
      if(lch) then
       allocate(chs(gas_ncell,ngsub,7))
       chs = 0d0
      endif
      capry = 0d0
c
c-- velocity gradients and electron densities for the Sobolev lines
c-- (microclumping: gradients over f, so that the Sobolev depths of the
c-- clump populations are those of the volume-mean opacity and the
c-- expansion opacity is per unit clump volume)
      if(bbs_on) then
       do i=1,gas_ncell
        l = gas_icell1 + i - 1
        call bbs_quad((grd_vxarr(l+1)-grd_vxarr(l))/
     &    (grd_xarr(l+1)-grd_xarr(l))/gas_fcl(i),
     &    (grd_vxarr(l+1)+grd_vxarr(l))/(grd_xarr(l+1)+grd_xarr(l))/
     &    gas_fcl(i),
     &    2d5/(grd_xarr(l+1)+grd_xarr(l))/gas_fcl(i),
     &    qarr(:,i),warr(:,i),qavg(i),qmin(i),qmax(i))
        nearr(i) = gas_nelec(i)*gas_natom(i)/max(gas_volcl(i),1d-300)
       enddo
      endif
c
c-- subgridded wavelength
      igs = 1
      wlsub(igs) = grp_wl(1)
      if(grp_ngs==1) then
       wlsub = grp_wl
      else
       help = 1d0/grp_ngs
       do ig=1,grp_ng
        do i=1,grp_ngs
         igs = igs + 1
         wlsub(igs) = (1d0 - i*help)*grp_wl(ig) + i*help*grp_wl(ig+1)
        enddo
       enddo
      endif
c
c-- helper arrays
      tempinv = 1.d0/gas_temp
      hckt = pc_h*pc_c/(pc_kb*gas_temp)
      hckti = pc_h*pc_c/(pc_kb*gas_tion)
c
c-- thomson scattering
      if(in_nothmson) then
       gas_sig = 0d0
      else
       gas_sig = cthomson*gas_nelec*gas_natom/gas_volcl
       where(gas_mass<=0d0) gas_sig = 0d0
      endif
c
      t0 = t_time()
c
c-- bound-bound
      if(.not. in_nobbopac) then
       do iz=1,gas_nelem
        do i=1,gas_ncell
         if(gas_mass(i)<=0d0) cycle
         forall(ii=1:min(iz,ion_el(iz)%ni - 1))
     &     grndlev(i,ii,iz) = ion_grndlev(iz,i)%oc(ii)*
     &     ion_grndlev(iz,i)%ginv(ii)
        enddo !i
       enddo !iz
c
c-- NLTE opacity calculation
c-- (with NLTE H in the multi-species treatment the H lines are Sobolev
c-- resonances in the transport, the populations from nltex_gas_update)
       if(.not.nxt_isel(1)) then
       allocate(npop(gas_ncell,nlte_nspecies,nlte_nelem))
c
       do iz=1,nlte_nelem
        do ii=1,iz
         nlte_nlev = nlte_data(iz)%i(ii)%nlev
         nlte_nlin = nlte_data(iz)%i(ii)%nlin
         coll_nlin = nlte_data(iz)%i(ii)%coll_nlin
c-- allocate temporary arrays
         allocate(gamma_PI(nlte_nlev),gamma_RR(nlte_nlev))
         allocate(rcoeff(nlte_nlev,nlte_nlev))
         allocate(rmatrix(nlte_nlev,nlte_nlev))
         allocate(rinv(nlte_nlev,nlte_nlev))
         allocate(npophelp(nlte_nlev),nrate(nlte_nlev))
c-- rate and population calculations
         do i=1,gas_ncell
          if(gas_mass(i)<=0d0) cycle
          allocate(npop(i,ii,iz)%n(nlte_nlev))
          rcoeff = 0d0
          rmatrix = 0d0
          rinv = 0d0
          npophelp = 0d0
          nrate = 0d0
          nrate(1) = 1d0
          npop(i,ii,iz)%n = 0d0
c-- (none of the element in the cell: no populations, no opacity)
          if(gas_natomfr(iz,i)<=0d0) cycle
c-- radiative terms
c
          do il=1,nlte_nlin
           llw = nlte_data(iz)%i(ii)%llw(il)
           lup = nlte_data(iz)%i(ii)%lup(il)
           Aul = nlte_data(iz)%i(ii)%Aul(il)
           Bul = nlte_data(iz)%i(ii)%Bul(il)
           Blu = nlte_data(iz)%i(ii)%Blu(il)
           wl0 = nlte_data(iz)%i(ii)%wl0(il)*pc_ang  !in cm
c-- igs pointer
           do igs=0,ngsub
            if(wlsub(igs+1)>wl0) exit
           enddo !igs
c-- line in group
           if(igs<1) cycle
           if(igs>ngsub) cycle !lines are not sorted
c
           wlm = 0.5d0*(grp_wl(igs+1)+grp_wl(igs))
           J_nu = (wlm**2/pc_c)*planck(wlm,gas_temp(i))
c-- calculate rate coefficients r(u->l) and r(l->u) for each level pair l,u
           do l=1,nlte_nlev
            do ll=1,nlte_nlev
             if(llw==l.and.lup==ll) then
              rcoeff(l,ll) = Blu*J_nu
             elseif(llw==ll.and.lup==l) then
              rcoeff(l,ll) = Aul + Bul*J_nu
             endif
            enddo !ll
           enddo !l
          enddo !il
c
          if(any(rcoeff/=rcoeff)) stop 'nlte opacity:rcoeff NaN'
c
c-- collisional (EIE) terms
c$omp parallel do schedule(static) default(none)
c$omp& private(l,ll,x_coll,f_coll,gamma,llw,lup,g_llw,g_lup,
c$omp&    gamma_d,Clu,Cul)
c$omp& shared(i,iz,ii,coll_nlin,gas_ncell,gas_mass,gas_temp,
c$omp&   gas_nelec,gas_natom,gas_volcl,tempinv,nlte_ndens,nlte_data,
c$omp&   nlte_nlev)
c$omp& reduction(+:rcoeff)
          do il=1,coll_nlin
           x_coll = nlte_data(iz)%i(ii)%delE(il)*tempinv(i)/kb_ev
           f_coll = nlte_data(iz)%i(ii)%C0(il) +
     &        nlte_data(iz)%i(ii)%C1(il)*log(x_coll) +
     &        nlte_data(iz)%i(ii)%C2(il)*log(x_coll)**2 +
     &        nlte_data(iz)%i(ii)%C3(il)*log(x_coll)**3
           f_coll = exp(f_coll)
           gamma = 1.58d-5*(f_coll/x_coll)*exp(-1d0*x_coll)*
     &        (tempinv(i)**1.5)/(kb_ev**1.5)
c-- de-excitation rates
           llw = nlte_data(iz)%i(ii)%llw_coll(il)
           lup = nlte_data(iz)%i(ii)%lup_coll(il)
           g_llw = nlte_data(iz)%i(ii)%glev(llw)
           g_lup = nlte_data(iz)%i(ii)%glev(lup)
           gamma_d = g_llw*gamma*exp(x_coll)/g_lup
c-- collisional rate coefficients
           Clu = gamma*gas_nelec(i)*gas_natom(i)/gas_volcl(i)
           Cul = gamma_d*gas_nelec(i)*gas_natom(i)/gas_volcl(i)
c-- update rate coefficients r(u->l) and r(l->u) for collision
           do l=1,nlte_nlev
            do ll=1,nlte_nlev
             if(llw==l.and.lup==ll) then
              rcoeff(l,ll) = rcoeff(l,ll) + Clu
             elseif(llw==ll.and.lup==l) then
              rcoeff(l,ll) = rcoeff(l,ll) + Cul
             endif
            enddo !ll
           enddo !l
          enddo !il
c$omp end parallel do
c
          if(any(rcoeff/=rcoeff)) stop 'nlte opacity:rcoeff NaN'
c-- PI/RR rates
          do ll=1,nlte_nlev
            l = nlte_data(iz)%i(ii)%lev_PI(ll)
            x_PI = nlte_data(iz)%i(ii)%delE_PI(ll)*tempinv(i)/kb_ev
            f_PI = nlte_data(iz)%i(ii)%C0_PI(ll) +
     &        nlte_data(iz)%i(ii)%C1_PI(ll)*log(x_PI) +
     &        nlte_data(iz)%i(ii)%C2_PI(ll)*log(x_PI)**2 +
     &        nlte_data(iz)%i(ii)%C3_PI(ll)*log(x_PI)**3
            f_PI = exp(f_PI)
            gamma_PI(l) = (f_PI/x_PI)*exp(-1d0*x_PI)*
     &        (tempinv(i)**1.5)/(kb_ev**1.5)
c
            x_RR = kb_ev*gas_radtemp(i)
            f_RR = nlte_data(iz)%i(ii)%C0_RR(ll) +
     &        nlte_data(iz)%i(ii)%C1_RR(ll)*log(x_RR) +
     &        nlte_data(iz)%i(ii)%C2_RR(ll)*log(x_RR)**2 +
     &        nlte_data(iz)%i(ii)%C3_RR(ll)*log(x_RR)**3
            f_RR = exp(f_RR)
            gamma_RR(l) = f_RR
            if(l>1) nrate(l) = -1d0*gamma_RR(l)*nlte_ndens(i,ii+1,iz)/
     &            nlte_ndens(i,ii,iz) ! RHS of rate matrix, gamma_RR*n_ionized/n_neutral
          enddo !ll
c-- populate rate matrix using rate coefficients
          do l=1,nlte_nlev
           do ll=1,nlte_nlev
            if(l==1) then
             rmatrix(l,ll) = 1d0
            elseif(l==ll) then
             rmatrix(l,ll) = -1d0*sum(rcoeff(l,:))
             rmatrix(l,ll) = rmatrix(l,ll) - gamma_PI(l)
            else
             rmatrix(l,ll) = rcoeff(ll,l)
            endif
           enddo !ll
          enddo !l
          if(any(rmatrix/=rmatrix)) stop 'nlte opacity:rmatrix NaN'
c-- calcualte inverse of the rate matrix
          rinv = inv(rmatrix,nlte_nlev,nlte_nlev)
          if(any(rinv/=rinv)) stop 'nlte opacity:rinv NaN'
c-- calculate level populations
          npophelp = matmul(rinv,nrate)
c-- save the populations for each gas cell
          npop(i,ii,iz)%n(:) = npophelp
c-- DEBUG
!           if(do_output) then
!             write(fname,'("npop_nlte.it",i1,".r",i1)') it,impi
!             open(2,file=fname,status='unknown',position='append')
!             write(2,'(*(es12.5))')
!      &       gas_rcell(i),gas_radtemp(i),npop(i,ii,iz)%n(:)
!             close(2)
!
!             write(fname,'("ndens_nlte.it",i1,".r",i1)') it,impi
!             open(3,file=fname,status='unknown',position='append')
!             write(3,'(*(es12.5))')
!      &       gas_rcell(i),gas_radtemp(i),nlte_ndens(i,ii,iz)
!             close(3)
!           endif
c
         enddo !i
         deallocate(gamma_PI,gamma_RR)
         deallocate(rcoeff,rmatrix,rinv,npophelp,nrate)
        enddo !ii
       enddo !iz
c
c
       dirty = .true.
       phi = 0d0
       do iz=1,nlte_nelem
        do ii=1,iz
         nlte_nlin = nlte_data(iz)%i(ii)%nlin
         do iln=1,nlte_nlin
          wl0 = nlte_data(iz)%i(ii)%wl0(iln)*pc_ang
c-- igs pointer
          do igs=0,ngsub
           if(wlsub(igs+1)>wl0) exit
           dirty = .true.
          enddo !igs
c-- line in group
          if(igs<1) cycle
          if(igs>ngsub) cycle !can't exit in omp
c
c-- update
          if(dirty) then
           dirty = .false.
           wl = .5*(wlsub(igs) + wlsub(igs+1))
           wlinv = 1d0/wl
           dwl = wlsub(igs+1) - wlsub(igs)  !in cm
c-- approximate profile function
           phi = wl**2/(dwl*pc_c)
          endif
          llw = nlte_data(iz)%i(ii)%llw(iln)
          lup = nlte_data(iz)%i(ii)%lup(iln)
          g_llw = nlte_data(iz)%i(ii)%gl(iln)
          g_lup = nlte_data(iz)%i(ii)%gu(iln)
          do i=1,gas_ncell
           if(gas_mass(i)<=0d0) cycle
           npop_llw = npop(i,ii,iz)%n(llw)*nlte_ndens(i,ii,iz) ! occupation number density of lower state
           npop_lup = npop(i,ii,iz)%n(lup)*nlte_ndens(i,ii,iz) ! occupation number density of upper state
           if(npop_llw<=0d0) cycle !(none of the element in the cell)
c-- absorption opacity
           caphelp = npop_llw*fconst*nlte_data(iz)%i(ii)%f(iln)
     &      *phi*(1d0-(npop_lup*g_llw/(npop_llw*g_lup)))
           cap(i,igs) = cap(i,igs) + caphelp
c-- emission opacity
           B_nu = (wl**2/pc_c)*planck(wl,gas_temp(i))
c
           emithelp = npop_lup*nlte_data(iz)%i(ii)%Aul(iln)*
     &        phi*pc_h*pc_c/(4d0*pc_pi*wl0)
c
           capemit(i,igs) = capemit(i,igs) + emithelp/B_nu
c-- emissivity for output
           emiss(i,igs) = emiss(i,igs) + emithelp
          enddo !i
         enddo !iln
        enddo !ii
       enddo !iz
c
       deallocate(npop)
       endif !.not.nxt_isel(1)
c
c-- LTE opacity calculations
c$omp parallel default(none)
c$omp& private(wl0,wl,wlinv,dwl,phi,ocggrnd,expfac,i,igs,iigs,
c$omp&   caphelp,emithelp,dirty,B_nu,iz,ii,kk,fq,eps,jion,eup,boltz,
c$omp&   expfe,iel,jst,k,gref,dchi,elv,ethr,jlv)
c$omp& shared(ngsub,gas_mass,gas_temp,grndlev,hckt,hckti,wlsub,bb_xs,
c$omp&   bb_nline,gas_ncell,nlte_nelem,nlte_ndens,nlte_data,
c$omp&   cap,capemit,emiss,capsc,qarr,warr,qavg,qmin,qmax,nearr,
c$omp&   bbs_on,bbs_sobolev,bbs_eps,nxt_isel,nxt_ionzs,nxt_etop,
c$omp&   nxa_ion,nxa_el,nxt_xloc,nxt_nelloc,wlv,nxt_elz,nxt_bbext,
c$omp&   lch,chs)
       iigs = 0
       dirty = .true.
       phi = 0d0
c$omp do schedule (static)
       do il=1,bb_nline
        wl0 = bb_xs(il)%wl0*pc_ang  !in cm
        iz = bb_xs(il)%iz
        if(iz.le.nlte_nelem) cycle ! precaution
        ii = bb_xs(il)%ii
c-- NLTE elements: lines within the model atoms are resonances in the
c-- transport.  Lines to levels above them, and lines of the top ion, stay
c-- here: the lower level is populated from the NLTE population of the
c-- highest model level at or below it (the level itself when it is in the
c-- model atom; the top state for the top ion), with Boltzmann excitation
c-- at T_e above that level.  Other stages are not populated.
c-- Line-list and model-atom energies of a level agree to ~1e-4.
        jion = 0
        if(nxt_isel(iz)) then
c-- (in_nltex_bbext = f: only the model atoms' lines, as CMFGEN with the
c-- same atoms)
         if(.not.nxt_bbext) cycle
         jion = nxt_ionzs(iz,ii)
         if(jion==0) cycle
         iel = nxt_elz(iz)
         if(jion>0) then
          eup = bb_xs(il)%chilw + 1d8/bb_xs(il)%wl0
          if(eup <= nxt_etop(jion)*(1d0+1d-4)+1d0) cycle
          ethr = bb_xs(il)%chilw*(1d0+1d-4) + 1d0
          jst = 1
          gref = 0d0
          do k=2,nxa_ion(jion)%nlev
           elv = nxa_ion(jion)%e(k)/(pc_h*pc_c)
           if(elv<=ethr .and. elv>gref) then
            jst = k
            gref = elv
           endif
          enddo
          dchi = max(0d0,bb_xs(il)%chilw - gref)
          gref = nxa_ion(jion)%g(jst)
          jlv = nxa_ion(jion)%lvoff + jst
          jst = nxa_el(iel)%xoff + nxa_ion(jion)%soff +
     &      nxa_ion(jion)%sl(jst)
         else
          dchi = bb_xs(il)%chilw
          gref = nxa_el(iel)%gtop
          jlv = 0
          jst = nxa_el(iel)%xoff + nxa_el(iel)%ns
         endif
        endif
c-- igs pointer
        do igs=iigs,ngsub
         if(wlsub(igs+1)>wl0) exit
         dirty = .true.
        enddo !igs
        iigs = igs
c-- line in group
        if(igs<1) cycle
        if(igs>ngsub) cycle !can't exit in omp
c
c-- update
        if(dirty) then
         dirty = .false.
         wl = .5*(wlsub(igs) + wlsub(igs+1))
         wlinv = 1d0/wl
         dwl = wlsub(igs+1) - wlsub(igs)  !in cm
c-- approximate expfac
         expfac = 1d0 - exp(-hckti*wlinv)
         expfe = 1d0 - exp(-hckt*wlinv)
c-- approximate profile function
         phi = wl**2/(dwl*pc_c)
        endif
c
c-- profile function
*       phi = wl0**2/(dwl*pc_c)  !exact phi
c
c-- evaluate cap
        do i=1,gas_ncell
         if(gas_mass(i)<=0d0) cycle
         if(jion/=0) then
          ocggrnd = nxt_nelloc(iel,i)*nxt_xloc(jst,i)/gref
          if(jlv>0) ocggrnd = ocggrnd*wlv(jlv,i)
          boltz = exp(-dchi*hckt(i))*expfe(i)
         else
          ocggrnd = grndlev(i,ii,iz)
          boltz = exp(-bb_xs(il)%chilw*hckti(i))*expfac(i)
         endif
         if(ocggrnd<=0d0) cycle
*        expfac = 1d0 - exp(-hckt(i)/wl0)  !exact expfac
         caphelp = phi*bb_xs(il)%gxs*ocggrnd*boltz
         if(bbs_on) then
c-- Sobolev strength K of the line, expansion opacity, thermalized share
          kk = caphelp/phi*wl0
          if(kk>0d0) then
           fq = bbs_fq(kk,qarr(:,i),warr(:,i),qavg(i),qmin(i),
     &      qmax(i))
           if(bbs_sobolev) caphelp = caphelp*fq/kk
           if(bbs_eps<0d0) then
            eps = bbs_epsl(wl0,nearr(i),gas_temp(i),ii,fq/kk)
           else
            eps = bbs_eps
           endif
           capsc(i,igs) = capsc(i,igs) + (1d0-eps)*caphelp
           caphelp = eps*caphelp
          endif
         endif
         cap(i,igs) = cap(i,igs) + caphelp
         if(lch) chs(i,igs,5) = chs(i,igs,5) + caphelp
c-- emission opacity
         capemit(i,igs) = capemit(i,igs) + caphelp
c-- emissivity for output
         B_nu = (wl**2/pc_c)*planck(wl,gas_temp(i)) !factor of lambda**2/c for B_nu to B_lambda conversion
         emithelp = caphelp*B_nu
         emiss(i,igs) = emiss(i,igs) + emithelp
        enddo !i
       enddo !il !bb_nline
c
c$omp end do
c$omp end parallel
c
      endif !in_nobbopac
c
      t1 = t_time()
c
c-- bound-free
      if(.not. in_nobfopac) then
c
       do iz=1,gas_nelem
        do i=1,gas_ncell
         if(gas_mass(i)<=0d0) cycle
         forall(ii=1:min(iz,ion_el(iz)%ni - 1))
     &    grndlev(i,ii,iz) = ion_grndlev(iz,i)%oc(ii)
        enddo !i
       enddo !iz
c
c-- recombination emission: with the electron temperature from the thermal
c-- balance the ions are not in LTE at T_e, and Kirchhoff's law with the
c-- actual ground state overestimates (or underestimates) the emission.
c-- The emitting ground state is the one in Saha equilibrium with the
c-- ground state of the next ion at T_e (identical in LTE at T_e).
       grndst = grndlev
       if(in_tesolve) then
        do iz=1,gas_nelem
         if(nxt_isel(iz)) cycle
         do i=1,gas_ncell
          if(gas_mass(i)<=0d0) cycle
          nedens = gas_nelec(i)*gas_natom(i)/gas_volcl(i)
          do ii=1,min(iz,ion_el(iz)%ni - 1)
           argx = min(ion_el(iz)%i(ii)%e/(pc_kb*gas_temp(i)),650d0)
           grndst(i,ii,iz) = ion_grndlev(iz,i)%oc(ii+1)*nedens*
     &       0.5d0*ion_grndlev(iz,i)%ginv(ii+1)/
     &       ion_grndlev(iz,i)%ginv(ii)*
     &       4.1412d-16*gas_temp(i)**(-1.5d0)*exp(argx)
c-- not more than all atoms of the element in this ground state
           grndst(i,ii,iz) = min(grndst(i,ii,iz),
     &       gas_natom(i)*gas_natomfr(iz,i)/gas_volcl(i))
          enddo !ii
         enddo !i
        enddo !iz
       endif
c
c$omp parallel do
c$omp& schedule(static) default(none)
c$omp& private(i,ii,iz,wl,en,ie,xs,B_nu)
c$omp& shared(ngsub,gas_ncell,gas_mass,gas_temp,grndlev,wlsub,
c$omp&  cap,capemit,emiss,ion_el,nxt_isel,grndst,lch,chs)
       do igs=1,ngsub
        wl = wlsub(igs)  !in cm
        en = pc_h*pc_c/(pc_ev*wl) !photon energy in eV
        do iz=1,gas_nelem
         if(nxt_isel(iz)) cycle !NLTE elements below
         do ii=1,min(iz,ion_el(iz)%ni - 1) !last stage is bare nucleus
          ie = iz - ii + 1
          xs = bfxs(iz,ie,en)
          if(xs==0d0) cycle
          do i=1,gas_ncell
            if(gas_mass(i)<=0d0) cycle
            cap(i,igs) = cap(i,igs) + xs*pc_mbarn*grndlev(i,ii,iz)
            if(lch) then
             chs(i,igs,3) = chs(i,igs,3) + xs*pc_mbarn*grndlev(i,ii,iz)
             chs(i,igs,4) = chs(i,igs,4) + xs*pc_mbarn*grndst(i,ii,iz)
            endif
c-- emission opacity
            capemit(i,igs) = capemit(i,igs) +
     &          xs*pc_mbarn*grndst(i,ii,iz)
c-- emissivity for output
            B_nu = (wl**2/pc_c)*planck(wl,gas_temp(i))
            emiss(i,igs) = emiss(i,igs) +
     &          xs*pc_mbarn*grndst(i,ii,iz)*B_nu
          enddo !i
         enddo !ii
        enddo !iz
!       write(6,*) 'wl done:',igs !DEBUG
!       write(6,*) cap(:,igs) !DEBUG
       enddo !igs
c$omp end parallel do
c
c-- NLTE elements: all levels (group means of the cross-sections), with
c-- stimulated recombination.  Absorption only: the recombination emission
c-- comes from the macro-atom.
      ndmp = 0
      call get_environment_variable('SL_OPACDUMP',dmpenv,status=ios)
      if(ios==0 .and. in_nltex) then
       do k=1,20
        read(dmpenv,*,iostat=ios) dmpc(1:k)
        if(ios/=0) exit
        ndmp = k
       enddo
       allocate(dmc(ngsub,ndmp,3),dme(ngsub,ndmp,3))
       allocate(dmel(ngsub,nxa_nion,ndmp,2))
       allocate(cprev(ngsub),eprev(ngsub))
       dmc = 0d0; dme = 0d0; dmel = 0d0
       do idm=1,ndmp
        i = dmpc(idm) - gas_icell1 + 1
        if(i<1 .or. i>gas_ncell) cycle
        dmc(:,idm,1) = cap(i,:)
        dme(:,idm,1) = capemit(i,:)
       enddo
      endif
      if(in_nltex) then
       gas_capnbf = 0.
       gas_emnbf = 0.
       allocate(capn(ngsub),emn(ngsub))
c-- core shells of the NLTE ions and top states (Verner & Yakovlev 1995):
c-- X-ray absorption next to the valence shell of the model atoms;
c-- absorption only (fast photoelectrons), not in gas_capnbf
       allocate(sinn(ngsub,nxa_nion+size(nxa_el)))
       do igs=1,ngsub
        en = pc_h*pc_c/(pc_ev*0.5d0*(wlsub(igs)+wlsub(igs+1)))
        do jion=1,nxa_nion
         sinn(igs,jion) = pc_mbarn*bfxs_inner(nxa_ion(jion)%z,
     &     nxa_ion(jion)%z-nxa_ion(jion)%stage+1,en)
        enddo
        do iel=1,size(nxa_el)
         jion = nxa_el(iel)%ion(nxa_el(iel)%nion)
         sinn(igs,nxa_nion+iel) = pc_mbarn*bfxs_inner(nxa_el(iel)%z,
     &     nxa_el(iel)%z-nxa_ion(jion)%stage,en)
        enddo
       enddo
c-- (in_nltex_coreheat) dI of the stages that the Auger rule
c-- (nltexmod, aug_rates) puts each ion up: two for 4 or more electrons,
c-- one for 3, none for fewer or past the top state; the NLTE ions' from
c-- the model atoms, the top states' (no model ion above them; one or two
c-- stages above the model) from data.ion
       allocate(dicore(nxa_nion+size(nxa_el)))
       dicore = 0d0
       ndimiss = 0
       if(in_nltex_coreheat .and. in_nltex_auger) then
        do iel=1,size(nxa_el)
         do j=1,nxa_el(iel)%nion
          jion = nxa_el(iel)%ion(j)
          ii = nxa_ion(jion)%z - nxa_ion(jion)%stage + 1
          if(ii<3) cycle
          k = 2
          if(ii==3) k = 1
          if(j+k > nxa_el(iel)%nion+1) cycle
          do l=j,j+k-1
           dicore(jion) = dicore(jion) +
     &       nxa_ion(nxa_el(iel)%ion(l))%chi/pc_ev
          enddo
         enddo
         jion = nxa_el(iel)%ion(nxa_el(iel)%nion)
         iz = nxa_el(iel)%z
         ii = iz - nxa_ion(jion)%stage
         if(ii<3) cycle
         k = 2
         if(ii==3) k = 1
         help = 0d0
         do l=nxa_ion(jion)%stage+1,nxa_ion(jion)%stage+k
          if(iz>gas_nelem) then
           help = -1d0
          elseif(l>ion_el(iz)%ni) then
           help = -1d0
          elseif(ion_el(iz)%i(l)%e<=0d0) then
           help = -1d0
          endif
          if(help<0d0) exit
          help = help + ion_el(iz)%i(l)%e/pc_ev
         enddo
         if(help>0d0) then
          dicore(nxa_nion+iel) = help
         else
          ndimiss = ndimiss + 1
         endif
        enddo
        if(impi==0 .and. ndimiss>0) write(6,'(1x,a,i4,a)')
     &    'opacity_nlte: in_nltex_coreheat:',ndimiss,
     &    ' top states without data.ion energies, dI = 0 (all heat)'
       endif
c-- (in_nltex_kfluor: the K shell of Z >= 20, times omega_K E_Ka/h nu;
c-- the NLTE ions need one subgroup per group)
       if(nxt_kfl) then
        if(ngsub/=grp_ng) stop 'opacity_nlte: in_nltex_kfluor, ngs=1'
        allocate(skn(ngsub,nxa_nion+size(nxa_el)),kfel(size(nxa_el)))
        skn = 0d0
        kfel = 0
        do kf=1,nxt_nfl
         kfel(nxt_flel(kf)) = kf
        enddo
        gas_capfl = 0.
        do igs=1,ngsub
         en = pc_h*pc_c/(pc_ev*0.5d0*(wlsub(igs)+wlsub(igs+1)))
         do jion=1,nxa_nion
          kf = kfel(nxa_ion(jion)%el)
          if(kf==0) cycle
          skn(igs,jion) = pc_mbarn*bfxs_kshell(nxa_ion(jion)%z,
     &      nxa_ion(jion)%z-nxa_ion(jion)%stage+1,en)*
     &      nxt_flom(kf)*nxt_flek(kf)/en
         enddo
         do iel=1,size(nxa_el)
          kf = kfel(iel)
          if(kf==0) cycle
          jion = nxa_el(iel)%ion(nxa_el(iel)%nion)
          skn(igs,nxa_nion+iel) = pc_mbarn*bfxs_kshell(nxa_el(iel)%z,
     &      nxa_el(iel)%z-nxa_ion(jion)%stage,en)*
     &      nxt_flom(kf)*nxt_flek(kf)/en
         enddo
        enddo
       endif
       do i=1,gas_ncell
        if(gas_mass(i)<=0d0) cycle
        capn = 0d0
        emn = 0d0
        idm = 0
        do k=1,ndmp
         if(dmpc(k)==gas_icell1+i-1) idm = k
        enddo
        do lv=1,nxa_nlv
         iel = nxa_lvel(lv)
         nl = nxt_nelloc(iel,i)
         if(nl<=0d0) cycle
         if(idm>0) then
          cprev = capn
          eprev = emn
         endif
         o = nxa_el(iel)%xoff
c-- LTE population relative to the actual continuum (level 1 of the next
c-- ion), times exp(-h nu0/kT) (applied with the frequency below)
         wcl = 1d0
         if(nxa_lvcl(lv)>0) wcl = wlv(nxa_lvcl(lv),i)
         xstar = nxt_xloc(o+nxa_lvc(lv),i)*wcl*nxt_neloc(i)*
     &     nxa_lvphi(lv)*4.1412d-16*gas_temp(i)**(-1.5d0)*
     &     nxd_lvw(lv,pdis(:,i))
         do igs=1,min(nxa_g1(lv),ngsub)
          capn(igs) = capn(igs) + nl*nxt_xloc(o+nxa_lvs(lv),i)*
     &      wlv(lv,i)*nxa_sgm(nxa_sgo(lv)+igs)
         enddo !igs
c-- stimulated recombination: from the edge up to h(nu-nu0) = 40 kT
         do igs=min(nxa_g1(lv),ngsub),1,-1
          nu = max(2d0*pc_c/(wlsub(igs)+wlsub(igs+1)),nxa_lvnu0(lv))
          argx = pc_h*(nu-nxa_lvnu0(lv))/(pc_kb*gas_temp(i))
          if(argx>40d0) exit
          capn(igs) = capn(igs) - nl*xstar*exp(-argx)*
     &    nxa_sgm(nxa_sgo(lv)+igs)
          emn(igs) = emn(igs) + nl*xstar*exp(-argx)*
     &    nxa_sgm(nxa_sgo(lv)+igs)
         enddo !igs
c-- level dissolution: the dissolved continuum below the edge
         if(nxd_on .and. pdis(1,i)>0d0) then
          if(nxd_ga(lv)>0) then
           nuc = nxd_numin(nxa_lvnu0(lv),nxd_z(lv),pdis(:,i))
           do igs=nxd_ga(lv),min(nxd_gb(lv),ngsub)
            if(pc_c/wlsub(igs)<=nuc) exit
            call nxd_gint(lv,igs,pdis(:,i),gas_temp(i),nuc,dm,dh,dhs,
     &        dsp)
            if(dm<=0d0) cycle
            nu = 2d0*pc_c/(wlsub(igs)+wlsub(igs+1))
            argx = pc_h*(nu-nxa_lvnu0(lv))/(pc_kb*gas_temp(i))
            capn(igs) = capn(igs) + nl*(nxt_xloc(o+nxa_lvs(lv),i)*
     &        wlv(lv,i) - xstar*exp(-argx))*dm
            emn(igs) = emn(igs) + nl*xstar*exp(-argx)*dm
           enddo
          endif
         endif
         if(idm>0) then
          jion = nxa_lvion(lv)
          dmel(:,jion,idm,1) = dmel(:,jion,idm,1) + capn - cprev
          dmel(:,jion,idm,2) = dmel(:,jion,idm,2) + emn - eprev
         endif
        enddo !lv
        do igs=1,ngsub
         capn(igs) = max(0d0,capn(igs))
         cap(i,igs) = cap(i,igs) + capn(igs)
         gas_capnbf(igs,i) = sngl(capn(igs))
c-- recombination emissivity (Milne): eta = 2h nu^3/c^2 n* e^-h nu/kT sigma,
c-- integrated over the group (midpoint) and divided by sigma_SB T^4/pi, as
c-- the Planck group integrals (the DDMC source spectrum, ddmc_spectra)
         nu1 = pc_c/wlsub(igs+1)
         nu2 = pc_c/wlsub(igs)
         nu = 0.5d0*(nu1+nu2)
         gas_emnbf(igs,i) = sngl(emn(igs)*2d0*pc_h*nu**3/pc_c**2*
     &     (nu2-nu1)/(pc_sb*gas_temp(i)**4/pc_pi))
        enddo !igs
c-- core shells
        do iel=1,size(nxa_el)
         nl = nxt_nelloc(iel,i)
         if(nl<=0d0) cycle
         o = nxa_el(iel)%xoff
         do j=1,nxa_el(iel)%nion
          jion = nxa_el(iel)%ion(j)
          help = nl*sum(nxt_xloc(o+nxa_ion(jion)%soff+1:
     &      o+nxa_ion(jion)%soff+nxa_ion(jion)%nsl,i))
          cap(i,:) = cap(i,:) + help*sinn(:,jion)
          if(lch) chs(i,:,1) = chs(i,:,1) + help*sinn(:,jion)
          if(lch .and. dicore(jion)>0d0) then
           do igs=1,ngsub
            fdi = dicore(jion)*pc_ev*0.5d0*(wlsub(igs)+wlsub(igs+1))/
     &        (pc_h*pc_c)
            chs(i,igs,6) = chs(i,igs,6) + help*sinn(igs,jion)*
     &        min(fdi,1d0)
           enddo
          endif
          if(nxt_kfl) then
           kf = kfel(iel)
           if(kf>0) gas_capfl(:,i,kf) = gas_capfl(:,i,kf) +
     &       sngl(help*skn(:,jion))
          endif
         enddo
c-- (in_nltex_topcore: not those of the top states; in_shock_nocore:
c-- not in the prescribed shock cells)
         if(.not.in_nltex_topcore .and. .not.(in_shock_nocore .and.
     &     src_tsh(gas_icell1+i-1)>0d0)) then
          help = nl*nxt_xloc(o+nxa_el(iel)%ns,i)
          cap(i,:) = cap(i,:) + help*sinn(:,nxa_nion+iel)
          if(lch) chs(i,:,2) = chs(i,:,2) + help*sinn(:,nxa_nion+iel)
          if(lch .and. dicore(nxa_nion+iel)>0d0 .and.
     &      in_nltex_topemit=='none') then
           do igs=1,ngsub
            fdi = dicore(nxa_nion+iel)*pc_ev*
     &        0.5d0*(wlsub(igs)+wlsub(igs+1))/(pc_h*pc_c)
            chs(i,igs,7) = chs(i,igs,7) + help*sinn(igs,nxa_nion+iel)*
     &        min(fdi,1d0)
           enddo
          endif
          if(nxt_kfl) then
           kf = kfel(iel)
           if(kf>0) gas_capfl(:,i,kf) = gas_capfl(:,i,kf) +
     &       sngl(help*skn(:,nxa_nion+iel))
          endif
         endif
        enddo !iel
       enddo !i
       deallocate(capn,emn,sinn,dicore)
       if(allocated(skn)) deallocate(skn,kfel)
      endif
c
c-- Rayleigh scattering by H I in the ground state, in the scattering
c-- opacity: cool dense H I gas in the blue and UV, and the Lorentz wings
c-- of Lyman alpha (in_rayleigh = 'lyman': rayleighmod, the subgroup means
c-- of the cross-section with the Lyman resonances; 'kurucz': Kurucz 1970,
c-- ATLAS9 HRAYOP, Dalgarno's fit with the frequency capped at Lyman alpha)
      if(bbs_on .and. in_rayleigh/='none') then
       if(in_rayleigh/='kurucz') then
        do igs=1,ngsub+1
         nusub(igs) = pc_c/wlsub(igs)
        enddo
        call ray_groups(ngsub+1,nusub,rsub)
       endif
       do igs=1,ngsub
        if(in_rayleigh/='kurucz') then
         xs = cthomson*rsub(igs)
        else
         wl = max(0.5d8*(wlsub(igs)+wlsub(igs+1)),1217.2d0)
         en = wl*wl
         xs = (5.799d-13 + 1.422d-6/en + 2.784d0/(en*en))/(en*en)
        endif
        do i=1,gas_ncell
         if(gas_mass(i)<=0d0) cycle
         if(nxt_isel(1)) then
          iel = nxt_elz(1)
          nl = nxt_nelloc(iel,i)*nxt_xloc(nxa_el(iel)%xoff+1,i)*
     &      wlv(nxa_el(iel)%lvoff+1,i)
         elseif(gas_nelem>=1) then
          nl = grndlev(i,1,1)
         else
          nl = 0d0
         endif
         capry(i,igs) = nl*xs
         capsc(i,igs) = capsc(i,igs) + nl*xs
        enddo !i
       enddo !igs
      endif
c
      endif !in_nobfopac
c
      do idm=1,ndmp
       i = dmpc(idm) - gas_icell1 + 1
       if(i<1 .or. i>gas_ncell) cycle
       dmc(:,idm,2) = cap(i,:)
       dme(:,idm,2) = capemit(i,:)
      enddo
      t2 = t_time()
c
c-- free-free
      if(.not. in_noffopac) then
c
c-- simple variant: nearest data grid point
       hlparr = (gas_natom/gas_volcl)**2*gas_nelec
       lwarn = .true.
c$omp parallel do default(none)
c$omp& schedule(static)
c$omp& private(i,iz,wl,wlinv,u,ru,du,iu,help,gg,rgg,dgg,igg,gff,B_nu,
c$omp&   z2,o)
c$omp& shared(ngsub,lwarn,hckt,hlparr,gas_ncell,gas_mass,gas_natomfr,
c$omp&   gas_z2,in_fflegacy,nxt_isel,nxt_elz,nxt_xloc,nxa_el,
c$omp&   gas_temp,wlsub,grp_wl,cap,capemit,emiss,ff_gff)
       do igs=1,ngsub
        wl = wlsub(igs)  !in cm
        wlinv = 1d0/wl  !in cm
c-- gcell loop
        do i=1,gas_ncell
         if(gas_mass(i)<=0d0) cycle
         u = hckt(i)*wlinv
         ru = 10d0*(log10(u) + 4d0) + 1d0
         iu = floor(ru)
         iu = max(iu,1)
         iu = min(iu,ff_nu-1)
         du = ru - iu
c
c-- element loop
         help = c1*sqrt(hckt(i))*(1d0 - exp(-u))*wl**3*hlparr(i)
         do iz=1,gas_nelem
c-- ions of charge z weighted by z^2: ion fractions from the EOS, the NLTE
c-- H II fraction for H (in_fflegacy: charge Z for all atoms)
          if(in_fflegacy) then
           z2 = dble(iz**2)
          elseif(nxt_isel(iz)) then
c-- NLTE element: charges of its states
           o = nxa_el(nxt_elz(iz))%xoff
           z2 = sum(nxa_el(nxt_elz(iz))%chg**2*
     &       nxt_xloc(o+1:o+nxa_el(nxt_elz(iz))%ns,i))
          else
           z2 = gas_z2(iz,i)
          endif
          if(z2<=0d0) cycle
          gg = z2*pc_rydberg*hckt(i)
          rgg = 5d0*(log10(gg) + 4d0) + 1d0
          igg = floor(rgg)
          igg = max(igg,1)
          igg = min(igg,ff_ngg-1)
          dgg = rgg - igg
c
c-- bilinear inter-extrapolation
          gff = (1d0-du)*(1d0-dgg)*ff_gff(iu,igg) +
     &          du*(1d0-dgg)*ff_gff(iu+1,igg) +
     &          (1d0-du)*dgg*ff_gff(iu,igg+1) +
     &          du*dgg*ff_gff(iu+1,igg+1)
          if(rgg>ff_ngg) gff = max(gff,1d0)
c-- cross section
          cap(i,igs) = cap(i,igs) +
     &      help*gff*z2*gas_natomfr(iz,i)
          capemit(i,igs) = capemit(i,igs) +
     &      help*gff*z2*gas_natomfr(iz,i)
c-- emissivity for output
          if(capemit(i,igs)/=capemit(i,igs))
     &       write(6,*) i,grp_wl(igs)/pc_ang,capemit(i,igs)
          B_nu = (wl**2/pc_c)*planck(wl,gas_temp(i))
          emiss(i,igs) = emiss(i,igs) +
     &      help*gff*z2*gas_natomfr(iz,i)*B_nu
         enddo !iz
        enddo !i
       enddo !igs
c$omp end parallel do
c
      endif !in_noffopac
c
      t3 = t_time()
c
c-- collapse subgridding
      if(grp_ngs/=1) then
       help = 1d0/grp_ngs  !assume evenly spaced subgroups
       do ig=1,grp_ng
        i = (ig-1)*grp_ngs + 1
        j = i + grp_ngs - 1
c-- absorption opacity
c-- first read
        capp = sum(cap(:,i:j), dim=2, mask=cap(:,i:j)>0d0)*help
        capr = sum(1d0/cap(:,i:j), dim=2, mask=cap(:,i:j)>0d0)*help
        where(capr>0d0) capr = 1d0/capr
c-- then overwrite
        cap(:,ig) = (1d0-in_opacmixrossel)*capp + in_opacmixrossel*capr
c-- "emission opacity"
c-- first read
        capp = 0d0
        capr = 0d0
        capp = sum(capemit(:,i:j), dim=2, mask=capemit(:,i:j)>0d0)*
     &    help
        capr = sum(1d0/capemit(:,i:j), dim=2,
     &    mask=capemit(:,i:j)>0d0)*help
        where(capr>0d0) capr = 1d0/capr
c-- overwrite
        capemit(:,ig) = (1d0-in_opacmixrossel)*capp +
     &    in_opacmixrossel*capr
c-- emissivity
        emiss(:,ig) = sum(emiss(:,i:j), dim=2, mask=emiss(:,i:j)>0d0)*
     &    help
c-- line scattering
        capsc(:,ig) = sum(capsc(:,i:j), dim=2)*help
        capry(:,ig) = sum(capry(:,i:j), dim=2)*help
c-- (the channels of the LTE-opacity term: group means)
        if(lch) then
         do k=1,7
          chs(:,ig,k) = sum(chs(:,i:j,k), dim=2)*help
         enddo
        endif
       enddo !ig
      endif
c
c-- save
      if(bbs_on) gas_capsc = transpose(sngl(capsc(:,:grp_ng)))
c-- (the Rayleigh share of the scattering opacity)
      if(bbs_on) then
       where(capsc(:,:grp_ng)>0d0) capry(:,:grp_ng) =
     &   min(capry(:,:grp_ng)/capsc(:,:grp_ng),1d0)
       gas_fray = transpose(sngl(capry(:,:grp_ng)))
      endif
c
c-- in_nltex_topemit: emission of the top states' core-shell absorption,
c-- shape kappa*B_nu(T_e) (the recombination continuum); 'kirc' as is
c-- (Kirchhoff with the actual top-state population), 'econ' scaled so
c-- that 4 pi int kappa J dnu (last Monte Carlo J) is re-emitted: the
c-- energy of the photoionized top state returns as radiation, not heat
c-- (Kirchhoff before the first Monte Carlo J)
      if(lch) then
       if(allocated(gas_capch)) then
        if(size(gas_capch,1)/=grp_ng .or.
     &    size(gas_capch,2)/=gas_ncell) deallocate(gas_capch,gas_topes,
     &    gas_topdi)
       endif
       if(.not.allocated(gas_capch)) allocate(
     &   gas_capch(grp_ng,gas_ncell,7),gas_topes(gas_ncell),
     &   gas_topdi(gas_ncell))
       gas_topes = 0d0
       gas_topdi = 0d0
       nstpg = 0
       ncapg = 0
       if(in_nltex_topemit/='none') then
        do i=1,gas_ncell
         if(gas_mass(i)<=0d0) cycle
         stp = 1d0
         if(in_nltex_topemit=='econ' .and. nxt_have_mc .and.
     &     nxt_ng==grp_ng) then
          lg = gas_icell1 + i - 1
          hktn = pc_h/(pc_kb*gas_temp(i))
          sa = 0d0
          sb = 0d0
          do ig=1,grp_ng
           bgv = 0d0
           if(hktn*nxt_nug(ig)<700d0) bgv = 2d0*pc_h*nxt_nug(ig)**3/
     &       pc_c**2/(exp(hktn*nxt_nug(ig)) - 1d0)
           sa = sa + chs(i,ig,2)*nxt_jg(ig,lg)*nxt_dnug(ig)
           sb = sb + chs(i,ig,2)*bgv*nxt_dnug(ig)
          enddo
          stp = 0d0
c-- (the ratio overflows where B_nu(T_e) of the shells' X-ray groups
c-- underflows against the J there, a cool cell: then Kirchhoff, counted)
          if(sb>0d0) then
           if(sa*1d-290 < sb) then
            stp = sa/sb
           else
            stp = 1d0
            nstpg = nstpg + 1
           endif
          endif
         endif
         gas_topes(i) = stp
         do ig=1,grp_ng
          capemit(i,ig) = capemit(i,ig) + stp*chs(i,ig,2)
          wl = 0.5d0*(grp_wl(ig) + grp_wl(ig+1))
          emiss(i,ig) = emiss(i,ig) + stp*chs(i,ig,2)*
     &      (wl**2/pc_c)*planck(wl,gas_temp(i))
         enddo
        enddo
       endif
c-- (in_nltex_coreheat, with in_nltex_topemit = 'none') the top states
c-- re-emit the dI share of their core-shell absorption (channel 7) as
c-- their recombination continuum, kappa*B_nu(T_e) scaled so that
c-- 4 pi int kappa_7 J dnu (last Monte Carlo J) returns (Kirchhoff before
c-- the first Monte Carlo J); the rest of h nu heats
       if(in_nltex_coreheat .and. in_nltex_topemit=='none') then
        do i=1,gas_ncell
         if(gas_mass(i)<=0d0) cycle
         if(all(chs(i,:grp_ng,7)<=0d0)) cycle
         stp = 1d0
         if(nxt_have_mc .and. nxt_ng==grp_ng) then
          lg = gas_icell1 + i - 1
          hktn = pc_h/(pc_kb*gas_temp(i))
          sa = 0d0
          sb = 0d0
          do ig=1,grp_ng
           bgv = 0d0
           if(hktn*nxt_nug(ig)<700d0) bgv = 2d0*pc_h*nxt_nug(ig)**3/
     &       pc_c**2/(exp(hktn*nxt_nug(ig)) - 1d0)
           sa = sa + chs(i,ig,7)*nxt_jg(ig,lg)*nxt_dnug(ig)
           sb = sb + chs(i,ig,7)*bgv*nxt_dnug(ig)
          enddo
          stp = 0d0
          if(sb>0d0) then
           if(sa*1d-290 < sb) then
            stp = sa/sb
           else
            stp = 1d0
            nstpg = nstpg + 1
           endif
          endif
         endif
c-- (the scale stp = sa/sb passes the guard above but can still make
c-- stp*kappa_7 exceed the single-precision range of gas_capemit where
c-- B_nu(T_e) is tiny in the groups of kappa_7 (a cool cell absorbing
c-- X-rays): there stp is capped at 1e30/max kappa_7, which keeps the
c-- re-emission finite and below its J-balanced value in those cells)
         cmx = maxval(chs(i,:grp_ng,7))
         if(stp*cmx > 1d30) then
          stp = 1d30/cmx
          ncapg = ncapg + 1
         endif
         gas_topdi(i) = stp
         do ig=1,grp_ng
          capemit(i,ig) = capemit(i,ig) + stp*chs(i,ig,7)
          wl = 0.5d0*(grp_wl(ig) + grp_wl(ig+1))
          emiss(i,ig) = emiss(i,ig) + stp*chs(i,ig,7)*
     &      (wl**2/pc_c)*planck(wl,gas_temp(i))
         enddo
        enddo
       endif
       if(nstpg>0) write(6,'(1x,a,i5,a,i3)') 'opacity_nlte: '//
     &   're-emission scale of the top states overflowed in',nstpg,
     &   ' cells, Kirchhoff there; rank',impi
       if(ncapg>0) write(6,'(1x,a,i5,a,i3)') 'opacity_nlte: '//
     &   'core-shell re-emission scale capped (real*4 range) in',
     &   ncapg,' cells; rank',impi
       do k=1,7
        gas_capch(:,:,k) = transpose(sngl(chs(:,:grp_ng,k)))
       enddo
       deallocate(chs)
      endif
      gas_cap = transpose(sngl(cap(:,:grp_ng)))
      gas_capemit = transpose(sngl(capemit(:,:grp_ng)))
      gas_emiss = transpose(sngl(emiss(:,:grp_ng)))
c
c-- sanity check
      j = 0
      do i=1,gas_ncell
       if(gas_mass(i)<=0d0) cycle
       do ig=1,grp_ng
        if(gas_cap(ig,i)==0.) j = ior(j,1)
        if(gas_cap(ig,i)<0.) j = ior(j,2)
        if(gas_cap(ig,i)/=gas_cap(ig,i)) j = ior(j,4)
        if(gas_cap(ig,i)>huge(gas_cap)) j = ior(j,8)
       enddo !ig
      enddo !i
      if(iand(j,1)/=0) write(0,*) 'opacity_calc: some cap==0'
      if(iand(j,2)/=0) write(0,*) 'opacity_calc: some cap<0'
      if(iand(j,4)/=0) write(0,*) 'opacity_calc: some cap==NaN'
      if(iand(j,4)/=0) stop 'opacity_calc: NaN in cap'
      if(iand(j,8)/=0) write(0,*) 'opacity_calc: some cap==inf'
c-- refine sanity check
      if(j>0) then
       j = 0
       do i=1,gas_ncell
        if(gas_mass(i)<=0d0) cycle
        do ig=1,grp_ng
         if(gas_cap(ig,i)/=0.) j = ior(j,1)
         if(gas_cap(ig,i)>=0.) j = ior(j,2)
         if(gas_cap(ig,i)==gas_cap(ig,i)) j = ior(j,4)
         if(gas_cap(ig,i)<=huge(gas_cap)) j = ior(j,8)
        enddo !ig
       enddo !i
       if(iand(j,1)==0) write(0,*) 'opacity_calc: all cap==0'
       if(iand(j,2)==0) write(0,*) 'opacity_calc: all cap<0'
       if(iand(j,4)==0) write(0,*) 'opacity_calc: all cap==NaN'
       if(iand(j,8)==0) write(0,*) 'opacity_calc: all cap==inf'
      endif
c
c-- sanity check ! capemit
      j = 0
      do i=1,gas_ncell
       if(gas_mass(i)<=0d0) cycle
       do ig=1,grp_ng
        if(gas_capemit(ig,i)==0.) j = ior(j,1)
        if(gas_capemit(ig,i)<0.) j = ior(j,2)
        if(gas_capemit(ig,i)/=gas_capemit(ig,i)) j = ior(j,4)
        if(gas_capemit(ig,i)>huge(gas_capemit)) j = ior(j,8)
       enddo !ig
      enddo !i
      if(iand(j,1)/=0) write(0,*) 'opacity_calc: some capemit==0'
      if(iand(j,2)/=0) write(0,*) 'opacity_calc: some capemit<0'
      if(iand(j,4)/=0) write(0,*) 'opacity_calc: some capemit==NaN'
      if(iand(j,4)/=0) stop 'opacity_calc: NaN in capemit'
      if(iand(j,8)/=0) write(0,*) 'opacity_calc: some capemit==inf'
c-- refine sanity check
      if(j>0) then
       j = 0
       do i=1,gas_ncell
        if(gas_mass(i)<=0d0) cycle
        do ig=1,grp_ng
         if(gas_capemit(ig,i)/=0.) j = ior(j,1)
         if(gas_capemit(ig,i)>=0.) j = ior(j,2)
         if(gas_capemit(ig,i)==gas_capemit(ig,i)) j = ior(j,4)
         if(gas_capemit(ig,i)<=huge(gas_capemit)) j = ior(j,8)
        enddo !ig
       enddo !i
       if(iand(j,1)==0) write(0,*) 'opacity_calc: all capemit==0'
       if(iand(j,2)==0) write(0,*) 'opacity_calc: all capemit<0'
       if(iand(j,4)==0) write(0,*) 'opacity_calc: all capemit==NaN'
       if(iand(j,8)==0) write(0,*) 'opacity_calc: all capemit==inf'
      endif
c
c-- sanity check ! emiss
      j = 0
      do i=1,gas_ncell
       if(gas_mass(i)<=0d0) cycle
       do ig=1,grp_ng
        if(gas_emiss(ig,i)==0.) j = ior(j,1)
        if(gas_emiss(ig,i)<0.) j = ior(j,2)
        if(gas_emiss(ig,i)/=gas_emiss(ig,i)) j = ior(j,4)
        if(gas_emiss(ig,i)>huge(gas_emiss)) j = ior(j,8)
       enddo !ig
      enddo !i
      ! if(iand(j,1)/=0) write(0,*) 'opacity_calc: some emiss==0'
      if(iand(j,2)/=0) write(0,*) 'opacity_calc: some emiss<0'
      if(iand(j,4)/=0) write(0,*) 'opacity_calc: some emiss==NaN'
      if(iand(j,8)/=0) write(0,*) 'opacity_calc: some emiss==inf'
c-- refine sanity check
      if(j>0) then
       j = 0
       do i=1,gas_ncell
        if(gas_mass(i)<=0d0) cycle
        do ig=1,grp_ng
         if(gas_emiss(ig,i)/=0.) j = ior(j,1)
         if(gas_emiss(ig,i)>=0.) j = ior(j,2)
         if(gas_emiss(ig,i)==gas_emiss(ig,i)) j = ior(j,4)
         if(gas_emiss(ig,i)<=huge(gas_emiss)) j = ior(j,8)
        enddo !ig
       enddo !i
       if(iand(j,1)==0) write(0,*) 'opacity_calc: all emiss==0'
       if(iand(j,2)==0) write(0,*) 'opacity_calc: all emiss<0'
       if(iand(j,4)==0) write(0,*) 'opacity_calc: all emiss==NaN'
       if(iand(j,8)==0) write(0,*) 'opacity_calc: all emiss==inf'
      endif
c
c-- SL_OPACDUMP: components before the NLTE bound-free (LTE lines and
c-- bound-free of the LTE elements), the NLTE bound-free (and core
c-- shells), and free-free; the NLTE bound-free per element: opacity
c-- and sum n* exp(-h nu/kT) sigma (eta = 2 h nu^3/c^2 times it)
      do idm=1,ndmp
       i = dmpc(idm) - gas_icell1 + 1
       if(i<1 .or. i>gas_ncell) cycle
       write(dmpenv,'(a,i4.4)') 'output.opacdump_',dmpc(idm)
       open(77,file=trim(dmpenv),status='replace')
       write(77,'(a,es13.5,a,i4)') '# T_e',gas_temp(i),
     &   '  ions',nxa_nion
       write(77,'(a,99i5)') '# 100Z+stage',(100*nxa_ion(k)%z+
     &   nxa_ion(k)%stage,k=1,nxa_nion)
       write(77,'(a)') '# wl1 wl2 [A]; cap: pre-NLTE-bf, NLTE bf, ff;'//
     &   ' capemit: same; line scatt.; per ion cap_bf, emn_bf'
       do igs=1,ngsub
        if(wlsub(igs)>1300d-8) exit
        write(77,'(2f10.3,1p,7es12.4,200es12.4)') wlsub(igs)*1d8,
     &    wlsub(igs+1)*1d8,dmc(igs,idm,1),
     &    dmc(igs,idm,2)-dmc(igs,idm,1),cap(i,igs)-dmc(igs,idm,2),
     &    dme(igs,idm,1),dme(igs,idm,2)-dme(igs,idm,1),
     &    capemit(i,igs)-dme(igs,idm,2),capsc(i,igs),
     &    (dmel(igs,k,idm,1),dmel(igs,k,idm,2),k=1,nxa_nion)
       enddo
       close(77)
      enddo
      if(ndmp>0) deallocate(dmc,dme,dmel,cprev,eprev)
c
      deallocate(cap)
      deallocate(capemit)
      deallocate(emiss)
      deallocate(capsc,capry)
c
      t4 = t_time()
c-- register timing
      call timereg(t_opac,t4-t0)
      call timereg(t_bb,t1-t0)
      call timereg(t_bf,t2-t1)
      call timereg(t_ff,t3-t2)
c
      contains

      ! Returns the inverse of a matrix calculated by finding the LU
      ! decomposition.  Depends on LAPACK.
      function inv(A,size1,size2) result(Ainv)
      !     --------------------------------------------------
      implicit none
      integer,intent(in) :: size1,size2
      real*8,intent(in) :: A(size1,size2)
      real*8,dimension(size1,size2) :: Ainv

      real*8,dimension(size1) :: work  ! work array for LAPACK
      integer,dimension(size1) :: ipiv   ! pivot indices
      integer :: n, info

      ! External procedures defined in LAPACK
      external DGETRF
      external DGETRI

      ! Store A in Ainv to prevent it from being overwritten by LAPACK
      Ainv = A
      n = size(A,1)

      ! SGETRF computes an LU factorization of a general M-by-N matrix A
      ! using partial pivoting with row interchanges.
      call DGETRF(n, n, Ainv, n, ipiv, info)

      if (info /= 0) then
        stop 'Matrix is numerically singular!'
      end if

      ! SGETRF computes the inverse of a matrix using the LU factorization
      ! computed by DGETRF.
      call DGETRI(n, Ainv, n, ipiv, work, n, info)

      if (info /= 0) then
       stop 'Matrix inversion failed!'
      end if
      end function inv
c
      end subroutine physical_opacity_nlte
c vim: fdm=marker
