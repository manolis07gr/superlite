!This file is part of SuperLite. SuperLite is released under the terms of the GNU GPLv3, see COPYING.
!Copyright (c) 2023 Gururaj A. Wagle.  All rights reserved.
program superlite

  use randommod
  use sourcemod
  use mpimod
  use transportmod
  use inputparmod
  use groupmod
  use gridmod
  use gasmod
  use particlemod
  use physconstmod
  use miscmod
  use totalsmod

  use inputstrmod
  use fluxmod

  use ionsmod, only:ions_read_data,ions_alloc_grndlev
  use nltemod
  use bfxsmod, only:bfxs_read_data
  use ffxsmod, only:ffxs_read_data
  use timingmod
  use countersmod
  use nltehmod, only:nlteh_set_collfits,nlteh_init
  use nlteatommod, only:nxa_nel,nxa_nion,nxa_ion,nxa_nlin,nxa_nst,nxa_read_cx,nxa_lgn,nxa_el
  use nltextrmod
  use xraysrcmod
  use formalmod, only:fi_spectrum
  use nltexmod, only:nx_esdamp,nx_ovl_dv,nxo_npair,nx_pc_on,nx_ldbse,nx_auger,nx_ovl_lmax,nx_ovl_zmax, &
       nxo_jzm,nx_ovl_addsame,nx_timing,nx_win_tol,nx_ovl_same,nx_ovl_remake,nx_dmask,nx_adamp, &
       nx_gth
  use nltedismod, only:nxd_on,nxd_setup
  use bbsobmod
  use tebalmod, only:te_damp,te_ntemin,te_zsolve,te_secant,te_ldbself,te_damped
  use nltentmod, only:nxn_on,nxn_emax,nxn_de,nxn_init
  use shockciemod, only:shc_read,shc_setup,shc_nel,shc_elz,shc_bias

  implicit none
!***********************************************************************
! TODO and wishlist:
!***********************************************************************
  integer :: ierr, it
  integer :: icell1, ncell !number of cells per rank (gas_ncell)
  real*8 :: t0, t1 !timing
  character(25) :: msg
!-- NLTE model-atom files
  integer :: i, nfatom, j, l
  real*8,allocatable :: shcx(:,:)
  real*8,allocatable :: mcell(:),xh(:),xhe(:)
  real*8,allocatable :: jgfi(:,:) !formal integral: J of the last in_fi_navg iterations
  integer :: nfi
  logical :: lclump = .false.
!-- (convergence test of the NLTE iteration: iterations in a row below
!-- in_nltex_tol; this iteration is the last)
  integer :: nconv = 0
  logical :: lstop = .false.
  character(256) :: fatom(300)
  character(8) :: envv
  character(64) :: envk
!
!-- mpi initialization
  call mpi_init(ierr) !MPI
  call mpi_comm_rank(MPI_COMM_WORLD,impi,ierr) !MPI
  call mpi_comm_size(MPI_COMM_WORLD,nmpi,ierr) !MPI
  lmpi0 = impi==impi0
  nxt_lmpi0 = lmpi0
!-- (diagnostics) escaped line and bound-free luminosity by ion stage
  call get_environment_variable('SL_EMION',envv,status=i)
  flx_emion = i==0 .and. (envv(1:1)=='t' .or. envv(1:1)=='T' .or. envv(1:1)=='1')
!-- (SL_CELLEM) per-cell emission and absorption of the last iteration
!-- (output.cellem_mc) and of the formal integral (output.cellem_fi)
  call get_environment_variable('SL_CELLEM',envv,status=i)
  flx_cellem = i==0 .and. (envv(1:1)=='t' .or. envv(1:1)=='T' .or. envv(1:1)=='1')
!
!-- initialize timing module
  call timingmod_init
  call countersmod_init
!
!--
!-- read and distribut input data
!================================
!-- this is done by the master task only and then broadcasted
  if(lmpi0) then
     t0 = t_time()
!-- startup message
     call banner
!-- read runtime parameters
     call read_inputpars
!-- redirect stdout to file if selected
     call open_logfiles
!-- parse and verify runtime parameters
     call parse_inputpars(nmpi)
!
!-- read input structure
     call read_inputstr(in_grd_igeom,in_ndim,nmpi)
!-- compressed domain, serialize non-void cells
     call inputstr_compress

!-- READ DATA
!-- read ion and level data
     call ions_read_data(gas_nelem)  !ion and level data
!-- read bbxs data
     if(.not.in_nobbopac) then!bound-bound cross section data
       if(in_nlte) then !NLTE
         call read_nlte_data(gas_nelem,in_nlte_nelem)
       else !lte & nebular approximation
         call read_bbxs_data(gas_nelem)
       endif
     endif
!-- read bfxs data
     if(.not.in_nobfopac) call bfxs_read_data !bound-free cross section data
!-- read ffxs data
     if(.not.in_noffopac) call ffxs_read_data !free-free cross section data
!
     t1 = t_time()
     t_setup = t1-t0
  endif !impi
!-- broadcast init info from impi0 rank to all others
  call bcast_permanent !MPI
  call provide_inputpars(nmpi)
!-- domain-decompose input structure
  call scatter_inputstruct(in_ndim,icell1,ncell) !MPI

!--
!-- setup remaining modules
!==========================
!-- wlgrid (before grid setup)
  call groupmod_init
  call fluxgrid_setup

!-- setup spatial grid
  call gridmod_init(lmpi0,grp_ng,str_nc,icell1,ncell)
  call grid_setup
!-- setup gas
  call gasmod_init(lmpi0,icell1,ncell,grp_ng)
  call gas_setup
!-- microclumping: volume filling factors of all cells
  allocate(mcell(grd_ncell))
  mcell = 0d0
  mcell(icell1:icell1+ncell-1) = gas_fcl
  call allreduce_sum(grd_ncell,mcell)
  where(mcell>0d0) grd_fcl = mcell
  deallocate(mcell)
  lclump = any(grd_fcl<1d0)
  if(lclump .and. lmpi0) write(6,'(1x,a,f7.4,a,f7.4)') 'microclumping: volume filling factor', &
       minval(grd_fcl),' -',maxval(grd_fcl)
!-- inputstr no longer needed
  call inputstr_dealloc

!-- create procedure pointers for the selected geometry
  call transportmod_init(grd_igeom)
!-- source particles
  call sourcemod_init(nmpi)
  call shock_temperatures
  if(lmpi0 .and. in_srctype=='lumg') write(6,'(1x,a,i4,a,es9.2,a)') 'shock cells:', &
       count(src_tsh>0d0),', max post-shock T',maxval(src_tsh),' K'
!-- CIE spectra of the shocks: table and the composition of the shock cells
  if(in_srctype=='lumg' .and. trim(in_shock_cie)/='none' .and. any(src_tsh>0d0)) then
     call shc_read(in_shock_cie)
     allocate(shcx(shc_nel,grd_ncell))
     shcx = 0d0
     do i=1,gas_ncell
        l = icell1 + i - 1
        if(src_tsh(l) <= 0d0) cycle
        do j=1,shc_nel
           if(shc_elz(j) <= gas_nelem) shcx(j,l) = gas_natomfr(shc_elz(j),i)
        enddo
     enddo
     call allreduce_sum(size(shcx),shcx)
     call shc_setup(grd_ncell,src_tsh,shcx)
     deallocate(shcx)
     if(lmpi0) write(6,'(1x,2a,i3,a)') 'shocks: CIE spectra from ',trim(in_shock_cie),shc_nel,' elements'
     if(in_shock_hfrac>0d0) then
        call shc_bias(in_shock_hfrac,in_shock_hemin,j)
        if(lmpi0) write(6,'(1x,a,f6.3,a,f9.1,a,i6,a)') 'shocks: share',in_shock_hfrac, &
             ' of the CIE photons drawn above',in_shock_hemin,' eV (',j,' bins), weighted'
        if(j==0 .and. lmpi0) write(6,'(1x,a)') 'shocks: no CIE bin above in_shock_hemin, no hard-band mixture'
     endif
  endif

!-- allocate arrays of sizes retreived in bcast_permanent
  call ions_alloc_grndlev(gas_nelem,gas_ncell)  !ground state occupation numbers
  if(in_nlte) call nlte_alloc_nlev(nlte_nelem,gas_ncell) !NLTE
!-- NLTE elements with line resonances and macro-atom: built-in hydrogen
!-- (in_nlteh) and the ions of the model-atom files
  if(in_nltex) then
     if(in_nlteh) then
        call nlteh_init(in_nlteh_nlev)
!-- H collision fits of data.nlte.h1 (tabulated by the built-in atom)
        if(allocated(nlte_data)) call nlteh_set_collfits(nlte_data(1)%i(1)%nlev,nlte_data(1)%i(1)%nplev, &
             nlte_data(1)%i(1)%glev,nlte_data(1)%i(1)%coll_nlin, &
             nlte_data(1)%i(1)%llw_coll,nlte_data(1)%i(1)%lup_coll, &
             nlte_data(1)%i(1)%C0,nlte_data(1)%i(1)%C1,nlte_data(1)%i(1)%C2, &
             nlte_data(1)%i(1)%C3,nlte_data(1)%i(1)%delE)
     endif
     call atomfiles(in_nltex_atoms,nfatom,fatom)
     if(len_trim(in_nltex_dir)>0) then
        do i=1,nfatom
           if(fatom(i)(1:1)/='/') fatom(i) = trim(in_nltex_dir)//'/'//trim(fatom(i))
        enddo
     endif
!-- (overlapping lines: the partners within in_nltex_overlap, nxt_init)
     nx_ovl_dv = in_nltex_overlap*1d5
     nx_ovl_lmax = in_nltex_ovllmax
     nx_ovl_zmax = in_nltex_ovlz
!-- (SL_NXTIMING=t: the seconds of the statistical equilibrium per gas update)
     call get_environment_variable('SL_NXTIMING',envv,status=i)
     nx_timing = i==0 .and. trim(envv)=='t'
     nxo_jzm = in_nltex_ovljz
     nx_ovl_addsame = in_nltex_ovlsame
     nx_win_tol = in_nltex_iwin
     nx_ovl_same = .not.in_nltex_ovlx
     nx_ovl_remake = in_nltex_ovlremake
     nx_dmask = in_nltex_dmask
     nx_adamp = in_nltex_adamp
     nx_gth = in_nltex_gth
     call nxt_init(grd_ncell,gas_ncell,grp_ng,grp_wl,nfatom,fatom(:nfatom),merge(in_nlteh_nlev,0,in_nlteh))
!-- (in_nltex_kfluor: K-shell fluorescence of the NLTE elements, Z >= 20)
     if(in_nltex_kfluor) then
        call nxt_kfl_init(grd_ncell,gas_ncell,grp_ng)
        if(lmpi0) write(6,'(1x,a,i3,a)') 'K-shell fluorescence (in_nltex_kfluor):',nxt_nfl,' NLTE elements with Z >= 20'
        if(lmpi0 .and. nxt_kfl) write(6,'(1x,a,10(i4,f6.3,f7.0))') '  Z, omega_K, E_Ka [eV]:', &
             (nxa_el(nxt_flel(i))%z,nxt_flom(i),nxt_flek(i),i=1,nxt_nfl)
     endif
!-- (the undamped change per cell for the convergence test, in_nltex_tol)
     if(in_nltex_tol>0d0) then
        allocate(nxt_resid(grd_ncell))
        nxt_resid = 0d0
     endif
     if(lmpi0 .and. nxo_npair>0) write(6,'(1x,a,f7.1,a,i8,a)') 'NLTE lines: overlapping resonance zones '// &
          'within',in_nltex_overlap,' km/s (',nxo_npair/2,' pairs)'
!-- charge exchange among the NLTE elements
     if(trim(in_nltex_chgexch)/='none' .and. len_trim(in_nltex_chgexch)>0) then
        fatom(1) = in_nltex_chgexch
        if(len_trim(in_nltex_dir)>0 .and. fatom(1)(1:1)/='/') fatom(1) = trim(in_nltex_dir)//'/'//trim(fatom(1))
        call nxa_read_cx(fatom(1),lmpi0)
     endif
!-- time-dependent statistical equilibrium: populations of the previous model
     if(trim(in_nltex_prev)/='none') then
        allocate(mcell(grd_ncell))
        mcell = 0d0
        mcell(icell1:icell1+ncell-1) = gas_mass
        call allreduce_sum(grd_ncell,mcell)
        call nxt_read_prev(in_nltex_prev,grd_ncell,mcell,in_nltex_dtprev,lmpi0)
        deallocate(mcell)
     endif
!-- warm start: the populations (and T_e with in_tesolve) of a saved state
     if(trim(in_nltex_init)/='none') then
        allocate(mcell(grd_ncell))
        mcell = 0d0
        mcell(icell1:icell1+ncell-1) = gas_mass
        call allreduce_sum(grd_ncell,mcell)
        call nxt_read_init(in_nltex_init,grd_ncell,mcell,lmpi0)
        if(in_fi_only .and. .not.nxt_have_mc) stop 'in_fi_only: needs the output.nltex_jmc of in_nltex_init'
        nxt_hold = in_nltex_hold
!-- (in_niter_early is meant for runs from scratch: in a warm start it
!-- reduces the packets of the first iterations all the same)
        if(lmpi0 .and. in_niter_early>0) write(6,'(1x,a,i0,a,i0,a)') &
             'warning: warm start with in_niter_early = ',in_niter_early, &
             ': these first iterations have 2^',in_src_n2s_early,' source particles (in_src_n2s_early)'
        if(lmpi0 .and. nxt_hold) write(6,'(1x,a)') &
             'NLTE populations held at the warm start in every iteration (in_nltex_hold)'
        deallocate(mcell)
        do i=1,ncell
           nxt_xloc(:,i) = nxt_xinit(:,icell1+i-1)
           if(in_tesolve .or. in_lumg_tsolve_cut>0d0) gas_temp(i) = nxt_tinit(icell1+i-1)
        enddo
     endif
     nxt_damp = in_nlteh_damp
     nxt_ldbtau = in_nltex_ldb
     nxt_jtrap = in_nltex_jtrap
     nxt_bbext = in_nltex_bbext
     if(lmpi0 .and. .not.nxt_bbext) write(6,'(1x,a)') &
          'NLTE elements: only the lines of the model atoms (in_nltex_bbext = f)'
     nx_pc_on = in_nltex_cdest
     if(lmpi0) write(6,'(1x,a,l2)') 'NLTE lines: continuum destruction of the trapped photons (in_nltex_cdest):',nx_pc_on
     nxt_cdestf = nx_pc_on .and. in_nltex_cdestf
     if(lmpi0 .and. nxt_cdestf) write(6,'(1x,a)') &
          'NLTE lines: continuum destruction with the line-overlap correction (in_nltex_cdestf)'
     nxt_cdestmc = nxt_cdestf .and. in_nltex_cdestmc
     nxt_cdestse = in_nltex_cdestse
     if(lmpi0 .and. in_nltex_tecdest) write(6,'(1x,a)') &
          'NLTE lines: continuum destruction of each cell in the thermal balance (in_nltex_tecdest)'
     if(lmpi0 .and. nxt_cdestmc .and. .not.nxt_cdestse) write(6,'(1x,a)') &
          'NLTE lines: continuum-destruction pump without the 1 - f of the rates and heating (in_nltex_cdestse = f)'
     if(lmpi0 .and. nxt_cdestmc) write(6,'(1x,a)') &
          'NLTE lines: continuum-destruction pump delivered by the Monte Carlo (in_nltex_cdestmc)'
     if(lmpi0 .and. in_nltex_cdestmc .and. .not.nxt_cdestmc) write(6,'(1x,a)') &
          'NLTE lines: in_nltex_cdestmc needs in_nltex_cdest and in_nltex_cdestf: off'
     nxt_jbbeta = in_nltex_jbbeta
     nxt_dmpsec = in_nltex_dmpsec
     nxt_accm = max(in_nltex_acc,0)
     nxt_javg = in_nltex_javg
     nxt_jbavg = in_nltex_jbavg
     if(in_nltex_jseed) call nxt_seed_javg(lmpi0)
     nxt_tolmin = in_nltex_tolmin
     nxt_maxit = in_nltex_maxit
     if(lmpi0 .and. nxt_maxit/=300) write(6,'(1x,a,i6,a)') 'NLTE populations: iteration limit', &
          nxt_maxit,' per cell (in_nltex_maxit)'
     nxt_ngacc = max(in_nltex_ng,0)
     if(lmpi0 .and. nxt_ngacc>0) write(6,'(1x,a,i3,a)') 'NLTE populations: Ng acceleration every', &
          max(nxt_ngacc,4),' solves (in_nltex_ng)'
     nxt_taumin = in_nltex_taumin
     nxt_jfill = in_nltex_jfill
     nxt_fbias = in_nltex_fbias
     nx_ldbse = in_nltex_ldbse
     nx_auger = in_nltex_auger
     if(lmpi0 .and. nx_auger) write(6,'(1x,a)') &
          'NLTE populations: X-ray inner-shell photoionization with the Auger electron (in_nltex_auger)'
     if(lmpi0 .and. nx_ldbse) write(6,'(1x,a)') &
          'NLTE populations: J of the groups in local detailed balance from the current populations (in_nltex_ldbse)'
     nxt_fwl1 = in_nltex_fwl1*1d-8
     nxt_fwl2 = in_nltex_fwl2*1d-8
     if(lmpi0 .and. nxt_fbias>1d0) write(6,'(1x,a,f8.1,a,2f8.1,a)') 'NLTE emission: biased',nxt_fbias, &
          ' times into',in_nltex_fwl1,in_nltex_fwl2,' A, weighted (in_nltex_fbias)'
     if(lmpi0 .and. nxt_javg>0d0) write(6,'(1x,a,f5.2,a)') &
          'NLTE group J: weight',nxt_javg,' of the previous iterations (in_nltex_javg)'
     if(lmpi0 .and. nxt_jbavg>0d0) write(6,'(1x,a,f5.2,a)') &
          'NLTE line J: weight',nxt_jbavg,' of the previous iterations (in_nltex_jbavg)'
     if(lmpi0 .and. nxt_dmpsec) write(6,'(1x,a)') 'NLTE populations: adaptive damping between iterations (in_nltex_dmpsec)'
     if(lmpi0) write(6,'(1x,a,l2)') 'NLTE lines: incident intensity weighted by beta(mu)/beta_bar (in_nltex_jbbeta):', &
          nxt_jbbeta
!-- level dissolution (occupation probabilities, CMFGEN's DO_DIS)
     nxd_on = in_nltex_dis
     if(nxd_on) then
        call nxd_setup(grp_ng,grp_wl)
        if(lmpi0) write(6,'(1x,a)') 'NLTE levels: dissolution by the plasma microfield (in_nltex_dis)'
     endif
     nxt_jbwin = in_nltex_jbwin*1d5
     if(lmpi0 .and. nxt_jbwin>0d0) write(6,'(1x,a,f7.1,a)') &
          'NLTE lines: incident intensity from windows of',in_nltex_jbwin,' km/s on their incident side'
!-- electron scattering of line photons trapped in their resonance zones
!-- (the electrons' Doppler shifts: thermal Thomson scattering)
     nxt_estrap = in_nltex_vturb>=0d0 .and. in_thm_thermal
     nxt_esrates = nxt_estrap .and. in_nltex_esrates
     call nxt_alloc_opt
     nxt_esdamp = in_nltex_esdamp
     nx_esdamp = in_nltex_esdamp
!-- (the microturbulence also widens the line profiles of the formal integral)
     if(in_nltex_vturb>=0d0) then
        nxt_vturb = in_nltex_vturb*1d5
        if(in_nltex_vturbmax>=0d0) nxt_vturb(2) = in_nltex_vturbmax*1d5
        nxt_vmax = grd_vxarr(grd_nx+1)
     endif
     if(nxt_estrap) then
        if(lmpi0) write(6,'(1x,a,f7.2,a,f7.2,a,l2)') 'NLTE lines: electron scattering in the resonance zones, '// &
             'microturbulence',nxt_vturb(1)*1d-5,' to',nxt_vturb(2)*1d-5,' km/s; in the rates:',nxt_esrates
     elseif(in_nltex_vturb>=0d0 .and. lmpi0) then
        write(6,'(1x,a,f7.2,a,f7.2,a)') 'NLTE lines: microturbulence',nxt_vturb(1)*1d-5,' to', &
             nxt_vturb(2)*1d-5,' km/s in the formal integral (the trapped-photon scattering needs in_thm_thermal)'
     endif
     nxt_ldbone = .not.in_puretran .and. in_trn_tauddmc<=in_nltex_ldb
     nxt_alion = in_nltex_ali
!-- Doppler-profile lines in the transport of slow cells
     nxt_dopmc = max(in_nltex_dopmc,0d0)
     nxt_dopz = max(in_nltex_dopz,1)
     nxt_dophom = in_nltex_dophom
     nxt_dopes = nxt_dopmc>0d0 .and. nxt_estrap .and. in_nltex_dopes
!-- (the static lines of the slow cells with this nxt_dopz: nxt_init made the list with the default)
     call nxt_act_lookup
     if(nxt_dopmc>0d0 .and. lmpi0) write(6,'(1x,a,i3,a,f6.2,a,l2)') 'NLTE lines: static Doppler profiles of the '// &
          'lines from Z =',nxt_dopz,' in the transport of the cells whose velocity changes by less than', &
          nxt_dopmc,' Doppler widths; their trapped-photon electron scattering in the rates:',nxt_dopes
     if(nxt_dophom .and. lmpi0) write(6,'(1x,a)') 'NLTE lines: in_nltex_dophom is obsolete '// &
          '(the slow-cell test is always max(|dv/dr|,v/r) r); it has no effect'
     if(lclump) then
        allocate(nxt_fcl(grd_ncell))
        nxt_fcl = grd_fcl
     endif
     nxt_tau0 = in_nlteh_tau0
     nxt_ntemin = in_nt_emin*pc_ev
     nxt_kkill = in_lumg_thermal .or. in_lumg_tkill>0d0
!-- fast electrons: Spencer-Fano degradation with all NLTE species
     if(in_nt_sf) then
        nxn_on = .true.
        nxn_emax = in_nt_sfemax
        nxn_de = in_nt_sfde
        call nxn_init(in_nltex_dir,grd_ncell,ncell,lmpi0)
        if(lmpi0 .and. in_nt_lumg>0d0) write(6,'(1x,a,f6.3,a)') 'fast electrons deposit',in_nt_lumg, &
             ' of the lumg energy of each cell (in_nt_lumg)'
     endif
     if(lmpi0) then
        write(6,'(1x,a,i3,a,i3,a,i6,a,i6,a)') 'NLTE:',nxa_nel,' elements,',nxa_nion,' ions,', &
             nxa_nst,' states,',nxa_nlin,' lines (Sobolev resonances, macro-atom)'
        do i=1,nxa_nion
           if(nxa_ion(i)%nsl < nxa_ion(i)%nlev) then
              write(6,'(3x,a8,i5,a,i5,a,i6,a)') nxa_ion(i)%name,nxa_ion(i)%nlev,' levels in', &
                   nxa_ion(i)%nsl,' super-levels',nxa_ion(i)%nlin,' lines'
           else
              write(6,'(3x,a8,i5,a,i6,a)') nxa_ion(i)%name,nxa_ion(i)%nlev,' levels',nxa_ion(i)%nlin,' lines'
           endif
        enddo
     endif
  endif
!-- fast photoelectrons from X-ray absorption
  te_ntemin = in_nt_emin*pc_ev
!-- electron temperature from the thermal balance
  if(in_tesolve .or. in_lumg_tsolve_cut>0d0) then
     te_damp = in_te_damp
     te_zsolve = in_te_zsolve
     te_secant = in_te_secant
     te_ldbself = in_te_ldbself
     if(lmpi0 .and. te_ldbself) write(6,'(1x,a)') &
          'T_e: the own recombination cycle of each level out of the groups in local detailed balance (in_te_ldbself)'
     te_damped = in_te_damped
     if(lmpi0 .and. te_damped) write(6,'(1x,a)') &
          'T_e: terms with the trial populations damped as the next statistical equilibrium (in_te_damped)'
     if(lmpi0) write(6,'(1x,a,f5.2,2a)') 'T_e from the thermal balance, damping', &
          in_te_damp,', LTE elements at T_ion = ',in_tion
  endif
!-- lines of the LTE elements: Sobolev expansion opacity and line scattering
  bbs_sobolev = in_bbsobolev
  bbs_eps = in_bbeps
  call bbs_init(grp_ng,grd_ncell,gas_ncell)
  if(lmpi0 .and. bbs_on) then
     if(bbs_eps<0d0) then
        write(6,'(1x,a,l2,a)') 'bb lines: Sobolev opacity',bbs_sobolev, &
             ', thermalization from van Regemorter rates'
     else
        write(6,'(1x,a,l2,a,f6.3)') 'bb lines: Sobolev opacity',bbs_sobolev, &
             ', thermalization share',bbs_eps
     endif
  endif
  call particle_alloc(lmpi0)

!-- initialize random number generator, use different seeds for each rank
!-- (in_rnd_offset: a restart chunk with other streams than the last)
  call rnd_init(in_nomp,impi+nmpi*in_rnd_offset)
!-- use extra stream for non-threaded code
  rnd_state = rnd_states(1)

!-- volume
  if(str_lvol) then ! gather grd_vol from gas_vol if vol in input.str
    call allgather_gridvolume
  else ! calculate grd_vol using grd_xarr
    call grid_volume(grd_igeom)
  endif

!-- gather initial radiation temperature
  call allgather_radtemp
!-- X-ray emission of wind shocks (CMFGEN's INC_XRAYS)
  if(trim(in_xray_table)/='none') then
     call xs_read(in_xray_table,[in_xray_t1,in_xray_t2])
     allocate(mcell(grd_ncell),xh(grd_ncell),xhe(grd_ncell))
     mcell = 0d0; xh = 0d0; xhe = 0d0
     mcell(icell1:icell1+ncell-1) = gas_natom
     xh(icell1:icell1+ncell-1) = gas_natomfr(1,:)
     xhe(icell1:icell1+ncell-1) = gas_natomfr(2,:)
     call allreduce_sum(grd_ncell,mcell)
     call allreduce_sum(grd_ncell,xh)
     call allreduce_sum(grd_ncell,xhe)
     call xs_setup(grd_ncell,0.5d0*(grd_vxarr(:grd_ncell)+grd_vxarr(2:)),grd_vol,grd_fcl,mcell,xh,xhe, &
          [in_xray_ff1,in_xray_ff2],1d5*[in_xray_v1,in_xray_v2],in_xray_smooth)
     deallocate(mcell,xh,xhe)
     xs_q = in_xray_q
     if(lmpi0) write(6,'(1x,a,es10.3,a,2(f6.3,es9.2,a))') 'X-ray emission of wind shocks:',sum(xs_pow), &
          ' erg/s (f, T:',in_xray_ff1,in_xray_t1,' K;',in_xray_ff2,in_xray_t2,' K)'
  endif


!-- memory usage
  if(lmpi0) then
     msg = 'post setup:'
     write(6,*) 'memusg: ',msg,memusg()
  endif

!-- Monte Carlo loop
!=================
  if(lmpi0) then
     write(6,*)
     write(6,*) "MC calculations:"
     write(6,*) "===================="
  endif
!
  do it=1,in_niter ! iterations
     t_timelin(1) = t_time() !timeline

!-- source particles of this iteration
     if(it<=in_niter_early) then
        src_ns = int(int(2,8)**in_src_n2s_early/nmpi)
     else
        src_ns = int(max(int(2,8)**in_src_n2s/nmpi,int(in_src_ns/nmpi,8)))
     endif
!-- write timestep
     if(lmpi0) then !NLTE
      write(6,*)
      write(6,'(1x,a4,1x,i2,a,i11)') 'it: ',it,'  source particles:',int(src_ns,8)*nmpi
     endif
!-- update all non-permanent variables
     call gas_update(it)
!-- (convergence test of the NLTE iteration, in_nltex_tol)
     if(in_nltex .and. in_nltex_tol>0d0 .and. it>1 .and. allocated(nxt_resid)) call conv_test

     call mpi_barrier(MPI_COMM_WORLD,ierr) !MPI
     t_timelin(2) = t_time() !timeline

!-- gather from gas workers and broadcast to world ranks
     call bcast_nonpermanent !MPI
!-- NLTE elements: Sobolev strengths, macro-atom and k-packet tables
     if(in_nltex) call nxt_tables(grd_ncell,grd_tempinv,grd_radtemp, &
          grd_capemitgrey,grd_xarr,grd_vxarr)
     if(in_nltex .and. nxt_cdestmc .and. lmpi0) write(6,'(1x,a,i8,a,es10.3,a,i10,a,i8)') &
          'NLTE lines: continuum-destruction pump: groups clipped at f = 1',nint(nxt_pmstat(1)), &
          ', largest clipped f',nxt_pmstat(2),', listed lines',nint(nxt_pmstat(3)), &
          ', packets at the per-packet diversion cap (last transport, rank 0)',nint(nxt_pmcapn)
     nxt_pmcapn = 0d0
     if(in_nltex .and. nxt_dopmc>0d0 .and. lmpi0) then
        if(allocated(nxt_slow)) write(6,'(1x,a,i5,a,i5,a)') 'NLTE lines: static Doppler profiles in', &
             count(nxt_slow),' of',grd_ncell,' cells'
     endif
     if(in_nltex .and. lmpi0 .and. nxt_bfstat(1)>0d0) write(6,'(1x,a,f7.4,a,f7.4)') &
          'NLTE bound-free sampling: mean share of full walks',nxt_bfstat(2)/nxt_bfstat(1), &
          ', groups above 0.1:',nxt_bfstat(3)/nxt_bfstat(1)
!-- microclumping: the transport sees the volume-mean opacities
     if(lclump) call clump_scale
!-- source energy
     call sourceenergy
!-- the X-ray source and the shock cells in the source functions of the
!-- thick groups (local detailed balance, DDMC spectra) and in the formal
!-- integral
     if(in_nltex .and. xs_on) call xray_emnbf
     if(in_nltex .and. in_srctype=='lumg') then
        if(any(src_tsh>0d0)) call shock_emnbf
     endif
!-- only the formal integral: the saved state and its Monte Carlo J
     if(in_fi_only) then
        call fi_spectrum(grd_ncell,grd_xarr,grd_vxarr, &
             grd_tempinv,in_fi_wl1,in_fi_wl2,in_fi_dv,in_fi_npc,impi,nmpi,lmpi0,dop=in_fi_doppler,nes=in_fi_nes,nesdv=in_fi_nesdv, &
             nestol=in_fi_nestol)
        exit
     endif

!-- update photospheric radius for NLTE calculations (experimental iterative method)
     if(in_nlte) call get_rphot
     if(lmpi0.and.in_nlte) then
       write(6,'(1x,a8,1x,es8.2)') "R_phot: ", R_phot
       write(6,*)
     endif
!
     if(lmpi0) write(6,*) "--> Calculating leakage opacity and Emission probability"
!-- source energy
     call ddmc_spectra          !Planck and DDMC source spectra of all cells
     call leakage_opacity       !IMC-DDMC albedo coefficients and DDMC leakage opacities
     call emission_probability  !emission probabilities for ep-group in each cell
     call allgather_leakage !MPI
!-- DDMC group lumping of all cells
     if(.not.in_puretran) call ddmc_lumps

     if(lmpi0) write(6,*) "--> Assign source particles"
!-- (SL_EMION) per-line emission and absorption of this iteration
     if(flx_emion .and. in_nltex) then
        if(.not.allocated(flx_lesc)) allocate(flx_lesc(nxa_nlin,flx_neib),flx_lemt(nxa_nlin),flx_labs(nxa_nlin))
        flx_lesc = 0d0
        flx_lemt = 0d0
        flx_labs = 0d0
     endif
!-- (SL_CELLEM) per-cell emission and absorption of this iteration, within
!-- the range of the formal integral
     if(flx_cellem) then
        if(.not.allocated(flx_cem)) allocate(flx_cem(5,3,grd_ncell),flx_cab(7,grd_ncell))
        flx_cem = 0d0
        flx_cab = 0d0
        flx_cewl = [in_fi_wl1,in_fi_wl2]
     endif
     call sourcenumbers         !number of source prt_particles

     if(src_nnew>0) then
        allocate(src_ivacant(src_nnew))
        call vacancies          !Storing vacant "prt_particles" indexes in ordered array "src_ivacant"
        call boundary_source    !properties of prt_particles on domain boundary
        call interior_source!(it) !properties of prt_particles emitted in domain interior
        call source_transformdirection
        deallocate(src_ivacant)
     endif
!-- tally source particles for output
     call sourcetally
!-- write output for source particle distribution
     call reduce_srctally
     if(lmpi0) call output_source
!
!
!-- advance particles
     if(lmpi0) write(6,*) "--> Particle MC tranport"
     t_timelin(3) = t_time() !timeline
     if(in_nltex) call nxt_tally_reset
     call particle_advance
     call reduce_gridtally !MPI  !collect transport results from all workers
     call allreduce_jrad !MPI !NLTE !collect radiation intensity from all workers
!-- NLTE elements: Monte Carlo estimators for the next iteration
     if(in_nltex) then
        call allreduce_nlteh !MPI
        call nxt_store_jg(grd_ncell,grp_ng,grd_jrad,grd_vol)
        call nxt_ldb(grd_ncell,grp_ng,grd_vol,grd_xarr(2:grd_ncell+1)-grd_xarr(1:grd_ncell), &
             grd_tempinv,grd_cap,grd_capemit,grd_planck,grd_spk,grd_nlump,grd_glump)
        call nxt_fstarved(grd_ncell,grp_ng)
        call nxt_jfill_cells(grd_ncell,grp_ng)
        call nxt_tally_finish(grd_ncell,grd_vol)
!-- (experimental) the J of a starved band from the formal solution
        if(in_nltex_fij>0 .or. in_nltex_fij2wl2>in_nltex_fij2wl1) call fij_update
!-- (diagnostics, SL_JSCALE=wl1,wl2,f: the group J of the rates and of the
!-- thermal balance between wl1 and wl2 [A] times f; a sensitivity test of
!-- the populations to a band of the radiation field, not physics)
        call jscale_test
!-- formal integral of the emergent spectrum with the radiation field of the
!-- last in_fi_navg iterations
        if(in_fi .and. (it>in_niter-max(in_fi_navg,1) .or. lstop)) then
           if(.not.allocated(jgfi)) then
              allocate(jgfi(grp_ng,grd_ncell))
              jgfi = 0d0
              nfi = 0
           endif
           jgfi = jgfi + nxt_jg
           nfi = nfi + 1
        endif
        if(in_fi .and. (it==in_niter .or. lstop)) then
           jgfi = jgfi/nfi
           call fi_spectrum(grd_ncell,grd_xarr,grd_vxarr, &
                grd_tempinv,in_fi_wl1,in_fi_wl2,in_fi_dv,in_fi_npc,impi,nmpi,lmpi0,jgfi,in_fi_doppler,in_fi_nes,in_fi_nesdv)
           if(lmpi0 .and. nfi>1) write(6,'(1x,a,i3,a)') 'formal integral with the J of the last',nfi,' iterations'
           deallocate(jgfi)
        endif
     endif
     call scatter_jrad !MPI

!-- estimated radiation energy
     if(in_nlte) call nlte_rad_est

!-- print packet advance load-balancing info
     if(lmpi0) then
        call timereg(t_pcktmin,t_pckt_stat(1))
        call timereg(t_pcktmea,t_pckt_stat(2))
        call timereg(t_pcktmax,t_pckt_stat(3))
     endif
     t_timelin(4) = t_time() !timeline

!-- tally flux packets
     call fluxtally
!-- output
     if(lmpi0) write(6,*) "--> Tally flux packets"
     call reduce_fluxtally !MPI  !collect flux results from all workers
     if(lmpi0) call output_flux
!
     if(lmpi0) write(6,*) "--> Print output files"

     call reduce_gasprop
     call reduce_totals

!-- output
     if(lmpi0) then

!-- write output
        call output_grid
        call output_grp
        if(it>1.and.in_io_opacdump=='one') in_io_opacdump = 'off'
        if((it==in_niter.or.lstop).and.in_io_profdump) call output_profile
!-- (NLTE populations and radiation field: every iteration, to follow the
!-- convergence)
        if(in_nltex) call nxt_write(grd_ncell,grd_rcell, &
             0.5d0*(grd_vxarr(:grd_ncell)+grd_vxarr(2:)),grd_tempinv,grd_radtemp,grd_vol)
!-- (SL_NXKEEP=t: a copy per iteration, output.nltex_itNN)
        if(in_nltex) then
           call get_environment_variable('SL_NXKEEP',envv,status=i)
           if(i==0 .and. trim(envv)=='t') then
              write(envk,'(a,i2.2)') 'cp output.nltex output.nltex_it',it
              call execute_command_line(trim(envk))
           endif
        endif
!-- (the state and its radiation field every iteration as well: a run that
!-- stops can be continued from the last one with in_nltex_init)
        if(in_nltex) call nxt_write_state(grd_ncell,grd_mass,grd_vol,grd_tempinv)

!-- write stdout
        write(6,*)
        write(6,*) "MC Results:"
        write(6,*) "===================="
        write(6,'(2(1x,a7))') 'nsrc','nflux'
        if(ct_nnonvacant(2)<1000000) then
           write(6,'(2(1x,i7))') ct_npcreate(2),ct_npflux(2)
        else
           write(6,'(2(i7,"k"))') ct_npcreate(2)/1000,ct_npflux(2)/1000
        endif
        if(flx_lumout>0d0) write(6,'(1x,a,es10.3,a,f7.4,a)') 'escaped outside the flux bins:', &
             flx_lumout,' erg/s (',flx_lumout/max(flx_lumout+sum(flx_luminos),1d-300),' of the total)'
        if(it==in_niter.or.lstop) call write_emitchan
        if((it==in_niter.or.lstop) .and. flx_cellem) call write_cellem
        write(6,*)
     endif !impi
!-- write timestep timing to file
     call timing_cycle(impi)
     call counters_cycle(impi)
     t_timelin(5) = t_time() !timeline
     t_timeline = t_timeline + (t_timelin(2:) - t_timelin(:4))

     if(lstop) exit
  enddo ! iterations
!
!
!--
!-- FINISH UP:
!=============
  call mpi_barrier(MPI_COMM_WORLD,ierr) !MPI
!-- Print timing output
  if(lmpi0) then
!
!-- print memory usage
     msg = 'post loop:'
     write(6,*)
     write(6,*) 'memusg: ',msg,memusg()

!-- print cpu timing usage
     t1 = t_time()
     t_all = t1 - t0
     call print_counters
     call print_timing
     write(6,*)
     write(6,*) 'SuperLite finished'
     if(in_io_grabstdout) write(0,'(a,f8.2,"s")')'SuperLite finished',t_all!repeat to stderr
  endif
!-- Clean up memory. (This helps to locate memory leaks)
  call dealloc_all
  call mpi_finalize(ierr) !MPI

contains
!
subroutine clump_scale
!-- microclumping (volume filling factor f): the opacities and emissivities
!-- of the gas are per unit clump volume (clump densities, Sobolev depths
!-- of the mean opacity); the transport takes their volume means, f times
!-- these (the NLTE Sobolev strengths are means already, nxt_tables)
  use bbsobmod, only:bbs_on,grd_capsc
  integer :: l
  real*4 :: f4
  do l=1,grd_ncell
     if(grd_fcl(l)>=1d0) cycle
     f4 = real(grd_fcl(l))
     grd_cap(:,l) = f4*grd_cap(:,l)
     grd_capemit(:,l) = f4*grd_capemit(:,l)
     grd_emiss(:,l) = f4*grd_emiss(:,l)
     grd_sig(l) = grd_fcl(l)*grd_sig(l)
     grd_capgrey(l) = grd_fcl(l)*grd_capgrey(l)
     grd_capemitgrey(l) = grd_fcl(l)*grd_capemitgrey(l)
     grd_capross(l) = grd_fcl(l)*grd_capross(l)
     if(in_nltex) grd_capnbf(:,l) = f4*grd_capnbf(:,l)
     if(in_nltex) grd_emnbf(:,l) = f4*grd_emnbf(:,l)
     if(nxt_kfl) grd_capfl(:,l,:) = f4*grd_capfl(:,l,:)
     if(bbs_on) grd_capsc(:,l) = f4*grd_capsc(:,l)
  enddo
end subroutine clump_scale
!
subroutine xray_emnbf
!-- add the emission of the X-ray source to grd_emnbf (the emissivity of the
!-- source functions, in the units of the Planck group integrals: Int eta
!-- dnu/(sigma T^4/pi)).  In a group so thick that the radiation is in
!-- local detailed balance (in_nltex_ldb, DDMC) the photoionizations then
!-- take the X-ray photons emitted there, as CMFGEN's source function
!-- holds its X-ray emissivity: without it J = S of the gas alone, and an
!-- X-ray-irradiated wind kept the He ionization of the wind without X-rays.
  integer :: l
  real*8,allocatable :: em(:,:)
  allocate(em(grp_ng,grd_ncell))
  call xs_group_emis(grd_ncell,grp_ng,grp_wl,grd_vol,em)
  do l=1,grd_ncell
     grd_emnbf(:,l) = grd_emnbf(:,l) + real(em(:,l)*pc_pi*grd_tempinv(l)**4/pc_sb)
  enddo
  deallocate(em)
end subroutine xray_emnbf
!
subroutine jscale_test
  character(256) :: env
  integer :: ios,ig,l
  real*8 :: v(3),wl
  logical,save :: linit = .false., lon = .false.
  real*8,save :: js(3) = 0d0
  if(.not.linit) then
     linit = .true.
     call get_environment_variable('SL_JSCALE',env,status=ios)
     if(ios==0 .and. len_trim(env)>0) then
        read(env,*,iostat=ios) v
        if(ios==0) then
           lon = .true.
           js = v
           if(lmpi0) write(6,'(1x,a,2f10.1,a,es10.3)') 'SL_JSCALE: group J of the rates between',js(1),js(2), &
                ' A times',js(3)
        endif
     endif
  endif
  if(.not.lon) return
  l = 0
  do ig=1,grp_ng
     wl = 0.5d8*(grp_wl(ig)+grp_wl(ig+1))
     if(wl<js(1) .or. wl>js(2)) cycle
     nxt_jg(ig,:) = js(3)*nxt_jg(ig,:)
     l = l + 1
  enddo
  if(lmpi0) write(6,'(1x,a,i6,a,2es11.3)') 'SL_JSCALE: groups scaled',l,'; grid [A]',grp_wl(1)*1d8,grp_wl(grp_ng+1)*1d8
end subroutine jscale_test
!
subroutine conv_test
!-- (in_nltex_tol) the median over the cells of the undamped change of the
!-- populations of this iteration's solve; below in_nltex_tol in
!-- in_nltex_nconv consecutive iterations, this iteration is the last
  real*8 :: r(grd_ncell),w,r0(grd_ncell),em(grd_ncell),wm,wr,wo,emt,ec
  integer :: i,k,n90,o(grd_ncell),i1,i2
  logical :: in90(grd_ncell)
  r = nxt_resid
  call allreduce_sum(grd_ncell,r)
  r0 = r
  do i=2,grd_ncell
     w = r(i)
     k = i - 1
     do while(k>=1)
        if(r(k) <= w) exit
        r(k+1) = r(k)
        k = k - 1
     enddo
     r(k+1) = w
  enddo
  w = r((grd_ncell+1)/2)
  nconv = merge(nconv+1,0,w<in_nltex_tol)
  lstop = nconv>=in_nltex_nconv
  if(lmpi0) write(6,'(1x,a,es9.2,a,es9.2,a,i2,a,i2,a,es8.1,a)') 'NLTE convergence: median undamped change', &
       w,' (in_nltex_tol',in_nltex_tol,'), below it',nconv,' of',in_nltex_nconv,' iterations (states above', &
       in_nltex_tolmin,')'
!-- (report only, the test above is unchanged) the same change by region,
!-- weighted by each cell's thermal emission of the last tables (k-packet
!-- emissivity x clump volume, nxt_kemis): its emission-weighted median,
!-- the median over the fewest cells that hold 90 % of the emission (the
!-- line-forming region) and over the other cells
  em = 0d0
  if(allocated(nxt_kemis)) em = max(0d0,nxt_kemis*grd_vol*grd_fcl)
  emt = sum(em)
  if(lmpi0 .and. emt>0d0) then
     o = cv_order_desc(em)
     in90 = .false.
     ec = 0d0
     n90 = 0
     do k=1,grd_ncell
        in90(o(k)) = .true.
        n90 = n90 + 1
        ec = ec + em(o(k))
        if(ec >= 0.9d0*emt) exit
     enddo
     i1 = findloc(in90,.true.,1)
     i2 = findloc(in90,.true.,1,back=.true.)
     o = cv_order_desc(-r0)
     ec = 0d0
     wm = r0(o(grd_ncell))
     do k=1,grd_ncell
        ec = ec + em(o(k))
        if(ec >= 0.5d0*emt) then
           wm = r0(o(k))
           exit
        endif
     enddo
     wr = cv_median(pack(r0,in90))
     wo = 0d0
     if(n90<grd_ncell) wo = cv_median(pack(r0,.not.in90))
     write(6,'(1x,a,es9.2,a,i4,a,i4,a,i4,a,es9.2,a,es9.2)') 'NLTE convergence by region: emission-weighted median', &
          wm,'; the',n90,' cells with 90 % of the emission (',i1,' -',i2,') median',wr,'; the other cells median',wo
  endif
  if(lmpi0 .and. lstop) write(6,'(1x,a)') 'NLTE converged: this iteration is the last'
end subroutine conv_test
!
function cv_order_desc(a) result(ix)
!-- indices of a in decreasing order (insertion sort; ncell is small)
    real*8,intent(in) :: a(:)
    integer :: ix(size(a)),m,j,t
    ix = [(m,m=1,size(a))]
    do m=2,size(a)
       t = ix(m)
       j = m - 1
       do while(j>=1)
          if(a(ix(j)) >= a(t)) exit
          ix(j+1) = ix(j)
          j = j - 1
       enddo
       ix(j+1) = t
    enddo
end function cv_order_desc
function cv_median(a) result(md)
    real*8,intent(in) :: a(:)
    real*8 :: md
    integer :: ix(size(a))
    md = 0d0
    if(size(a)==0) return
    ix = cv_order_desc(-a)
    md = a(ix((size(a)+1)/2))
end function cv_median
!
subroutine fij_update
!-- (in_nltex_fij) the J of the groups between in_nltex_fijwl1 and
!-- in_nltex_fijwl2 for the rates from the formal solution with the source
!-- functions of this iteration (electron-scattering passes from the Monte
!-- Carlo J): deterministic where the Monte Carlo has few or no packets (the
!-- X-rays and the He II continuum of a thin wind), as CMFGEN's J.  The
!-- groups in local detailed balance keep theirs (Lambda* S + J_ext).
!-- (in_nltex_fij2) the same in a second band
  if(in_nltex_fij>0) call fij_band(in_nltex_fijwl1,in_nltex_fijwl2,in_nltex_fijdv,in_nltex_fijnes,2, &
       'in_nltex_fij)')
  if(in_nltex_fij2wl2>in_nltex_fij2wl1) call fij_band(in_nltex_fij2wl1,in_nltex_fij2wl2,in_nltex_fij2dv, &
       in_nltex_fij2nes,in_nltex_fij2rpc,'in_nltex_fij2)')
end subroutine fij_update
!
subroutine fij_band(wa,wb,dv,nes,rpc,lab)
!-- one band of fij_update: wa, wb [A], grid dv [km/s]
  real*8,intent(in) :: wa,wb,dv
  integer,intent(in) :: nes,rpc
  character(*),intent(in) :: lab
  integer :: l,ig,n,k,nb
  real*8,allocatable :: jf(:,:),jbf(:,:)
  allocate(jf(grp_ng,grd_ncell),jbf(nxa_nlin,grd_ncell))
  call fi_spectrum(grd_ncell,grd_xarr,grd_vxarr,grd_tempinv,wa*1d-8,wb*1d-8, &
       dv,in_fi_npc,impi,nmpi,lmpi0,dop=in_fi_doppler,nes=nes,jgout=jf,jbout=jbf,rpc=rpc)
!-- (the intensity incident on the lines in the band: the Monte Carlo
!-- resonance estimator is starved there as the group J is, and its
!-- fallback, the group J without the lines' own photons, left He II Lya
!-- of the zeta Pup outer wind 20 times below its source function)
  nb = 0
  do l=1,grd_ncell
     do k=1,nxa_nlin
        if(jbf(k,l)<0d0) cycle
        ig = nxa_lgn(k)
        if(in_nltex_ldb>0d0 .and. grd_cap(ig,l)*(grd_xarr(l+1)-grd_xarr(l))>=in_nltex_ldb) cycle
        nxt_jb(k,l) = jbf(k,l)
        nxt_ljb(k,l) = .true.
        nb = nb + 1
     enddo
  enddo
  n = 0
  do l=1,grd_ncell
     do ig=1,grp_ng
        if(jf(ig,l)<0d0) cycle
        if(in_nltex_ldb>0d0 .and. grd_cap(ig,l)*(grd_xarr(l+1)-grd_xarr(l))>=in_nltex_ldb) cycle
        nxt_jg(ig,l) = jf(ig,l)
        n = n + 1
     enddo
  enddo
  if(lmpi0) write(6,'(1x,a,i8,a,f7.1,a,f8.1,a)') 'NLTE J of',n,' groups x cells from the formal solution (', &
       wa,' -',wb,' A, '//lab
  if(lmpi0) write(6,'(1x,a,i9,a)') 'NLTE incident intensity of',nb,' lines x cells from the formal solution'
  deallocate(jf,jbf)
end subroutine fij_band
!
subroutine shock_emnbf
!-- add the emission of the shock cells to grd_emnbf as xray_emnbf: their
!-- injected energy (without the share of the wind X-rays), emitted as the
!-- cooling flow of interior_source, uniform in T between the gas and the
!-- post-shock temperatures (in_shock_tmax at most), CIE spectra
!-- (in_shock_cie) or the bremsstrahlung shape
  use shockciemod, only:shc_group_frac
  integer :: l
  real*8 :: tlo,thi,p
  real*8,allocatable :: f(:)
  allocate(f(grp_ng))
  do l=1,grd_ncell
     if(src_tsh(l)<=0d0 .or. grd_emit(l)<=0d0 .or. grd_vol(l)<=0d0) cycle
     p = grd_emit(l)
     if(xs_on) p = p*(1d0 - xs_px(l))
     tlo = 1d0/grd_tempinv(l)
     thi = max(tlo,min(src_tsh(l),in_shock_tmax))
     call shc_group_frac(l,tlo,thi,grp_ng,grp_wl,f)
     grd_emnbf(:,l) = grd_emnbf(:,l) + real(p*f/(4d0*pc_pi*grd_vol(l))*pc_pi*grd_tempinv(l)**4/pc_sb)
  enddo
  deallocate(f)
end subroutine shock_emnbf
!
subroutine write_cellem
!-- (SL_CELLEM) output.cellem_mc: per cell the comoving luminosity emitted
!-- and absorbed by the Monte Carlo of the iteration within the range of
!-- the formal integral
  integer :: l,k,o
  character(5),parameter :: kn(5) = ['line ','bf   ','therm','2ph  ','other']
  character(4),parameter :: on(3) = ['src ','reem','div ']
  open(4,file='output.cellem_mc',status='replace')
  write(4,'(a,f9.1,a,f9.1,a)') '# (SL_CELLEM) Monte Carlo per cell [erg/s], comoving, the last iteration,'// &
       ' within the formal integral''s range',1d8*flx_cewl(1),' -',1d8*flx_cewl(2),' A (comoving wavelength)'
  write(4,'(a)') '# emitted by outcome (line, bf = NLTE bound-free, therm = free-free + LTE opacities, 2ph,'// &
       ' other = shock/X-ray/radiation release) and origin (src = interior source, reem = re-emission after'// &
       ' an absorption, div = continuum absorption diverted into a line, in_nltex_cdestmc)'
  write(4,'(a)') '# absorbed by process: a_bf NLTE bound-free, a_cont other continuum (thermal pool),'// &
       ' a_div diverted into a line, a_xray fast electrons, a_sob Sobolev line resonance, a_stat static'// &
       ' line profile, a_core line core after an electron scattering; IMC and DDMC steps; electron and'// &
       ' Sobolev-continuum (bbsob) scattering are not absorption; the inner boundary is not a cell'
  write(4,'(a)') '# columns: cell, emitted e_<outcome>_<origin> (5 x 3), e_tot, absorbed (7), a_tot, e_tot - a_tot'
  write(4,'(a6,15(1x,a11),1x,a11,8(1x,a11),1x,a11)') '# cell',((trim(kn(k))//'_'//trim(on(o)),k=1,5),o=1,3),'e_tot', &
       'a_bf','a_cont','a_div','a_xray','a_sob','a_stat','a_core','a_tot','e-a'
  do l=1,grd_ncell
     write(4,'(i6,1p,26(1x,e11.4))') l,((flx_cem(k,o,l),k=1,5),o=1,3),sum(flx_cem(:,:,l)), &
          (flx_cab(k,l),k=1,7),sum(flx_cab(:,l)),sum(flx_cem(:,:,l))-sum(flx_cab(:,l))
  enddo
  close(4)
end subroutine write_cellem
!
subroutine write_emitchan
!-- escaped luminosity by last emission process and element, per band
  integer :: k,z,b,s
  character(12),parameter :: kn(0:6) = [character(12) :: 'unknown','inner_bound', &
       'thermal','bound-free','line','two-photon','shock']
  open(4,file='output.emitchan',status='replace')
  write(4,'(a)') '# escaped luminosity [erg/s] by last emission process and element (Z), per band [A]'
  write(4,'(a12,a4,11a11)') '# process','Z','<912','912-1500','1500-2e3','2e3-3e3','3e3-5e3','5e3-7e3', &
       '7e3-1e4','1e4-2.5e4','2.5e4-1e5','>1e5','total'
  do k=0,6
     do z=0,30
        if(sum(flx_emch(k,z,:))<=0d0) cycle
        write(4,'(a12,i4,1p,11e11.3)') kn(k),z,(flx_emch(k,z,b),b=1,flx_nemb),sum(flx_emch(k,z,:))
     enddo
  enddo
  close(4)
  if(.not.flx_emion) return
  open(4,file='output.emitchan_ion',status='replace')
  write(4,'(a)') '# escaped luminosity [erg/s] by last emission (line, bound-free), element Z and ion stage'// &
       ' (1 = neutral; bound-free: the recombining ion''s lower level), per band [A] (SL_EMION)'
  write(4,'(a12,2a4,10a11)') '# process','Z','ion','912-2e3','2e3-3e3','3e3-4e3','4e3-5e3','5e3-5.5e3', &
       '5.5e3-6.1e3','6.1e3-7e3','7e3-1e4','1e4-2.5e4','total'
  do k=3,4
     do z=1,30
        do s=1,6
           if(sum(flx_emi(k,s,z,:))<=0d0) cycle
           write(4,'(a12,2i4,1p,10e11.3)') kn(k),z,s,(flx_emi(k,s,z,b),b=1,flx_neib),sum(flx_emi(k,s,z,:))
        enddo
     enddo
  enddo
  close(4)
  if(allocated(flx_lesc)) call write_emitline
end subroutine write_emitchan
!
subroutine write_emitline
!-- (SL_EMION) output.emitchan_line: the lines that last emitted the most
!-- escaping luminosity in a band, the lines that absorbed the most at
!-- 2000-4000 A, and per ion the absorption and emission of its lines by band
  use nlteatommod, only:nxa_lwl,nxa_lion
  integer :: n,i,ib
  integer :: jb(2,4)
  real*8 :: tb,wlo,whi
  real*8,allocatable :: v(:),wa(:)
  logical,allocatable :: msk(:)
!-- bands as flx_eiband indices: 2000-4000, 4000-5000, 5500-6100, 6100-7000
  jb = reshape([2,3, 4,4, 6,6, 7,7],[2,4])
  n = size(flx_lemt)
  allocate(v(n),msk(n),wa(n))
  wa = 1d8*nxa_lwl(:n)
  open(4,file='output.emitchan_line',status='replace')
  write(4,'(a)') '# (SL_EMION) per NLTE line [erg/s]: L_band escaped in the band with the line as last emitter,'// &
       ' its share of the escaped line + bound-free L of the band, escaped in all bands (912 A - 2.5 um),'// &
       ' emitted (sources and re-emissions, all wavelengths), absorbed (IMC: resonance and continuum diverted'// &
       ' to the line, and the core absorption after an electron scattering; DDMC steps are not tallied);'// &
       ' air wavelength [A]'
  do ib=1,4
     tb = sum(flx_emi(:,:,:,jb(1,ib):jb(2,ib)))
     v = sum(flx_lesc(:,jb(1,ib):jb(2,ib)),dim=2)
     write(4,'(/,a,f7.0,a,f7.0,a,1p,e10.3,a,e10.3)') '# top escaping lines in',1d8*flx_eiband(jb(1,ib)),' -', &
          1d8*flx_eiband(jb(2,ib)+1),' A; line + bf escaped',tb,'; these lines',sum(v)
     call toplist(v,tb,wa)
  enddo
!-- absorbers at 2000-4000 A
  wlo = 2000d0; whi = 4000d0
  where(wa>=wlo .and. wa<whi)
     v = flx_labs
  elsewhere
     v = 0d0
  endwhere
  write(4,'(/,a,1p,e10.3,a,e10.3)') '# top absorbing lines at 2000-4000 A; absorbed in these lines',sum(v), &
       '; in all lines',sum(flx_labs)
  call toplist(v,sum(v),wa)
!-- per ion, by line wavelength
  write(4,'(/,a)') '# per ion: absorbed and emitted in its lines by line wavelength [A], and escaped (last emitter) by band'
  write(4,'(a8,2(a12,a11,a11,a11),3a11)') '# ion','abs 2-3e3','abs 3-4e3','abs 4-5e3','abs 5.5-6.1', &
       'emt 2-3e3','emt 3-4e3','emt 4-5e3','emt 5.5-6.1','esc 2-4e3','esc 4-5e3','esc 5.5-6.1'
  do i=1,size(nxa_ion)
     msk = nxa_lion(:n)==i
     if(.not.any(msk)) cycle
     if(sum(flx_labs,mask=msk)+sum(flx_lemt,mask=msk)<=0d0) cycle
     write(4,'(a8,1p,11e11.3)') nxa_ion(i)%name, &
          sum(flx_labs,mask=msk.and.wa>=2000d0.and.wa<3000d0),sum(flx_labs,mask=msk.and.wa>=3000d0.and.wa<4000d0), &
          sum(flx_labs,mask=msk.and.wa>=4000d0.and.wa<5000d0),sum(flx_labs,mask=msk.and.wa>=5500d0.and.wa<6100d0), &
          sum(flx_lemt,mask=msk.and.wa>=2000d0.and.wa<3000d0),sum(flx_lemt,mask=msk.and.wa>=3000d0.and.wa<4000d0), &
          sum(flx_lemt,mask=msk.and.wa>=4000d0.and.wa<5000d0),sum(flx_lemt,mask=msk.and.wa>=5500d0.and.wa<6100d0), &
          sum(sum(flx_lesc(:,2:3),dim=2),mask=msk),sum(flx_lesc(:,4),mask=msk),sum(flx_lesc(:,6),mask=msk)
  enddo
  close(4)
  deallocate(v,msk,wa)
end subroutine write_emitline
!
subroutine toplist(val,tot,wa)
!-- (write_emitline) the ntop largest entries of val, with the line's tallies
  use nlteatommod, only:nxa_lion,nxa_lloc
  real*8,intent(in) :: val(:),tot,wa(:)
  integer,parameter :: ntop = 40
  integer :: j,k,i,m
  logical :: msk(size(val))
  character(24) :: lo,up
    write(4,'(a5,a8,a10,6a11,2x,a)') '# rnk','line','wl_air','L_band','share','L_esc_all','L_emit','L_abs', &
         'abs/emit','ion: lower - upper'
    msk = val>0d0
    do j=1,ntop
       if(.not.any(msk)) exit
       k = maxloc(val,dim=1,mask=msk)
       msk(k) = .false.
       i = nxa_lion(k)
       m = nxa_lloc(k)
       lo = '?'; up = '?'
       if(allocated(nxa_ion(i)%lname) .and. allocated(nxa_ion(i)%ll)) then
          if(m>=1 .and. m<=size(nxa_ion(i)%ll)) then
             lo = nxa_ion(i)%lname(nxa_ion(i)%ll(m))
             up = nxa_ion(i)%lname(nxa_ion(i)%lu(m))
          endif
       endif
       write(4,'(i5,i8,f10.2,1p,6e11.3,2x,a)') j,k,wa(k),val(k),val(k)/max(tot,1d-300),sum(flx_lesc(k,:)), &
            flx_lemt(k),flx_labs(k),flx_labs(k)/max(flx_lemt(k),1d-300), &
            trim(nxa_ion(i)%name)//': '//trim(lo)//' - '//trim(up)
    enddo
end subroutine toplist


subroutine atomfiles(str,n,files)
!-- split a blank-separated list of model-atom files
  character(*),intent(in) :: str
  integer,intent(out) :: n
  character(*),intent(out) :: files(:)
  integer :: k,j
  n = 0
  k = 1
  do while(k <= len_trim(str))
     if(str(k:k)==' ' .or. str(k:k)==',') then
        k = k + 1
        cycle
     endif
     j = k
     do while(j <= len_trim(str))
        if(str(j:j)==' ' .or. str(j:j)==',') exit
        j = j + 1
     enddo
     n = n + 1
     if(n > size(files)) stop 'in_nltex_atoms: too many files'
     files(n) = str(k:j-1)
     k = j
  enddo
end subroutine atomfiles

end program superlite
! vim: fdm=marker
