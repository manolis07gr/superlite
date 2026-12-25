!This file is part of SuperLite. SuperLite is released under the terms of the GNU GPLv3, see COPYING.
subroutine te_update(it)
!-----------------------------------------------------------------------
! Electron temperature of this rank's gas cells from the thermal balance
! with the radiation field of the previous Monte Carlo iteration
! (tebalmod).  Non-radiative heating: energy injected outside shocks by the
! 'lumg' source (shock cells radiate theirs with the shock spectrum).
! At the last iteration each rank writes the heating and cooling terms of
! its cells at the new temperature to output.tebal_<rank>.
!-----------------------------------------------------------------------
  use gasmod
  use gridmod
  use sourcemod, only:src_tsh
  use inputparmod
  use nlteatommod, only:nxa_nel,nxa_el,nxa_nst,nxa_nlin,nxa_nlv,nxa_lvion,nxa_lvel
  use nltexmod, only:nx_solve_cell,nx_jline,nx_vtb,nx_pcsg,nx_bfscl
  use nltexmod, only:nx_pc_on,nx_kcg,nx_jcg,nx_pc_vtb
  use nltextrmod
  use tebalmod
  use nltentmod, only:nxn_on,nxn_rates,nxn_done,nxn_fhc
  use xraysrcmod, only:xs_on,xs_px
  use mpimod, only:lmpi0,impi
  use physconstmod, only:pc_h,pc_c,pc_kb,pc_pi
  implicit none
  integer,intent(in) :: it
  integer :: i,l,ierr,nfail,iel,k,nunc
  real*8 :: neoth,qb,qv,gext,tnew,dmax,dmin,edep,ne,tsol,edl,wp
  real*8 :: nel(nxa_nel),x(nxa_nst),nti(nxa_nst),ntx(nxa_nst),beta(nxa_nlin),terms(te_nterm)
  real*8 :: jl(nxa_nlin)
  real*4 :: capabs(nxt_ng),capem(nxt_ng)
!-- (in_te_ldiag, in_nltex_topemit, in_nltex_corent: the channels of the
!-- LTE-opacity term, gas_capch)
  logical :: lch,lcb,lct
  real*8 :: ecore,fhs,bgv,jhv,hktn,ck,dg(2,4),wdg(2,4)
  integer :: kf
  integer :: kc
!-- per cell: previous proposed change of ln T and damping weight
  real*8,allocatable,save :: dprev(:),dloc(:)
!-- (te_secant: ln T and ln of the root of the last iteration)
  real*8,allocatable,save :: ltp(:),lrp(:)
  logical :: lout,ltr
  integer :: kd,ig,lv
  character(64) :: dname
  character(24) :: fname
!-- (diagnostics: cells whose balance function is tabulated, from the
!-- environment variable SL_TESCAN, a comma-separated list of cell numbers)
  integer,allocatable,save :: iscan(:)
!-- (diagnostics: T_e held at a fixed value in a range of cells, from the
!-- environment variable SL_TEHOLD = first cell,last cell,T_e [K]; T_e <= 0:
!-- each cell keeps its current T_e)
  real*8,save :: thold(3) = [0d0,-1d0,0d0]
  character(256) :: env
  integer :: lu,n,ios
!
  if(.not.nxt_have_mc) return
  if(.not.allocated(dprev)) then
     allocate(dprev(gas_ncell),dloc(gas_ncell),ltp(gas_ncell),lrp(gas_ncell))
     dprev = 0d0
     ltp = 0d0
     lrp = 0d0
     dloc = te_damp
     call get_environment_variable('SL_TESCAN',env,status=ios)
     n = 0
     if(ios == 0 .and. len_trim(env) > 0) n = count([(env(k:k)==',',k=1,len_trim(env))]) + 1
     allocate(iscan(n))
     if(n > 0) read(env,*,iostat=ios) iscan
     if(ios /= 0) deallocate(iscan)
     if(.not.allocated(iscan)) allocate(iscan(0))
     call get_environment_variable('SL_TEHOLD',env,status=ios)
     if(ios == 0 .and. len_trim(env) > 0) then
        read(env,*,iostat=ios) thold
        if(ios /= 0) thold = [0d0,-1d0,0d0]
        if(lmpi0 .and. ios == 0) write(6,'(1x,a,2i5,f10.1)') 'SL_TEHOLD: T_e held in cells', &
             nint(thold(1)),nint(thold(2)),thold(3)
     endif
  endif
  lout = it==in_niter
  if(lout) then
     write(fname,'(a,i4.4)') 'output.tebal_',impi
     open(41,file=fname,status='replace')
     write(41,'(a)') '# thermal balance per cell at the new T_e [erg/s/cm^3]: '// &
          'LTE-opacity net cooling, NLTE photoionization heating, NLTE recombination cooling, '// &
          'NLTE collisional net cooling, Compton net cooling, external heating'
     write(41,'(a)') '#  cell        T_e       T_old     lte_net     pi_heat     rec_cool    coll_net    compton_net ext_heat'// &
          '    T_root  coll_max  Z  s  u'
!-- (per-cell convergence: the undamped change of the last statistical
!-- equilibrium, trial solves at their iteration limit, the distance of
!-- the root from the new T_e, the population weight of te_damped)
     write(fname,'(a,i4.4)') 'output.teconv_',impi
     open(45,file=fname,status='replace')
     write(45,'(a)') '#  cell   nltex_resid  te_unconv  |T_root/T_e-1|   w_pop  ierr'
     if(in_te_ldiag .and. allocated(gas_capch)) then
        write(fname,'(a,i4.4)') 'output.teldiag_',impi
        open(46,file=fname,status='replace')
        write(46,'(a)') '# LTE-opacity term of the thermal balance (tebal lte_net) by channel at the new T_e, '// &
             'net cooling [erg/s/cm^3] (negative: heating), below | above in_nt_emin: core shells of the NLTE '// &
             'ions, of the top states (with its in_nltex_topemit emission), LTE bound-free, LTE lines; '// &
             'rest = lte_net - the channels in it (free-free, other lines); top_scale (in_nltex_topemit)'
        write(46,'(a,a5,a,l2,a,es10.3)') '# in_nltex_topemit ',in_nltex_topemit,'  in_nltex_corent', &
             in_nltex_corent,'  in_nt_emin [eV]',in_nt_emin
        write(46,'(a)') '#  cell        T_e     lte_net   core_lo     top_lo   ltebf_lo   lteln_lo    core_hi'// &
             '     top_hi   ltebf_hi   lteln_hi       rest  top_scale'
     endif
  endif
  nfail = 0
  nunc = 0
  dmax = 1d0
  dmin = 1d0
  do i=1,gas_ncell
     if(gas_mass(i)<=0d0) cycle
     l = gas_icell1 + i - 1
!-- (in_lumg_tsolve_cut: only the cells chosen by the lumg hybrid)
     if(.not.in_tesolve) then
        if(.not.nxt_tsolve(l)) cycle
     endif
     do iel=1,nxa_nel
        nel(iel) = gas_natom(i)*gas_natomfr(nxa_el(iel)%z,i)/gas_volcl(i)
     enddo
     neoth = nxt_neothloc(i)*gas_natom(i)/gas_volcl(i)
     qb = (grd_vxarr(l+1)-grd_vxarr(l))/(grd_xarr(l+1)-grd_xarr(l))/gas_fcl(i)
     qv = (grd_vxarr(l+1)+grd_vxarr(l))/(grd_xarr(l+1)+grd_xarr(l))/gas_fcl(i)
!-- (per unit clump volume: microclumping)
     gext = 0d0
     if(in_srctype=='lumg' .and. src_tsh(l)<=0d0) gext = (1d0 - in_lumg_rad)*grd_emit(l)/gas_volcl(i)
!-- (time-dependent NLTE: the share released by the recombining gas is
!-- emitted by the macro-atom, not by the thermal pool)
     if(nxt_dtinv>0d0) then
        if(allocated(nxt_prel)) gext = gext*(1d0 - nxt_prel(l))
     endif
!-- (and the X-rays of wind shocks are mechanical, not thermal)
     if(xs_on) then
        if(allocated(xs_px)) gext = gext - grd_emit(l)*xs_px(l)/gas_volcl(i)
     endif
     gext = max(gext,0d0)
!-- fast photoelectrons: non-thermal ionization and excitation of H and He
!-- (Shull & van Steenberg), or of all NLTE species (Spencer-Fano,
!-- nltentmod) with the share in_nt_lumg of the injected energy, of which
!-- only the heat share heats
     edep = nxt_ntdep(nxt_ng,nxt_nug,nxt_dnug,nxt_jg(:,l),nxt_capdep(i))
!-- (in_nltex_corent: the core-shell absorption below in_nt_emin makes fast
!-- photoelectrons too: into the deposition, out of the LTE-opacity term,
!-- its heat share into the external heating below)
     lch = allocated(gas_capch)
     if(lch) lch = size(gas_capch,1)==nxt_ng .and. size(gas_capch,2)>=i
     lcb = lch .and. in_nltex_corent .and. te_ntemin>0d0
     lct = lcb .and. in_nltex_topemit=='none'
     ecore = 0d0
     if(lcb) then
        do ig=1,nxt_ng
           if(pc_h*nxt_nug(ig) > te_ntemin) cycle
           ck = gas_capch(ig,i,1)
           if(lct) ck = ck + gas_capch(ig,i,2)
!-- (in_nltex_kfluor: not the K-alpha share)
           if(nxt_kfl) ck = max(ck - sum(gas_capfl(ig,i,:)),0d0)
           ecore = ecore + ck*nxt_jg(ig,l)*nxt_dnug(ig)
        enddo
        ecore = 4d0*pc_pi*ecore
        edep = edep + ecore
     endif
     if(nxn_on) then
        edl = 0d0
        if(in_nt_lumg>0d0 .and. in_srctype=='lumg' .and. src_tsh(l)<=0d0) &
             edl = in_nt_lumg*grd_emit(l)/gas_volcl(i)
        call nxn_rates(i,nel,nxt_xloc(:,i),nxt_neloc(i),gas_temp(i),edep+edl,nti)
        ntx = 0d0
        gext = max(gext - (1d0 - nxn_fhc)*edl,0d0)
     else
        call nxt_ntrates(nel,nxt_xloc(:,i),edep,nti,ntx)
     endif
     if(lcb) gext = gext + te_heatshare(nel,nxt_xloc(:,i))*ecore
!-- absorption by the LTE elements (NLTE bound-free is in the NLTE terms)
     capabs = gas_cap(:,i) - gas_capnbf(:,i)
     capem = gas_capemit(:,i)
!-- (in_nltex_kfluor: the K-alpha share of the core-shell absorption leaves
!-- the cell as fluorescence, the Monte Carlo re-emits it: not heat)
     if(nxt_kfl) then
        do kf=1,nxt_nfl
           capabs = capabs - gas_capfl(:,i,kf)
        enddo
        capabs = max(capabs,0.)
     endif
!-- (in_nltex_topemit = 'econ': the top states' core shells re-emit what
!-- they absorb, net zero: both out of the balance)
     if(lch .and. in_nltex_topemit=='econ') then
        capabs = max(capabs - gas_capch(:,i,2),0.)
        capem = max(capem - sngl(gas_topes(i))*gas_capch(:,i,2),0.)
     endif
!-- (in_nltex_coreheat: the dI/h nu share of the core-shell absorption is
!-- the ionization energy of the Auger stages, not heat: channel 6 for the
!-- NLTE ions, which the rates put up; channel 7 for the top states, whose
!-- re-emission of it, gas_topdi, is out of the balance too. Not with
!-- in_nltex_corent, which takes the core shells into the deposition)
     if(lch .and. in_nltex_coreheat .and. .not.lcb) then
        if(size(gas_capch,3) >= 7) then
           capabs = max(capabs - gas_capch(:,i,6) - gas_capch(:,i,7),0.)
           if(allocated(gas_topdi)) capem = max(capem - sngl(gas_topdi(i))*gas_capch(:,i,7),0.)
        endif
     endif
!-- (in_nltex_corent: the core shells below in_nt_emin are in the deposition)
     if(lcb) then
        do ig=1,nxt_ng
           if(pc_h*nxt_nug(ig) > te_ntemin) cycle
           ck = gas_capch(ig,i,1)
           if(lct) ck = ck + gas_capch(ig,i,2)
           if(nxt_kfl) ck = max(ck - sum(gas_capfl(ig,i,:)),0d0)
           capabs(ig) = max(capabs(ig) - sngl(ck),0.)
        enddo
     endif
!-- (accelerated lambda iteration of the bound-free transitions)
     if(in_nltex_ali .or. in_nltex_ldb>0d0) call nxt_ali_cell(nxt_ng,gas_cap(:,i),gas_fcl(i), &
          grd_xarr(l+1)-grd_xarr(l),lali=in_nltex_ali)
!-- (electron scattering of trapped line photons in the rates)
     call nxt_es_cell(l,0.5d0*(grd_vxarr(l)+grd_vxarr(l+1)))
!-- (in_nltex_tecdest: the continuum destruction with this cell's group
!-- opacity, J and microturbulence, as nxt_gas_solve sets them)
     if(in_nltex_tecdest .and. nx_pc_on .and. (in_nltex_ali .or. in_nltex_ldb>0d0)) then
        if(allocated(nx_kcg)) then
           if(size(nx_kcg)/=nxt_ng) deallocate(nx_kcg)
        endif
        if(.not.allocated(nx_kcg)) allocate(nx_kcg(nxt_ng))
        nx_kcg = gas_cap(:,i)
        nx_pc_vtb = nxt_vturbv(0.5d0*(grd_vxarr(l)+grd_vxarr(l+1)))
        if(allocated(nx_jcg)) then
           if(size(nx_jcg)/=nxt_ng) deallocate(nx_jcg)
        endif
        if(.not.allocated(nx_jcg)) allocate(nx_jcg(nxt_ng))
        nx_jcg = nxt_jg(:,l)
        ltr = .false.
        if(allocated(nxt_trap)) ltr = nxt_trap(l)>1d-3 .and. nxt_have_mc
        if(nxt_have_mc .and. .not.ltr) nx_jcg = nxt_jgc(:,l)
     endif
!-- (in_nltex_cdestf/cdestmc: this cell's line-overlap factors and the share
!-- of the continuum absorption its lines take, for the rates and the heating)
     if(nxt_cdestf .and. allocated(nxt_pcs)) then
        if(allocated(nx_pcsg)) then
           if(size(nx_pcsg)/=nxt_ng) deallocate(nx_pcsg)
        endif
        if(.not.allocated(nx_pcsg)) allocate(nx_pcsg(nxt_ng))
        nx_pcsg = nxt_pcs(:,l)
     endif
     if(nxt_cdestmc .and. nxt_cdestse .and. allocated(nxt_pmf)) then
        if(allocated(nx_bfscl)) then
           if(size(nx_bfscl)/=nxt_ng) deallocate(nx_bfscl)
        endif
        if(.not.allocated(nx_bfscl)) allocate(nx_bfscl(nxt_ng))
        nx_bfscl = 1d0 - nxt_pmf(:,l)
     endif
     lu = 0
     if(any(iscan == l)) then
        lu = 43
        write(fname,'(a,i4.4)') 'output.tescan_',l
        open(lu,file=fname,position='append')
        write(lu,'(a,i3,a,f10.1)') '# iteration',it,', T_old',gas_temp(i)
     endif
!-- (te_damped: the weight of the next statistical equilibrium of the cell)
     wp = 1d0
     if(te_damped) wp = nxt_popweight(l)
     if(nxt_dtinv>0d0) then
        call te_balance(gas_temp(i),gas_radtemp(i),nel,neoth,qb,qv,nxt_ng,nxt_nug,nxt_dnug, &
             nxt_jg(:,l),nxt_jb(:,l),nxt_ljb(:,l),nti,ntx,capabs,capem,gext, &
             nxt_xloc(:,i),tnew,ierr,tsol,xprev=nxt_xprev(:,l),dtinv=nxt_dtinv,scanlu=lu,wpop=wp)
     else
        call te_balance(gas_temp(i),gas_radtemp(i),nel,neoth,qb,qv,nxt_ng,nxt_nug,nxt_dnug, &
             nxt_jg(:,l),nxt_jb(:,l),nxt_ljb(:,l),nti,ntx,capabs,capem,gext, &
             nxt_xloc(:,i),tnew,ierr,tsol,scanlu=lu,wpop=wp)
     endif
     if(lu > 0) then
        write(lu,'(a,2f10.1)') '# root, new T',tsol,tnew
        close(lu)
     endif
     if(te_secant) then
        call te_stepsec(gas_temp(i),tsol,ltp(i),lrp(i),dloc(i),tnew)
     else
        call te_step(gas_temp(i),tsol,dprev(i),dloc(i),tnew)
     endif
     if(l >= nint(thold(1)) .and. l <= nint(thold(2))) then
        tnew = thold(3)
!-- (T_e <= 0: held at the cell's current T_e, e.g. that of a warm start)
        if(thold(3) <= 0d0) tnew = gas_temp(i)
     endif
     if(ierr/=0) nfail = nfail + 1
     if(te_lastunc) nunc = nunc + 1
     if(lout) then
        if(allocated(nxt_resid)) then
           write(45,'(i7,es14.4,l8,es15.4,f10.4,i5)') l,nxt_resid(l),te_lastunc,abs(tsol/tnew-1d0),wp,ierr
        else
           write(45,'(i7,es14.4,l8,es15.4,f10.4,i5)') l,-1d0,te_lastunc,abs(tsol/tnew-1d0),wp,ierr
        endif
     endif
     if(lout) then
        x = nxt_xloc(:,i)
        if(nxt_dtinv>0d0) then
           call nx_solve_cell(tnew,gas_radtemp(i),nel,neoth,qb,qv,nxt_ng,nxt_nug,nxt_dnug, &
                nxt_jg(:,l),nxt_jb(:,l),nxt_ljb(:,l),nti,ntx,x,ne,beta,ierr, &
                xprev=nxt_xprev(:,l),dtinv=nxt_dtinv)
        else
           call nx_solve_cell(tnew,gas_radtemp(i),nel,neoth,qb,qv,nxt_ng,nxt_nug,nxt_dnug, &
                nxt_jg(:,l),nxt_jb(:,l),nxt_ljb(:,l),nti,ntx,x,ne,beta,ierr)
        endif
!-- (te_damped: the row is that of the damped populations, as the balance)
        if(te_damped .and. ierr/=1) then
           call te_damp_pop(nel,nxt_xloc(:,i),x,wp)
           ne = neoth
           do iel=1,nxa_nel
              ne = ne + nel(iel)*sum(nxa_el(iel)%chg*x(nxa_el(iel)%xoff+1:nxa_el(iel)%xoff+nxa_el(iel)%ns))
           enddo
        endif
        do k=1,nxa_nlin
           jl(k) = nx_jline(k,nxt_ng,nxt_nug,nxt_jg(:,l),nxt_jb(k,l),nxt_ljb(k,l))
        enddo
!-- (diagnostics, SL_LDBDIAG: the cell's heating per group and level)
        kd = 0
        if(allocated(nxt_dgcell)) then
           do k=1,size(nxt_dgcell)
              if(nxt_dgcell(k)==l) kd = k
           enddo
        endif
        if(kd > 0) then
           if(.not.allocated(nxt_dgg)) kd = 0
        endif
        te_dgon = kd > 0
        if(te_ldbself) then
           call te_terms(tnew,nxt_ng,nxt_nug,nxt_dnug,nxt_jg(:,l),capabs,capem,nel,x,ne, &
                gext,terms,beta=beta,jl=jl,ldbt=gas_temp(i),ldbx=nxt_xloc(:,i),ldbne=nxt_neloc(i))
        else
           call te_terms(tnew,nxt_ng,nxt_nug,nxt_dnug,nxt_jg(:,l),capabs,capem,nel,x,ne, &
                gext,terms,beta=beta,jl=jl)
        endif
        write(41,'(i7,2f12.1,6es12.4,f12.1,es12.4,i4,2i6)') l,tnew,gas_temp(i),terms,tsol, &
             te_cmax(1),nint(te_cmax(2)),nint(te_cmax(3)),nint(te_cmax(4))
!-- (in_te_ldiag: the channels of lte_net, with the J weights of te_terms)
        if(in_te_ldiag .and. lch) then
           fhs = te_heatshare(nel,x)
           hktn = pc_h/(pc_kb*tnew)
           dg = 0d0
           do ig=1,nxt_ng
              bgv = 0d0
              if(hktn*nxt_nug(ig) < 700d0) bgv = 2d0*pc_h*nxt_nug(ig)**3/pc_c**2/(exp(hktn*nxt_nug(ig)) - 1d0)
              kc = 1
              jhv = nxt_jg(ig,l)
              if(te_ntemin > 0d0 .and. pc_h*nxt_nug(ig) > te_ntemin) then
                 kc = 2
                 jhv = fhs*jhv
              endif
              if(allocated(nx_bfscl)) then
                 if(size(nx_bfscl)==nxt_ng) jhv = jhv*nx_bfscl(ig)
              endif
              dg(kc,1) = dg(kc,1) - gas_capch(ig,i,1)*jhv*nxt_dnug(ig)
              dg(kc,2) = dg(kc,2) + gas_capch(ig,i,2)*(gas_topes(i)*bgv - jhv)*nxt_dnug(ig)
              dg(kc,3) = dg(kc,3) + (gas_capch(ig,i,4)*bgv - gas_capch(ig,i,3)*jhv)*nxt_dnug(ig)
              dg(kc,4) = dg(kc,4) + gas_capch(ig,i,5)*(bgv - jhv)*nxt_dnug(ig)
           enddo
           dg = 4d0*pc_pi*dg
!-- (the channels in lte_net: not the top states with 'econ', not the core
!-- shells below in_nt_emin with in_nltex_corent)
           wdg = 1d0
           if(in_nltex_topemit=='econ') wdg(:,2) = 0d0
           if(lcb) wdg(1,1) = 0d0
           if(lct) wdg(1,2) = 0d0
           write(46,'(i7,f12.1,10es11.3,f11.4)') l,tnew,terms(1),dg(1,:),dg(2,:), &
                terms(1) - sum(wdg*dg),gas_topes(i)
        endif
        if(te_dgon) then
           te_dgon = .false.
           write(dname,'(a,i4.4)') 'output.ldbdiag_',l
           open(44,file=dname,status='replace')
           write(44,'(a,i5,a,i4,a,2f10.1,a,2es12.4)') '# cell',l,' iteration',it,'  T_e, T_old',tnew,gas_temp(i), &
                '  te_ldbrm heat, cool [erg/s/cm3]',te_ldbrm
           write(44,'(a,6es12.4)') '# terms (lte_net pi_heat rec_cool coll_net compton ext) [erg/s/cm3]',terms
           write(44,'(a,3es12.4)') '# sum over groups of pi heating: photoionization, dissolved, stimulated',sum(te_pig,dim=2)
           write(44,'(a)') '# per group: J [erg/s/cm2/Hz/sr] of the rates and of the thermal balance; then '// &
                'tau, Lambda*, J_IMC, J_DDMClump, J_ext, S_th, S_nbf, eta_l, kappa_l, kappa, S (nxt_ldb); '// &
                'then 4 pi heating per group [erg/s/cm3]: photoionization, dissolved, stimulated'
           write(44,'(a)') '#    ig     lam[A]           J         tau        Lam*       J_IMC     J_lump'// &
                '       J_ext        S_th       S_nbf       eta_l     kappa_l       kappa           S'// &
                '      pi_ph      pi_dis     pi_stim'
           do ig=1,nxt_ng
              write(44,'(i7,f11.3,1p,15es12.4)') ig,2.99792458d18/nxt_nug(ig),nxt_jg(ig,l),nxt_dgg(:,ig,kd),te_pig(:,ig)
           enddo
           write(44,'(a)') '# per level: lv Z ion n_l*w [cm-3], 4 pi heating [erg/s/cm3]: photoionization, '// &
                'dissolved, stimulated, te_ldbself removed'
           do lv=1,nxa_nlv
              if(all(te_pilv(2:5,lv)==0d0)) cycle
              write(44,'(3i6,1p,5es12.4)') lv,nxa_el(nxa_lvel(lv))%z,nxa_lvion(lv),te_pilv(:,lv)
           enddo
           close(44)
        endif
     endif
     call nxt_ali_off
     if(nxn_on) call nxn_done
     nx_vtb = -1d0
     dmax = max(dmax,tnew/gas_temp(i))
     dmin = min(dmin,tnew/gas_temp(i))
     gas_temp(i) = tnew
  enddo
  if(lout) close(41)
  if(lout) close(45)
  if(lout .and. in_te_ldiag .and. allocated(gas_capch)) close(46)
  if(lmpi0) write(6,'(1x,a,i3,a,f6.3,a,f6.3,a,i4,a,i4)') 'T_e (it',it,'): change factor', &
       dmin,' ..',dmax,' (rank 0), cells without root:',nfail, &
       ', with unconverged trial populations:',nunc
end subroutine te_update
! vim: fdm=marker
!
!
subroutine nebular_wtr
!-----------------------------------------------------------------------
! Radiation temperature and dilution factor of the Monte Carlo radiation
! field of the previous iteration in this rank's cells (Mazzali & Lucy
! 1993): T_R from the mean frequency, nu_mean = 3.832 kT_R/h, and
! W = pi J/(sigma T_R^4).  The LTE elements are excited at T_R
! (gas_tion) and ionized in the nebular approximation.  Without estimators
! (first iteration) T_R is the input temperature and W = 1.
!-----------------------------------------------------------------------
  use gasmod
  use nltextrmod
  implicit none
  real*8,parameter :: hh = 6.6260693d-27, kb = 1.3806505d-16, sb = 5.670400d-5, pi = 3.141592653589793d0
  integer :: i,l
  real*8 :: j0,j1
  if(.not.nxt_have_mc) return
  do i=1,gas_ncell
     if(gas_mass(i)<=0d0) cycle
     l = gas_icell1 + i - 1
     j0 = sum(nxt_jg(:,l)*nxt_dnug)
     j1 = sum(nxt_nug*nxt_jg(:,l)*nxt_dnug)
     if(j0<=0d0) cycle
     gas_tion(i) = hh*(j1/j0)/(3.832d0*kb)
     gas_wdil(i) = min(1d0, pi*j0/(sb*gas_tion(i)**4))
  enddo
end subroutine nebular_wtr
! vim: fdm=marker
