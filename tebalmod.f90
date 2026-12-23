!This file is part of SuperLite. SuperLite is released under the terms of the GNU GPLv3, see COPYING.
module tebalmod
!-----------------------------------------------------------------------
! Electron temperature from the thermal balance of the gas, with the
! radiation field of the previous Monte Carlo iteration:
!
!   f(T) = Lambda(T) - Gamma(T) = 0,
!
! per unit volume [erg/s/cm^3]:
!  * opacities of the LTE elements (free-free, bound-free, thermalized
!    share of the lines) from the last opacity calculation, absorption
!    and emission (bound-free emission from ground states in Saha
!    equilibrium with the next ion at T_e):
!      4 pi sum_g (kem_g B_g(T) - kabs_g J_g) dnu_g
!  * NLTE elements (nlteatommod), re-solved at each trial T (all elements by
!    default; with te_zsolve < 99 only Z <= te_zsolve, the others held: a
!    held population gives the wrong temperature dependence of the
!    collisional term of radiatively pumped levels):
!      photoionization heating of every level l (edge nu_l)
!        4 pi n_el sum_l sum_g (x_l - x_l* e^{-h(nu-nu_l)/kT}) J_g Int_g sigma_l (1 - nu_l/nu) dnu
!      recombination cooling  n_e sum_l n_c(l) rc_l(T)  (kinetic energy, Milne)
!      collisions  n_e sum_{l<u} (n_l q_lu - n_u q_ul) (E_u - E_l)
!                + n_e sum_l (n_l c_l - n_e n_c c3b_l) chi_l
!      (with super-levels: between states, nxa_coll_el; level populations
!      n_l = n_S w_l), and the lines within super-levels, thermal at T_e
!      (net emission beta (n_u A_ul - (n_l B_lu - n_u B_ul) J) h nu)
!  * Compton  sigma_T n_e/(m_e c^2) 4 pi sum_g J_g dnu_g (4kT - h nu_g (1 + n_g)),
!    n_g = c^2 J_g/(2 h nu_g^3) the photon occupation number (induced
!    scattering; the balance is exact for a Planck field at T)
!  * heating not carried by the radiation field: energy injected in the
!    cell outside shocks ('lumg' source)
!  * photons above te_ntemin make fast photoelectrons: only the heat share
!    fh (Shull & van Steenberg 1985, or the Spencer-Fano solution of the
!    cell, nltentmod) of their absorption heats the gas, the rest ionizes
!    and excites H and He, or all NLTE species (rates in the populations)
!
! f is bracketed in log T (steps of 5, 10, 20, 30 % ... from the old
! temperature) and the root found by secant steps (Illinois) to 0.1 %;
! each trial starts from the populations of the nearest temperature tried,
! solved to 1e-3; after the first trial only the elements with at least
! 1 % of the heating and cooling terms are re-solved.  The new temperature is mixed geometrically with the old one
! (te_damp) and its change per iteration limited to a factor te_maxfac;
! te_step damps per cell adaptively: the weight is halved when the proposed
! change reverses sign (the 2-cycles of a temperature update against an
! optically thick radiation field that responds to it) and relaxes back
! to te_damp while the changes keep their sign.
!-----------------------------------------------------------------------
  use nlteatommod
  use nltedismod
  use nltexmod, only:nx_solve_cell,nx_cx_heat,nx_jline,nx_ovl_cell,nx_ovl_keep,nxo_npair,nx_dis,nx_bfscl
  use nltexmod, only:nx_ali_on,nx_ali_lst,nx_ali_kap,nx_ldbse
  use nltextrmod, only:nxt_shares,nxt_elh,nxt_elhe
  use nltentmod, only:nxn_on,nxn_fhc
  implicit none
  private
  real*8,parameter :: pi = 3.141592653589793d0
  real*8,parameter :: hh = 6.6260693d-27, cc = 2.99792458d10, kb = 1.3806505d-16
  real*8,parameter :: sigt = 6.6524587d-25, mec2 = 9.1093826d-28*2.99792458d10**2
  real*8,public :: te_damp = 0.5d0              !weight of the new temperature
  real*8,public :: te_maxfac = 1.5d0            !maximum change per iteration
  real*8,public :: te_tmin = 1d3, te_tmax = 1d7
  real*8,public :: te_ntemin = 0d0              !fast photoelectrons above [erg], 0: off
!-- elements with Z <= te_zsolve are re-solved at each trial temperature;
!-- the populations of the heavier ones are held (their rates still follow T)
!-- (diagnostics: terms(4) split into collisions between states, charge
!-- exchange, lines within super-levels; set by te_terms)
  real*8,public :: te_t4parts(3) = 0d0
!-- (diagnostics, set by te_terms: the collisional net cooling between
!-- states per element [erg/s/cm^3], and its largest single term: value,
!-- Z, states s -> u of the element)
  real*8,public :: te_collel(99) = 0d0, te_cmax(4) = 0d0
  integer,public :: te_zsolve = 99
!-- (diagnostics: the last te_balance had trial temperatures whose
!-- statistical equilibrium stopped at its iteration limit)
  logical,public :: te_lastunc = .false.
  integer,parameter,public :: te_nterm = 6
!-- secant steps (te_stepsec) instead of te_step (inputparmod in_te_secant)
  logical,public :: te_secant = .false.
!-- (te_ldbself, in_te_ldbself) the thermal balance takes each NLTE level's
!-- own on-the-spot recombination cycle out of the groups in local detailed
!-- balance with Lambda* = 1 (nx_ali_lst >= 0.99, J = S of the old
!-- temperature and populations), as the statistical equilibrium does
!-- (nx_el_rates, ALI): the photoionization heating by the level's own
!-- recombination photons at the old temperature and populations, and its
!-- recombination cooling into those photons at the trial temperature.
!-- Without it the heating holds the cell's own emission at T_old while
!-- the cooling follows the trial T, and the root of a cell whose Lyman
!-- continuum is in LDB with tau(912) ~ 1 in a neighbour runs away
!-- (CSM_PHYSICS 4.16).  te_ldbrm: the heating and cooling removed in the
!-- last te_terms [erg/s/cm^3]
  logical,public :: te_ldbself = .false.
  real*8,public :: te_ldbrm(2) = 0d0
!-- (te_damped, in_te_damped) the terms at each trial T take the solved
!-- populations damped toward the stored ones with the weight wpop of the
!-- next statistical equilibrium, x_old^(1-w) x_T^w per state, renormalized
!-- per element, and n_e from them.  The stored state follows the solution
!-- only by w per iteration, so without it the balance is that of a state
!-- the gas does not reach: where the solve overshoots (a Lambda iteration
!-- of the Lyman continuum in a group with Lambda* = 0) the heating of
!-- the undamped H I ground was 3.3 times that of the stored state
!-- (CSM_PHYSICS 4.16).  The escape probabilities stay those of the solve.
  logical,public :: te_damped = .false.
!-- (diagnostics, te_dgon: te_terms splits its NLTE photoionization heating
!-- [erg/s/cm^3]: te_pig(:,ig) per group, from the levels' photoionization,
!-- from the dissolved continua below their edges, and less the stimulated
!-- recombination; te_pilv(:,lv) per level, its population n_l w_l, the
!-- same three parts, and the te_ldbself heating removed)
  logical,public :: te_dgon = .false.
  real*8,allocatable,public :: te_pig(:,:)   !(3,ng)
  real*8,allocatable,public :: te_pilv(:,:)  !(5,nxa_nlv)
  public :: te_balance,te_terms,te_step,te_stepsec,te_heatshare,te_damp_pop
!
contains
!
!
pure function te_heatshare(nel,x) result(fh)
!-- heat share of the energy of fast photoelectrons (1 without NLTE H)
  real*8,intent(in) :: nel(nxa_nel),x(nxa_nst)
  real*8 :: fh,fih,feh,fihe,fehe,y
  fh = 1d0
  if(te_ntemin <= 0d0) return
!-- (Spencer-Fano with all NLTE species: the heat share of the cell)
  if(nxn_on) then
     fh = nxn_fhc
     return
  endif
  if(nxt_elh==0) return
  y = 0d0
  if(nxt_elhe>0 .and. nel(nxt_elh)>0d0) y = 12d0*nel(nxt_elhe)/nel(nxt_elh)
  call nxt_shares(x(nxa_el(nxt_elh)%xoff+nxa_el(nxt_elh)%ns),y,fh,fih,feh,fihe,fehe)
end function te_heatshare
!
!
subroutine te_pisums(ng,nug,dnug,jg,pa,pb)
!-- photoionization heating integrals of each level that do not depend on
!-- T: Sum_g J_g Int_g sigma (1 - nu_l/nu) dnu for groups below (pa) and
!-- above (pb) the fast-electron threshold te_ntemin
  integer,intent(in) :: ng
  real*8,intent(in) :: nug(ng),dnug(ng),jg(ng)
  real*8,intent(out) :: pa(nxa_nlv),pb(nxa_nlv)
  integer :: lv,ig
  real*8 :: w
  logical :: lsc
  pa = 0d0
  pb = 0d0
  lsc = allocated(nx_bfscl)
  if(lsc) lsc = size(nx_bfscl)==ng
  do lv=1,nxa_nlv
     do ig=1,nxa_g1(lv)
        w = jg(ig)*(nxa_sgm(nxa_sgo(lv)+ig)*dnug(ig) - hh*nxa_lvnu0(lv)*nxa_sgh(nxa_sgo(lv)+ig))
!-- (in_nltex_cdestmc: less the share the group's lines take)
        if(lsc) w = w*nx_bfscl(ig)
        if(te_ntemin > 0d0 .and. hh*nug(ig) > te_ntemin) then
           pb(lv) = pb(lv) + w
        else
           pa(lv) = pa(lv) + w
        endif
     enddo
  enddo
end subroutine te_pisums
!
!
subroutine te_terms(temp,ng,nug,dnug,jg,capabs,capem,nel,x,ne,gam_ext,terms,pa,pb,elc,beta,jl, &
     ldbt,ldbx,ldbne)
!-----------------------------------------------------------------------
! Heating and cooling terms at temperature temp for fixed populations.
! terms(1) LTE opacities, net cooling         terms(2) NLTE photoionization heating
! terms(3) NLTE recombination cooling         terms(4) NLTE collisional net cooling
!                                              (electrons, charge exchange, and
!                                              lines within super-levels)
! terms(5) Compton net cooling                terms(6) external heating
! f = t1 - t2 + t3 + t4 + t5 - t6
!-----------------------------------------------------------------------
  integer,intent(in) :: ng
  real*8,intent(in) :: temp,nug(ng),dnug(ng),jg(ng),nel(nxa_nel),x(nxa_nst),ne,gam_ext
  real*4,intent(in) :: capabs(ng),capem(ng)
  real*8,intent(out) :: terms(te_nterm)
  real*8,intent(in),optional :: pa(nxa_nlv),pb(nxa_nlv)  !te_pisums (computed if absent)
!-- (optional) per element: sum of the magnitudes of its photoionization
!-- heating, recombination cooling and collisional terms [erg/s/cm^3]
  real*8,intent(out),optional :: elc(nxa_nel)
!-- (optional) escape probabilities and incident intensities of the lines:
!-- the lines within super-levels (none without super-levels)
  real*8,intent(in),optional :: beta(nxa_nlin),jl(nxa_nlin)
!-- (optional, te_ldbself) the temperature, populations and electron density
!-- of the source function S of the groups in local detailed balance: each
!-- level's own recombination cycle in those groups is taken out
  real*8,intent(in),optional :: ldbt,ldbx(nxa_nst),ldbne
  real*8 :: se(nxa_nel),sh0,sg
  real*8 :: hkto,xso,nll,fg,wq,ag,ao,dhl,dcl,hpart
  logical :: lls
  integer :: ig,lv,iel,o,i,j,k,ns,lo,s,u
  real*8 :: hkt,bg,sm,xs,fh,jh,nu,sh,sst,chi
  real*8 :: qa(nxa_nlv),qb(nxa_nlv),wg(nxa_nlv),wc
  real*8 :: pd(3),wo,nuc,dm,dh,dhs,dsp,ph,ps,pr
  logical :: lgo,lsc
  real*8,allocatable :: cq(:,:),eup(:,:),edn(:,:),cil(:),c3l(:)
!
  hkt = hh/(kb*temp)
  terms = 0d0
  fh = te_heatshare(nel,x)
!-- (in_nltex_cdestmc: the share of each group's continuum absorption that
!-- activates its lines does not heat)
  lsc = allocated(nx_bfscl)
  if(lsc) lsc = size(nx_bfscl)==ng
!-- (level dissolution: the cell's occupation probabilities, nltedismod)
  pd = 0d0
  if(nxd_on) call nxd_cellx(ne,nel,x,temp,pd)
  call nxd_weights(temp,pd,wg)
!-- (te_ldbself: the groups in local detailed balance)
  lls = te_ldbself .and. present(ldbt) .and. present(ldbx) .and. present(ldbne)
  if(lls) lls = nx_ali_on .and. .not.nx_ldbse .and. allocated(nx_ali_lst) .and. allocated(nx_ali_kap)
  if(lls) lls = size(nx_ali_lst)==ng .and. size(nx_ali_kap)==ng
  if(lls) lls = ldbt > 0d0
  hkto = 0d0
  if(lls) hkto = hh/(kb*ldbt)
  te_ldbrm = 0d0
  if(te_dgon) then
     if(allocated(te_pig)) then
        if(size(te_pig,2)/=ng) deallocate(te_pig)
     endif
     if(.not.allocated(te_pig)) allocate(te_pig(3,ng))
     if(.not.allocated(te_pilv)) allocate(te_pilv(5,nxa_nlv))
     te_pig = 0d0
     te_pilv = 0d0
  endif
!-- LTE opacities and Compton
  do ig=1,ng
     if(hkt*nug(ig) < 700d0) then
        bg = 2d0*hh*nug(ig)**3/cc**2/(exp(hkt*nug(ig)) - 1d0)
     else
        bg = 0d0
     endif
     jh = jg(ig)
     if(te_ntemin > 0d0 .and. hh*nug(ig) > te_ntemin) jh = fh*jg(ig)
     if(lsc) jh = jh*nx_bfscl(ig)
     terms(1) = terms(1) + (capem(ig)*bg - capabs(ig)*jh)*dnug(ig)
     terms(5) = terms(5) + jg(ig)*dnug(ig)*(4d0*kb*temp - &
          hh*nug(ig)*(1d0 + cc**2*jg(ig)/(2d0*hh*nug(ig)**3)))
  enddo
  terms(1) = 4d0*pi*terms(1)
  terms(5) = 4d0*pi*sigt*ne/mec2*terms(5)
!-- NLTE photoionization heating (net of stimulated recombination) and
!-- recombination cooling
  if(present(pa) .and. present(pb)) then
     qa = pa
     qb = pb
  else
     call te_pisums(ng,nug,dnug,jg,qa,qb)
  endif
  sm = 0d0
  sh = 0d0
  se = 0d0
  do lv=1,nxa_nlv
     iel = nxa_lvel(lv)
     if(nel(iel) <= 0d0) cycle
     o = nxa_el(iel)%xoff
!-- the continuum: level 1 of the next ion
     wc = 1d0
     if(nxa_lvcl(lv)>0) wc = wg(nxa_lvcl(lv))
     wo = nxd_lvw(lv,pd)
     xs = x(o+nxa_lvc(lv))*wc*ne*nxa_lvphi(lv)*nxa_sahac*temp**(-1.5d0)*wo
!-- Int_g sigma (1 - nu_l/nu) dnu = sgm dnu - h nu_l sgh; stimulated
!-- recombination from the edge up to h(nu-nu0) = 40 kT
     sst = 0d0
     do ig=nxa_g1(lv),1,-1
        nu = max(nug(ig),nxa_lvnu0(lv))
        if(hkt*(nu-nxa_lvnu0(lv)) > 40d0) exit
        jh = jg(ig)
        if(te_ntemin > 0d0 .and. hh*nug(ig) > te_ntemin) jh = fh*jg(ig)
        if(lsc) jh = jh*nx_bfscl(ig)
        sst = sst + jh*exp(-hkt*(nu-nxa_lvnu0(lv)))* &
             (nxa_sgm(nxa_sgo(lv)+ig)*dnug(ig) - hh*nxa_lvnu0(lv)*nxa_sgh(nxa_sgo(lv)+ig))
        if(te_dgon) te_pig(3,ig) = te_pig(3,ig) - 4d0*pi*nel(iel)*xs*jh*exp(-hkt*(nu-nxa_lvnu0(lv)))* &
             (nxa_sgm(nxa_sgo(lv)+ig)*dnug(ig) - hh*nxa_lvnu0(lv)*nxa_sgh(nxa_sgo(lv)+ig))
     enddo
!-- (diagnostics: the photoionization of the level per group, as te_pisums)
     if(te_dgon) then
        nll = nel(iel)*x(o+nxa_lvs(lv))*wg(lv)
        te_pilv(1,lv) = nll
        do ig=1,min(nxa_g1(lv),ng)
           wq = jg(ig)*(nxa_sgm(nxa_sgo(lv)+ig)*dnug(ig) - hh*nxa_lvnu0(lv)*nxa_sgh(nxa_sgo(lv)+ig))
           if(lsc) wq = wq*nx_bfscl(ig)
           if(te_ntemin > 0d0 .and. hh*nug(ig) > te_ntemin) wq = fh*wq
           te_pig(1,ig) = te_pig(1,ig) + 4d0*pi*nll*wq
           te_pilv(2,lv) = te_pilv(2,lv) + 4d0*pi*nll*wq
        enddo
        te_pilv(4,lv) = -4d0*pi*nel(iel)*xs*sst
     endif
!-- (level dissolution: the dissolved continuum below the edge takes
!-- h(nu0 - nu) from the gas per photoionization and gives it per
!-- recombination, as CMFGEN's QUAD_MULTI)
     ph = 0d0
     ps = 0d0
     pr = 0d0
     lgo = pd(1) > 0d0
     if(lgo) lgo = nxd_ga(lv) > 0
     if(lgo) then
        nuc = nxd_numin(nxa_lvnu0(lv),nxd_z(lv),pd)
        do ig=nxd_ga(lv),min(nxd_gb(lv),ng)
           if(nug(ig) + 0.5d0*dnug(ig) <= nuc) exit
           call nxd_gint(lv,ig,pd,temp,nuc,dm,dh,dhs,dsp)
           if(dm <= 0d0) cycle
           if(lsc) then
              ph = ph + jg(ig)*nx_bfscl(ig)*(dm*dnug(ig) - hh*nxa_lvnu0(lv)*dh)
              ps = ps + jg(ig)*nx_bfscl(ig)*hh*(nug(ig) - nxa_lvnu0(lv))*dhs
           else
              ph = ph + jg(ig)*(dm*dnug(ig) - hh*nxa_lvnu0(lv)*dh)
              ps = ps + jg(ig)*hh*(nug(ig) - nxa_lvnu0(lv))*dhs
           endif
           if(te_dgon) then
              wq = jg(ig)
              if(lsc) wq = wq*nx_bfscl(ig)
              te_pig(2,ig) = te_pig(2,ig) + 4d0*pi*nel(iel)*x(o+nxa_lvs(lv))*wg(lv)*wq* &
                   (dm*dnug(ig) - hh*nxa_lvnu0(lv)*dh)
              te_pig(3,ig) = te_pig(3,ig) - 4d0*pi*nel(iel)*xs*wq*hh*(nug(ig) - nxa_lvnu0(lv))*dhs
           endif
           pr = pr + hh*(nug(ig) - nxa_lvnu0(lv))*dsp
        enddo
     endif
!-- (te_ldbself) the level's own recombination photons in the groups in
!-- local detailed balance that it re-absorbs, f_g = Lambda*_g min(1,
!-- n_l sigma_g/kappa_g) of them (nx_el_rates): their heating dhl, with
!-- the emission of the old temperature and populations that J = S holds,
!-- and the cooling into them dcl at the trial temperature, both per 4 pi.
!-- (They cancel at T = T_old; never more than the level's heating and
!-- recombination cooling: Monte Carlo noise of kappa)
     dhl = 0d0
     dcl = 0d0
     if(lls) then
        nll = nel(iel)*x(o+nxa_lvs(lv))*wg(lv)
        xso = ldbx(o+nxa_lvc(lv))*wc*ldbne*nxa_lvphi(lv)*nxa_sahac*ldbt**(-1.5d0)*wo
        if(nll > 0d0) then
           do ig=min(nxa_g1(lv),ng),1,-1
              nu = max(nug(ig),nxa_lvnu0(lv))
              ag = hkt*(nu-nxa_lvnu0(lv))
              ao = hkto*(nu-nxa_lvnu0(lv))
              if(ag > 40d0 .and. ao > 40d0) exit
              if(nx_ali_lst(ig) < 0.99d0 .or. nx_ali_kap(ig) <= 0d0) cycle
              fg = nx_ali_lst(ig)*min(1d0,nll*nxa_sgm(nxa_sgo(lv)+ig)/nx_ali_kap(ig))
              wq = fg*2d0*hh*nu**3/cc**2* &
                   (nxa_sgm(nxa_sgo(lv)+ig)*dnug(ig) - hh*nxa_lvnu0(lv)*nxa_sgh(nxa_sgo(lv)+ig))
              if(wq <= 0d0) cycle
              if(ag <= 40d0) dcl = dcl + wq*exp(-ag)
              if(ao <= 40d0) dhl = dhl + wq*exp(-ao)
           enddo
           dhl = nel(iel)*xso*dhl
           dcl = nel(iel)*xs*dcl
        endif
     endif
     sh0 = nel(iel)*(x(o+nxa_lvs(lv))*wg(lv)*(qa(lv) + fh*qb(lv) + ph) - xs*(sst + ps))
     if(te_dgon) then
        te_pilv(3,lv) = 4d0*pi*nel(iel)*x(o+nxa_lvs(lv))*wg(lv)*ph
        te_pilv(4,lv) = te_pilv(4,lv) - 4d0*pi*nel(iel)*xs*ps
     endif
     if(lls) then
        hpart = max(sh0,0d0)
        dhl = min(dhl,hpart)
        sh0 = sh0 - dhl
        te_ldbrm(1) = te_ldbrm(1) + 4d0*pi*dhl
        if(te_dgon) te_pilv(5,lv) = 4d0*pi*dhl
     endif
     sm = sm + sh0
     se(iel) = se(iel) + 4d0*pi*abs(sh0)
     sh0 = nel(iel)*x(o+nxa_lvc(lv))*wc*(nxa_rcool(lv,temp)*wo + &
          4d0*pi*nxa_lvphi(lv)*nxa_sahac*temp**(-1.5d0)*2d0/cc**2*pr*wo)
     if(lls .and. ne > 0d0) then
        dcl = min(4d0*pi*dcl/ne,max(sh0,0d0))
        sh0 = sh0 - dcl
        te_ldbrm(2) = te_ldbrm(2) + ne*dcl
     endif
     sh = sh + sh0
     se(iel) = se(iel) + ne*abs(sh0)
  enddo
  terms(2) = 4d0*pi*sm
  terms(3) = ne*sh
!-- collisions: excitation/de-excitation between states and
!-- ionization/three-body recombination
  sm = 0d0
  te_collel = 0d0
  te_cmax = 0d0
  do iel=1,nxa_nel
     if(nel(iel) <= 0d0) cycle
     o = nxa_el(iel)%xoff
     ns = nxa_el(iel)%ns
     lo = nxa_el(iel)%lvoff
     allocate(cq(ns,ns),eup(ns,ns),edn(ns,ns),cil(nxa_el(iel)%nlv),c3l(nxa_el(iel)%nlv))
     call nxa_coll_el(iel,temp,cq,eup,edn,cil,c3l)
     sh0 = sm
!-- (sg: the gross collisional exchange of the element, the sum of the
!-- magnitudes of its up and down terms.  It measures how far the
!-- element's collisional term can move when T moves: an element whose
!-- populations are in collisional balance at T has a net term near zero
!-- but a gross one that can be the largest of the cell.  te_balance
!-- holds an element whose magnitude is below 1 % of the cell's; with the
!-- net term it held such an element, whose fixed populations then gave
!-- a collisional term that swung by 1e2 times the heating within a few
!-- per cent of T and pinned the root at the old temperature: the dense
!-- shell of the Icn twin D22U12N, held sulfur, cooling 5 times its
!-- heating at its "root")
     sg = 0d0
     do s=1,ns
        if(x(o+s) <= 0d0) cycle
        do u=1,ns
           if(u/=s) then
              sm = sm + nel(iel)*x(o+s)*(eup(s,u) - edn(s,u))
              sg = sg + nel(iel)*x(o+s)*(abs(eup(s,u)) + abs(edn(s,u)))
              chi = ne*nel(iel)*x(o+s)*(eup(s,u) - edn(s,u))
              if(abs(chi) > abs(te_cmax(1))) te_cmax = [chi,dble(nxa_el(iel)%z),dble(s),dble(u)]
           endif
        enddo
     enddo
     do k=1,nxa_el(iel)%nlv
        lv = lo + k
        i = nxa_lvion(lv)
        chi = hh*nxa_lvnu0(lv)
        wc = 1d0
        if(nxa_lvcl(lv)>0) wc = wg(nxa_lvcl(lv))
        sm = sm + nel(iel)*(x(o+nxa_lvs(lv))*wg(lv)*cil(k) - x(o+nxa_lvc(lv))*wc*ne*c3l(k))*chi
        sg = sg + nel(iel)*(x(o+nxa_lvs(lv))*wg(lv)*cil(k) + x(o+nxa_lvc(lv))*wc*ne*c3l(k))*chi
     enddo
     se(iel) = se(iel) + ne*sg
     if(iel <= size(te_collel)) te_collel(iel) = ne*(sm - sh0)
     deallocate(cq,eup,edn,cil,c3l)
  enddo
  terms(4) = ne*sm
  te_t4parts = [terms(4),0d0,0d0]
  if(nxa_ncx>0) then
     te_t4parts(2) = -nx_cx_heat(temp,nel,x,wg)
     terms(4) = terms(4) + te_t4parts(2)
  endif
!-- lines within super-levels: thermal at T_e
  if(nxa_anysl .and. present(beta) .and. present(jl)) then
     sm = 0d0
     do k=1,nxa_nlin
        if(nxa_lsl(k)/=nxa_lsu(k)) cycle
        iel = nxa_lel(k)
        if(nel(iel) <= 0d0) cycle
        o = nxa_el(iel)%xoff
        sh0 = nel(iel)*x(o+nxa_lsu(k))*beta(k)*hh*nxa_lnu(k)* &
             (wg(nxa_luv(k))*(nxa_la(k) + nxa_lbul(k)*jl(k)) - wg(nxa_llv(k))*nxa_lblu(k)*jl(k))
        sm = sm + sh0
        se(iel) = se(iel) + abs(sh0)
     enddo
     terms(4) = terms(4) + sm
     te_t4parts(3) = sm
  endif
  terms(6) = gam_ext
  if(present(elc)) elc = se
end subroutine te_terms
!
!
subroutine te_balance(told,trad,nel,neoth,qb,qv,ng,nug,dnug,jg,jb,ljb,nti,ntx,capabs, &
     capem,gam_ext,x,tnew,ierr,tsolout,xprev,dtinv,scanlu,wpop)
!-----------------------------------------------------------------------
! Solve f(T) = 0 with the NLTE populations re-solved at each trial T; x is
! the initial guess for the populations (unchanged on return).  tnew is
! the damped and limited new temperature, tsolout (optional) the root;
! ierr = 1 if f has no sign change in [te_tmin, te_tmax] (the root is the
! bound).  xprev, dtinv (optional): time-dependent statistical equilibrium
! (nx_solve_cell).  scanlu (optional, diagnostics): after the solve, write
! f(T)/(sum of the magnitudes of the terms) at 41 temperatures within
! told*exp(+-0.3) to that unit.  wpop (optional, with te_damped): the
! weight of the next statistical equilibrium's solution (te_damp_pop).
!-----------------------------------------------------------------------
  real*8,intent(in) :: told,trad,nel(nxa_nel),neoth,qb,qv,gam_ext
  integer,intent(in) :: ng
  real*8,intent(in) :: nug(ng),dnug(ng),jg(ng),jb(nxa_nlin),nti(nxa_nst),ntx(nxa_nst)
  logical,intent(in) :: ljb(nxa_nlin)
  real*4,intent(in) :: capabs(ng),capem(ng)
  real*8,intent(in) :: x(nxa_nst)
  real*8,intent(out) :: tnew
  integer,intent(out) :: ierr
  real*8,intent(out),optional :: tsolout
  real*8,intent(in),optional :: xprev(nxa_nst),dtinv
  integer,intent(in),optional :: scanlu
  real*8,intent(in),optional :: wpop
  integer :: it,side,ielast,nunc,je
  real*8 :: nelast,xhlast,tlast(te_nterm)
  real*8 :: a,b,c,fa,fb,fc,tsol,lo,hi,step,elc(nxa_nel),scale
  logical :: lsol(nxa_nel),lfirst
  real*8 :: pa(nxa_nlv),pb(nxa_nlv),jl(nxa_nlin),wg(nxa_nlv)
!
  ierr = 0
  nunc = 0
  call te_pisums(ng,nug,dnug,jg,pa,pb)
  do it=1,nxa_nlin
     jl(it) = nx_jline(it,ng,nug,jg,jb(it),ljb(it))
  enddo
!-- (overlapping lines: the zones of the cell at the old temperature, kept
!-- by the solves at the trial temperatures)
  if(nxo_npair > 0) then
     call nxd_weights(told,nx_dis,wg)
     call nx_ovl_cell(told,nel,x,wg,qb,qv)
     nx_ovl_keep = .true.
  endif
!-- first evaluation with every element (Z <= te_zsolve) re-solved; then
!-- only the elements with at least 1 % of the summed magnitudes of the
!-- NLTE heating and cooling terms (and of the other terms) are re-solved
  lsol = nxa_el(:)%z <= te_zsolve
  lfirst = .true.
!-- bracket in log T around the old temperature
  a = log(told)
  fa = fval(a)
  b = a
  fb = fa
  lo = log(te_tmin)
  hi = log(te_tmax)
  step = 0.05d0
  do it=1,40
     if(fa < 0d0) then
        b = min(a + step, hi)
     else
        b = max(a - step, lo)
     endif
     fb = fval(b)
     if(fa*fb <= 0d0) exit
     if(b <= lo .or. b >= hi) exit
     a = b
     fa = fb
     step = min(2d0*step, 0.3d0)
  enddo
  c = b
  if(fa*fb > 0d0) then
!-- no root: the bound
     ierr = 1
     tsol = exp(b)
  else
!-- Illinois (regula falsi) iterations
     side = 0
     do it=1,60
        c = (a*fb - b*fa)/(fb - fa)
        fc = fval(c)
        if(abs(b - a) < 1d-3 .or. fc == 0d0) exit
        if(fc*fb < 0d0) then
           a = b
           fa = fb
           b = c
           fb = fc
           side = 0
        else
           b = c
           fb = fc
           if(side == -1) fa = 0.5d0*fa
           side = -1
        endif
     enddo
     tsol = exp(c)
  endif
  if(present(tsolout)) tsolout = tsol
  te_lastunc = nunc > 0
!-- damping and limiter
  tnew = told**(1d0-te_damp)*tsol**te_damp
  tnew = min(max(tnew, told/te_maxfac), told*te_maxfac)
  tnew = min(max(tnew, te_tmin), te_tmax)
!-- (diagnostics: the balance function around the old temperature)
  if(present(scanlu)) then
     if(scanlu > 0) then
        write(scanlu,'(a,99(1x,i2,l2))') '# Z, re-solved:',(nxa_el(it)%z,lsol(it),it=1,nxa_nel)
        call lte_bands(scanlu)
        write(scanlu,'(a)') '#  T  f/scale  ierr  ne  x_top(el 1)  lte_net pi_heat rec_cool coll_net compton ext'// &
             ' | coll_net: states, charge exchange, lines in super-levels'
        do it=0,40
           c = log(told) - 0.3d0 + 0.015d0*it
           fc = fval(c)
           write(scanlu,'(f10.1,es13.4,i3,11es13.4)') exp(c), fc/max(scale,1d-300), ielast, nelast, xhlast, tlast, &
                te_t4parts
           write(scanlu,'(a,99(1x,i2,es11.3))') '#   coll per element (Z, incl. ionization):', &
                (nxa_el(je)%z,te_collel(je),je=1,min(nxa_nel,size(te_collel)))
           write(scanlu,'(a,es11.3,a,i3,a,2i6)') '#   largest term',te_cmax(1),'  Z',nint(te_cmax(2)), &
                '  states',nint(te_cmax(3)),nint(te_cmax(4))
        enddo
     endif
  endif
  nx_ovl_keep = .false.
contains
  real*8 function fval(lt)
    real*8,intent(in) :: lt
    real*8 :: t,xx(nxa_nst),ne,beta(nxa_nlin),terms(te_nterm)
    integer :: ie
    t = exp(lt)
!-- start from the populations at the old temperature: with the Lyman
!-- continuum in local detailed balance (J = S of the cell) the equations
!-- of a cell can have a neutral and an ionized solution besides the one
!-- that continues the old state, and a warm start from another trial
!-- temperature (formerly the nearest one) jumped between them
    xx = x
    call solve(t,xx,ne,beta,ie,100)
!-- (a solve that fails, singular or not converged, is retried with more
!-- iterations.  If it is still at its iteration limit the terms are those
!-- of its last iterate: the old populations would leave the collisions
!-- between states, the largest terms of a dense cell, in detailed balance
!-- only at the excitation temperature of those populations, and the root
!-- would be the old temperature whatever the heating.  A singular or not
!-- finite solve takes the old populations.)
    if(ie /= 0) then
       xx = x
       call solve(t,xx,ne,beta,ie,400)
    endif
    ielast = ie
    nelast = ne
    xhlast = xx(nxa_el(1)%xoff + nxa_el(1)%ns)
    if(ie == 2) then
       if(any(xx /= xx) .or. any(abs(xx) > huge(xx)) .or. any(xx < 0d0)) ie = 1
    endif
    if(ie == 2) nunc = nunc + 1
    if(ie == 1) then
       xx = x
       ne = neoth + free_el(xx)
    elseif(te_damped .and. present(wpop)) then
       call te_damp_pop(nel,x,xx,wpop)
       ne = neoth + free_el(xx)
    endif
    if(te_ldbself) then
       call te_terms(t,ng,nug,dnug,jg,capabs,capem,nel,xx,ne,gam_ext,terms,pa,pb,elc,beta,jl, &
            ldbt=told,ldbx=x,ldbne=neoth+free_el(x))
    else
       call te_terms(t,ng,nug,dnug,jg,capabs,capem,nel,xx,ne,gam_ext,terms,pa,pb,elc,beta,jl)
    endif
    tlast = terms
    fval = terms(1) - terms(2) + terms(3) + terms(4) + terms(5) - terms(6)
    if(lfirst) then
       lfirst = .false.
       scale = sum(elc) + abs(terms(1)) + abs(terms(5)) + abs(terms(6))
!-- (an element is held at its populations of the old temperature only if
!-- its terms, with the gross collisional exchange, are below 1 % of the
!-- terms the collisions have to balance: the LTE opacity, NLTE
!-- photoionization heating and recombination cooling, Compton and the
!-- external heating.  Compared with the cell's sum of the gross terms, a
!-- dense cell's large cancelling exchanges, 1e3 times its net, would
!-- again let an element that pins the root be held)
       lsol = lsol .and. elc >= 1d-2*(abs(terms(1)) + terms(2) + terms(3) + abs(terms(5)) + abs(terms(6)))
    endif
  end function fval
  subroutine solve(t,xx,ne,beta,ie,mit)
!-- statistical equilibrium at the trial temperature t from the guess xx
    real*8,intent(in) :: t
    real*8,intent(inout) :: xx(nxa_nst)
    real*8,intent(out) :: ne,beta(nxa_nlin)
    integer,intent(out) :: ie
    integer,intent(in) :: mit
    if(present(xprev) .and. present(dtinv)) then
       call nx_solve_cell(t,trad,nel,neoth,qb,qv,ng,nug,dnug,jg,jb,ljb,nti,ntx,xx,ne,beta,ie, &
            lsolve=lsol,tol=1d-3,maxit=mit,xprev=xprev,dtinv=dtinv)
    else
       call nx_solve_cell(t,trad,nel,neoth,qb,qv,ng,nug,dnug,jg,jb,ljb,nti,ntx,xx,ne,beta,ie, &
            lsolve=lsol,tol=1d-3,maxit=mit)
    endif
  end subroutine solve
  real*8 function free_el(xx)
    real*8,intent(in) :: xx(nxa_nst)
    integer :: je,jo
    free_el = 0d0
    do je=1,nxa_nel
       jo = nxa_el(je)%xoff
       free_el = free_el + nel(je)*sum(nxa_el(je)%chg*xx(jo+1:jo+nxa_el(je)%ns))
    enddo
  end function free_el
  subroutine lte_bands(lu)
!-- (diagnostics) the LTE-opacity net cooling 4 pi int (capem B - capabs J)
!-- dnu at the old temperature by wavelength band, and the absorption and
!-- emission parts of each
    integer,intent(in) :: lu
    real*8,parameter :: wb(6) = [0d0,10d0,100d0,912d0,3000d0,1d99]
    real*8 :: ab(5),em(5),wl,hk,bgg
    integer :: ig,ib
    ab = 0d0
    em = 0d0
    hk = hh/(kb*told)
    do ig=1,ng
       wl = cc/nug(ig)*1d8
       ib = 5
       do while(ib > 1 .and. wl < wb(ib))
          ib = ib - 1
       enddo
       bgg = 0d0
       if(hk*nug(ig) < 700d0) bgg = 2d0*hh*nug(ig)**3/cc**2/(exp(hk*nug(ig)) - 1d0)
       ab(ib) = ab(ib) + 4d0*pi*capabs(ig)*jg(ig)*dnug(ig)
       em(ib) = em(ib) + 4d0*pi*capem(ig)*bgg*dnug(ig)
    enddo
    write(lu,'(a)') '# LTE opacity at T_old by band [A]: <10, 10-100, 100-912, 912-3000, >3000: '// &
         'absorbed 4pi int capabs J, emitted 4pi int capem B [erg/s/cm^3]'
    write(lu,'(a,5es12.4)') '# absorbed',ab
    write(lu,'(a,5es12.4)') '# emitted ',em
  end subroutine lte_bands
end subroutine te_balance
!
!
pure subroutine te_damp_pop(nel,xo,xx,w)
!-- (te_damped) the populations xx solved at a trial temperature damped
!-- toward the stored ones xo as nxt_gas_solve damps them,
!-- xo^(1-w) xx^w per state, renormalized per element (w >= 1: unchanged)
  real*8,intent(in) :: nel(nxa_nel),xo(nxa_nst),w
  real*8,intent(inout) :: xx(nxa_nst)
  integer :: je,jo,ns
  if(w >= 1d0) return
  xx = max(xo,1d-300)**(1d0-w)*max(xx,1d-300)**w
  do je=1,nxa_nel
     if(nel(je) <= 0d0) cycle
     jo = nxa_el(je)%xoff
     ns = nxa_el(je)%ns
     xx(jo+1:jo+ns) = xx(jo+1:jo+ns)/sum(xx(jo+1:jo+ns))
  enddo
end subroutine te_damp_pop
!
!
pure subroutine te_step(told,tsol,dprev,dloc,tnew)
!-- adaptive damping of one cell: dprev, the previous proposed change of
!-- ln T, and dloc, the cell's weight (start: 0 and te_damp), are updated
  real*8,intent(in) :: told,tsol
  real*8,intent(inout) :: dprev,dloc
  real*8,intent(out) :: tnew
  real*8 :: dl
  dl = log(tsol/told)
  if(dl*dprev < 0d0) then
     dloc = max(0.5d0*dloc, 0.05d0)
  else
     dloc = min(1.25d0*dloc, te_damp)
  endif
  dprev = dl
  tnew = told*exp(dloc*dl)
  tnew = min(max(tnew, told/te_maxfac), told*te_maxfac)
  tnew = min(max(tnew, te_tmin), te_tmax)
end subroutine te_step
!
!
pure subroutine te_stepsec(told,tsol,lt0,lr0,w,tnew)
!-- secant step of one cell (te_secant): the root R of the thermal balance
!-- moves with the old temperature T (through the radiation field and the
!-- populations), so T = R(T) is a fixed point; with g = dlnR/dlnT, the
!-- secant of the last two iterations (lt0, lr0: their ln T and ln R; 0:
!-- none), the step w ln(R/T), w = 1/(1 - g), lands on it: w < 1 damps an
!-- oscillation (g < 0), w > 1 accelerates a slow approach (0 < g < 1;
!-- the outer layers of a supernova, whose lines heat by their own
!-- emission).  w in [0.1, 2], the geometric mean with the cell's last
!-- weight (Monte Carlo noise); with a step of ln T below 0.5 % or g >= 1
!-- the last weight (start te_damp).  The limiter te_maxfac as te_step.
  real*8,intent(in) :: told,tsol
  real*8,intent(inout) :: lt0,lr0,w
  real*8,intent(out) :: tnew
  real*8 :: lt,lr,g,wn
  lt = log(told)
  lr = log(tsol)
  if(lt0 /= 0d0 .and. abs(lt - lt0) > 5d-3) then
     g = (lr - lr0)/(lt - lt0)
     if(g < 1d0) then
        wn = min(max(1d0/(1d0 - g),0.1d0),2d0)
        w = min(max(sqrt(wn*w),0.1d0),2d0)
     endif
  endif
  lt0 = lt
  lr0 = lr
  tnew = told*exp(w*(lr - lt))
  tnew = min(max(tnew, told/te_maxfac), told*te_maxfac)
  tnew = min(max(tnew, te_tmin), te_tmax)
end subroutine te_stepsec
!
end module tebalmod
! vim: fdm=marker
