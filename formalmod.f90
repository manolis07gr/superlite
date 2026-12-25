!This file is part of SuperLite. SuperLite is released under the terms of the GNU GPLv3, see COPYING.
module formalmod
!-----------------------------------------------------------------------
! Formal integral of the emergent spectrum, as CMFGEN's cmf_flux, after
! the last iteration (in_fi).  The observer-frame intensity is integrated
! along rays of impact parameter p through the spherical grid, with the
! source functions of the last iteration:
!  - continuum (per group of the cell): absorption and thermal emission of
!    the LTE opacities (emission opacity times B(T_e)), the recombination
!    emissivity of the NLTE levels, electron scattering of the Monte Carlo
!    J redistributed by the thermal electron motions (the angle-averaged
!    kernel of thermal Thomson scattering, isotropic or dipole as in the
!    transport: esk), the scattering part of the expansion opacity of the
!    LTE lines (J);
!  - NLTE lines with the source function of the level populations
!    (complete redistribution) and Doppler profiles, the thermal width of
!    the ion and the microturbulence (in_nltex_vturb, linear in v up to
!    in_nltex_vturbmax): K/(sqrt(pi) v_D) exp(-x^2) per unit length, which
!    is the Sobolev depth K/|Q(mu)| where the flow crosses the profile
!    quickly, and in a slow flow (a coasting wind: the narrow P-Cygni
!    absorption) the depth of the profile over the path (as CMFGEN's
!    cmf_flux); or (dop absent/false) Sobolev resonances where the comoving
!    frequency crosses the line (several in a non-monotonic flow);
!  - with nxt_estrap, the line photons scattered by electrons while trapped
!    in their resonance zones (nx_bes), n_u A bes h nu/(4 pi) per line
!    with the populations of the iterations (as CMFGEN's cmf_flux adds the
!    incoherent scattering to the populations of iterations with coherent
!    scattering), redistributed by the thermal electrons as the electron
!    scattering of J, on a grid of the comoving frequency (30 km/s or the
!    spacing of the spectrum).  These photons are not in the Monte Carlo J
!    (but with nxt_esrates, which emits them in the iterations), so their
!    next scattering is added to first order: the mean intensity
!    of the optically thin shells of their emission, J(r) = L/(32 pi^2 r r')
!    ln|(r+r')/(r-r')| (no Doppler shifts between the shells), scattered
!    with the same kernel (rescat).
! The invariant I/nu^3 is integrated with the comoving source functions
! (first order in v/c).  Rays through the inner boundary start with the
! Monte Carlo J of the innermost cell.  L_nu = 8 pi^2 int I p dp on a
! grid uniform in ln(wavelength); the frequencies are shared out among
! the MPI ranks.
!-----------------------------------------------------------------------
  implicit none
  private
  public :: fi_spectrum
  real*8,parameter :: pi = 3.141592653589793d0, cc = 2.99792458d10, hh = 6.6260693d-27
  real*8,parameter :: kb = 1.3806505d-16, me = 9.1093826d-28, sb = 5.670400d-5
!-- thermal electron scattering of a monochromatic beam, averaged over the
!-- scattering angle, against u = |dnu|/(nu sqrt(2kT/m_e c^2)) on [0, ukmax]
  integer,parameter :: nkt = 350
  real*8,parameter :: ukmax = 7d0
  real*8 :: ktab(0:nkt)
!-- (the extent of a Doppler profile in units of the Doppler width)
  real*8,parameter :: xpmaxg = 4.5d0
!-- (in_fi_lgrid: the optical depth up to which consecutive pieces of a
!-- substep are one step of the integration)
  real*8,parameter :: dtmerge = 1d-3
!-- (the emissivity of the grid in single precision: S/nu^3 ~ 1e-47 in cgs,
!-- stored times egs)
  real*8,parameter :: egs = 1d45
!
contains
!
!
subroutine fi_spectrum(ncell,xarr,vxarr,tempinv,wl1,wl2,dvkms,npc,impi,nmpi,lmpi0,jgavg,dop,nes,nesdv,jgout,jbout,nestol,rpc)
  use gridmod, only:grd_cap,grd_sig,grd_capemit
  use bbsobmod, only:grd_capsc
  use groupmod, only:grp_ng,grp_wl
  use nltextrmod, only:nxt_jg,nxt_nug,nxt_dnug,grd_emnbf,nxt_estrap,nxt_vturbv,nxt_esrates,nxt_fhot
  use inputparmod, only:in_fi_hotscale,in_fi_escale,in_fi_lcut,in_fi_lgrid,in_fi_ldv,in_fi_mask,in_fi_cellem
  use nlteatommod, only:nxa_nel,nxa_nlin,nxa_lnu,nxa_lel
  use nltexmod, only:nx_vdop
  use mpimod, only:allreduce_sum
  use transportmod, only:trn_thm_aniso
  use fluxmod, only:flx_cellem
  integer,intent(in) :: ncell,npc,impi,nmpi
  real*8,intent(in) :: xarr(ncell+1),vxarr(ncell+1),tempinv(ncell),wl1,wl2,dvkms
  logical,intent(in) :: lmpi0
  real*8,intent(in),optional :: jgavg(:,:) !(ng,ncell) J of several iterations (else nxt_jg)
  logical,intent(in),optional :: dop       !Doppler line profiles (else Sobolev resonances)
  integer,intent(in),optional :: nes       !passes of the electron-scattering J (else the Monte Carlo J)
  real*8,intent(in),optional :: nesdv      !spacing [km/s] of the J of the passes but the last two (else dvkms)
  real*8,intent(in),optional :: nestol     !stop the passes on the coarse grid once L and every cell's J change by less (then the two fine passes; else all nes)
!-- (J mode, with nes > 0: the J of the last pass averaged over each group
!-- that the comoving grid covers, -1 for the others; no output files)
  real*8,intent(out),optional :: jgout(:,:) !(ng,ncell)
!-- (and the intensity incident on each NLTE line: the J of the last pass
!-- five Doppler widths blueward of the line in the comoving frame, the
!-- continuum and the other lines that its resonance zone receives; -1
!-- outside the grid)
  real*8,intent(out),optional :: jbout(:,:) !(nlin,ncell)
  integer,intent(in),optional :: rpc       !rays per cell outside the core: 2 (default) or 1 (at the cell centre)
  integer :: nnu,i,j,ic,ig,ng,np,k,jg,nt,nesp,nj,mx,ipass,jj,k1,k2,nend
  real*8 :: dln,t,x,bnu,se,sig2,wsum,lnu0,dl,lt0,dlt,lext,lj0,wdep,dmax,lprev,nga,dlj,estol
  real*8,allocatable :: wl(:),lnu(:),chi(:,:),eta(:,:),p(:),wp(:),lng(:),etes(:,:),jgx(:,:)
  real*8,allocatable :: vdc(:,:),vdmax(:),jfi(:,:),jnw(:,:),etj(:,:),vol(:),jold(:,:),jmc0(:,:),lnj(:)
  real*4,allocatable :: etr(:,:)
  logical :: ldop,lj,ldep,lfine,lswitch
!-- (speed: the geometry of every ray, which does not depend on the
!-- frequency, once: per substep its cell, ends, the factors nu_cmf/nu at
!-- its ends and dv/dr; rg_off(j)+1..rg_off(j+1) the substeps of ray j, of
!-- which the first rg_nbk(j) (core rays) are behind the inner boundary)
  integer,allocatable :: rg_off(:),rg_nbk(:),rg_c(:)
  real*8,allocatable :: rg_za(:),rg_zb(:),rg_fa(:),rg_fb(:),rg_dvdr(:),rg_mu(:)
!-- (and the active lines lt_j1..lt_j2 per cell in the order of
!-- wavelength: K, the source function over nu^3, the element; contiguous
!-- in the line index where the original lookups jumped through the atoms)
  integer :: lt_j1,lt_j2
  real*8,allocatable :: lt_kq(:,:),lt_sl(:,:)
  integer,allocatable :: lt_el(:)
!-- (in_fi_lgrid: the line opacity [1/cm] and
!-- emissivity (opacity times S/nu^3) per cell at the comoving ln(nu) =
!-- lg_l0 + k lg_h, k = 0..lg_n)
  logical :: lg_on
  integer :: lg_n
  real*8 :: lg_l0,lg_h
  real*4,allocatable :: lg_chi(:,:),lg_eta(:,:)
!-- (a lookup table of the first active line at or above a wavelength,
!-- uniform in ln(wavelength), for lineidx)
  integer,parameter :: nlk = 2**18
  integer :: lk_idx(0:nlk+1)
  real*8 :: lk_l0,lk_dl
  logical :: lk_on
!-- (and of the group of a wavelength, for groupof: gk_idx(b) the group of
!-- exp(gk_l0 + b gk_dl))
  integer,parameter :: ngk = 2**16
  integer :: gk_idx(0:ngk+1)
  real*8 :: gk_l0,gk_dl
  logical :: gk_on
!-- (wall-clock time per stage, written by rank 0)
  real*8 :: tm0,tm1,tmst(6)
  integer*8 :: icnt,irate
!
  ng = grp_ng
  lk_on = .false.
  lg_on = .false.
  gk_on = .false.
  tmst = 0d0
  call grouptable
  tm0 = wtime()
!-- Doppler widths of the lines per element and cell: thermal and the
!-- microturbulence
  ldop = .false.
  if(present(dop)) ldop = dop
  nesp = 0
  if(present(nes)) nesp = max(nes,0)
  lj = nesp > 0
  ldep = .false.
  wdep = 0d0
  allocate(vdc(nxa_nel,ncell),vdmax(ncell))
  do ic=1,ncell
     x = nxt_vturbv(0.5d0*(vxarr(ic)+vxarr(ic+1)))
     do k=1,nxa_nel
        vdc(k,ic) = nx_vdop(k,1d0/tempinv(ic),x)
     enddo
     vdmax(ic) = maxval(vdc(:,ic))
  enddo
!-- observer wavelengths
  dln = dvkms*1d5/cc
  nnu = int(log(wl2/wl1)/dln) + 1
  allocate(wl(nnu),lnu(nnu))
  do i=1,nnu
     wl(i) = wl1*exp((i-1)*dln)
  enddo
  call es_kernel(trn_thm_aniso)
  allocate(jgx(ng,ncell))
  if(present(jgavg)) then
     jgx = jgavg
  else
     jgx = nxt_jg
  endif
!-- continuum opacity and emissivity per group and cell (comoving frame);
!-- the electron scattering of J (etes) is smooth in frequency and is
!-- interpolated between the group centres (etesi), the rest is constant
!-- within a group (edges at group boundaries stay sharp)
  allocate(chi(ng,ncell),eta(ng,ncell),lng(ng),etes(ng,ncell))
  lng = log(nxt_nug)
  do ic=1,ncell
     t = 1d0/tempinv(ic)
!-- electron scattering of J redistributed in frequency (thermal electrons)
     se = sqrt(2d0*kb*t/me)/cc
     do ig=1,ng
        x = hh*nxt_nug(ig)/(kb*t)
        bnu = 0d0
        if(x < 700d0) bnu = 2d0*hh*nxt_nug(ig)**3/cc**2/em1(x)
        chi(ig,ic) = grd_cap(ig,ic) + grd_sig(ic)
        eta(ig,ic) = (grd_capemit(ig,ic)*bnu + grd_emnbf(ig,ic)*sb*t**4/pi/nxt_dnug(ig))*fhot(ic)
        if(allocated(grd_capsc)) then
           chi(ig,ic) = chi(ig,ic) + grd_capsc(ig,ic)
           eta(ig,ic) = eta(ig,ic) + grd_capsc(ig,ic)*jgx(ig,ic)
        endif
!-- J averaged over the redistribution kernel
        sig2 = 0d0
        wsum = 0d0
        do jg=ig,1,-1
           dl = (lng(jg) - lng(ig))/se
           if(dl > ukmax) exit
           x = esk(dl)*nxt_dnug(jg)/nxt_nug(jg)
           sig2 = sig2 + x*jgx(jg,ic)
           wsum = wsum + x
        enddo
        do jg=ig+1,ng
           dl = (lng(ig) - lng(jg))/se
           if(dl > ukmax) exit
           x = esk(dl)*nxt_dnug(jg)/nxt_nug(jg)
           sig2 = sig2 + x*jgx(jg,ic)
           wsum = wsum + x
        enddo
        etes(ig,ic) = 0d0
        if(wsum > 0d0) etes(ig,ic) = grd_sig(ic)*sig2/wsum
     enddo
  enddo
!-- electron scattering of the trapped line photons [erg/s/cm^3/Hz/sr] at
!-- comoving ln(nu) = lt0 + (j-1) dlt
  nt = 0
  dlt = max(dln,1d-4)
  lext = 0.02d0 + ukmax*maxval(sqrt(2d0*kb/(me*tempinv)))/cc + maxval(abs(vxarr))/cc
  lt0 = log(cc/wl2) - lext
!-- (not with the passes: their rays resolve the line profiles, J inside a
!-- line approaches its source function, and the passes scatter that J, so
!-- the trapped photons' scattering is already in the emissivity; adding
!-- n_u A bes again counted it twice, 25 L_bol of gross emission in the
!-- dense shell of the IIn model A)
  tm1 = wtime()
  tmst(1) = tmst(1) + tm1 - tm0
  tm0 = tm1
  if(nxt_estrap .and. .not.lj) then
     nt = int((log(cc/wl1) + lext - lt0)/dlt) + 2
     allocate(etr(nt,ncell))
     call trapped_es(etr)
!-- (with nxt_esrates the iterations emit these photons, and their further
!-- scattering is in the electron scattering of the Monte Carlo J)
     if(.not.nxt_esrates) call rescat(etr)
     tm1 = wtime()
     tmst(2) = tmst(2) + tm1 - tm0
     tm0 = tm1
!-- (its luminosity in the table: 4 pi Int eta dnu dV)
     if(lmpi0) then
        x = 0d0
        do ic=1,ncell
           x = x + 4d0*pi*4d0*pi/3d0*(xarr(ic+1)**3-xarr(ic)**3)* &
                sum(dble(etr(:,ic))*exp(lt0 + (/(j-1,j=1,nt)/)*dlt))*dlt
        enddo
        write(6,'(1x,a,es11.4,a)') 'formal integral: electron scattering of trapped line photons',x,' erg/s'
     endif
  endif
!-- impact parameters: core rays uniform in p^2, then two per cell (rpc =
!-- 1: one, at the cell centre)
  k = 2
  if(present(rpc)) k = rpc
  np = npc + k*ncell
  allocate(p(np),wp(np))
  do j=1,npc
     p(j) = xarr(1)*sqrt((j-0.5d0)/npc)
  enddo
  do ic=1,ncell
     if(k == 1) then
        p(npc+ic) = xarr(ic) + 0.5d0*(xarr(ic+1)-xarr(ic))
     else
        p(npc+2*ic-1) = xarr(ic) + 0.25d0*(xarr(ic+1)-xarr(ic))
        p(npc+2*ic) = xarr(ic) + 0.75d0*(xarr(ic+1)-xarr(ic))
     endif
  enddo
!-- trapezoid weights of int I p dp (I -> 0 at the outer edge)
  wp = 0d0
  do j=1,np
     if(j>1) wp(j) = wp(j) + 0.5d0*(p(j)-p(j-1))*p(j)
     if(j<np) then
        wp(j) = wp(j) + 0.5d0*(p(j+1)-p(j))*p(j)
     else
        wp(j) = wp(j) + 0.5d0*(xarr(ncell+1)-p(j))*p(j)
     endif
  enddo
  wp(1) = wp(1) + 0.5d0*p(1)*p(1)
!-- (speed: the ray geometry and the line tables, once)
  call raygeom
  x = 2d0*lext + 2d0*max(dln,1d-4)
  if(present(nesdv)) x = x + 2d0*nesdv*1d5/cc
  x = x + 10d0*maxval(vdmax)/cc + 1d-2
  call linetables(wl1*exp(-x),wl2*exp(x))
  if(in_fi_cellem .and. lmpi0 .and. .not.present(jgout)) call cellem
  tm1 = wtime()
  tmst(3) = tmst(3) + tm1 - tm0
  tm0 = tm1
!-- the frequencies of this rank
  lnu = 0d0
  if(.not.lj) then
     do i=impi+1,nnu,nmpi
        lnu0 = 0d0
        do j=1,np
           lnu0 = lnu0 + wp(j)*ray(j,cc/wl(i))
        enddo
        lnu(i) = 8d0*pi*pi*lnu0
     enddo
     tm1 = wtime()
     tmst(4) = tmst(4) + tm1 - tm0
     tm0 = tm1
  else
!-- electron scattering with the J of the formal solution (as CMFGEN's
!-- cmf_flux): comoving J per cell on the grid of the spectrum, extended by
!-- the kernel and the flow, from the Monte Carlo J; each pass integrates
!-- the rays of all its frequencies with the emissivity of the previous J
!-- and tallies the new J along them (parallel rays sample every direction
!-- of a spherical shell: J = 1/V sum_p 2 pi p dp Int I dz).  With nesdv
!-- the J and the rays of all passes but the last two are on a coarser
!-- grid (the scattering emissivity is smooth over the electron kernel,
!-- several hundred km/s); then its J goes onto the grid of the spectrum,
!-- whose rays resolve the line cores also where the flow is slow (a ray
!-- samples one comoving frequency there), for the last two passes
     dlj = dln
     if(present(nesdv) .and. nesp > 2) dlj = max(dln,nesdv*1d5/cc)
     lfine = dlj <= dln*(1d0 + 1d-9)
     if(lfine) dlj = dln
     mx = int(lext/dlj) + 1
     nj = int(log(wl(nnu)/wl(1))/dlj + 1d-6) + 1 + 2*mx
     if(.not.lfine) nj = nj + 1
!-- (on the grid of the spectrum: nj = nnu + 2 mx)
     lj0 = log(cc/wl(nnu)) - mx*dlj
     allocate(jfi(nj,ncell),jnw(nj,ncell),etj(nj,ncell),vol(ncell),jold(nj,ncell),lnj(nj))
!-- the volume of a cell as the rays sample it (sum_p 2 pi p dp of their
!-- chords on both sides), so that a uniform I gives J = I: the shell volume
!-- differs by 0.2-7 % (70 % in a thin innermost cell), an excess that a
!-- scattering wind amplifies pass by pass
     do ic=1,ncell
        vol(ic) = 0d0
        do j=1,np
           vol(ic) = vol(ic) + 4d0*pi*wp(j)*(sqrt(max(xarr(ic+1)**2-p(j)**2,0d0)) - &
                sqrt(max(xarr(ic)**2-p(j)**2,0d0)))
        enddo
     enddo
     call jinit
     allocate(jmc0(nj,ncell))
     jmc0 = jfi
     lprev = 0d0
     lswitch = .false.
     estol = 0d0
     if(present(nestol)) estol = nestol
     nend = nesp
     ipass = 0
!-- (spectrum mode: continue from the J of the passes saved in
!-- output.fi_jcheck by an interrupted run of the same grid; not those on
!-- the grid of the spectrum after the coarse passes)
     if(.not.present(jgout)) call jcheck(.false.)
     do
        ipass = ipass + 1
        if(ipass > nend) exit
        if(.not.lfine .and. ipass == nend-1) then
           call jfine
           lswitch = .true.
        endif
        call jemis
        lnu = 0d0
        jnw = 0d0
        lnj = 0d0
        ldep = .true.
        do jj=impi+1,nj,nmpi
           lnu0 = 0d0
           do j=1,np
              wdep = 2d0*pi*wp(j)
              lnu0 = lnu0 + wp(j)*ray(j,exp(lj0 + (jj-1)*dlj))
           enddo
           lnj(jj) = 8d0*pi*pi*lnu0
        enddo
        ldep = .false.
        tm1 = wtime()
        tmst(5) = tmst(5) + tm1 - tm0
        tm0 = tm1
        call allreduce_sum(nj*ncell,jnw)
        call allreduce_sum(nj,lnj)
        dmax = 0d0
        do ic=1,ncell
           jnw(:,ic) = jnw(:,ic)/vol(ic)
           x = sum(jfi(mx+1:nj-mx,ic))
           if(x > 0d0) dmax = max(dmax,abs(sum(jnw(mx+1:nj-mx,ic))/x - 1d0))
        enddo
!-- every third pass Ng's acceleration from the last three J (the passes
!-- are a linear iteration; in a thick scattering wind it converges slowly)
        nga = 0d0
        if(mod(ipass,3) == 0 .and. ipass < nend .and. .not.lswitch) call ngacc(nga)
        jold = jfi
        jfi = jnw
        if(lfine) then
           do i=1,nnu
              lnu(i) = lnj(nnu+mx+1-i)
           enddo
           x = sum(lnu(2:)*(cc/wl(1:nnu-1)-cc/wl(2:nnu)))
        else
!-- (L of the coarse grid within the range of the spectrum)
           x = 0d0
           do jj=mx+1,nj-mx-1
              x = x + 0.5d0*(lnj(jj)+lnj(jj+1))*(exp(lj0 + jj*dlj) - exp(lj0 + (jj-1)*dlj))
           enddo
        endif
        if(lmpi0) write(6,'(1x,a,i3,a,es11.4,a,f8.4,a,es9.2,a,f8.3)') 'formal integral: e.s. pass',ipass, &
             ', L =',x,' erg/s, change',x/max(lprev,1d-300)-1d0,', largest change of a cell J',dmax, &
             ', Ng',nga
!-- (converged on the coarse grid: the two passes on the grid of the
!-- spectrum next, or the end; not right after Ng's step)
        if(estol > 0d0 .and. .not.lswitch .and. nga == 0d0 .and. ipass >= 3 .and. ipass < nend-2 .and. &
             dmax < estol .and. abs(x/max(lprev,1d-300)-1d0) < estol) then
           if(lfine) then
              nend = ipass
           else
              nend = ipass + 2
           endif
           if(lmpi0) write(6,'(1x,a,es9.2,a,i3)') 'formal integral: passes converged to',estol,', last pass',nend
        endif
        lprev = x
        if(.not.present(jgout) .and. .not.lswitch .and. lmpi0) call jcheck(.true.)
     enddo
!-- (J mode: the group means of the J of the last pass)
     if(present(jgout)) then
        jgout = -1d0
        do ig=1,ng
           k1 = ceiling((log(cc/grp_wl(ig+1)) - lj0)/dlj - 1d-9) + 1
           k2 = floor((log(cc/grp_wl(ig)) - lj0)/dlj + 1d-9) + 1
           if(k1 < mx+1 .or. k2 > nj-mx .or. k2 < k1) cycle
           do ic=1,ncell
              jgout(ig,ic) = sum(jfi(k1:k2,ic))/dble(k2-k1+1)
           enddo
        enddo
     endif
     if(present(jbout)) then
        jbout = -1d0
        do k=1,nxa_nlin
           do ic=1,ncell
              x = (log(nxa_lnu(k)) + 5d0*vdc(nxa_lel(k),ic)/cc - lj0)/dlj + 1d0
              k1 = floor(x)
              if(k1 < mx+1 .or. k1+1 > nj-mx) exit
              x = x - k1
              jbout(k,ic) = (1d0-x)*jfi(k1,ic) + x*jfi(k1+1,ic)
           enddo
        enddo
     endif
!-- J of the last pass against the Monte Carlo J per cell, Int J dnu over
!-- the comoving frequencies of the spectrum and its thirds
     if(lmpi0 .and. .not.present(jgout)) then
        open(4,file='output.fi_jes',status='replace')
        write(4,'(a)') '# formal integral (in_fi_nes): Int J dnu of the last pass / Monte Carlo, per cell'
        write(4,'(a)') '# cell  r_centre[cm]  all  blue third  middle third  red third'
        do ic=1,ncell
           k = nj - 2*mx
           write(4,'(i5,es13.5,4f9.4)') ic,0.5d0*(xarr(ic)+xarr(ic+1)),jratio(ic,mx+1,mx+k), &
                jratio(ic,mx+2*k/3+1,mx+k),jratio(ic,mx+k/3+1,mx+2*k/3),jratio(ic,mx+1,mx+k/3)
        enddo
        close(4)
!-- (diagnostics, with the environment variable SL_FIJCELL set: the
!-- comoving J of the last pass per cell, output.fi_jcell)
        call get_environment_variable('SL_FIJCELL',length=k)
        if(k > 0) then
           open(4,file='output.fi_jcell',status='replace')
           write(4,'(a)') '# formal integral (in_fi_nes): comoving J of the last pass '// &
                '[erg/s/cm^2/Hz/sr] per cell'
           write(4,'(a,2i8)') 'nj ncell',nj,ncell
           write(4,'(a)') '# comoving wavelengths [A] (decreasing); per cell: r_centre [cm], J'
           write(4,'(1p,8es15.7)') (cc/exp(lj0 + (jj-1)*dlj)*1d8,jj=1,nj)
           do ic=1,ncell
              write(4,'(1p,es13.5)') 0.5d0*(xarr(ic)+xarr(ic+1))
              write(4,'(1p,8es12.4)') jfi(:,ic)
           enddo
           close(4)
        endif
!-- (SL_CELLEM) the emission and absorption per cell, output.cellem_fi
        if(flx_cellem) call cellem_fi
     endif
     deallocate(jfi,jnw,etj,vol,jold,jmc0,lnj)
  endif
  if(.not.lj) call allreduce_sum(nnu,lnu)
  tm1 = wtime()
  tmst(6) = tmst(6) + tm1 - tm0
  if(lmpi0) write(6,'(1x,a,6f10.1)') 'formal integral: time [s] setup, trapped e.s., tables, rays, passes, rest', &
       tmst
!-- L_lambda [erg/s/A]
  if(lmpi0 .and. .not.present(jgout)) then
     open(4,file='output.fi_spectrum',status='replace')
     write(4,'(a)') '# formal integral (in_fi): wavelength [A], L_lambda [erg/s/A], L_nu [erg/s/Hz]'
     write(4,'(a,i8,a,f8.2,a,i5,a)') '#',nnu,' points,',dvkms,' km/s spacing,',np,' rays'
     do i=1,nnu
        write(4,'(f14.4,2es14.6)') wl(i)*1d8,lnu(i)*cc/wl(i)**2*1d-8,lnu(i)
     enddo
     close(4)
     write(6,'(1x,a,es12.4,a)') 'formal integral: L =',sum(lnu(2:)*(cc/wl(1:nnu-1)-cc/wl(2:nnu))), &
          ' erg/s in the range (output.fi_spectrum)'
  endif
  deallocate(wl,lnu,chi,eta,lng,p,wp,etes,jgx,vdc,vdmax)
  if(allocated(etr)) deallocate(etr)
  deallocate(rg_off,rg_nbk,rg_c,rg_za,rg_zb,rg_fa,rg_fb,rg_dvdr,rg_mu)
  if(allocated(lt_kq)) deallocate(lt_kq,lt_sl,lt_el)
  if(allocated(lg_chi)) deallocate(lg_chi,lg_eta)
!
contains
!
  subroutine cellem_fi
!-- (SL_CELLEM) output.cellem_fi: per cell the volume emission 4 pi V Int eta
!-- dnu and absorption 4 pi V Int chi J dnu [erg/s] of the formal integral
!-- over the comoving frequencies of its J (the range of the spectrum),
!-- with the J of the last pass: continuum emission of the LTE opacities
!-- (free-free and LTE bound-free, kappa_emit B(T_e)), NLTE bound-free
!-- recombination (grd_emnbf), lines (K nu/c beta S of the level populations, the
!-- lines kept after in_fi_lcut), Sobolev-continuum scattering (bbsob,
!-- kappa_sc J_MC) and electron scattering (sigma J of the passes);
!-- absorbed by the continuum (grd_cap), the lines (K nu/c beta J at the line
!-- centre; beta the mu-averaged Sobolev escape probability), bbsob and
!-- electrons.  "true" leaves out the two scatterings.
    use nltextrmod, only:nxt_wlact
    integer :: c,jl,g,j
    real*8 :: v,nu,dnu,tc,bn,y,w,jl1,el(5),ab(4)
    integer :: iq
    real*8 :: be,q,tq,dvc,vrc,rcc
    real*8,parameter :: gmu(8) = [0.019855071751231856d0,0.10166676129318664d0, &
         0.23723379504183550d0,0.40828267875217510d0,0.59171732124782490d0, &
         0.76276620495816450d0,0.89833323870681336d0,0.98014492824876814d0]
    real*8,parameter :: gw(8) = [0.050614268145188130d0,0.11119051722668724d0, &
         0.15685332293894364d0,0.18134189168918100d0,0.18134189168918100d0, &
         0.15685332293894364d0,0.11119051722668724d0,0.050614268145188130d0]
    open(4,file='output.cellem_fi',status='replace')
    write(4,'(a,f9.1,a,f9.1,a)') '# (SL_CELLEM) formal integral per cell [erg/s], comoving, last pass, over',&
         cc/exp(lj0 + (nj-mx-1)*dlj)*1d8,' -',cc/exp(lj0 + mx*dlj)*1d8,' A (comoving)'
    write(4,'(a)') '# emitted: e_lte = kappa_emit B(T_e) (free-free + LTE opacities), e_nbf NLTE bound-free,'// &
         ' e_line lines (K nu/c beta S, beta = mu-averaged Sobolev'// &
         ' escape probability), e_sob Sobolev-continuum scattering of J_MC, e_es electron scattering;'// &
         ' absorbed: a_cont grd_cap J, a_line K nu/c beta J(line centre), a_sob, a_es; e_true = e_lte + e_nbf +'// &
         ' e_line, a_true = a_cont + a_line (the Monte Carlo counterparts of e_tot and a_tot in output.cellem_mc)'
    write(4,'(a6,a13,a9,13a12)') '# cell','r_centre','T_e','e_lte','e_nbf','e_line','e_sob','e_es','e_true', &
         'a_cont','a_line','a_sob','a_es','a_true','et-at'
    do c=1,ncell
       v = 4d0*pi*4d0*pi/3d0*(xarr(c+1)**3 - xarr(c)**3)
       tc = 1d0/tempinv(c)
       el = 0d0
       ab = 0d0
       rcc = 0.5d0*(xarr(c) + xarr(c+1))
       dvc = (vxarr(c+1) - vxarr(c))/(xarr(c+1) - xarr(c))
       vrc = vel(c,rcc)/rcc
       do jl=mx+1,nj-mx
          nu = exp(lj0 + (jl-1)*dlj)
          dnu = nu*dlj
          g = groupof(nu)
          if(g <= 0) cycle
          y = hh*nu/(kb*tc)
          bn = 0d0
          if(y < 700d0) bn = 2d0*hh*nu**3/cc**2/em1(y)
          el(1) = el(1) + grd_capemit(g,c)*bn*fhot(c)*dnu
          el(2) = el(2) + grd_emnbf(g,c)*sb*tc**4/pi/nxt_dnug(g)*fhot(c)*dnu
          ab(1) = ab(1) + grd_cap(g,c)*jfi(jl,c)*dnu
          if(allocated(grd_capsc)) then
             el(4) = el(4) + grd_capsc(g,c)*jgx(g,c)*dnu
             ab(3) = ab(3) + grd_capsc(g,c)*jfi(jl,c)*dnu
          endif
          el(5) = el(5) + etj(jl,c)*dnu
          ab(4) = ab(4) + grd_sig(c)*jfi(jl,c)*dnu
       enddo
       do j=lt_j1,lt_j2
          if(lt_kq(j,c) <= 0d0) cycle
          nu = cc/nxt_wlact(j)
          w = (log(nu) - lj0)/dlj + 1d0
          if(w < mx+1 .or. w >= nj-mx) cycle
          jl = int(w)
          w = w - jl
          jl1 = (1d0-w)*jfi(jl,c) + w*jfi(jl+1,c)
!-- Sobolev escape probability, averaged over mu (8-point Gauss on [0,1]):
!-- the net of a line is K nu/c beta (S - J_c); the gross K nu/c S of a thick
!-- line is reabsorbed in place and would swamp the cell totals
          be = 0d0
          do iq=1,8
             q = abs(gmu(iq)**2*dvc + (1d0-gmu(iq)**2)*vrc)
             tq = lt_kq(j,c)/max(q,1d-30)
             if(tq < 1d-6) then
                be = be + gw(iq)*(1d0 - 0.5d0*tq)
             else
                be = be + gw(iq)*(-em1(-tq))/tq
             endif
          enddo
          el(3) = el(3) + lt_kq(j,c)*nu/cc*be*lt_sl(j,c)*nu**3
          ab(2) = ab(2) + lt_kq(j,c)*nu/cc*be*jl1
       enddo
       el = v*el
       ab = v*ab
       write(4,'(i6,es13.5,f9.1,1p,13e12.4)') c,0.5d0*(xarr(c)+xarr(c+1)),tc,el,el(1)+el(2)+el(3), &
            ab,ab(1)+ab(2),el(1)+el(2)+el(3)-ab(1)-ab(2)
    enddo
    close(4)
  end subroutine cellem_fi
!
  subroutine jfine
!-- the J of the coarse passes onto the grid of the spectrum (linear in
!-- ln nu; the Monte Carlo J beyond the coarse grid)
    real*8,allocatable :: jc(:,:)
    real*8 :: w,lj0c,dljc
    integer :: jl,njc,kc
    allocate(jc(nj,ncell))
    jc = jfi
    njc = nj
    lj0c = lj0
    dljc = dlj
    dlj = dln
    mx = int(lext/dlj) + 1
    nj = nnu + 2*mx
    lj0 = log(cc/wl(nnu)) - mx*dlj
    deallocate(jfi,jnw,etj,jold,lnj,jmc0)
    allocate(jfi(nj,ncell),jnw(nj,ncell),etj(nj,ncell),jold(nj,ncell),lnj(nj),jmc0(nj,ncell))
    call jinit
    jmc0 = jfi
    do jl=1,nj
       w = (lj0 + (jl-1)*dlj - lj0c)/dljc + 1d0
       kc = int(w)
       if(kc < 1 .or. kc >= njc) cycle
       w = w - kc
       jfi(jl,:) = (1d0-w)*jc(kc,:) + w*jc(kc+1,:)
    enddo
    jold = jfi
    lfine = .true.
    deallocate(jc)
  end subroutine jfine
!
  real*8 function jratio(c,ja,jb)
!-- Int J dnu of the passes over Int of the Monte Carlo J, J grid points ja..jb
    integer,intent(in) :: c,ja,jb
    real*8 :: s1,s2,w
    integer :: jl
    s1 = 0d0
    s2 = 0d0
    do jl=ja,jb
       w = exp(lj0 + (jl-1)*dlj)
       s1 = s1 + w*jfi(jl,c)
       s2 = s2 + w*jmc0(jl,c)
    enddo
    jratio = 0d0
    if(s2 > 0d0) jratio = s1/s2
  end function jratio
!
  subroutine trapped_es(et)
!-- emissivity of the line photons scattered by electrons in the resonance
!-- zones: the thermal-electron kernel (as the e.s. of J above) about the
!-- line, per cell (volume mean: microclumping)
    use nltextrmod, only:nxt_bes,nxt_x,nxt_nel,nxt_w,nxt_fcl
    use nlteatommod
    real*4,intent(out) :: et(nt,ncell)
    integer :: c,kl,iel,o,j0,j1,jj
    integer :: mc1,mc2,mmode,miz,ios
    logical :: lmask
    real*8 :: em,emax,sel,lk,ww,dk
    real*8 :: mw1,mw2
    real*8,allocatable :: ex(:),et8(:,:)
!-- (in_fi_mask: the masked lines, as fimask, emit no trapped photons
!-- either, in both modes)
    lmask = len_trim(in_fi_mask) > 0
    if(lmask) then
       miz = 0
       read(in_fi_mask,*,iostat=ios) mw1,mw2,mc1,mc2,mmode,miz
       if(ios /= 0) then
          miz = 0
          read(in_fi_mask,*) mw1,mw2,mc1,mc2,mmode
       endif
    endif
!-- (speed: the frequencies of the bins once; the cells shared out among
!-- the ranks, each cell's sum in the same order as before)
    allocate(ex(nt))
    do jj=1,nt
       ex(jj) = exp(lt0 + (jj-1)*dlt)
    enddo
    et = 0d0
    do c=1,ncell
       if(mod(c-1,nmpi) /= impi) cycle
       sel = sqrt(2d0*kb/(me*tempinv(c)))/cc
       emax = 0d0
       do kl=1,nxa_nlin
          if(nxt_bes(kl,c) <= 0d0) cycle
          iel = nxa_lel(kl)
          if(lmask) then
             if(c >= mc1 .and. c <= mc2 .and. nxa_lwl(kl)*1d8 >= mw1 .and. &
                  nxa_lwl(kl)*1d8 <= mw2 .and. (miz <= 0 .or. nxa_el(iel)%z == miz)) cycle
          endif
          o = nxa_el(iel)%xoff
!-- n_u A bes h nu / (4 pi)
          em = nxt_nel(iel,c)*nxt_x(o+nxa_lsu(kl),c)*nxt_w(nxa_luv(kl),c)* &
               nxa_la(kl)*nxt_bes(kl,c)*hh*nxa_lnu(kl)/(4d0*pi)
          if(allocated(nxt_fcl)) em = em*nxt_fcl(c)
          if(em <= 1d-8*emax) cycle
          emax = max(emax,em)
          lk = log(nxa_lnu(kl))
          j0 = max(1,int((lk - ukmax*sel - lt0)/dlt) + 1)
          j1 = min(nt,int((lk + ukmax*sel - lt0)/dlt) + 2)
          do jj=j0,j1
             dk = abs(lt0 + (jj-1)*dlt - lk)/sel
             ww = esk(dk)/(sel*ex(jj))
             et(jj,c) = et(jj,c) + real(em*ww)
          enddo
       enddo
    enddo
    allocate(et8(nt,ncell))
    et8 = dble(et)
    call allreduce_sum(nt*ncell,et8)
    et = real(et8)
    deallocate(ex,et8)
  end subroutine trapped_es
!
  real*8 function ray(jr,nu)
!-- observer-frame intensity I_nu of ray jr (impact parameter p(jr)), along
!-- the substeps of raygeom
    integer,intent(in) :: jr
    real*8,intent(in) :: nu
    integer :: is,i0
    real*8 :: ui
    ui = 0d0
    i0 = rg_off(jr)
!-- core ray: in a pass of the electron-scattering J also its part behind
!-- the inner boundary, toward it (only tallied: those directions of J)
    if(rg_mu(jr) > 0d0) then
       if(ldep) then
          do is=i0+1,i0+rg_nbk(jr)
             call substep(ui,nu,p(jr),rg_c(is),rg_za(is),rg_zb(is),nu*rg_fa(is),nu*rg_fb(is),rg_dvdr(is))
          enddo
       endif
!-- from the inner boundary on the observer's side
       ui = core_i(rg_mu(jr),nu)
    endif
    do is=i0+rg_nbk(jr)+1,rg_off(jr+1)
       call substep(ui,nu,p(jr),rg_c(is),rg_za(is),rg_zb(is),nu*rg_fa(is),nu*rg_fb(is),rg_dvdr(is))
    enddo
    ray = ui*nu**3
  end function ray
!
  subroutine raygeom
!-- the substeps of every ray (as the integration used to find them anew
!-- for each frequency): the crossings with the shell edges from the back
!-- to the front, the intervals between them each inside one cell, in
!-- substeps by the change of the line-of-sight velocity (50 km/s); nu_cmf
!-- = nu fa (fb) at their ends
    integer :: jr,ie,ne,ipass2,n,nbk
    real*8 :: zs(2*ncell+2),pp
    allocate(rg_off(np+1),rg_nbk(np),rg_mu(np))
    do ipass2=1,2
       n = 0
       do jr=1,np
          pp = p(jr)
          if(ipass2 == 1) rg_off(jr) = n
          rg_mu(jr) = -1d0
          nbk = 0
          ne = 0
          if(pp < xarr(1)) then
             do ie=ncell+1,1,-1
                ne = ne + 1
                zs(ne) = -sqrt(xarr(ie)**2 - pp*pp)
             enddo
             call segs(ipass2,pp,zs,ne,n)
             nbk = n - rg_off(jr)
             ne = 1
             zs(1) = sqrt(xarr(1)**2 - pp*pp)
             rg_mu(jr) = zs(1)/xarr(1)
             do ie=2,ncell+1
                ne = ne + 1
                zs(ne) = sqrt(xarr(ie)**2 - pp*pp)
             enddo
          else
             do ie=ncell+1,1,-1
                if(xarr(ie) <= pp) exit
                ne = ne + 1
                zs(ne) = -sqrt(xarr(ie)**2 - pp*pp)
             enddo
             ne = ne + 1
             zs(ne) = 0d0
             do ie=1,ncell+1
                if(xarr(ie) <= pp) cycle
                ne = ne + 1
                zs(ne) = sqrt(xarr(ie)**2 - pp*pp)
             enddo
          endif
          call segs(ipass2,pp,zs,ne,n)
          if(ipass2 == 1) rg_nbk(jr) = nbk
       enddo
       if(ipass2 == 1) then
          rg_off(np+1) = n
          allocate(rg_c(n),rg_za(n),rg_zb(n),rg_fa(n),rg_fb(n),rg_dvdr(n))
       endif
    enddo
  end subroutine raygeom
!
  subroutine segs(ipass2,pp,zs,ne,n)
!-- the substeps of the intervals between the crossings zs (increasing z):
!-- counted (ipass2 = 1) or stored (2) after the n before them
    integer,intent(in) :: ipass2,ne
    real*8,intent(in) :: pp,zs(ne)
    integer,intent(inout) :: n
    integer :: iz,c,ns,is
    real*8 :: za,zb,zm,ra,rb,rm,dvdr,va,vb,vlos(2)
    do iz=1,ne-1
       za = zs(iz)
       zb = zs(iz+1)
       if(zb <= za) cycle
       zm = 0.5d0*(za+zb)
       rm = sqrt(pp*pp + zm*zm)
       c = cellof(rm)
       dvdr = (vxarr(c+1)-vxarr(c))/(xarr(c+1)-xarr(c))
       ra = sqrt(pp*pp + za*za)
       rb = sqrt(pp*pp + zb*zb)
       vlos(1) = za/max(ra,1d-300)*vel(c,ra)
       vlos(2) = zb/max(rb,1d-300)*vel(c,rb)
       ns = max(2,min(200,int(abs(vlos(2)-vlos(1))/5d6)+1))
       do is=1,ns
          n = n + 1
          if(ipass2 == 1) cycle
          va = za + (zb-za)*(is-1)/dble(ns)
          vb = za + (zb-za)*is/dble(ns)
          ra = sqrt(pp*pp + va*va)
          rb = sqrt(pp*pp + vb*vb)
          rg_c(n) = c
          rg_za(n) = va
          rg_zb(n) = vb
          rg_fa(n) = 1d0 - va/max(ra,1d-300)*vel(c,ra)/cc
          rg_fb(n) = 1d0 - vb/max(rb,1d-300)*vel(c,rb)/cc
          rg_dvdr(n) = dvdr
       enddo
    enddo
  end subroutine segs
!
  subroutine cellem
!-- (in_fi_cellem) per cell and band [A] the energy [erg/s] that the source
!-- functions emit, 4 pi V int eta dnu: true continuum (thermal and
!-- bound-free), scattering (the LTE expansion lines' and the electrons' of
!-- the Monte Carlo J), the NLTE lines that the rays reach (4 pi V K nu S/c
!-- with the Sobolev escape probability, and without), and the continuum
!-- absorption of the Monte Carlo J, 4 pi V int kappa J dnu; the
!-- Monte Carlo's emission per cell and group is output.src_luminos
    use gridmod, only:grd_cap,grd_capemit,grd_sig
    use nltextrmod, only:nxt_act,nxt_wlact,nxt_beta
    integer,parameter :: nb = 10
    real*8,parameter :: be(nb+1) = [0d0,100d0,504d0,912d0,1150d0,2000d0,3000d0,3500d0,1d4,3d4,1d99]
    real*8 :: e(5,nb),vc,tc,xg,bg,w,nul,s
    integer :: c,g,b,j,k,iu
    open(newunit=iu,file='output.fi_cellem',status='replace')
    write(iu,'(a)') '# formal integral (in_fi_cellem): per cell and band [A], the energy [erg/s] that the source functions'// &
         ' emit: 1 true continuum, 2 scattering (LTE expansion lines and electrons, of the Monte Carlo J), 3 NLTE'// &
         ' lines times their Sobolev escape probability, 4 NLTE lines (all), 5 continuum absorption of the Monte Carlo J'
    write(iu,'(a,11f9.0)') '# band edges [A]:',be(:nb),1d9
    write(iu,'(a)') '# cell, then for each band the 5 quantities'
    do c=1,ncell
       e = 0d0
       vc = 4d0*pi/3d0*(xarr(c+1)**3 - xarr(c)**3)
       tc = 1d0/tempinv(c)
       do g=1,ng
          w = cc/nxt_nug(g)*1d8
          b = count(be(2:) <= w) + 1
          if(b > nb) b = nb
          xg = hh*nxt_nug(g)/(kb*tc)
          bg = 0d0
          if(xg < 700d0) bg = 2d0*hh*nxt_nug(g)**3/cc**2/em1(xg)
          s = 4d0*pi*vc*nxt_dnug(g)
          e(1,b) = e(1,b) + s*(grd_capemit(g,c)*bg + grd_emnbf(g,c)*sb*tc**4/pi/nxt_dnug(g))*fhot(c)
          e(2,b) = e(2,b) + s*etes(g,c)
          if(allocated(grd_capsc)) e(2,b) = e(2,b) + s*grd_capsc(g,c)*jgx(g,c)
          e(5,b) = e(5,b) + s*grd_cap(g,c)*jgx(g,c)
       enddo
       do j=lt_j1,lt_j2
          if(lt_kq(j,c) <= 0d0) cycle
          k = nxt_act(j)
          w = nxt_wlact(j)*1d8
          b = count(be(2:) <= w) + 1
          if(b > nb) b = nb
          nul = cc/nxt_wlact(j)
          s = 4d0*pi*vc*lt_kq(j,c)*nul/cc*lt_sl(j,c)*nul**3
          e(3,b) = e(3,b) + s*nxt_beta(k,c)
          e(4,b) = e(4,b) + s
       enddo
       write(iu,'(i5,1p,50es11.3e3)') c,e
    enddo
    close(iu)
    write(6,'(1x,a)') 'formal integral: per-cell emission by band, output.fi_cellem (in_fi_cellem)'
  end subroutine cellem
!
  subroutine linetables(wa,wb)
!-- the active lines with wavelengths in [wa,wb] (all that the rays can
!-- reach): K and the source function over nu^3 per cell, the element;
!-- and the lookup table of lineidx
    use nltextrmod, only:nxt_nact,nxt_act,nxt_wlact,nxt_kq
    use nlteatommod, only:nxa_lel
    real*8,intent(in) :: wa,wb
    integer :: j,k,c,b,g,ka,kb
    integer*8 :: ncut,nkeep
    real*8 :: nul,l,r,sref,vd,x
    lk_on = .false.
    lt_j1 = 1
    lt_j2 = 0
    if(nxt_nact <= 0) return
!-- (the lookup table over all active lines)
    lk_l0 = log(nxt_wlact(1))
    lk_dl = (log(nxt_wlact(nxt_nact)) - lk_l0)/nlk
    if(lk_dl > 0d0) then
       lk_idx(0) = 1
       j = 1
       do b=1,nlk
          l = exp(lk_l0 + b*lk_dl)
          do while(j <= nxt_nact)
             if(nxt_wlact(j) >= l) exit
             j = j + 1
          enddo
          lk_idx(b) = j
       enddo
       lk_idx(nlk+1) = nxt_nact + 1
       lk_on = .true.
    endif
    lt_j1 = lineidx(wa,.true.)
    lt_j2 = lineidx(wb,.false.)
    if(lt_j2 < lt_j1) return
    allocate(lt_kq(lt_j1:lt_j2,ncell),lt_sl(lt_j1:lt_j2,ncell),lt_el(lt_j1:lt_j2))
    ncut = 0
    nkeep = 0
    do j=lt_j1,lt_j2
       k = nxt_act(j)
       lt_el(j) = nxa_lel(k)
       nul = cc/nxt_wlact(j)
       g = groupof(nul)
       do c=1,ncell
          lt_kq(j,c) = nxt_kq(k,c)
          lt_sl(j,c) = 0d0
          if(nxt_kq(k,c) <= 0d0) cycle
          lt_sl(j,c) = srcline(k,c,nul)/nul**3
!-- (in_fi_lcut: a line negligible against the continuum of its group,
!-- in opacity at its centre and, if its source function is the larger,
!-- in emission; source functions as I/nu^3)
          if(in_fi_lcut > 0d0 .and. g > 0) then
             if(chi(g,c) > 0d0) then
                r = nxt_kq(k,c)/(sqrt(pi)*vdc(lt_el(j),c)*chi(g,c))
                sref = max(jgx(g,c),(eta(g,c) + etes(g,c))/chi(g,c))/nul**3
                if(r*max(1d0,lt_sl(j,c)/max(sref,1d-300)) < in_fi_lcut) then
                   lt_kq(j,c) = 0d0
                   ncut = ncut + 1
                   cycle
                endif
             endif
          endif
          nkeep = nkeep + 1
       enddo
    enddo
    if(lmpi0) write(6,'(1x,a,i10,a,i10,a,es9.2,a)') 'formal integral: line-cell pairs',nkeep,' kept,',ncut, &
         ' below in_fi_lcut (',in_fi_lcut,')'
    if(len_trim(in_fi_mask) > 0) call fimask
!-- (in_fi_lgrid, with the Doppler profiles: the lines on the comoving grid,
!-- K/(sqrt(pi) v_D) exp(-x^2) for |x| < xpmax at each node)
!-- (not in the J mode of the rates, in_nltex_fij: its band, 5-912 A, would
!-- need a grid of 2.6e6 points per cell)
    if(.not.(in_fi_lgrid .and. ldop) .or. present(jgout)) return
    lg_h = in_fi_ldv*1d5/cc
    if(lg_h <= 0d0) lg_h = minval(vdc)/cc/6d0
    lg_l0 = log(cc/wb)
    lg_n = int((log(cc/wa) - lg_l0)/lg_h) + 1
!-- (at most 1.5 GB per rank, else each line's profile)
    if(8d0*(lg_n+1)*dble(ncell) > 1.5d9) then
       if(lmpi0) write(6,'(1x,a,i10,a)') 'formal integral: comoving line grid of',lg_n+1, &
            ' points per cell too large, lines one by one'
       return
    endif
    allocate(lg_chi(0:lg_n,ncell),lg_eta(0:lg_n,ncell))
    lg_chi = 0.
    lg_eta = 0.
    do c=1,ncell
       do j=lt_j1,lt_j2
          if(lt_kq(j,c) <= 0d0) cycle
          vd = vdc(lt_el(j),c)
          nul = cc/nxt_wlact(j)
          l = log(nul)
          ka = max(0,ceiling((l - 1.01d0*xpmaxg*vd/cc - lg_l0)/lg_h))
          kb = min(lg_n,floor((l + 1.01d0*xpmaxg*vd/cc - lg_l0)/lg_h))
          r = lt_kq(j,c)/(sqrt(pi)*vd)
          do b=ka,kb
             x = (exp(lg_l0 + b*lg_h)/nul - 1d0)*cc/vd
             if(abs(x) >= xpmaxg) cycle
             sref = r*exp(-x*x)
             lg_chi(b,c) = lg_chi(b,c) + real(sref)
             lg_eta(b,c) = lg_eta(b,c) + real(sref*lt_sl(j,c)*egs)
          enddo
       enddo
    enddo
    lg_on = .true.
    if(lmpi0) write(6,'(1x,a,f7.3,a,i9,a)') 'formal integral: lines on a comoving grid of',lg_h*cc*1d-5, &
         ' km/s (',lg_n+1,' points per cell)'
  end subroutine linetables
!
  subroutine fimask
!-- (in_fi_mask, a diagnostic) the lines with wavelengths in [w1,w2] [A]
!-- in the cells c1..c2: mode 0 removed, 1 pure absorbers (S = 0); iz > 0
!-- only the lines of that element
    use nltextrmod, only:nxt_wlact
    use nlteatommod, only:nxa_el
    integer :: j,c1,c2,mode,iz,nm,ios
    real*8 :: w1,w2
    iz = 0
    read(in_fi_mask,*,iostat=ios) w1,w2,c1,c2,mode,iz
    if(ios /= 0) then
       iz = 0
       read(in_fi_mask,*) w1,w2,c1,c2,mode
    endif
    if(mode < 0 .or. mode > 1) stop 'in_fi_mask: mode 0|1'
    c1 = max(c1,1)
    c2 = min(c2,ncell)
    nm = 0
    do j=lt_j1,lt_j2
       if(nxt_wlact(j)*1d8 < w1 .or. nxt_wlact(j)*1d8 > w2) cycle
       if(iz > 0 .and. nxa_el(lt_el(j))%z /= iz) cycle
       nm = nm + 1
       if(mode == 0) lt_kq(j,c1:c2) = 0d0
       if(mode == 1) lt_sl(j,c1:c2) = 0d0
       if(lmpi0) write(6,'(1x,a,f12.3,a,i3)') 'formal integral: in_fi_mask line',nxt_wlact(j)*1d8,' A, Z =',nxa_el(lt_el(j))%z
    enddo
    if(lmpi0) write(6,'(1x,a,i6,a,i5,a,i5,a,i2)') 'formal integral: in_fi_mask',nm,' lines in cells',c1,' -',c2,', mode',mode
  end subroutine fimask
!
  subroutine rescat(et)
!-- first-order electron scattering of the trapped-photon emission et:
!-- J of each cell from all cells' emission as optically thin shells, each
!-- weighted by exp(-tau_es) to the outer edge (the emission of the optically
!-- thick layers stays there), then sigma times J redistributed with the
!-- thermal-electron kernel, added to et
    real*4,intent(inout) :: et(nt,ncell)
    real*8,allocatable :: jt(:,:),dd(:,:),et8(:,:),kw(:)
    real*8 :: rc(ncell),ra,rb,lj,sel,u,tauo(ncell+1)
    integer :: c,c2,jj,j2,m
    allocate(jt(nt,ncell),dd(ncell,ncell))
    tauo(ncell+1) = 0d0
    do c=ncell,1,-1
       rc(c) = 0.5d0*(xarr(c)+xarr(c+1))
       tauo(c) = tauo(c+1) + grd_sig(c)*(xarr(c+1)-xarr(c))
    enddo
!-- J per unit luminosity of a shell [1/cm^2/sr]; within a cell the mean
!-- over two sub-shells (the logarithm diverges at r = r')
    do c=1,ncell
       do c2=1,ncell
          dd(c,c2) = 0d0
          do m=1,2
             ra = rc(c)
             rb = xarr(c2) + (0.25d0 + 0.5d0*(m-1))*(xarr(c2+1)-xarr(c2))
             dd(c,c2) = dd(c,c2) + 0.5d0*log(abs((ra+rb)/(ra-rb)))/(32d0*pi*pi*ra*rb)
          enddo
       enddo
    enddo
!-- J of the trapped emission: shell luminosity 4 pi V eta per Hz
    jt = 0d0
    do c2=1,ncell
       ra = 4d0*pi*4d0*pi/3d0*(xarr(c2+1)**3 - xarr(c2)**3)*exp(-0.5d0*(tauo(c2)+tauo(c2+1)))
       if(ra <= 0d0) cycle
       do c=1,ncell
          jt(:,c) = jt(:,c) + dd(c,c2)*ra*dble(et(:,c2))
       enddo
    enddo
!-- its electron scattering with the thermal-electron kernel (bins of
!-- width dlt in ln nu; the kernel per unit u = dln(nu)/sel)
!-- (speed: the kernel weights once per cell; the cells shared out among
!-- the ranks)
    allocate(et8(nt,ncell))
    et8 = 0d0
    do c=1,ncell
       if(mod(c-1,nmpi) /= impi) cycle
       sel = sqrt(2d0*kb/(me*tempinv(c)))/cc
       m = int(ukmax*sel/dlt) + 1
       allocate(kw(0:m))
       do j2=0,m
          kw(j2) = esk(j2*dlt/sel)
       enddo
       do jj=1,nt
          lj = 0d0
          do j2=max(1,jj-m),min(nt,jj+m)
             if(jt(j2,c) <= 0d0) cycle
             lj = lj + kw(abs(jj-j2))*jt(j2,c)
          enddo
          et8(jj,c) = dble(et(jj,c) + real(grd_sig(c)*lj*dlt/sel))
       enddo
       deallocate(kw)
    enddo
    call allreduce_sum(nt*ncell,et8)
    et = real(et8)
    deallocate(jt,dd,et8)
  end subroutine rescat
!
  subroutine es_kernel(ldip)
!-- the kernel table: a scattering angle theta shifts by u ~ N(0, t),
!-- t = 1-cos theta (u in units of sqrt(2kT/m_e c^2)), t uniform on [0,2]
!-- (isotropic) or weighted by 1+cos^2 theta (dipole); midpoint rule in
!-- s = sqrt(t)
    logical,intent(in) :: ldip
    integer,parameter :: ns = 400
    integer :: j,k
    real*8 :: u,sq,p
    do j=0,nkt
       u = ukmax*j/dble(nkt)
       ktab(j) = 0d0
       do k=1,ns
          sq = sqrt(2d0)*(k-0.5d0)/ns
          if(ldip) then
             p = 3d0/8d0*(1d0 + (1d0-sq*sq)**2)
          else
             p = 0.5d0
          endif
          ktab(j) = ktab(j) + p*exp(-u*u/(2d0*sq*sq))
       enddo
       ktab(j) = ktab(j)*sqrt(2d0/pi)*sqrt(2d0)/ns
    enddo
  end subroutine es_kernel
!
  real*8 function esk(u)
!-- the kernel at u >= 0 (per unit u; normalized over -inf < u < inf)
    real*8,intent(in) :: u
    real*8 :: w
    integer :: j
    esk = 0d0
    if(u >= ukmax) return
    w = u/ukmax*nkt
    j = int(w)
    w = w - j
    esk = (1d0-w)*ktab(j) + w*ktab(j+1)
  end function esk
!
  real*8 function etesi(nuc,g,c)
!-- electron-scattering emissivity of J at comoving frequency nuc in group g
!-- of cell c, linear in ln(nu) between the group centres
    real*8,intent(in) :: nuc
    integer,intent(in) :: g,c
    real*8 :: l,w
    integer :: g2
    l = log(nuc)
    if(l < lng(g)) then
       g2 = min(g+1,ng)       !(groups in order of wavelength)
    else
       g2 = max(g-1,1)
    endif
    etesi = etes(g,c)
    if(g2 == g) return
    w = (l - lng(g))/(lng(g2) - lng(g))
    etesi = (1d0-w)*etes(g,c) + w*etes(g2,c)
  end function etesi
!
  real*8 function etrap(nuc,c)
!-- trapped-photon e.s. emissivity at comoving frequency nuc in cell c
    real*8,intent(in) :: nuc
    integer,intent(in) :: c
    real*8 :: w
    integer :: j
    etrap = 0d0
    if(nt <= 0) return
    w = (log(nuc) - lt0)/dlt
    j = int(w) + 1
    if(j < 1 .or. j >= nt) return
    w = w - (j-1)
    etrap = (1d0-w)*etr(j,c) + w*etr(j+1,c)
  end function etrap
!
  real*8 function core_i(mu,nu)
!-- invariant intensity I/nu^3 leaving the inner boundary: the Monte Carlo
!-- J of the innermost cell at the comoving frequency
    real*8,intent(in) :: mu,nu
    real*8 :: nuc
    integer :: g
    nuc = nu*(1d0 - mu*vxarr(1)/cc)
    g = groupof(nuc)
    core_i = 0d0
    if(g>0) core_i = jgx(g,1)/nuc**3
  end function core_i
!
  subroutine substep(ui,nu,pp,c,za,zb,nua,nub,dvdr)
!-- continuum and the NLTE line resonances between comoving frequencies
!-- nua (at za) and nub (at zb) in cell c
    use nltextrmod, only:nxt_nact,nxt_act,nxt_wlact,nxt_kq
    real*8,intent(inout) :: ui
    real*8,intent(in) :: nu,pp,za,zb,nua,nub,dvdr
    integer,intent(in) :: c
    integer :: g,ja,jb,j,jstep,k
    real*8 :: tprev,tk,ds,ch,sc,num,dtau,zk,rk,mu,q,tau,sl,nul
    num = 0.5d0*(nua+nub)
    g = groupof(num)
    ch = 0d0
    sc = 0d0
    if(g>0) then
       ch = chi(g,c)*num/nu
       if(chi(g,c) > 0d0) sc = (eta(g,c) + esem(num,g,c) + etrap(num,c))/chi(g,c)/num**3
    endif
    if(ldop) then
       if(lg_on) then
          call substep_grid(ui,nu,c,za,zb,nua,nub,ch,sc)
       else
          call substep_dop(ui,nu,c,za,zb,nua,nub,ch,sc)
       endif
       return
    endif
!-- active lines with comoving frequency between nua and nub
    ja = 0
    jb = -1
    if(nxt_nact>0 .and. nua/=nub) then
       ja = lineidx(cc/max(nua,nub),.true.)
       jb = lineidx(cc/min(nua,nub),.false.)
    endif
    tprev = 0d0
    if(jb >= ja .and. ja >= 1) then
!-- frequency falling along the ray: increasing wavelength
       if(nub < nua) then
          j = ja
          jstep = 1
       else
          j = jb
          jstep = -1
       endif
       do
          k = nxt_act(j)
          nul = cc/nxt_wlact(j)
          tk = (nul - nua)/(nub - nua)
          tk = min(max(tk,tprev),1d0)
          ds = (tk - tprev)*(zb - za)
          call contd(ui,ch*ds,sc,c,nua+(nub-nua)*0.5d0*(tprev+tk),ds)
!-- Sobolev resonance
          zk = za + tk*(zb - za)
          rk = sqrt(pp*pp + zk*zk)
          mu = zk/max(rk,1d-300)
          q = abs(mu*mu*dvdr + (1d0-mu*mu)*vel(c,rk)/rk)
          tau = nxt_kq(k,c)/max(q,1d-30)
          if(tau > 0d0) then
             sl = srcline(k,c,nul)
             if(tau > 50d0) then
                ui = sl/nul**3
             else
                ui = ui*exp(-tau) + sl/nul**3*(1d0 - exp(-tau))
             endif
          endif
          tprev = tk
          if(j == merge(jb,ja,jstep==1)) exit
          j = j + jstep
       enddo
    endif
    ds = (1d0 - tprev)*(zb - za)
    call contd(ui,ch*ds,sc,c,nua+(nub-nua)*0.5d0*(tprev+1d0),ds)
  end subroutine substep
!
  subroutine substep_grid(ui,nu,c,za,zb,nua,nub,ch,sc)
!-- (in_fi_lgrid) the substep with the line opacity and emissivity of the
!-- comoving grid, linear between its points: pieces between the points
!-- that the comoving frequency crosses, each with its exact mean of the
!-- linear opacity and emissivity and the continuum of the substep;
!-- consecutive pieces are one step of the integration (constant source
!-- function) while their optical depth stays below dtmerge (and, in a pass
!-- of the electron-scattering J, within a point of the J grid): to first
!-- order in their depth the same intensity
    real*8,intent(inout) :: ui
    real*8,intent(in) :: nu,za,zb,nua,nub,ch,sc
    integer,intent(in) :: c
    real*8 :: ds,ua,ub,u0,u1,t0,t1,c0,c1,e0,e1,w,dtp,stp,at,ast,ata,num,fmax,rdu
    integer :: k
    logical :: lup
    ds = zb - za
    ua = (log(nua) - lg_l0)/lg_h
    ub = (log(nub) - lg_l0)/lg_h
!-- (outside the grid: each line's profile)
    if(min(ua,ub) < 0d0 .or. max(ua,ub) >= dble(lg_n)) then
       call substep_dop(ui,nu,c,za,zb,nua,nub,ch,sc)
       return
    endif
    lup = ub > ua
    rdu = 0d0
    if(ub /= ua) rdu = 1d0/(ub - ua)
!-- (the largest span of a step in comoving frequency [dln nu] in a pass)
    fmax = 1d99
    if(ldep) fmax = dlj
    k = int(ua)
    w = ua - k
    c0 = (1d0-w)*lg_chi(k,c) + w*lg_chi(k+1,c)
    e0 = (1d0-w)*lg_eta(k,c) + w*lg_eta(k+1,c)
    u0 = ua
    t0 = 0d0
    at = 0d0
    ast = 0d0
    ata = 0d0
    do
!-- the next grid point, or the end of the substep
       if(lup) then
          u1 = dble(int(u0) + 1)
          if(u1 >= ub) u1 = ub
       else
          u1 = dble(ceiling(u0) - 1)
          if(u1 <= ub) u1 = ub
       endif
       if(ub /= ua) then
          t1 = (u1 - ua)*rdu
       else
          t1 = 1d0
       endif
       if(u1 == ub) t1 = 1d0
       k = min(int(u1),lg_n-1)
       w = u1 - k
       c1 = (1d0-w)*lg_chi(k,c) + w*lg_chi(k+1,c)
       e1 = (1d0-w)*lg_eta(k,c) + w*lg_eta(k+1,c)
!-- the piece: continuum and lines (opacity in the observer frame: times
!-- nu_cmf/nu)
       num = nua + (nub - nua)*0.5d0*(t0 + t1)
       w = (t1 - t0)*ds
       dtp = ch*w
       stp = dtp*sc
       if(c0 + c1 > 0.) then
          w = 0.5d0*w*num/nu
          dtp = dtp + (c0 + c1)*w
          stp = stp + (e0 + e1)*w*(1d0/egs)
       endif
!-- (the steps so far, then this piece, unless it joins them)
       if(at > 0d0 .and. (at + dtp > dtmerge .or. abs(t1 - ata)*abs(nub - nua) > fmax*nua)) then
          num = nua + (nub - nua)*0.5d0*(ata + t0)
          call contd(ui,at,ast/at,c,num,(t0 - ata)*ds)
          at = 0d0
          ast = 0d0
       endif
       if(at <= 0d0) ata = t0
       at = at + dtp
       ast = ast + stp
       if(t1 >= 1d0) exit
       t0 = t1
       u0 = u1
       c0 = c1
       e0 = e1
    enddo
    if(at > 0d0) then
       num = nua + (nub - nua)*0.5d0*(ata + 1d0)
       call contd(ui,at,ast/at,c,num,(1d0 - ata)*ds)
    endif
  end subroutine substep_grid
!
  subroutine substep_dop(ui,nu,c,za,zb,nua,nub,ch,sc)
!-- the substep with Doppler line profiles: opacity K/(sqrt(pi) v_D)
!-- exp(-x^2) per unit length, x = (nu_cmf/nu_l - 1) c/v_D (over the whole
!-- profile K/|Q|, the Sobolev depth), and the source function of the level
!-- populations (complete redistribution).  The comoving frequency is linear
!-- along the substep, so the depth of a line over a piece is exact (erf).
!-- The pieces march along the substep: within the profile of a line
!-- (|x| < xpmax) at most dxp in its x, and they stop where a profile
!-- begins; line and continuum share the source function within a piece.
!-- A line whose profile the ray crosses within a tenth of the cell width
!-- (path per Doppler width ds/|dx|: the Sobolev length) is a point
!-- resonance as in substep (fast flows: the ejecta of a supernova).
    use nltextrmod, only:nxt_nact,nxt_act,nxt_wlact,nxt_kq
    use nlteatommod, only:nxa_lel
    real*8,intent(inout) :: ui
    real*8,intent(in) :: nu,za,zb,nua,nub,ch,sc
    integer,intent(in) :: c
    integer,parameter :: mxl = 400
    real*8,parameter :: xpmax = 4.5d0, dxp = 0.5d0, fsob = 0.1d0
    integer :: ja,jb,j,k,nl,il,ns,is,m,npd,na,ia
    real*8 :: numin,numax,nul,vd,xa,xb,ds,t0,t1,dtc,dtl,st,x0,x1,w,dcell,kq,sl,e0,e1
    real*8 :: lxa(mxl),lxb(mxl),lsl(mxl),lkv(mxl),lta(mxl),ltb(mxl),ldt(mxl)
    real*8 :: stk(mxl),sttau(mxl),stsl(mxl),lt1(mxl),lerf(mxl)
    integer :: ip(mxl),iact(mxl)
    numin = min(nua,nub)
    numax = max(nua,nub)
    ds = zb - za
    dcell = xarr(c+1) - xarr(c)
    nl = 0
    ns = 0
    if(nxt_nact>0) then
       ja = lineidx(cc/(numax*(1d0 + xpmax*vdmax(c)/cc)),.true.)
       jb = lineidx(cc/(numin*(1d0 - xpmax*vdmax(c)/cc)),.false.)
       do j=max(ja,1),jb
!-- (K, the source function and the element from the tables; the lookups
!-- through the atoms for lines outside them)
          if(j >= lt_j1 .and. j <= lt_j2) then
             kq = lt_kq(j,c)
             if(kq <= 0d0) cycle
             sl = lt_sl(j,c)
             vd = vdc(lt_el(j),c)
             nul = cc/nxt_wlact(j)
          else
             k = nxt_act(j)
             kq = nxt_kq(k,c)
             if(kq <= 0d0) cycle
             nul = cc/nxt_wlact(j)
             sl = srcline(k,c,nul)/nul**3
             vd = vdc(nxa_lel(k),c)
          endif
          xa = (nua/nul - 1d0)*cc/vd
          xb = (nub/nul - 1d0)*cc/vd
          if(min(xa,xb) >= xpmax .or. max(xa,xb) <= -xpmax) cycle
!-- (short Sobolev length: a point resonance where x = 0, depth K ds/(v_D |dx|))
          if(abs(xb - xa) > 1d-12) then
             if(ds/abs(xb - xa) < fsob*dcell) then
                w = -xa/(xb - xa)
                if(w < 0d0 .or. w >= 1d0 .or. ns == mxl) cycle
                ns = ns + 1
                stk(ns) = w
                sttau(ns) = kq*ds/(vd*abs(xb - xa))
                stsl(ns) = sl
                cycle
             endif
          endif
          if(nl == mxl) cycle
          nl = nl + 1
          lxa(nl) = xa
          lxb(nl) = xb
          lsl(nl) = sl
          lkv(nl) = kq/vd
!-- (the part of the substep within the profile, and the step in it)
          if(abs(xb - xa) > 1d-12) then
             x0 = (-xpmax - xa)/(xb - xa)
             x1 = (xpmax - xa)/(xb - xa)
             lta(nl) = max(min(x0,x1),0d0)
             ltb(nl) = min(max(x0,x1),1d0)
             ldt(nl) = dxp/abs(xb - xa)
          else
             lta(nl) = 0d0
             ltb(nl) = 1d0
             ldt(nl) = 1d0
          endif
       enddo
    endif
    if(nl == 0 .and. ns == 0) then
       call contd(ui,ch*ds,sc,c,0.5d0*(nua+nub),ds)
       return
    endif
!-- the point resonances in the order along the substep
    do is=2,ns
       w = stk(is); x0 = sttau(is); x1 = stsl(is)
       m = is - 1
       do while(m >= 1)
          if(stk(m) <= w) exit
          stk(m+1) = stk(m); sttau(m+1) = sttau(m); stsl(m+1) = stsl(m)
          m = m - 1
       enddo
       stk(m+1) = w; sttau(m+1) = x0; stsl(m+1) = x1
    enddo
!-- (speed: the profiles in the order in which the substep enters them,
!-- ip; those it is in, iact, in the order of il, so that the sums are
!-- those of a loop over all lines; erf at the start of a piece is that at
!-- the end of the line's previous piece)
    if(nub < nua) then
       do il=1,nl
          ip(il) = il
       enddo
    else
       do il=1,nl
          ip(il) = nl + 1 - il
       enddo
    endif
    do il=2,nl
       m = ip(il)
       w = lta(m)
       ia = il - 1
       do while(ia >= 1)
          if(lta(ip(ia)) <= w) exit
          ip(ia+1) = ip(ia)
          ia = ia - 1
       enddo
       ip(ia+1) = m
    enddo
    lt1(1:nl) = -1d0
    npd = 1
    na = 0
    is = 1
    t0 = 0d0
    do while(t0 < 1d0)
!-- (the profiles entered by t0, then those left by t0 out)
       do while(npd <= nl)
          m = ip(npd)
          if(lta(m) > t0) exit
          ia = na
          do while(ia >= 1)
             if(iact(ia) < m) exit
             iact(ia+1) = iact(ia)
             ia = ia - 1
          enddo
          iact(ia+1) = m
          na = na + 1
          npd = npd + 1
       enddo
       m = 0
       do ia=1,na
          if(ltb(iact(ia)) <= t0) cycle
          m = m + 1
          iact(m) = iact(ia)
       enddo
       na = m
!-- the end of this piece
       t1 = 1d0
       if(is <= ns) t1 = stk(is)
       if(npd <= nl) t1 = min(t1,lta(ip(npd)))
       do ia=1,na
          il = iact(ia)
          t1 = min(t1,t0+ldt(il),ltb(il))
       enddo
       if(t1 > t0) then
          dtc = ch*(t1 - t0)*ds
          dtl = 0d0
          st = dtc*sc
          do ia=1,na
             il = iact(ia)
             x0 = lxa(il) + (lxb(il) - lxa(il))*t0
             x1 = lxa(il) + (lxb(il) - lxa(il))*t1
             if(abs(x1 - x0) > 1d-6) then
                if(lt1(il) == t0) then
                   e0 = lerf(il)
                else
                   e0 = erf(x0)
                endif
                e1 = erf(x1)
                lt1(il) = t1
                lerf(il) = e1
                w = 0.5d0*(e1 - e0)/(x1 - x0)
             else
                w = exp(-(0.5d0*(x0+x1))**2)/sqrt(pi)
             endif
!-- (opacity in the observer frame: times nu_cmf/nu)
             w = lkv(il)*w*(t1 - t0)*ds*(nua + (nub - nua)*0.5d0*(t0 + t1))/nu
             dtl = dtl + w
             st = st + w*lsl(il)
          enddo
          if(dtc + dtl > 0d0) call contd(ui,dtc+dtl,st/(dtc+dtl),c,nua+(nub-nua)*0.5d0*(t0+t1),(t1-t0)*ds)
       endif
!-- point resonances at the end of the piece
       do while(is <= ns)
          if(stk(is) > t1) exit
          if(sttau(is) > 50d0) then
             ui = stsl(is)
          else
             ui = ui*exp(-sttau(is)) + stsl(is)*(1d0 - exp(-sttau(is)))
          endif
          is = is + 1
       enddo
       t0 = max(t1,min(t0+1d-9,1d0))
    enddo
  end subroutine substep_dop
!
  subroutine cont(ui,dtau,sc)
    real*8,intent(inout) :: ui
    real*8,intent(in) :: dtau,sc
    real*8 :: e
    if(dtau <= 0d0) return
    if(dtau > 50d0) then
       ui = sc
    elseif(dtau < 1d-8) then
       ui = ui + (sc - ui)*dtau
    elseif(dtau < 1d-5) then
       ui = ui*exp(-dtau) - sc*em1(-dtau)
    else
!-- (em1(-dtau) = exp(-dtau) - 1 here: one exp)
       e = exp(-dtau)
       ui = ui*e - sc*(e - 1d0)
    endif
  end subroutine cont
!
  subroutine contd(ui,dtau,sc,c,nuc,ds)
!-- cont, and in a pass of the electron-scattering J the tally of the mean
!-- intensity over the piece (length ds, comoving frequency nuc, cell c)
!-- into the two nearest points of the J grid
    real*8,intent(inout) :: ui
    real*8,intent(in) :: dtau,sc,nuc,ds
    integer,intent(in) :: c
    real*8 :: um,w
    integer :: jl
    if(ldep .and. ds > 0d0) then
       if(dtau > 50d0) then
          um = sc + (ui - sc)/dtau
       elseif(dtau > 1d-8) then
          um = sc - (ui - sc)*em1(-dtau)/dtau
       else
          um = ui + 0.5d0*(sc - ui)*dtau
       endif
       w = (log(nuc) - lj0)/dlj + 1d0
       jl = int(w)
       if(jl >= 1 .and. jl < nj) then
          w = w - jl
          um = wdep*ds*um*nuc**3
          jnw(jl,c) = jnw(jl,c) + (1d0-w)*um
          jnw(jl+1,c) = jnw(jl+1,c) + w*um
       endif
    endif
    call cont(ui,dtau,sc)
  end subroutine contd
!
  subroutine jcheck(lwrite)
!-- checkpoint of the passes on the coarse grid (spectrum mode): the J of the
!-- last two passes after each pass, so that a run stopped before its end
!-- (a long full-range spectrum: an hour a pass) continues from its last pass
    logical,intent(in) :: lwrite
    integer :: n1,n2,ip,ios
    real*8 :: lp,w0,w1
    logical :: lex
    if(lwrite) then
       open(7,file='output.fi_jcheck.tmp',form='unformatted',status='replace')
       write(7) nj,ncell,ipass,lprev,lj0,dlj
       write(7) jfi
       write(7) jold
       close(7)
       call rename('output.fi_jcheck.tmp','output.fi_jcheck')
       return
    endif
    inquire(file='output.fi_jcheck',exist=lex)
    if(.not.lex) return
    open(7,file='output.fi_jcheck',form='unformatted',status='old',iostat=ios)
    if(ios /= 0) return
    read(7,iostat=ios) n1,n2,ip,lp,w0,w1
    if(ios /= 0 .or. n1 /= nj .or. n2 /= ncell .or. abs(w0-lj0) > 1d-9*abs(lj0) .or. &
         abs(w1/dlj-1d0) > 1d-9 .or. ip >= nend-2) then
       close(7)
       if(lmpi0) write(6,'(1x,a)') 'formal integral: output.fi_jcheck of another grid or too late, not used'
       return
    endif
    read(7,iostat=ios) jfi
    if(ios == 0) read(7,iostat=ios) jold
    close(7)
    if(ios /= 0) then
       call jinit
       jold = 0d0
       return
    endif
    ipass = ip
    lprev = lp
    if(lmpi0) write(6,'(1x,a,i3,a,es11.4,a)') 'formal integral: continues after pass',ip, &
         ' (output.fi_jcheck), L =',lp,' erg/s'
  end subroutine jcheck
!
  subroutine ngacc(a)
!-- Ng's acceleration (first order) of the J of the passes from the last
!-- three iterates jold, jfi, jnw: jnw <- (1-a) jnw + a jfi with a from
!-- the least squares of the relative changes (skipped when it would
!-- extrapolate by more than a factor 100; J stays >= 0)
    real*8,intent(out) :: a
    real*8 :: s1,s2,d0,d1,w
    integer :: c,jl
    a = 0d0
    s1 = 0d0
    s2 = 0d0
    do c=1,ncell
       do jl=1,nj
          if(jnw(jl,c) <= 0d0) cycle
          w = 1d0/jnw(jl,c)**2
          d0 = jnw(jl,c) - jfi(jl,c)
          d1 = jfi(jl,c) - jold(jl,c)
          s1 = s1 + w*d0*(d0 - d1)
          s2 = s2 + w*(d0 - d1)**2
       enddo
    enddo
    if(s2 <= 0d0) return
    a = s1/s2
    if(abs(a) > 100d0) then
       a = 0d0
       return
    endif
    jnw = max((1d0-a)*jnw + a*jfi, 0d0)
  end subroutine ngacc
!
  subroutine jinit
!-- the Monte Carlo J of the groups on the J grid (linear in ln nu between
!-- the group centres)
    integer :: c,jl,g,g2
    real*8 :: l,w
    do jl=1,nj
       l = lj0 + (jl-1)*dlj
       g = groupof(exp(l))
       if(g <= 0) then
          jfi(jl,:) = 0d0
          cycle
       endif
       if(l < lng(g)) then
          g2 = min(g+1,ng)
       else
          g2 = max(g-1,1)
       endif
       w = 0d0
       if(g2 /= g) w = (l - lng(g))/(lng(g2) - lng(g))
       do c=1,ncell
          jfi(jl,c) = (1d0-w)*jgx(g,c) + w*jgx(g2,c)
       enddo
    enddo
  end subroutine jinit
!
  subroutine jemis
!-- electron-scattering emissivity of the J of the grid: sigma times J
!-- averaged over the thermal-electron kernel (weights renormalized at the
!-- ends of the grid)
    integer :: c,jl,j2,m
    real*8 :: sel,s1,s2,w
    real*8,allocatable :: kw(:)
    do c=1,ncell
       sel = sqrt(2d0*kb/(me*tempinv(c)))/cc
       m = int(ukmax*sel/dlj) + 1
       allocate(kw(0:m))
       do j2=0,m
          kw(j2) = esk(j2*dlj/sel)
       enddo
       do jl=1,nj
          s1 = 0d0
          s2 = 0d0
          do j2=max(1,jl-m),min(nj,jl+m)
             w = kw(abs(jl-j2))
             s1 = s1 + w*jfi(j2,c)
             s2 = s2 + w
          enddo
          etj(jl,c) = 0d0
          if(s2 > 0d0) etj(jl,c) = grd_sig(c)*s1/s2
       enddo
       deallocate(kw)
    enddo
  end subroutine jemis
!
  real*8 function esem(nuc,g,c)
!-- electron-scattering emissivity at comoving frequency nuc: of the J of
!-- the passes on its grid, else of the Monte Carlo J (etesi)
    real*8,intent(in) :: nuc
    integer,intent(in) :: g,c
    real*8 :: w
    integer :: jl
    if(lj) then
       w = (log(nuc) - lj0)/dlj + 1d0
       jl = int(w)
       if(jl >= 1 .and. jl < nj) then
          w = w - jl
          esem = (1d0-w)*etj(jl,c) + w*etj(jl+1,c)
          return
       endif
    endif
    esem = etesi(nuc,g,c)
  end function esem
!
  real*8 function srcline(k,c,nul)
!-- source function of global line k in cell c from the level populations
    use nltextrmod, only:nxt_x,nxt_nel,nxt_w
    use nlteatommod
    integer,intent(in) :: k,c
    real*8,intent(in) :: nul
    integer :: i,iel,o,l,u
    real*8 :: nl,nup,rr
    srcline = 0d0
    i = nxa_lion(k)
    iel = nxa_lel(k)
    o = nxa_el(iel)%xoff
    l = nxa_ion(i)%ll(nxa_lloc(k))
    u = nxa_ion(i)%lu(nxa_lloc(k))
    nl = nxt_x(o+nxa_lsl(k),c)*nxt_w(nxa_llv(k),c)
    nup = nxt_x(o+nxa_lsu(k),c)*nxt_w(nxa_luv(k),c)
    if(nup <= 0d0) return
    rr = nxa_ion(i)%g(u)*nl/(nxa_ion(i)%g(l)*nup) - 1d0
    if(rr <= 0d0) return
    srcline = 2d0*hh*nul**3/cc**2/rr*fhot(c)
  end function srcline
!
  real*8 function fhot(c)
!-- (in_fi_hotscale) the share of the thermal emission of a hot cell of the
!-- hybrid that the Monte Carlo injects; 1 elsewhere
    integer,intent(in) :: c
    fhot = 1d0
    if((in_fi_hotscale .or. in_fi_escale) .and. allocated(nxt_fhot)) fhot = nxt_fhot(c)
  end function fhot
!
  integer function lineidx(w,lfirst)
!-- first active line at or above wavelength w (lfirst), or last at or
!-- below it
    use nltextrmod, only:nxt_nact,nxt_wlact
    real*8,intent(in) :: w
    logical,intent(in) :: lfirst
    integer :: a,b,m
    a = 0
    b = nxt_nact + 1
!-- (the bracket from the lookup table, if it holds)
    if(lk_on) then
       m = int(min(max((log(w) - lk_l0)/lk_dl,0d0),dble(nlk)))
       a = lk_idx(m) - 1
       b = lk_idx(m+1)
       if(a > 0) then
          if(nxt_wlact(a) >= w) a = -1
       endif
       if(b <= nxt_nact .and. a >= 0) then
          if(nxt_wlact(b) < w) a = -1
       endif
       if(a < 0) then
          a = 0
          b = nxt_nact + 1
       endif
    endif
    do while(b-a>1)
       m = (a+b)/2
       if(nxt_wlact(m) < w) then
          a = m
       else
          b = m
       endif
    enddo
!-- nxt_wlact(a) < w <= nxt_wlact(b)
    if(lfirst) then
       lineidx = b
    else
       lineidx = a
       if(b <= nxt_nact) then
          if(nxt_wlact(b) == w) lineidx = b
       endif
    endif
  end function lineidx
!
  subroutine grouptable
!-- the lookup table of groupof: the group of each point of a grid uniform
!-- in ln(wavelength) over the groups
    integer :: b,g
    real*8 :: w
    gk_l0 = log(grp_wl(1))
    gk_dl = (log(grp_wl(ng+1)) - gk_l0)/ngk
    if(.not.(gk_dl > 0d0)) return
    g = 1
    do b=0,ngk+1
       w = exp(gk_l0 + b*gk_dl)
       do while(g < ng)
          if(grp_wl(g+1) > w) exit
          g = g + 1
       enddo
       gk_idx(b) = g
    enddo
    gk_on = .true.
  end subroutine grouptable
!
  integer function groupof(nuc)
!-- group of comoving frequency nuc (0: outside the grid)
    real*8,intent(in) :: nuc
    real*8 :: w
    integer :: a,b,m
    w = cc/nuc
    groupof = 0
    if(w < grp_wl(1) .or. w >= grp_wl(ng+1)) return
    a = 1
    b = ng + 1
!-- (the bracket from the lookup table gk_idx, if it holds: grp_wl(a) <= w
!-- < grp_wl(b))
    if(gk_on) then
       m = int(min(max((log(w) - gk_l0)/gk_dl,0d0),dble(ngk)))
       a = gk_idx(m)
       b = gk_idx(m+1) + 1
       if(grp_wl(a) > w .or. grp_wl(b) <= w) then
          a = 1
          b = ng + 1
       endif
    endif
    do while(b-a>1)
       m = (a+b)/2
       if(grp_wl(m) <= w) then
          a = m
       else
          b = m
       endif
    enddo
    groupof = a
  end function groupof
!
  integer function cellof(r)
    real*8,intent(in) :: r
    integer :: a,b,m
    a = 1
    b = ncell + 1
    do while(b-a>1)
       m = (a+b)/2
       if(xarr(m) <= r) then
          a = m
       else
          b = m
       endif
    enddo
    cellof = a
  end function cellof
!
  real*8 function wtime()
!-- wall-clock time [s]
    call system_clock(icnt,irate)
    wtime = dble(icnt)/dble(max(irate,1_8))
  end function wtime
!
  real*8 function vel(c,r)
!-- velocity at radius r in cell c (linear in r)
    integer,intent(in) :: c
    real*8,intent(in) :: r
    vel = vxarr(c) + (vxarr(c+1)-vxarr(c))*(r - xarr(c))/(xarr(c+1)-xarr(c))
  end function vel
end subroutine fi_spectrum
!
!
pure real*8 function em1(x)
!-- exp(x) - 1 without cancellation
  real*8,intent(in) :: x
  if(abs(x) < 1d-5) then
     em1 = x*(1d0 + 0.5d0*x*(1d0 + x/3d0))
  else
     em1 = exp(x) - 1d0
  endif
end function em1
!
end module formalmod
! vim: fdm=marker
