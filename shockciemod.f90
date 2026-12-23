!This file is part of SuperLite. SuperLite is released under the terms of the GNU GPLv3, see COPYING.
module shockciemod
!-----------------------------------------------------------------------
! Emission of the radiative shocks ('lumg' source, src_tsh > 0) as a
! cooling flow in collisional ionization equilibrium (CIE).  Isobaric
! cooling releases the same energy per unit temperature, so T is uniform
! between the gas temperature and the post-shock temperature; at T the
! photon wavelength follows the CIE spectrum of the cell's composition,
!   eps_lambda(T) = sum_el n_el eps_el,lambda(T)   (per n_e),
! from per-element emissivity tables (lines, free-free, free-bound,
! two-photon) made from the CHIANTI database with ChiantiPy
! (Tools/chianti_cie_spectra.py; in_shock_cie).  Between the table
! temperatures one of the two neighbours is drawn with the linear weight in
! log T; outside the table the caller keeps the bremsstrahlung shape.
!-----------------------------------------------------------------------
  implicit none
  private
  logical,public :: shc_on = .false.
  integer,public :: shc_nel = 0
  integer,allocatable,public :: shc_elz(:)      !(nel) atomic numbers of the table
  integer :: nt = 0, nw = 0
  real*8,allocatable :: logt(:)                 !(nt) log10 T [K]
  real*8,allocatable :: ledg(:)                 !(nw+1) log10 of the bin edges [A]
  real*8,allocatable :: em(:,:,:)               !(nw,nt,nel) emissivity per bin per n_e n_el
!-- shock cells: cumulative normalized spectrum at each table temperature
  integer,allocatable :: shc_cell(:)            !(ncell) index of the shock cell, 0: none
  real*8,allocatable :: cum(:,:,:)              !(nw,nt,nshock)
!-- (in_shock_hfrac) hard-band mixture: share hfrac drawn from the bins
!-- 1..nh (all above the energy of shc_bias), weighted
  real*8 :: hfrac = 0d0
  integer :: nh = 0
  public :: shc_read,shc_setup,shc_sample,shc_tmin,shc_tmax,shc_group_frac
  public :: shc_bias
!
contains
!
!
subroutine shc_read(fname)
!-- read the CIE emissivity table (all ranks)
  character(*),intent(in) :: fname
  integer :: iu,ios,i,j,k,z,n
  character(64) :: key
  real*8 :: lt
  real*8,allocatable :: edg(:)
  open(newunit=iu,file=fname,status='old',action='read',iostat=ios)
  if(ios/=0) then
     write(0,*) 'shc_read: cannot open ',trim(fname)
     stop 'shc_read: CIE table missing'
  endif
  do
     read(iu,'(a)',iostat=ios) key
     if(ios/=0) stop 'shc_read: no header'
     if(key(1:1)/='#') exit
  enddo
  backspace(iu)
  read(iu,*) key,shc_nel
  allocate(shc_elz(shc_nel))
  read(iu,*) key,shc_elz
  read(iu,*) key,nt
  allocate(logt(nt))
  read(iu,*) key,logt
  read(iu,*) key,nw
  allocate(edg(nw+1),ledg(nw+1),em(nw,nt,shc_nel))
  read(iu,*) key,edg
  ledg = log10(edg)
  read(iu,*) key
  em = 0d0
  do n=1,shc_nel*nt
     read(iu,*,iostat=ios) z,lt
     if(ios/=0) stop 'shc_read: table truncated'
     k = findloc(shc_elz,z,1)
     j = minloc(abs(logt-lt),1)
     if(k<1 .or. abs(logt(j)-lt)>1d-3) stop 'shc_read: bad record'
     read(iu,*) (em(i,j,k),i=1,nw)
  enddo
  close(iu)
  em = max(em,0d0)
  shc_on = .true.
end subroutine shc_read
!
!
subroutine shc_setup(ncell,tsh,xfr)
!-- cumulative spectra of the shock cells (tsh > 0) for the number of atoms
!-- xfr(k,l) of table element k in cell l (any normalization)
  integer,intent(in) :: ncell
  real*8,intent(in) :: tsh(ncell),xfr(shc_nel,ncell)
  integer :: l,n,j,k
  real*8 :: s
  if(allocated(shc_cell)) deallocate(shc_cell)
  if(allocated(cum)) deallocate(cum)
  allocate(shc_cell(ncell))
  shc_cell = 0
  n = 0
  do l=1,ncell
     if(tsh(l)>0d0) then
        n = n + 1
        shc_cell(l) = n
     endif
  enddo
  allocate(cum(nw,nt,max(n,1)))
  cum = 0d0
  do l=1,ncell
     n = shc_cell(l)
     if(n==0) cycle
     do j=1,nt
        do k=1,shc_nel
           cum(:,j,n) = cum(:,j,n) + xfr(k,l)*em(:,j,k)
        enddo
        do k=2,nw
           cum(k,j,n) = cum(k,j,n) + cum(k-1,j,n)
        enddo
        s = cum(nw,j,n)
        if(s > 0d0) then
           cum(:,j,n) = cum(:,j,n)/s
        else
!-- no emitting element in the table: flat in log lambda
           cum(:,j,n) = [(dble(k)/nw,k=1,nw)]
        endif
     enddo
  enddo
end subroutine shc_setup
!
!
pure real*8 function shc_tmin()
!-- lowest temperature of the table [K]
  shc_tmin = 10d0**logt(1)
end function shc_tmin
!
!
pure real*8 function shc_tmax()
!-- highest temperature of the table [K]
  shc_tmax = 10d0**logt(nt)
end function shc_tmax
!
!
subroutine shc_bias(f,emin,nhard)
!-- (in_shock_hfrac) the share f of the photons at each table temperature is
!-- drawn from the spectrum above emin [eV] (the bins wholly above it), the
!-- rest from the whole spectrum.  The drawn probability of bin b is
!-- q_b = (1-f) p_b + f p_b/P_h (hard bins), (1-f) p_b (others), with P_h
!-- the hard share at that temperature; the photon has the weight p_b/q_b,
!-- so the emitted energy is the same in expectation in every bin
  real*8,intent(in) :: f,emin
  integer,intent(out) :: nhard
  real*8 :: lwc
  hfrac = 0d0
  nh = 0
  if(f>0d0 .and. emin>0d0 .and. nw>0) then
!-- (bin edges ascending in wavelength: the hard bins come first)
     lwc = log10(12398.42d0/emin)
     do while(nh<nw)
        if(ledg(nh+2)>lwc) exit
        nh = nh + 1
     enddo
     if(nh>0 .and. nh<nw) hfrac = f
     if(hfrac==0d0) nh = 0
  endif
  nhard = nh
end subroutine shc_bias
!
!
subroutine shc_sample(l,t,r1,r2,r3,wl,w)
!-- comoving wavelength [cm] of a photon of shock cell l emitted by gas at
!-- temperature t (table range), from three uniform random numbers; w the
!-- weight of the hard-band mixture (shc_bias; 1 without it)
  integer,intent(in) :: l
  real*8,intent(in) :: t,r1,r2,r3
  real*8,intent(out) :: wl
  real*8,intent(out),optional :: w
  integer :: n,j,a,b,m
  real*8 :: x,x2,ph
  n = shc_cell(l)
!-- table temperature: neighbour in log T with the linear weight
  x = (log10(t) - logt(1))/(logt(2) - logt(1))
  j = min(max(int(x) + 1,1),nt-1)
  x = x - (j-1)
  if(r1 < x) j = j + 1
  j = min(max(j,1),nt)
!-- (hard-band mixture: r2 picks the component and, rescaled, the bin)
  x2 = r2
  ph = 0d0
  if(hfrac>0d0) then
     ph = cum(nh,j,n)
     if(ph>1d-8 .and. ph<1d0) then
        if(r2<hfrac) then
           x2 = r2/hfrac*ph
        else
           x2 = (r2-hfrac)/(1d0-hfrac)
        endif
     else
        ph = 0d0
     endif
  endif
!-- bin: first with cum >= x2
  a = 0
  b = nw
  do while(b-a>1)
     m = (a+b)/2
     if(cum(m,j,n) >= x2) then
        b = m
     else
        a = m
     endif
  enddo
!-- uniform in log lambda within the bin
  wl = 1d-8*10d0**(ledg(b) + r3*(ledg(b+1) - ledg(b)))
  if(present(w)) then
     w = 1d0
     if(ph>0d0) then
        if(b<=nh) then
           w = 1d0/((1d0-hfrac) + hfrac/ph)
        else
           w = 1d0/(1d0-hfrac)
        endif
     endif
  endif
end subroutine shc_sample
!
!
subroutine shc_group_frac(l,tlo,thi,ng,wlg,f)
!-----------------------------------------------------------------------
! Share of the emission of shock cell l in each group, for the source
! functions of the thick groups: the cooling flow emits uniformly in T
! between tlo and thi [K] (the source, interior_source), at each T the CIE
! spectrum within the table (the two neighbouring table temperatures with
! the linear weight in log T, uniform in log lambda within a bin, as
! shc_sample) and the bremsstrahlung shape outside it (photon energy
! exponential with mean kT).  wlg(ng+1) the group edges [cm], increasing;
! the emission beyond the grid goes to its first or last group, where the
! source clips it.  Without the CIE table (shc_on false) bremsstrahlung.
!-----------------------------------------------------------------------
  integer,intent(in) :: l,ng
  real*8,intent(in) :: tlo,thi,wlg(ng+1)
  real*8,intent(out) :: f(ng)
  integer,parameter :: nts = 64
  real*8,parameter :: hck = 6.6260693d-27*2.99792458d10/1.3806505d-16
  integer :: n,i,j,ig
  real*8 :: t,x,e
  real*8,allocatable :: lg(:),ft(:,:)
  logical,allocatable :: done(:)
!
  f = 0d0
  n = 0
  if(shc_on) then
     if(allocated(shc_cell)) n = shc_cell(l)
  endif
  if(n>0) then
     allocate(lg(ng+1),ft(ng,nt),done(nt))
     lg = log10(wlg*1d8)
     done = .false.
  endif
  do i=1,nts
     t = tlo + (i-0.5d0)/nts*max(thi-tlo,0d0)
     if(n>0 .and. t>=shc_tmin() .and. t<=shc_tmax()) then
        x = (log10(t) - logt(1))/(logt(2) - logt(1))
        j = min(max(int(x) + 1,1),nt-1)
        x = min(max(x - (j-1),0d0),1d0)
        if(.not.done(j)) call tgroups(j)
        if(.not.done(j+1)) call tgroups(j+1)
        f = f + ((1d0-x)*ft(:,j) + x*ft(:,j+1))/nts
     else
!-- bremsstrahlung shape: the share of exp(-h nu/kT) in each group
        do ig=1,ng
           f(ig) = f(ig) + (exp(-hck/(wlg(ig+1)*t)) - exp(-hck/(wlg(ig)*t)))/nts
        enddo
!-- (above the highest energy of the grid, below its lowest)
        e = exp(-hck/(wlg(1)*t))
        f(1) = f(1) + e/nts
        f(ng) = f(ng) + (1d0 - exp(-hck/(wlg(ng+1)*t)))/nts
     endif
  enddo
contains
  subroutine tgroups(jt)
!-- the CIE spectrum of table temperature jt over the groups
    integer,intent(in) :: jt
    integer :: b,g
    real*8 :: p,a0,a1,o
    ft(:,jt) = 0d0
    g = 1
    do b=1,nw
       p = cum(b,jt,n)
       if(b>1) p = p - cum(b-1,jt,n)
       if(p<=0d0) cycle
       a0 = min(ledg(b),ledg(b+1))
       a1 = max(ledg(b),ledg(b+1))
       if(a1<=lg(1)) then
          ft(1,jt) = ft(1,jt) + p
          cycle
       elseif(a0>=lg(ng+1)) then
          ft(ng,jt) = ft(ng,jt) + p
          cycle
       endif
!-- (the parts below and above the grid)
       if(a0<lg(1)) ft(1,jt) = ft(1,jt) + p*(lg(1)-a0)/(a1-a0)
       if(a1>lg(ng+1)) ft(ng,jt) = ft(ng,jt) + p*(a1-lg(ng+1))/(a1-a0)
!-- the groups it overlaps
       g = max(1,min(g,ng))
       do while(g>1 .and. lg(g)>a0)
          g = g - 1
       enddo
       do while(g<ng .and. lg(g+1)<=a0)
          g = g + 1
       enddo
       do while(g<=ng)
          if(lg(g)>=a1) exit
          o = min(a1,lg(g+1)) - max(a0,lg(g))
          if(o>0d0) ft(g,jt) = ft(g,jt) + p*o/(a1-a0)
          g = g + 1
       enddo
       g = max(1,g-1)
    enddo
    done(jt) = .true.
  end subroutine tgroups
end subroutine shc_group_frac
!
end module shockciemod
! vim: fdm=marker
