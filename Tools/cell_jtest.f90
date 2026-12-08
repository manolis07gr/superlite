!This file is part of SuperLite. SuperLite is released under the terms of the GNU GPLv3, see COPYING.
program cell_jtest
!-----------------------------------------------------------------------
! SuperLite's statistical equilibrium of cells of a run in an external
! radiation field, against the same cells with the run's own Monte Carlo
! J: are the rate equations or the radiation field behind a difference
! from another code?  The external J(nu) per cell (cmfj_<cell>.dat: nu
! [Hz], J; Tools/cmfgen_j_cells.py writes CMFGEN's) gives the group J
! (mean over each group) and the incident intensity of each Sobolev line
! (J five Doppler widths, 20 km/s, to its blue).  The Lyman continuum and
! shortward stay in detailed balance with the current populations: the
! run's own J there (local detailed balance held it at S of the saved
! state) with Lambda* = 1, so the external J does not set the ground
! states of H, He directly.  Starts from the run's saved state
! (output.nltex_state, output.nltex_jmc; the run's model atoms, clump
! densities with the fcl column of input.str, n_e as saved, no
! non-thermal or charge-exchange-free changes).
!
! usage: cell_jtest <run dir> <cell,cell,...> <J dir> [mode [wl_max [dis]]]
!   mode: all (default); fuv: the external J below wl_max [A] only (groups
!   and lines; default 1250); cont: the groups only; lines: the line
!   intensities only; hlines: those of the H lines only.  dis: level
!   dissolution (in_nltex_dis).  dump (7th argument): the net flows into
!   the ground state of H and the ionization flows of each element of
!   both solutions (as SL_RATEDUMP) to cell_jtest_dump_<cell>.
! build (as test_nebular in Tests/unit/run_tests.sh), with a CMake build B:
!   mpif90 -O2 -fallow-argument-mismatch -I$B Tools/cell_jtest.f90 \
!     $(find $B/CMakeFiles/superlite.dir -name '*.o' ! -name superlite.f90.o) -llapack -lblas
!-----------------------------------------------------------------------
  use nlteatommod
  use nltexmod
  use nltextrmod
  use nltedismod, only:nxd_on,nxd_setup,nxd_cellx
  use bfxsmod, only:bfxs_read_data
  implicit none
  integer,parameter :: mf = 300
  character(256) :: run,line,arg,jdir,mode,adir,cxfile,fname
  character(64) :: an(mf)
  character(256) :: files(mf)
  character(8192) :: atoms
  character(8) :: sym(40)
  character(2),parameter :: zs(30) = [character(2) :: 'h','he','li','be','b','c','n','o','f','ne','na','mg', &
       'al','si','p','s','cl','ar','k','ca','sc','ti','v','cr','mn','fe','co','ni','cu','zn']
  real*8,parameter :: am(30) = [1.008d0,4.0026d0,6.94d0,9.012d0,10.81d0,12.011d0,14.007d0,15.999d0,18.998d0, &
       20.180d0,22.990d0,24.305d0,26.982d0,28.085d0,30.974d0,32.06d0,35.45d0,39.948d0,39.098d0,40.078d0, &
       44.956d0,47.867d0,50.942d0,51.996d0,54.938d0,55.845d0,58.933d0,58.693d0,63.546d0,65.38d0]
  real*8,parameter :: mu = 1.66053907d-24, cl = 2.99792458d10, vd = 20d5
  integer :: i,k,ic,ncell,nst,nel_,ng,ierr,nc,cells(200),ig,n,ios,j,iv,iel,ii,lv,nf,nsym,ncol,z
  integer,allocatable :: col(:)
  real*8,allocatable :: wlg(:),hdr(:,:),str(:,:),xs(:,:),x(:),beta(:),nti(:),ntx(:),nuc(:),jc(:),jg(:),jb(:),nel(:)
  real*4,allocatable :: kap(:)
  logical,allocatable :: ljb(:)
  real*8 :: qb,qv,ne,nu1,nu2,s,w,nu0,dr,xo(2),wlmax,ovl,vturb,fcl
  logical :: extlyc = .false.
  logical :: lg,ll,ldmp,cdest
  integer :: mxit,ierr1,nit1
  logical :: luniq,llcmp
  real*8,allocatable :: xa(:),xb(:)
!
!-- (SL_OVLZ: nx_ovl_zmax, the overlap pairs with a line up to this Z, as
!-- in_nltex_ovlz; SL_UNIQ=t: the solution with the own J also from LTE
!-- and again from itself, and the largest relative difference of a state
!-- above 1e-4 between them: is the statistical equilibrium unique?)
  call get_environment_variable('SL_OVLZ',arg,status=ios)
  if(ios==0 .and. len_trim(arg)>0) read(arg,*) nx_ovl_zmax
  call get_environment_variable('SL_TIMING',arg,status=ios)
  if(ios==0 .and. trim(arg)=='t') nx_timing = .true.
  call get_environment_variable('SL_DMASK',arg,status=ios)
  if(ios==0 .and. len_trim(arg)>0) read(arg,*) nx_dmask
  call get_environment_variable('SL_IWIN',arg,status=ios)
  if(ios==0 .and. len_trim(arg)>0) read(arg,*) nx_win_tol
  call get_environment_variable('SL_OVLK0',arg,status=ios)
  if(ios==0 .and. trim(arg)=='t') nx_ovl_k0 = .true.
  call get_environment_variable('SL_OVLIMPL',arg,status=ios)
  if(ios==0 .and. trim(arg)=='t') nx_ovl_impl = .true.
  call get_environment_variable('SL_OVLEVERY',arg,status=ios)
  if(ios==0 .and. len_trim(arg)>0) read(arg,*) nx_ovl_every
  call get_environment_variable('SL_TRACE',arg,status=ios)
  if(ios==0 .and. trim(arg)=='t') nx_trace = .true.
  call get_environment_variable('SL_OVLSAME',arg,status=ios)
  if(ios==0 .and. trim(arg)=='t') nx_ovl_same = .true.
  call get_environment_variable('SL_OVLFIX',arg,status=ios)
  if(ios==0 .and. trim(arg)=='t') nx_ovl_remake = .false.
  call get_environment_variable('SL_UNIQ',arg,status=ios)
  luniq = ios==0 .and. trim(arg)=='t'
!-- (SL_LINECMP=t: to cell_jtest_lines_<cell>, the collisional cooling per
!-- element at the saved state and at both solutions, and for C, N, O, Mg,
!-- Si and Fe the pairs of states with the largest collisional cooling, with
!-- the J/S and net radiative rates of their lines in the own and the
!-- external J, at the populations and escape probabilities of each solution)
!-- SL_EXTLYC=t: the external J also below 911.76 A (default: own MC J there)
  call get_environment_variable('SL_EXTLYC',arg,status=ios)
  if(ios==0 .and. trim(arg)=='t') extlyc = .true.
  call get_environment_variable('SL_DUMPIN',arg,status=ios)
  if(ios==0 .and. trim(arg)=='t') nx_dump_in = .true.
  call get_environment_variable('SL_LINECMP',arg,status=ios)
  llcmp = ios==0 .and. trim(arg)=='t'
!-- (SL_MAXIT: iteration limit of the statistical equilibrium, default 300)
  mxit = 300
  call get_environment_variable('SL_MAXIT',arg,status=ios)
  if(ios==0 .and. len_trim(arg)>0) read(arg,*) mxit
!-- (SL_LDBSE=t: nx_ldbse, the J of the groups in local detailed balance
!-- from the current populations)
  call get_environment_variable('SL_LDBSE',arg,status=ios)
  if(ios==0 .and. len_trim(arg)>0) read(arg,*) nx_ldbse
!-- (SL_AUGER=t: nx_auger, X-ray inner-shell ionization with the Auger
!-- electron, as in_nltex_auger; the core-shell cross-sections from
!-- data.bf_verner in the working directory)
  call get_environment_variable('SL_AUGER',arg,status=ios)
  if(ios==0 .and. len_trim(arg)>0) read(arg,*) nx_auger
  if(nx_auger) call bfxs_read_data
  call get_command_argument(1,run)
  call get_command_argument(2,arg)
  nc = count([(arg(i:i)==',',i=1,len_trim(arg))]) + 1
  read(arg,*) cells(1:nc)
  call get_command_argument(3,jdir)
  mode = 'all'
  if(command_argument_count() >= 4) call get_command_argument(4,mode)
  wlmax = 1250d0
  if(command_argument_count() >= 5) then
     call get_command_argument(5,arg)
     read(arg,*) wlmax
  endif
  nxd_on = .false.
  if(command_argument_count() >= 6) then
     call get_command_argument(6,arg)
     nxd_on = trim(arg)=='dis'
  endif
  ldmp = .false.
  if(command_argument_count() >= 7) then
     call get_command_argument(7,arg)
     ldmp = trim(arg)=='dump'
  endif
!-- (dump: the flows into one state, element and state index of the
!-- element as the 8th and 9th arguments)
  if(command_argument_count() >= 9) then
     call get_command_argument(8,arg)
     read(arg,*) nx_dump_el
     call get_command_argument(9,arg)
     read(arg,*) nx_dump_st
  endif
!-- the run's model atoms, charge exchange, overlap and microturbulence
  adir = ''
  atoms = ''
  cxfile = 'chgexch.dat'
  ovl = 0d0
  vturb = 0d0
  cdest = .true.
  open(9,file=trim(run)//'/input.par',status='old')
  do
     read(9,'(a)',iostat=ios) line
     if(ios /= 0) exit
     if(index(line,'in_nltex_dir') > 0) adir = quoted(line)
     if(index(line,'in_nltex_atoms') > 0) then
        backspace(9)
        read(9,'(a)') atoms
        atoms = quoted(atoms)
     endif
     if(index(line,'in_nltex_chgexch') > 0) cxfile = quoted(line)
     if(index(line,'in_nltex_overlap') > 0) ovl = value(line)
     if(index(line,'in_nltex_vturb ') > 0 .or. index(line,'in_nltex_vturb=') > 0) vturb = value(line)
     if(index(line,'in_nltex_cdest') > 0) cdest = index(line,'= t') > 0 .or. index(line,'=t') > 0 .or. &
          index(line,'.true.') > 0
  enddo
  close(9)
  nf = 0
  an = ''
  read(atoms,*,iostat=ios) an
  do i=1,mf
     if(len_trim(an(i)) == 0 .or. index(an(i),'.atom') == 0) exit
     nf = i
  enddo
  if(nf == 0) stop 'cell_jtest: no in_nltex_atoms in input.par'
  write(*,'(a,a,a,i3,a,f6.1,a,f6.1,a)') ' atoms ',trim(adir),':',nf,' files, overlap',ovl,' km/s, vturb',vturb,' km/s'
  write(*,'(a,a,a,f8.1,a,l2)') ' mode ',trim(mode),'  wl_max',wlmax,'  dissolution',nxd_on
  open(9,file=trim(run)//'/input.wlgrid',status='old')
  read(9,*) ng
  allocate(wlg(ng+1))
  read(9,*) wlg
  close(9)
  nx_ovl_dv = ovl*1d5
  open(9,file=trim(run)//'/output.nltex_state',status='old')
  read(9,'(a)') line
  read(9,*) line,line,line,nel_,nst,ncell
  read(9,'(a)') line
  read(9,'(a)') line
  allocate(hdr(5,ncell),xs(nst,ncell))
  do ic=1,ncell
     read(9,*) hdr(:,ic)
     read(9,*) xs(:,ic)
  enddo
  close(9)
  do i=1,nf
     files(i) = trim(adir)//'/'//trim(an(i))
  enddo
  call nxt_init(ncell,ncell,ng,wlg,nf,files(1:nf),0)
  if(trim(cxfile) /= 'none') call nxa_read_cx(trim(adir)//'/'//trim(cxfile),.false.)
  call nxt_read_init(trim(run)//'/output.nltex_state',ncell,hdr(2,:),.true.)
  if(nxd_on) call nxd_setup(ng,wlg)
!-- the structure and the mass fractions (input.str: columns after lum)
  open(9,file=trim(run)//'/input.str',status='old')
  read(9,'(a)') line
  read(9,'(a)') line
  read(9,'(a)') line
  sym = ''
  read(line(2:),*,iostat=ios) sym
  nsym = count(sym /= '')
  ncol = nsym
  allocate(str(ncol,ncell))
  do ic=1,ncell
     read(9,*) str(:,ic)
  enddo
  close(9)
  allocate(col(nxa_nel),nel(nxa_nel))
  col = 0
  do iel=1,nxa_nel
     z = nxa_el(iel)%z
     do k=9,nsym
        if(trim(sym(k)) == trim(zs(z))) col(iel) = k
     enddo
     if(col(iel) == 0) stop 'cell_jtest: an NLTE element is not in input.str'
  enddo
  allocate(x(nxa_nst),beta(nxa_nlin),nti(nxa_nst),ntx(nxa_nst),jg(ng),jb(nxa_nlin),ljb(nxa_nlin),kap(ng))
  nti = 0d0
  ntx = 0d0
  nx_ovl_vtb = vturb*1d5
  nxt_ldbtau = 30d0
  nxt_ldbone = .true.
!-- continuum destruction of the trapped line photons (in_nltex_cdest, on by
!-- default) with the bound-free opacity of the ground states as the
!-- continuum (the Lyman continuum inside it; the excited levels' continua
!-- are left out)
  nx_pc_on = cdest
  nx_pc_vtb = vturb*1d5
  write(*,'(a)') ' cell        r       x(H 1) own J   x(H 1) ext. J    x(H 2) own J  x(H 2) ext. J'
  do i=1,nc
     ic = cells(i)
!-- microclumping (fcl column): the clump densities, and the Sobolev
!-- depths with the volume-mean opacity (as GAS/nltex_gas_update.f90)
     fcl = 1d0
     if(trim(sym(9)) == 'fcl') fcl = str(9,ic)
     do iel=1,nxa_nel
        nel(iel) = hdr(3,ic)*str(col(iel),ic)/(am(nxa_el(iel)%z)*mu)/fcl
     enddo
     qb = (str(4,ic)-str(3,ic))/(str(2,ic)-str(1,ic))/fcl
     qv = (str(4,ic)+str(3,ic))/(str(2,ic)+str(1,ic))/fcl
     dr = str(2,ic) - str(1,ic)
!-- bound-free opacity of the ground states of all ions (the ALI's shares)
     kap = 0.
     do iel=1,nxa_nel
        do j=1,nxa_el(iel)%nion
           ii = nxa_el(iel)%ion(j)
           lv = nxa_ion(ii)%lvoff + 1
           do ig=1,min(nxa_g1(lv),ng)
              kap(ig) = kap(ig) + real(nel(iel)*xs(nxa_el(iel)%xoff+nxa_lvs(lv),ic)*nxa_sgm(nxa_sgo(lv)+ig))
           enddo
        enddo
     enddo
     if(nx_pc_on) then
        if(.not.allocated(nx_kcg)) allocate(nx_kcg(ng))
        nx_kcg = kap
     endif
!-- the external J at the cell
     write(fname,'(a,a,i0,a)') trim(jdir),'/cmfj_',ic,'.dat'
     open(9,file=trim(fname),status='old')
     n = 0
     do
        read(9,*,iostat=ios) w
        if(ios /= 0) exit
        n = n + 1
     enddo
     rewind(9)
     if(allocated(nuc)) deallocate(nuc,jc)
     allocate(nuc(n),jc(n))
     do k=1,n
        read(9,*) nuc(k),jc(k)
     enddo
     close(9)
     do ig=1,ng
        nu2 = cl/wlg(ig)
        nu1 = cl/wlg(ig+1)
!-- (every group with Lyman-continuum opacity: one that straddles the edge
!-- holds n_1 at the external J's S_LyC as firmly as the continuum itself)
        if(wlg(ig) < 911.76d-8 .and. .not.extlyc) then
           jg(ig) = nxt_jg(ig,ic)
           cycle
        endif
        kap(ig) = 0.
        lg = trim(mode)=='all' .or. trim(mode)=='cont' .or. (trim(mode)=='fuv' .and. wlg(ig) < wlmax*1d-8)
        if(.not.lg) then
           jg(ig) = nxt_jg(ig,ic)
           cycle
        endif
        s = 0d0
        w = 0d0
        call seg(nu1,nu2,s,w)
        jg(ig) = s/max(w,1d-300)
     enddo
     do k=1,nxa_nlin
        ll = trim(mode)=='all' .or. trim(mode)=='lines' .or. (trim(mode)=='fuv' .and. cl/nxa_lnu(k) < wlmax*1d-8) &
             .or. (trim(mode)=='hlines' .and. nxa_el(nxa_lel(k))%z==1)
        if(ll) then
           nu0 = nxa_lnu(k)*(1d0 + 5d0*vd/cl)
           jb(k) = interp(nu0)
           ljb(k) = .true.
        else
           jb(k) = nxt_jb(k,ic)
           ljb(k) = nxt_ljb(k,ic)
        endif
     enddo
     if(llcmp) call linecmp(0,xs(:,ic),hdr(5,ic))
     do iv=1,2
        x = xs(:,ic)
        nx_dis = 0d0
        if(nxd_on) call nxd_cellx(hdr(5,ic),nel,x,hdr(4,ic),nx_dis)
        nx_dump = ldmp
        if(iv==1) then
           call nxt_ali_off
           call nx_solve_cell(hdr(4,ic),hdr(4,ic),nel,0d0,qb,qv,ng,nxt_nug,nxt_dnug,nxt_jg(:,ic),nxt_jb(:,ic), &
                nxt_ljb(:,ic),nti,ntx,x,ne,beta,ierr,maxit=mxit)
           xo = [x(1),x(2)]
           ierr1 = ierr
           nit1 = nx_nits
           if(luniq) call uniq
!-- (SL_IONS=t: the ion fractions of every element of this solution to
!-- cell_jtest_ions_<cell>: Z, stage (1 = neutral), fraction; the saved state's too)
           call get_environment_variable('SL_IONS',arg,status=ios)
           if(ios==0 .and. trim(arg)=='t') call ions_out(ic,xs(:,ic),x)
        else
           call nxt_ali_cell(ng,kap,1d0,dr,lali=.false.)
           call nx_solve_cell(hdr(4,ic),hdr(4,ic),nel,0d0,qb,qv,ng,nxt_nug,nxt_dnug,jg,jb,ljb,nti,ntx,x,ne,beta,ierr, &
                maxit=mxit)
           call nxt_ali_off
        endif
        if(ldmp) call dump(iv)
        if(llcmp) call linecmp(iv,x,ne)
     enddo
     write(*,'(i5,es12.4,4es15.4,a,2i2,a,2i6)') ic,0.5d0*(str(1,ic)+str(2,ic)),xo(1),x(1),xo(2),x(2),'  ierr',ierr1,ierr, &
          '  its',nit1,nx_nits
     if(nx_timing) write(*,'(a,3f10.2)') ' nx_el_step seconds: before the matrix, matrix, solve',nx_tim
  enddo
contains
  subroutine uniq
!-- (SL_UNIQ) the solution from LTE at the saved T_e and n_e, and the
!-- solution started from the solution itself
    integer :: ie2,ie3,n2,n3
    real*8 :: d2,d3,ne2
    if(.not.allocated(xa)) allocate(xa(nxa_nst),xb(nxa_nst))
    xa = x
    ne2 = hdr(5,ic)
    call nx_lte(hdr(4,ic),ne2,xb)
    call nx_solve_cell(hdr(4,ic),hdr(4,ic),nel,0d0,qb,qv,ng,nxt_nug,nxt_dnug,nxt_jg(:,ic),nxt_jb(:,ic), &
         nxt_ljb(:,ic),nti,ntx,xb,ne2,beta,ie2,maxit=mxit)
    n2 = nx_nits
    d2 = maxval(abs(xb/max(xa,1d-300) - 1d0),mask=xa > 1d-4)
    xb = xa
    ne2 = ne
    call nx_solve_cell(hdr(4,ic),hdr(4,ic),nel,0d0,qb,qv,ng,nxt_nug,nxt_dnug,nxt_jg(:,ic),nxt_jb(:,ic), &
         nxt_ljb(:,ic),nti,ntx,xb,ne2,beta,ie3,maxit=mxit)
    n3 = nx_nits
    d3 = maxval(abs(xb/max(xa,1d-300) - 1d0),mask=xa > 1d-4)
    write(*,'(a,i5,a,es10.2,a,i2,i5,a,es10.2,a,i2,i5)') ' uniq cell',ic,': from LTE',d2,' ierr/its',ie2,n2, &
         '; from itself',d3,' ierr/its',ie3,n3
    x = xa
  end subroutine uniq
  subroutine ions_out(icl,x0,x1)
    integer,intent(in) :: icl
    real*8,intent(in) :: x0(:),x1(:)
    integer :: je,jj,io,so,u
    character(64) :: fn
    write(fn,'(a,i0)') 'cell_jtest_ions_',icl
    open(newunit=u,file=trim(fn),status='replace')
    write(u,'(a)') '# Z stage fraction(saved state) fraction(solution with the own J)'
    do je=1,nxa_nel
       so = nxa_el(je)%xoff
       do jj=1,nxa_el(je)%nion
          io = nxa_el(je)%ion(jj)
          write(u,'(2i4,2es13.4)') nxa_ion(io)%z,nxa_ion(io)%stage, &
               sum(x0(so+nxa_ion(io)%soff+1:so+nxa_ion(io)%soff+nxa_ion(io)%nsl)), &
               sum(x1(so+nxa_ion(io)%soff+1:so+nxa_ion(io)%soff+nxa_ion(io)%nsl))
       enddo
       io = nxa_el(je)%ion(nxa_el(je)%nion)
       write(u,'(2i4,2es13.4)') nxa_ion(io)%z,nxa_ion(io)%stage+1,x0(so+nxa_el(je)%ns),x1(so+nxa_el(je)%ns)
    enddo
    close(u)
  end subroutine ions_out
  subroutine linecmp(jv,xx,nee)
!-- (SL_LINECMP) collisional cooling per element and per pair of states at
!-- the populations xx (jv 0: the saved state; 1, 2: the solutions with the
!-- own and the external J), and the lines of the largest pairs
    integer,intent(in) :: jv
    real*8,intent(in) :: xx(:),nee
    integer,parameter :: ztop(6) = [6,7,8,12,14,26]
    integer :: lu,je,o,ns,s1,s2,kk,kd,ip,jj,zz
    character(64) :: fn
    real*8 :: wlv(nxa_nlv),pl,pu,jo,je_,sl,no,nx_,cp,tot(nxa_nel),am_,eo,ex
    real*8,allocatable :: cq(:,:),eup(:,:),edn(:,:),cil(:),c3l(:),pc(:,:)
    write(fn,'(a,i0)') 'cell_jtest_lines_',ic
    if(jv==0) then
       open(newunit=lu,file=trim(fn),status='replace')
       write(lu,'(a,i5,a,es11.4,a)') '##### cell',ic,'  T',hdr(4,ic),'  (erg/s/cm^3; + = cooling)'
    else
       open(newunit=lu,file=trim(fn),position='append')
    endif
    write(lu,'(a,a,a,es11.4)') '## populations: ',trim(merge('saved state         ', &
         merge('solution, own J     ','solution, external J',jv==1),jv==0)),'  n_e',nee
    call nxa_weights(hdr(4,ic),wlv)
    tot = 0d0
    do je=1,nxa_nel
       o = nxa_el(je)%xoff
       ns = nxa_el(je)%ns
       allocate(cq(ns,ns),eup(ns,ns),edn(ns,ns),cil(nxa_el(je)%nlv),c3l(nxa_el(je)%nlv),pc(ns,ns))
       call nxa_coll_el(je,hdr(4,ic),cq,eup,edn,cil,c3l)
       pc = 0d0
       do s1=1,ns
          do s2=s1+1,ns
             pc(s1,s2) = nee*nel(je)*(xx(o+s1)*(eup(s1,s2)-edn(s1,s2)) + xx(o+s2)*(eup(s2,s1)-edn(s2,s1)))
          enddo
       enddo
       tot(je) = sum(pc)
       zz = nxa_el(je)%z
       if(jv>0 .and. any(ztop==zz)) then
          write(lu,'(a,i3,a,es11.3,a)') '# Z',zz,'  bound-bound collisional',tot(je), &
               ': pairs (states l u), coll, line of largest n_u A: ion, lambda [A], ljb(own), beta, '// &
               'J_own/S, J_ext/S; pair sums of h nu x net radiative u->l, own and external J'
          do ip=1,6
             kk = maxloc(reshape(abs(pc),[ns*ns]),1) - 1
             s1 = mod(kk,ns) + 1
             s2 = kk/ns + 1
             cp = pc(s1,s2)
             if(cp == 0d0) exit
             pc(s1,s2) = 0d0
             kd = 0
             am_ = 0d0
             eo = 0d0
             ex = 0d0
             do kk=1,nxa_nlin
                if(nxa_lel(kk) /= je) cycle
                if(.not.((nxa_lsl(kk)==s1 .and. nxa_lsu(kk)==s2) .or. (nxa_lsl(kk)==s2 .and. nxa_lsu(kk)==s1))) cycle
                pl = nel(je)*xx(o+nxa_lsl(kk))*wlv(nxa_llv(kk))
                pu = nel(je)*xx(o+nxa_lsu(kk))*wlv(nxa_luv(kk))
                jo = nx_jline(kk,ng,nxt_nug,nxt_jg(:,ic),nxt_jb(kk,ic),nxt_ljb(kk,ic))
                je_ = nx_jline(kk,ng,nxt_nug,jg,jb(kk),ljb(kk))
                no = beta(kk)*(pu*nxa_la(kk) - (pl*nxa_lblu(kk) - pu*nxa_lbul(kk))*jo)
                nx_ = beta(kk)*(pu*nxa_la(kk) - (pl*nxa_lblu(kk) - pu*nxa_lbul(kk))*je_)
                eo = eo + 6.62607015d-27*nxa_lnu(kk)*no
                ex = ex + 6.62607015d-27*nxa_lnu(kk)*nx_
                if(pu*nxa_la(kk) > am_) then
                   am_ = pu*nxa_la(kk)
                   kd = kk
                endif
             enddo
             if(kd == 0) then
                write(lu,'(a,2i5,es11.3,a)') '#   ',s1,s2,cp,'   (no line)'
                cycle
             endif
             pl = nel(je)*xx(o+nxa_lsl(kd))*wlv(nxa_llv(kd))
             pu = nel(je)*xx(o+nxa_lsu(kd))*wlv(nxa_luv(kd))
             sl = pu*nxa_la(kd)/max(pl*nxa_lblu(kd) - pu*nxa_lbul(kd),1d-300)
             jo = nx_jline(kd,ng,nxt_nug,nxt_jg(:,ic),nxt_jb(kd,ic),nxt_ljb(kd,ic))
             je_ = nx_jline(kd,ng,nxt_nug,jg,jb(kd),ljb(kd))
             write(lu,'(a,2i5,es11.3,1x,a8,f11.2,l3,3es11.3,2es12.3)') '#   ',s1,s2,cp,nxa_ion(nxa_lion(kd))%name, &
                  cl/nxa_lnu(kd)*1d8,nxt_ljb(kd,ic),beta(kd),jo/sl,je_/sl,eo,ex
          enddo
       endif
       deallocate(cq,eup,edn,cil,c3l,pc)
    enddo
    write(lu,'(a,99(1x,i2,es11.3))') '# bound-bound collisional per element (Z):',(nxa_el(je)%z,tot(je),je=1,nxa_nel)
    close(lu)
  end subroutine linecmp
  subroutine dump(jv)
!-- the flows of the last solution (nx_dump, as SL_RATEDUMP)
    integer,intent(in) :: jv
    integer :: lu,kk,jj
    character(64) :: fn
    real*8 :: wlv(nxa_nlv),netl(nxa_nlin),pl,pu,jlk
    nx_dump = .false.
    write(fn,'(a,i0)') 'cell_jtest_dump_',ic
    open(newunit=lu,file=trim(fn),position='append')
    if(jv==1) write(lu,'(a,i5,a,a,a,f8.1)') '##### cell',ic,'  mode ',trim(mode),'  wl_max',wlmax
    write(lu,'(a,a,a,es11.4,a,es11.4,a,2es11.4)') '# solution with the ',trim(merge('own J     ','external J',jv==1)), &
         '  T',hdr(4,ic),'  n_e',ne,'  x_1, x_2',x(1),x(2)
    write(lu,'(a)') '# Lyman lines and H alpha: lambda [A], beta, beta + bes, J resonance, J e.s., J rates, S, '// &
         'net u->l per H particle, J e.s. expectation'
    do kk=1,size(nx_dlya,2)
       if(nx_dlya(1,kk) > 0d0) write(lu,'(a,f9.2,8es12.4)') '#  ',nx_dlya(:,kk)
    enddo
    write(lu,'(a,es12.4)') '# charge exchange into the ground state:',nx_dcx
    write(lu,'(a)') '# state  net flow into the ground state [1/s per H particle], charge exchange apart'
    do kk=2,nx_dns
       write(lu,'(i6,es14.5)') kk,nx_dflow(kk)
    enddo
!-- lines inside the H Lyman continuum: their net radiative rate
!-- n_u A beta (1 - J_l/S) per volume, which H I absorbs (He I 584, the
!-- Fe III 3d6-3d5 4p lines at 800-870 A in a dense wind)
    write(lu,'(a)') '# lines inside the Lyman continuum: net radiative u->l [cm^-3 s^-1] '// &
         'per ion, and the largest lines (lambda [A], net, beta, J_l, S)'
    call nxa_weights(hdr(4,ic),wlv)
    netl = 0d0
    do kk=1,nxa_nlin
       if(cl/nxa_lnu(kk) >= 911.76d-8) cycle
       jj = nxa_lel(kk)
       pl = nel(jj)*x(nxa_el(jj)%xoff+nxa_lsl(kk))*wlv(nxa_llv(kk))
       pu = nel(jj)*x(nxa_el(jj)%xoff+nxa_lsu(kk))*wlv(nxa_luv(kk))
       jlk = nx_jline(kk,ng,nxt_nug,merge(nxt_jg(:,ic),jg,jv==1),merge(nxt_jb(kk,ic),jb(kk),jv==1), &
            merge(nxt_ljb(kk,ic),ljb(kk),jv==1))
       netl(kk) = beta(kk)*(pu*nxa_la(kk) - (pl*nxa_lblu(kk) - pu*nxa_lbul(kk))*jlk)
    enddo
    do kk=1,nxa_nion
       pl = 0d0
       do jj=1,nxa_nlin
          if(nxa_lion(jj) == kk) pl = pl + netl(jj)
       enddo
       if(pl /= 0d0) write(lu,'(a,a8,es12.4)') '#   ',nxa_ion(kk)%name,pl
    enddo
    do jj=1,10
       kk = maxloc(abs(netl),1)
       if(netl(kk) == 0d0) exit
       pl = nel(nxa_lel(kk))*x(nxa_el(nxa_lel(kk))%xoff+nxa_lsl(kk))*wlv(nxa_llv(kk))
       pu = nel(nxa_lel(kk))*x(nxa_el(nxa_lel(kk))%xoff+nxa_lsu(kk))*wlv(nxa_luv(kk))
       jlk = nx_jline(kk,ng,nxt_nug,merge(nxt_jg(:,ic),jg,jv==1),merge(nxt_jb(kk,ic),jb(kk),jv==1), &
            merge(nxt_ljb(kk,ic),ljb(kk),jv==1))
       write(lu,'(a,a8,f10.3,4es12.4)') '#     ',nxa_ion(nxa_lion(kk))%name,cl/nxa_lnu(kk)*1d8,netl(kk),beta(kk),jlk, &
            pu*nxa_la(kk)/max(pl*nxa_lblu(kk) - pu*nxa_lbul(kk),1d-300)
       netl(kk) = 0d0
    enddo
!-- (He II Lya 303.78 and He I 584.33 A: whether their incident intensity
!-- is the resonance estimator or the fallback)
    do kk=1,nxa_nlin
       pl = cl/nxa_lnu(kk)*1d8
       if(abs(pl-303.78d0) > 0.1d0 .and. abs(pl-584.33d0) > 0.1d0) cycle
       jj = nxa_lel(kk)
       pl = nel(jj)*x(nxa_el(jj)%xoff+nxa_lsl(kk))*wlv(nxa_llv(kk))
       pu = nel(jj)*x(nxa_el(jj)%xoff+nxa_lsu(kk))*wlv(nxa_luv(kk))
       jlk = nx_jline(kk,ng,nxt_nug,merge(nxt_jg(:,ic),jg,jv==1),merge(nxt_jb(kk,ic),jb(kk),jv==1), &
            merge(nxt_ljb(kk,ic),ljb(kk),jv==1))
       write(lu,'(a,a8,f10.3,a,l2,4es12.4)') '# line ',nxa_ion(nxa_lion(kk))%name,cl/nxa_lnu(kk)*1d8, &
            ' estimator',merge(nxt_ljb(kk,ic),ljb(kk),jv==1),netl(kk),beta(kk),jlk, &
            pu*nxa_la(kk)/max(pl*nxa_lblu(kk) - pu*nxa_lbul(kk),1d-300)
    enddo
    if(nx_dump_el > 0 .and. allocated(nx_dflx)) then
       write(lu,'(a,i3,a,i4,a,es12.4,a)') '# element',nx_dump_el,' state',nx_dump_st,' (fraction', &
            x(nxa_el(nx_dump_el)%xoff+nx_dump_st),'): net flows into it from each state [1/s per particle], largest'
       do jj=1,12
          kk = maxloc(abs(nx_dflx),1)
          if(nx_dflx(kk) == 0d0) exit
          write(lu,'(a,i5,es14.5)') '#   ',kk,nx_dflx(kk)
          nx_dflx(kk) = 0d0
       enddo
    endif
    write(lu,'(a)') '# H states: fraction of H'
    write(lu,'(5es13.5)') x(nxa_el(1)%xoff+1:nxa_el(1)%xoff+nxa_el(1)%ns)
    write(lu,'(a)') '# per element and ion stage [1/s per particle of the element]: up, down, net charge exchange up'
    do kk=1,nxa_nel
       do jj=1,nxa_el(kk)%nion
          write(lu,'(2i4,a,3es13.4)') nxa_el(kk)%z,jj,'  ',nx_dion(:,jj,kk)
       enddo
    enddo
    if(allocated(nx_dproc)) then
       write(lu,'(a)') '# per element and ion stage, by process [1/s per particle of the element]: photoionization '// &
            '<504, 504-912, 912-1600, >1600 A, electron impact, fast electrons; recombination radiative+stimulated, three-body'
       do kk=1,nxa_nel
          do jj=1,nxa_el(kk)%nion
             write(lu,'(a,2i4,8es12.4)') '#p',nxa_el(kk)%z,jj,nx_dproc(:,jj,kk)
          enddo
       enddo
    endif
    if(allocated(nx_dlv)) then
       write(lu,'(a)') '# per level: #l Z stage level threshold [Hz] photoionization, electron-impact ionization of its state '// &
            '(first level only) [1/s per particle of the element]'
       do kk=1,nxa_nel
          if(nxa_el(kk)%z < 26) cycle
          do jj=nxa_el(kk)%lvoff+1,nxa_el(kk)%lvoff+nxa_el(kk)%nlv
             write(lu,'(a,3i5,3es12.4)') '#l',nxa_el(kk)%z,nxa_ion(nxa_lvion(jj))%stage,jj-nxa_el(kk)%lvoff, &
                  nxa_lvnu0(jj),nx_dlv(:,jj)
          enddo
       enddo
    endif
    close(lu)
  end subroutine dump
  function quoted(l) result(q)
    character(*),intent(in) :: l
    character(2048) :: q
    integer :: a,b
    q = ''
    a = index(l,"'")
    if(a == 0) return
    b = index(l(a+1:),"'")
    if(b == 0) return
    q = l(a+1:a+b-1)
  end function quoted
  real*8 function value(l)
    character(*),intent(in) :: l
    integer :: a,io
    character(64) :: t
    value = 0d0
    a = index(l,'=')
    if(a == 0) return
    t = adjustl(l(a+1:))
    a = index(t,'d')
    if(a > 0) t(a:a) = 'e'
    read(t,*,iostat=io) value
  end function value
  real*8 function interp(nu)
    real*8,intent(in) :: nu
    integer :: lo,hi,mid
    if(nu <= nuc(1)) then
       interp = jc(1)
       return
    endif
    if(nu >= nuc(n)) then
       interp = jc(n)
       return
    endif
    lo = 1
    hi = n
    do while(hi - lo > 1)
       mid = (lo + hi)/2
       if(nuc(mid) > nu) then
          hi = mid
       else
          lo = mid
       endif
    enddo
    interp = jc(lo) + (jc(hi) - jc(lo))*(nu - nuc(lo))/(nuc(hi) - nuc(lo))
  end function interp
  subroutine seg(a,b,s,w)
!-- integral of J over [a,b] (trapezoid on the external points) and the width
    real*8,intent(in) :: a,b
    real*8,intent(inout) :: s,w
    real*8 :: xa,ya,xb,yb
    integer :: q
    xa = a
    ya = interp(a)
    do q=1,n
       if(nuc(q) <= a) cycle
       if(nuc(q) >= b) exit
       xb = nuc(q)
       yb = jc(q)
       s = s + 0.5d0*(ya + yb)*(xb - xa)
       xa = xb
       ya = yb
    enddo
    yb = interp(b)
    s = s + 0.5d0*(ya + yb)*(b - xa)
    w = b - a
  end subroutine seg
end program cell_jtest
