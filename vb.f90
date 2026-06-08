program bagaglio
  use module
  implicit none

  integer :: i, n, j, nsiti, nso, dim, lwork, lrwork, liwork, info, isito,jsito, npoints, nstate, dimm2, dimm, dimz, dimp, dimp2,m, temp_pos, pos_min, pos_max
  integer, allocatable :: basis(:), nz(:), iwork(:),  basism2(:), basism(:), basisz(:), basisp(:), basisp2(:),oldpositions(:), newposition(:), old(:), mini(:), maxi(:)
  complex*16, allocatable :: hamiltonian(:,:), hamiltonian_vb(:,:), coup_mono(:,:), soc(:,:), sso(:,:), soo(:,:), work(:), dummy(:,:), mu(:,:,:), sq(:,:),sqrot(:,:), mono_rot(:,:), sso_rot(:,:), soo_rot(:,:), soc_rot(:,:)
  complex*16 :: imag, pf, dot_product,  minn, maxx
  real*8, allocatable :: coord(:,:), u(:), esite(:), r(:,:), hop_so(:,:), hop_so_vb(:,:), pot(:), hop(:,:), hop_vb(:,:), eigenvalue(:), eigenvalue_vb(:), rwork(:), hop_use(:,:), hop_use_vb(:,:), carica(:,:), dipole(:,:), temporary(:), charges(:,:), spectral(:,:)
  real*8, allocatable:: numa(:), numa_rot(:,:), eigm2(:), eigm(:), eigz(:), eigp(:), eigp2(:),numd(:), numd_rot(:,:),numb1(:), numb1_rot(:,:),numb2(:), numb2_rot(:,:)
  real*8 :: length, t, dx, dy, dz, me, gs, e, e0, pi, cl, temp, t_inf
  logical :: PPPflag, hubbardflag, SOCflag, bool, swap_flag
  complex*16, allocatable::hamm2(:,:), hamm(:,:), hamz(:,:), hamp(:,:), hamp2(:,:), coupx(:,:), coupy(:,:), coupz(:,:), soox(:,:), sooy(:,:), sooz(:,:), ssox(:,:), ssoy(:,:), ssoz(:,:)
  complex*16, allocatable:: coupx_r(:,:), coupy_r(:,:), coupz_r(:,:), soox_r(:,:), sooy_r(:,:), sooz_r(:,:), ssox_r(:,:), ssoy_r(:,:), ssoz_r(:,:), socx_r(:,:), socy_r(:,:), socz_r(:,:)
  character(1) :: jobz, uplo, unit
  character(1), allocatable :: state(:)
  character(10),allocatable:: LABEL(:), org(:), config(:)
  real*8,allocatable::copia(:), ss22(:), sz_exp(:), sorted(:), vec_out(:),  molt(:)
  complex*16,allocatable::mat_out(:,:),v1(:), v2(:), sz(:,:), szrot(:,:)

  ! Variabili temporanee per ordinamento
  real*8 :: tmp_r
  integer :: tmp_i

  !=========================CONSTANTS=========================
  imag = cmplx(0.0, 1.0)
  me = 9.1093837015d-31
  gs = 2.00231930436256
  e = 1.602176634d-19
  e0 = 8.8541878128d-12
  pi = dacos(-1.0d0)
  cl = 299792458
  pf = ((gs * e**2) / (8 * pi * e0 * me * cl**2)) * 10.0d10
  write(*,*) 'PF Costant:', pf
  npoints=1d5

  !===========================================================
  ! Reading input data
  open(10,file='dim2.dat')
  read(10,*) dim
  read(10,*) dimm2
  read(10,*) dimm
  read(10,*) dimz
  read(10,*) dimp
  read(10,*) dimp2
  close(10)

  open(1, file='input-f90.inp')
  read(1,*) nsiti
  read(1,*) length ! Angstrom
  read(1,*) t ! eV
  read(1,*) PPPflag
  read(1,*) hubbardflag
  read(1,*) SOCflag
  read(1,*) nstate
  nso = 2 * nsiti
  allocate(coord(nsiti, 3), basis(dim), u(nsiti), esite(nsiti), r(nsiti, nsiti), nz(nsiti))

  do i = 1, nsiti
      read(1,*) u(i), esite(i), nz(i)
  end do
  close(1)

  open(2,file='geom_rotate.dat')
  do i = 1, nsiti
     read(2,*) coord(i, 1), coord(i, 2), coord(i, 3)
  end do
  close(2)

  !======================= BASIS SETUP =======================
  allocate( basism2(dimm2), basism(dimm), basisz(dimz), basisp(dimp), basisp2(dimp2))
  basism2=0; basism=0; basisz=0; basisp=0; basisp2=0

  open(1,file='basis-2.dat')
  do i=1,dimm2; read(1,*) basism2(i); enddo
  close(1)
  open(1,file='basism.dat')
  do i=1,dimm; read(1,*) basism(i); enddo
  close(1)
  open(1,file='basisz.dat')
  do i=1,dimz; read(1,*) basisz(i); enddo
  close(1)
  open(1,file='basisp.dat')
  do i=1,dimp; read(1,*) basisp(i); enddo
  close(1)
  open(1,file='basis2.dat')
  do i=1,dimp2; read(1,*) basisp2(i); enddo
  close(1)

  do i=1,dim
      if(i.eq.dimm2)basis(i)=basism2(i)
      if((i.ge.(dimm2+1).and.(i.le.dimm2+dimm)))basis(i)=basism(i-dimm2)
      if((i.le.(dimm2+dimm+dimz)).and.(i.ge.(dimm2+dimm+1)))basis(i)=basisz(i-dimm2-dimm)
      if((i.le.(dimm2+dimm+dimz+dimp)).and.(i.ge.(dimm2+dimm+dimz+1)))basis(i)=basisp(i-dimm2-dimm-dimz)
      if((i.le.(dimm2+dimm+dimz+dimp+dimp2)).and.(i.ge.(dimm2+dimm+dimz+dimp+1)))basis(i)=basisp2(i-dimm2-dimm-dimz-dimp)
  enddo
  deallocate( basism2, basism, basisz, basisp, basisp2)

  allocate(charges(dim,nsiti),numa(dim), numd(dim), numb1(dim), numb2(dim))
  numa=0d0; numb1=0d0; numb2=0d0; numd=0d0

  do i =1, dim
      if(btest(basis(i),0))numa(i)=numa(i) + 1
      if(btest(basis(i),1))numa(i)=numa(i) + 1
      if(btest(basis(i),2))numb1(i)=numb1(i) + 1
      if(btest(basis(i),3))numb1(i)=numb1(i) + 1
      if(btest(basis(i),4))numb2(i)=numb2(i) + 1
      if(btest(basis(i),5))numb2(i)=numb2(i) + 1
      if(btest(basis(i),6))numd(i)=numd(i) + 1
      if(btest(basis(i),7))numd(i)=numd(i) + 1
  enddo

  call charge(charges, basis, nz, dim, nso)

  ! Operatori Spin S^2 e Sz
  allocate(sq(dim,dim), sz(dim,dim))
  call s2_realspace(dim, nso, basis, sz, sq)
  sz = 0d0
  do i = 1, dim
      do j = 0, nso,2
         if(btest(basis(i),j)) sz(i,i)=sz(i,i) + 0.5d0
         if(btest(basis(i),j+1)) sz(i,i)=sz(i,i) - 0.5d0
      enddo
  enddo

  ! Computing the distance matrix
  do i = 1, nsiti
      do j = 1, nsiti
         dx = coord(i, 1) - coord(j, 1)
         dy = coord(i, 2) - coord(j, 2)
         dz = coord(i, 3) - coord(j, 3)
         r(i, j) = dsqrt(dx**2 + dy**2 + dz**2)
      end do
  end do

  ! Costruzione potenziale diagonale
  allocate(pot(dim))
  if(hubbardflag) call site_energy_u(nso, dim, esite, u, basis, pot)
  if(PPPflag) call ppp_diag(dim, nsiti, coord, esite, basis, u, nz, pot)

  !===========================================================================
  ! GENERAZIONE BASE VALENCE BOND (t infinitesimale)
  !===========================================================================
  t_inf = 1.0d-5
  allocate(hop_use_vb(nsiti, nsiti), hop_so_vb(nso, nso), hop_vb(dim, dim))
  hop_use_vb = 0.0d0

  do i = 1, nsiti
      do j = 1, nsiti
         if (dabs(r(i, j) - length) < 1.0d-4)   hop_use_vb(i, j) = t_inf

      end do
  end do

  hop_so_vb = 0.0d0
  call op_siti_2_so(hop_so_vb, hop_use_vb, nso, nsiti)
  call sq_oe_op_real(nso, dim, hop_so_vb, hop_vb, basis)

  allocate(hamiltonian_vb(dim,dim), eigenvalue_vb(dim))
  hamiltonian_vb = 0d0
  do i = 1, dim
      hamiltonian_vb(i,i) = pot(i)
      do j = 1, dim
         hamiltonian_vb(i,j) = hamiltonian_vb(i,j) - hop_vb(i,j)
      end do
  end do

  ! Diagonalizzazione H Valence Bond
  lrwork = (1 + 5*dim + 2*dim**2)
  liwork = (3 + 5*dim)
  lwork = (2*dim + dim**2)
  allocate(work(max(1, lwork)), rwork(lrwork), iwork(max(1, liwork)))

  call check_hermitian(hamiltonian_vb, dim, bool)
  if(.not.bool) write(*,*) 'Hamiltonian VB error'

  call zheevd('V', 'U', dim, hamiltonian_vb, dim, eigenvalue_vb, work, lwork, rwork, lrwork, iwork, liwork, info)

  !===========================================================================
  ! ORDINAMENTO BASE VB TRAMITE S^2 E Sz
  !===========================================================================
  allocate(sqrot(dim,dim), szrot(dim, dim))
  sqrot = 0d0; szrot = 0d0
  call rotate_cplx_2x2(dim, sqrot, sq, hamiltonian_vb)
  call rotate_cplx_2x2(dim, szrot, sz, hamiltonian_vb)

  allocate(ss22(dim), sz_exp(dim), old(dim))
  do i = 1, dim
      ss22(i) = dreal(sqrot(i,i))
      sz_exp(i) = dreal(szrot(i,i))
      old(i) = i
  end do

  ! Lexicographical In-Memory Sort (Evita perdite di precisione I/O)
  do i = 1, dim - 1
      do j = i + 1, dim
          swap_flag = .false.
          if (ss22(j) < ss22(i) - 1.0d-4) then
              swap_flag = .true.
          else if (abs(ss22(j) - ss22(i)) <= 1.0d-4) then
              if (sz_exp(j) < sz_exp(i) - 1.0d-4) then
                  swap_flag = .true.
              end if
          end if

          if (swap_flag) then
              ! Swap indici
              tmp_i = old(i); old(i) = old(j); old(j) = tmp_i
              ! Swap S^2
              tmp_r = ss22(i); ss22(i) = ss22(j); ss22(j) = tmp_r
              ! Swap Sz
              tmp_r = sz_exp(i); sz_exp(i) = sz_exp(j); sz_exp(j) = tmp_r
              ! Swap energie
              tmp_r = eigenvalue_vb(i); eigenvalue_vb(i) = eigenvalue_vb(j); eigenvalue_vb(j) = tmp_r
          end if
      end do
  end do

  ! Applica la permutazione agli autovettori VB
  allocate(mat_out(dim,dim))
  do j = 1, dim
      mat_out(:, j) = hamiltonian_vb(:, old(j))
  end do
  hamiltonian_vb = mat_out  ! Ora hamiltonian_vb è la base VB perfettamente ordinata
  deallocate(mat_out)

  ! Stampa controllo base VB
    open(unit=1, file='vb_basis.dat', status='replace')
      do i = 1, dim
          write(1, '(<dim>(F10.5, 2X))') (DREAL(hamiltonian_vb(i,j)), j = 1, dim)
      end do
      close(1)

  end program bagaglio