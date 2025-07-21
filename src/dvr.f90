subroutine build_Tkin_nD_sincDVR(nD,ng,N,dx,mass)

  use mod_ham_dat, only: Hmat
 
  implicit none

  integer,          intent(in)    :: nD,N
  integer,          intent(in)    :: ng(nD)

  double precision, intent(in)    :: mass
  double precision, intent(in)    :: dx(nD)

  select case (nD)
    case(1)
      call build_Tkin_1D_sincDVR(N,ng(1),mass,dx(1),Hmat)
    case(2)
      call build_Tkin_2D_sincDVR(N,ng(1),ng(2),mass,dx(1),dx(2))
    case(3) 
      call build_Tkin_3D_sincDVR(N,ng(1),ng(2),ng(3),mass,dx(1),dx(2),dx(3))
  end select

end subroutine build_Tkin_nD_sincDVR

subroutine build_Tkin_1D_sincDVR(n,ng,mass,dx,A)

  implicit none

  integer,          intent(in)    :: N
  integer,          intent(in)    :: ng

  double precision, intent(in)    :: mass
  double precision, intent(in)    :: dx
  double precision, intent(inout) :: A(N,N)

  integer          :: ig,jg

  double precision :: Tij

  do ig=1,ng
    do jg=ig,ng
      call Tij_1D_sincDVR(ig,jg,mass,dx,Tij)
      A(jg,ig)=Tij
      A(ig,jg)=A(jg,ig)
    enddo
  enddo
  return

end subroutine

subroutine build_Tkin_2D_sincDVR(n,ng1,ng2,mass,dx1,dx2)

  use mod_memory
  use mod_ham_dat, only: Hmat

  implicit none

  integer,          intent(in)    :: N
  integer,          intent(in)    :: ng1,ng2

  double precision, intent(in)    :: mass
  double precision, intent(in)    :: dx1,dx2

  double precision, allocatable, dimension(:,:) :: T1,E1
  double precision, allocatable, dimension(:,:) :: T2,E2
  double precision, allocatable, dimension(:,:) :: D1,D2
  
  integer          :: ig,jg

  call malloc(T1,ng1,ng1,"T1")
  call build_Tkin_1D_sincDVR(ng1,ng1,mass,dx1,T1)
  call malloc(E2,ng2,ng2,"E2")
  call build_ident(ng2,E2)
! call malloc(D1,n,n,"D1")
  call KronProd(ng1,ng1,T1,ng2,ng2,E2,Hmat)
  deallocate(T1,E2)
  call malloc(E1,ng1,ng1,"E1")
  call build_ident(ng1,E1)
  call malloc(T2,ng2,ng2,"T2")
  call build_Tkin_1D_sincDVR(ng2,ng2,mass,dx2,T2)
! call malloc(D2,n,n,"D2")
  call KronProd(ng1,ng1,E1,ng2,ng2,T2,Hmat)
  deallocate(E1,T2)
! Hmat=D1+D2
! deallocate(D1,D2)
  mem_loc=0.d0
  return

end subroutine

subroutine build_Tkin_3D_sincDVR(n,ng1,ng2,ng3,mass,dx1,dx2,dx3)

  use mod_memory
  use mod_ham_dat, only: Hmat

  implicit none

  integer,          intent(in)    :: N
  integer,          intent(in)    :: ng1,ng2,ng3

  double precision, intent(in)    :: mass
  double precision, intent(in)    :: dx1,dx2,dx3

  double precision, allocatable, dimension(:,:) :: T1,E1
  double precision, allocatable, dimension(:,:) :: T2,E2
  double precision, allocatable, dimension(:,:) :: T3,E3
  double precision, allocatable, dimension(:,:) :: X
! double precision, allocatable, dimension(:,:) :: D1,D2,D3

  call malloc(T1,ng1,ng1,"T1")
  call build_Tkin_1D_sincDVR(ng1,ng1,mass,dx1,T1)
  call malloc(T2,ng2,ng2,"T2")
  call build_Tkin_1D_sincDVR(ng2,ng2,mass,dx2,T2)
  call malloc(T3,ng3,ng3,"T3")
  call build_Tkin_1D_sincDVR(ng3,ng3,mass,dx3,T3)
  call malloc(E1,ng1,ng1,"E1")
  call build_ident(ng1,E1)
  call malloc(E2,ng2,ng2,"E2")
  call build_ident(ng2,E2)
  call malloc(E3,ng3,ng3,"E3")
  call build_ident(ng3,E3)
  call malloc(X,ng1*ng2,ng1*ng2,"X")
  call KronProd(ng1,ng1,T1,ng2,ng2,E2,X)
! call malloc(D1,n,n,"D1")
  call KronProd(ng1*ng2,ng1*ng2,X,ng3,ng3,E3,Hmat)
  deallocate(T1)
  call KronProd(ng1,ng1,E1,ng2,ng2,T2,X)
! call malloc(D2,n,n,"D2")
  call KronProd(ng1*ng2,ng1*ng2,X,ng3,ng3,E3,Hmat)
  deallocate(T2)
  call KronProd(ng1,ng1,E1,ng2,ng2,E2,X)
! call malloc(D3,n,n,"D3")
  call KronProd(ng1*ng2,ng1*ng2,X,ng3,ng3,T3,Hmat)
  deallocate(T3)
  deallocate(X,E1,E2,E3)
! Hmat=D1+D2+D3
! deallocate(D1,D2,D3)
  mem_loc=0.d0
  return

end subroutine

subroutine Tij_1D_sincDVR(ig,jg,mass,dx,Tij)
 
  implicit none

  integer,          intent(in)    :: ig,jg

  double precision, intent(in)    :: mass
  double precision, intent(in)    :: dx

  double precision, intent(inout) :: Tij

  integer :: ij

  integer, save :: init=0
  double precision, save :: pisq

  if(init.eq.0) then
    init=1
    pisq=acos(-1.d0)**2
  endif
  !
  ij=ig-jg
  Tij=(-1.d0)**ij/(2.d0*mass*dx*dx)
  if(ig.eq.jg) then
    Tij=Tij*pisq/3.d0
  else
    Tij=Tij*2.d0/dble(ij*ij)
  endif
  return

end subroutine

subroutine KronProd(m,n,A,p,q,B,C)

  implicit none

  integer, intent(in) :: m,n
  integer, intent(in) :: p,q
  double precision, intent(in)    :: A(m,n)
  double precision, intent(in)    :: B(p,q)
  double precision, intent(inout) :: C(m*p,n*q)
  
  integer :: i,j
  integer :: r,s,t,u
  double precision :: aij

  do j=1,n
    do i=1,m
      aij=A(i,j)
      r=(i-1)*p+1
      s=r+p-1
      t=(j-1)*q+1
      u=t+q-1
      C(r:s,t:u)=C(r:s,t:u)+aij*B
    end do
  end do
  return

end subroutine KronProd

subroutine build_ident(n,a)

  implicit none

  integer,          intent(in)  :: n
  double precision, intent(out) :: A(n,n)

  integer :: i

  A=0.d0
  do i=1,n
    a(i,i)=1.d0
  enddo
  return

end subroutine

subroutine build_Vpot_nD_DVR(nD,ngi,Ng,xm,dx,xs,ipot)
 
  implicit none

  integer,          intent(in)    :: nD,Ng
  integer,          intent(in)    :: ngi(nD)

  double precision, intent(in)    :: xm(nD)
  double precision, intent(in)    :: dx(nD)
  double precision, intent(in)    :: xs(nD)

  integer,          intent(in)    :: ipot
  
  select case (nD)
    case(1)
      call build_Vpot_1D_DVR(Ng,ngi(1),xm(1),dx(1),ipot)
    case(2)
      call build_Vpot_2D_DVR(Ng,ngi(1),ngi(2),xm(1),xm(2),dx(1),dx(2),ipot)
    case(3) 
      call build_Vpot_3D_DVR(Ng,ngi(1),ngi(2),ngi(3),xm(1),xm(2),xm(3),dx(1),dx(2),dx(3),ipot)
  end select

end subroutine build_Vpot_nD_DVR

subroutine build_Vpot_1D_DVR(n,nx,xm,dx,ipot)
  
  use mod_ham_dat, only: Hmat
 
  implicit none

  integer, parameter :: nD=1

  integer,          intent(in)    :: n
  integer,          intent(in)    :: nx
  integer,          intent(in)    :: ipot
  double precision, intent(in)    :: xm
  double precision, intent(in)    :: dx

  integer :: ig
  integer :: ix
  integer :: ind(3)
  double precision :: x(nD)
  double precision :: Vij

  ind=1
  ig=0
  x=xm-dx
  do ix=1,nx
    ind(1)=ix
    x=x+dx
    ig=ig+1
    select case(ipot)
      case(1)
        call eval_pot_poly(nD,x(1),Vij)
      case(2:3)
        call eval_pot_grid(nD,ind,Vij)
      case(4)
        call potproc(nD,x(1),Vij)
    end select
    Hmat(ig,ig)=Hmat(ig,ig)+Vij
  enddo
  return

end subroutine

subroutine build_Vpot_2D_DVR(n,nx,ny,xm,ym,dx,dy,ipot)

  use mod_ham_dat, only: Hmat
 
  implicit none

  integer, parameter :: nD=2

  integer,          intent(in)    :: n
  integer,          intent(in)    :: nx,ny
  integer,          intent(in)    :: ipot
  double precision, intent(in)    :: xm,ym
  double precision, intent(in)    :: dx,dy

  integer :: ig
  integer :: ix,iy
  integer :: ind(3)
  double precision :: xy(nD)
  double precision :: Vij

  ind=1
  ig=0
  xy(1)=xm-dx
  do ix=1,nx
    ind(1)=ix
    xy(1)=xy(1)+dx
    xy(2)=ym-dy
    do iy=1,ny
      ind(2)=iy
      xy(2)=xy(2)+dy
      ig=ig+1
      select case(ipot)
        case(1)
          call eval_pot_poly(nD,xy(1),Vij)
        case(2:3)
          call eval_pot_grid(nD,ind,Vij)
        case(4)
          call potproc(nD,xy(1),Vij)
      end select
      Hmat(ig,ig)=Hmat(ig,ig)+Vij
    enddo
  enddo
  return

end subroutine

subroutine build_Vpot_3D_DVR(n,nx,ny,nz,xm,ym,zm,dx,dy,dz,ipot)

  use mod_ham_dat, only: Hmat
 
  implicit none

  integer, parameter :: nD=3

  integer,          intent(in)    :: n
  integer,          intent(in)    :: nx,ny,nz
  integer,          intent(in)    :: ipot
  double precision, intent(in)    :: xm,ym,zm
  double precision, intent(in)    :: dx,dy,dz

  integer :: ig
  integer :: ix,iy,iz
  integer :: ind(3)
  double precision :: xyz(nD)
  double precision :: Vij

  write(6,*) "build_Vpot_3D_DVR",nx,ny,nz
  ig=0
  xyz(1)=xm-dx
  do ix=1,nx
    ind(1)=ix
    xyz(1)=xyz(1)+dx
    xyz(2)=ym-dy
    do iy=1,ny
      ind(2)=iy
      xyz(2)=xyz(2)+dz
      xyz(3)=zm-dz
      do iz=1,nz
        ind(3)=iz
        xyz(3)=xyz(3)+dz
        ig=ig+1
        select case(ipot)
          case(1)
            call eval_pot_poly(nD,xyz(1),Vij)
          case(2:3)
            call eval_pot_grid(nD,ind,Vij)
          case(4)
            call potproc(nD,xyz(1),Vij)
        end select
        Hmat(ig,ig)=Hmat(ig,ig)+Vij
      enddo
    enddo
  enddo
  return

end subroutine

subroutine normalize_dvr_wfu(ng,wf,dt)

  implicit none

  integer,          intent(in)    :: ng
  double precision, intent(inout) :: wf(ng)
  double precision, intent(in)    :: dt

  integer :: ig

  double precision :: nrm

  nrm=0.d0
  do ig=1,ng
    nrm = nrm + wf(ig)*wf(ig)*dt
  enddo
  nrm = 1.d0/sqrt(nrm)
  call dscal(ng,nrm,wf,1)
  return

end subroutine

