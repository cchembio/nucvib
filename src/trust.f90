module mod_trust_region
  
  implicit none

  double precision, allocatable, dimension(:,:) :: xfit
  double precision, allocatable, dimension(:,:) :: qfit
  integer,          allocatable, dimension(:,:) :: nfit

contains

  subroutine get_trust_region(nD)
 
    implicit none
  
    integer, intent(in) :: nD

    integer :: iD
  
    allocate(xfit(2,nD))
    do iD = 1, nD
      read(5,*) xfit(1:2,iD)
    enddo
  
  end subroutine
  
  subroutine convert_trust_region_x2q(nD,mass,ylam,qco)

     use mod_tools, only: transpose_sqmat,vmult

     implicit none

     integer,          intent(in) :: nD
     double precision, intent(in) :: mass     
     double precision, intent(in) :: ylam(nD) 
     double precision, intent(in) :: qco(nD,nD)

     integer :: iD,jD,iz,jz
     double precision :: r(nD)
     double precision :: qx(nD)
     double precision :: q(nD)
     double precision :: xlam(nD)
     double precision :: rco(nD,nD)

     ! some setup
     do iD = 1, nD
       xlam(iD)=1.d0/ylam(iD)
     enddo
     rco=qco
     call weigh_matrix(nD,rco,mass,0.5d0)
     call transpose_sqmat(nD,rco)
     ! Transformation
     allocate(qfit(2,nD))
     qfit=0.d0
     do iD = 1, nD
       r=0.d0
       do iz = 1, 2
         r(iD) = xfit(iz,iD)
         call dscal(nD,sqrt(mass),r,1)
         call dgemv('N',nD,nD,1.d0,rco,nD,r,1,0.d0,qx,1)
         call vmult(nD,qx,xlam,q)
         qfit(iz,iD) = sign(1.d0,q(iD))*max(abs(q(iD)),abs(qfit(iz,iD)))
       enddo
     enddo

  end subroutine
  
  subroutine convert_trust_region_q2n(nD,maxmpu,mpu,XQn)

     implicit none

     integer,          intent(in) :: nD
     integer,          intent(in) :: maxmpu
     integer,          intent(in) :: mpu(nD)
     double precision, intent(in) :: XQn(maxmpu,nD)

     integer :: iD,iz,iP
     
     if(allocated(nfit)) return ! quick exit if already done once... 
     allocate(nfit(2,nD))
     nfit=0
     do iD = 1, nD
       iz=1
       do iP = 1, mpu(iD)
         if(XQn(iP,iD).gt.qfit(iz,iD)) then
           nfit(iz,iD) = iP - mod(iz,2)
           iz=iz+1
         endif
         if(iz.eq.3) exit
       enddo
     enddo

  end subroutine

  subroutine report_trust_region(nD)

    implicit none

    integer, intent(in) :: nD

    integer :: iD,iz

    character(len=1), dimension(2) :: cpm=(/'-','+'/)

    write(6,'(/1x,A13,/1x,13("-"))') "TRUST REGIONS"
    write(6,'(/1x,A15/)') "CARTESIAN SPACE"
    do iz = 1, 2
      write(6,'(1x,A1)',advance='NO') cpm(iz)
      do iD = 1, nD
        write(6,'(F10.6)',advance='NO') xfit(iz,iD)
      enddo
      write(6,*)
    enddo
    write(6,'(/1x,A17/)') "NORMAL MODE SPACE"
    do iz = 1, 2
      write(6,'(1x,A1)',advance='NO') cpm(iz)
      do iD = 1, nD
        write(6,'(F10.6)',advance='NO') qfit(iz,iD)
      enddo
      write(6,*)
    enddo
    write(6,'(/1x,A24/)') "GAUSS-HERMITE GRID SPACE"
    do iz = 1, 2
      write(6,'(1x,A1)',advance='NO') cpm(iz)
      do iD = 1, nD
        write(6,'(3x,I4,3x)',advance='NO') nfit(iz,iD)
      enddo
      write(6,*)
    enddo

  end subroutine report_trust_region

end module mod_trust_region
