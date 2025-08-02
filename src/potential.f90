subroutine setup_potential()
 
  use mod_vibctrl,  only: nD,ipot,iprt
  use mod_grid_dat, only: ngi,ng
  use mod_pot_dat,  only: nc
  use mod_trust_region

  implicit none

  character(len=100) :: cfile

  interface
    subroutine alloc_Vgrid(nD,ipot,iprt,ngi,ng)
      integer, intent(in) :: nD
      integer, intent(in) :: ipot
      integer, intent(in) :: iprt
      integer, intent(in), optional :: ngi(nD)
      integer, intent(in), optional :: ng
    end subroutine
  end interface 

  ! init_grid is done for all potential types since it will
  ! be used also for poly-types in combination with grid solvers
  write(6,'(/1x,"================")')
  write(6,'( 1x,"POTENTIAL ENERGY")')
  write(6,'( 1x,"================")')
  call init_grid(nD)
  select case(ipot)
    case(1) ! pre-fitted polynomial potential
      call alloc_Vgrid(nD,ipot,0)
      call setup_pot_poly(nD,iprt) 
      call get_pot_poly(nD)
      call get_trust_region(nD)
    case(2) ! grid based potential from "list"-like file
      read(5,'(A100)') cfile 
      call setup_grid_list(cfile,nD)
      call alloc_Vgrid(nD,ipot,iprt,ngi,ng)
      call get_pot_list(trim(cfile),nD,ng)
      write(6,'(/1x,"POTENTIAL READ FROM FILE: ",A)') trim(cfile)
    case(3) ! grid based potential from "cube"-like file
      read(5,'(A100)') cfile 
      call setup_grid_cube(cfile,nD)
      call alloc_Vgrid(nD,ipot,iprt,ngi,ng)
      call get_pot_cube(trim(cfile),nD,ng)
      write(6,'(/1x,"POTENTIAL READ FROM FILE: ",A)') trim(cfile)
    case(4) ! user defined potential in potproc
      nc=1
      write(6,'(/1x,"USER DEFINED POTENTIAL ROUTINE")')
      call alloc_Vgrid(nD,ipot,0)
      call setup_pot_poly(nD,iprt) 
  end select
  return

end subroutine

subroutine alloc_Vgrid(nD,ipot,iprt,ngi,ng)

  use mod_memory
  use mod_pot_dat

  implicit none

  integer, intent(in) :: nD
  integer, intent(in) :: ipot
  integer, intent(in) :: iprt
  integer, intent(in), optional :: ngi(nD)
  integer, intent(in), optional :: ng

  select case(ipot)
    case(1) ! polynomial potential (grid and Vgrid not referenced, dummy alloc)
      call malloc(grid,1,1,1,"GRID")
      call malloc(Vgrid,1,"Vgrid")
    case(2:3) ! List and cube based potentials
      select case(nD)
        case(1) 
          call malloc(grid,ngi(1),1,1,"GRID")
        case(2) 
          call malloc(grid,ngi(1),ngi(2),1,"GRID")
        case(3) 
          call malloc(grid,ngi(1),ngi(2),ngi(3),"GRID")
      end select
      call malloc(Vgrid,ng,"Vgrid")
    case(4) ! user defined potential (grid and Vgrid not referenced, dummy alloc)
      call malloc(grid,1,1,1,"GRID")
      call malloc(Vgrid,1,"Vgrid")
  end select
  if(iprt.ne.0) call mem_report("POTGRID")
  return

end subroutine

subroutine setup_pot_poly(nD,iprt) 

  use mod_memory
  use mod_vibctrl, only: ipot
  use mod_pot_dat

  implicit none

  integer, intent(in) :: nD
  integer, intent(in) :: iprt
 
  call malloc(sym,nD,"SYM")
  sym=0   
  call malloc(maxpot,nD,"MAXPOT")
  maxpot=0
  if(ipot.eq.4) maxpot=8
  call malloc(pot,nd,nc,"POT")
  call malloc(cv,nc,"Cv")
  if(iprt.ne.0) call mem_report("POTPOLY")

end subroutine

subroutine get_pot_poly(nD)

  use mod_pot_dat

  implicit none

  integer, intent(in) :: nD

  integer :: ic,iD,iz
  integer, dimension(nD) :: ip
  double precision :: c

  do ic=1,nc
    read(5,*) c,ip
    cv(ic)=c
    do iD=1,nD
      pot(iD,ic)=ip(iD)
      if(ip(iD).gt.maxpot(iD)) maxpot(iD)=ip(iD)
    enddo
    if(sum(ip).eq.0) Eref=c
  enddo
! do iD = 1, nD
!   read(5,*) (xfit(iz,iD),iz=1,2)
! enddo
  write(6,'(/1x,"POLYNOMIAL EXPANSION"/)')
  do ic = 1, nc
    write(6,'(1x,I5,":")',advance='NO') ic
    do iD =1, nD
      write(6,'(I3)',advance='NO') pot(iD,ic)
    enddo
    write(6,'(F17.12)',advance='NO') cv(ic)
    write(6,*)
  enddo
  return 

end subroutine

subroutine get_pot_list(cfile,nD,Ng)

  use mod_pot_dat

  implicit none

  character(len=*), intent(in)                      :: cfile
  integer,          intent(in)                      :: nD
  integer,          intent(in)                      :: Ng

  integer               :: ig
  integer, dimension(3) :: ind

  double precision, dimension(nD) :: cor
  double precision                :: en

  open(unit=11,file=trim(cfile),status='OLD')
  do ig=1,ng
    read(11,*) cor,en
    call convert_cor2ind(nD,cor,ind)
    grid(ind(1),ind(2),ind(3))=ig
    Vgrid(ig)=en
  enddo
  close(unit=11)
  return

end subroutine

subroutine get_pot_cube(cfile,nD,Ng)

  use mod_pot_dat

  implicit none

  character(len=*), intent(in)                      :: cfile
  integer,          intent(in)                      :: nD
  integer,          intent(in)                      :: Ng

  return

end subroutine

subroutine eval_pot_poly(nD,coord,V)

  use mod_pot_dat

  implicit none

  integer,          intent(in)    :: nD
  double precision, intent(in)    :: coord(nD)
  double precision, intent(inout) :: V

  integer :: ic,iD
  double precision :: Vterm

  V=0.d0
  do ic=1,nc
    Vterm=cv(ic)
    do iD=1,nD 
      Vterm=Vterm*coord(iD)**pot(iD,ic)
    enddo
    V=V+Vterm
  enddo
  return

end subroutine

subroutine eval_pot_grid(nD,ind,V)

  use mod_pot_dat

  implicit none

  integer,                    intent(in)    :: nD
  integer,                    intent(in)    :: ind(nD)
  double precision,           intent(inout) :: V
! double precision, optional, intent(inout) :: coord(nD)

  integer :: ip

! if(present(coord)) call convert_cor2ind(nD,coord,ind)
  ip = grid(ind(1),ind(2),ind(3))
  V = Vgrid(ip)
  return

end subroutine

subroutine stash_potential(nD)
 
  use mod_pot_dat

  implicit none

  integer, intent(in) :: nD
  
  integer :: ic

  ncr=nc
  allocate(cvr(ncr))
  allocate(potr(nD,ncr))
  do ic=1,ncr
    cvr(ic)=cv(ic)
    potr(1:nD,ic)=pot(1:nD,ic)
  enddo
  deallocate(cv,pot)
  return

end subroutine 

subroutine pop_potential(nD)
 
  use mod_pot_dat

  implicit none

  integer, intent(in) :: nD

  integer :: ic

  deallocate(cv,pot)
  nc=ncr
  allocate(cv(nc))
  allocate(pot(nD,nc))
  do ic=1,nc
    cv(ic)=cvr(ic)
    pot(1:nD,ic)=potr(1:nD,ic)
  enddo
  deallocate(cvr,potr)
  return

end subroutine 
