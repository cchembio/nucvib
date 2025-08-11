module mod_memory

  implicit none

  interface malloc
      ! NAMING: allocate_DIMENSION_VALTYPE_INDTYPE
      module procedure allocate_1d_i4b_i4b
      module procedure allocate_2d_i4b_i4b
      module procedure allocate_3d_i4b_i4b
      module procedure allocate_4d_i4b_i4b
      module procedure allocate_1d_dp_i4b
      module procedure allocate_2d_dp_i4b
      module procedure allocate_3d_dp_i4b
      module procedure allocate_4d_dp_i4b
  end interface malloc  

  double precision :: mem_tot
  double precision :: mem_loc
  double precision :: mem_frm
  integer :: ikMGT
  character(len=2), dimension(5) :: cmem_un=(/' B','kB','MB','GB','TB'/)

contains

  subroutine reset_mem()

    implicit none

    mem_loc=0.d0
    mem_tot=0.d0
    return

  end subroutine

  subroutine allocate_1d_i4b_i4b(array,n,nam)

    implicit none
   
    integer, allocatable, intent(inout) :: array(:)
    integer,              intent(in)    :: n
    character(len=*),     intent(in)    :: nam
    
    integer :: istat
    logical :: lalloc

    ! CHECK FOR ALLOCATION
    lalloc=allocated(array)
    if(lalloc) then
      deallocate(array,stat=istat)
      if(istat.ne.0) call merror(istat,nam)
    endif
    allocate(array(n),stat=istat)
    if(istat.ne.0) call merror(istat,nam)
    mem_loc=mem_loc+4.d0*dble(n)
    return

  end subroutine

  subroutine allocate_2d_i4b_i4b(array,n,m,nam)

    implicit none
   
    integer, allocatable, intent(inout) :: array(:,:)
    integer,              intent(in)    :: n,m
    character(len=*),     intent(in)    :: nam
    
    integer :: istat
    logical :: lalloc

    ! CHECK FOR ALLOCATION
    lalloc=allocated(array)
    if(lalloc) then
      deallocate(array,stat=istat)
      if(istat.ne.0) call merror(istat,nam)
    endif
    allocate(array(n,m),stat=istat)
    if(istat.ne.0) call merror(istat,nam)
    mem_loc=mem_loc+4.d0*dble(n*m)
    return

  end subroutine

  subroutine allocate_3d_i4b_i4b(array,n,m,l,nam)

    implicit none
   
    integer, allocatable, intent(inout) :: array(:,:,:)
    integer,              intent(in)    :: n,m,l
    character(len=*),     intent(in)    :: nam
    
    integer :: istat
    logical :: lalloc

    ! CHECK FOR ALLOCATION
    lalloc=allocated(array)
    if(lalloc) then
      deallocate(array,stat=istat)
      if(istat.ne.0) call merror(istat,nam)
    endif
    allocate(array(n,m,l),stat=istat)
    if(istat.ne.0) call merror(istat,nam)
    mem_loc=mem_loc+4.d0*dble(n*m*l)
    return

  end subroutine

  subroutine allocate_4d_i4b_i4b(array,n,m,l,k,nam)

    implicit none
   
    integer, allocatable, intent(inout) :: array(:,:,:,:)
    integer,              intent(in)    :: n,m,l,k
    character(len=*),     intent(in)    :: nam
    
    integer :: istat
    logical :: lalloc

    ! CHECK FOR ALLOCATION
    lalloc=allocated(array)
    if(lalloc) then
      deallocate(array,stat=istat)
      if(istat.ne.0) call merror(istat,nam)
    endif
    allocate(array(n,m,l,k),stat=istat)
    if(istat.ne.0) call merror(istat,nam)
    mem_loc=mem_loc+4.d0*dble(n*m*l*k)
    return

  end subroutine

  subroutine allocate_1d_dp_i4b(array,n,nam)

    implicit none
   
    double precision, allocatable, intent(inout) :: array(:)
    integer,                       intent(in)    :: n
    character(len=*),              intent(in)    :: nam
    
    integer :: istat
    logical :: lalloc

    ! CHECK FOR ALLOCATION
    lalloc=allocated(array)
    if(lalloc) then
      deallocate(array,stat=istat)
      if(istat.ne.0) call merror(istat,nam)
    endif
    allocate(array(n),stat=istat)
    if(istat.ne.0) call merror(istat,nam)
    mem_loc=mem_loc+8.d0*dble(n)
    return

  end subroutine

  subroutine allocate_2d_dp_i4b(array,n,m,nam)

    implicit none
   
    double precision, allocatable, intent(inout) :: array(:,:)
    integer,                       intent(in)    :: n,m
    character(len=*),              intent(in)    :: nam
    
    integer :: istat
    logical :: lalloc

    ! CHECK FOR ALLOCATION
    lalloc=allocated(array)
    if(lalloc) then
      deallocate(array,stat=istat)
      if(istat.ne.0) call merror(istat,nam)
    endif
    allocate(array(n,m),stat=istat)
    if(istat.ne.0) call merror(istat,nam)
    mem_loc=mem_loc+8.d0*dble(n*m)
    return

  end subroutine

  subroutine allocate_3d_dp_i4b(array,n,m,l,nam)

    implicit none
   
    double precision, allocatable, intent(inout) :: array(:,:,:)
    integer,                       intent(in)    :: n,m,l
    character(len=*),              intent(in)    :: nam
    
    integer :: istat
    logical :: lalloc

    ! CHECK FOR ALLOCATION
    lalloc=allocated(array)
    if(lalloc) then
      deallocate(array,stat=istat)
      if(istat.ne.0) call merror(istat,nam)
    endif
    allocate(array(n,m,l),stat=istat)
    if(istat.ne.0) call merror(istat,nam)
    mem_loc=mem_loc+8.d0*dble(n*m*l)
    return

  end subroutine

  subroutine allocate_4d_dp_i4b(array,n,m,l,k,nam)

    implicit none
   
    double precision, allocatable, intent(inout) :: array(:,:,:,:)
    integer,                       intent(in)    :: n,m,l,k
    character(len=*),              intent(in)    :: nam
    
    integer :: istat
    logical :: lalloc

    ! CHECK FOR ALLOCATION
    lalloc=allocated(array)
    if(lalloc) then
      deallocate(array,stat=istat)
      if(istat.ne.0) call merror(istat,nam)
    endif
    allocate(array(n,m,l,k),stat=istat)
    if(istat.ne.0) call merror(istat,nam)
    mem_loc=mem_loc+8.d0*dble(n*m*l*k)
    return

  end subroutine

  subroutine merror(ifehl,nam)
    
    implicit none
    
    integer,          intent(in) :: ifehl
    character(len=*), intent(in) :: nam
  
    write(6,'("ALLOCATION ERROR ",A," ISTAT=",I10)') trim(nam),ifehl
    call nvibterminate(ifehl)

  end subroutine

  subroutine mem_report(cblck)

    implicit none

    character(len=*), intent(in) :: cblck

    write(6,'(/1x,A12,/1x,12("-"),/1x)') "MEMORY USAGE"
    call memory_format(mem_loc)
    write(6,'(1x,"NEW ALLOCATION: ",F7.2,1x,A2," IN BLOCK: ",A)') mem_frm,cmem_un(ikMGT),trim(cblck)
    mem_tot=mem_tot+mem_loc
    call memory_format(mem_tot)
    write(6,'(1x,"  TOTAL MEMORY: ",F7.2,1x,A2)') mem_frm,cmem_un(ikMGT)
    call flush(6)
    mem_loc=0.d0

  end subroutine

  subroutine memory_format(mem)

    implicit none

    double precision, intent(in) :: mem

    ikMGT=1
    do while(mem/(1024.d0**ikmGT).gt.1.d0)
      ikMGT=ikMGT+1
    enddo
    mem_frm=mem/(1024.d0**(ikMGT-1))
    return

  end subroutine

end module
