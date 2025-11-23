program NucInp

  implicit none

  integer, parameter :: iunit=10
  integer, parameter :: ounit=11
  character(len=4), parameter, dimension(3) :: cpot_type=(/'POLY','GRID','PROC'/)
  character(len=3), parameter, dimension(2) :: csolv_type=(/'FBR','DVR'/)

  character(len=:), allocatable :: cfile
  character(len=:), allocatable :: cstep
  character(len=:), allocatable :: crootd
  character(len=200) :: cbuf
  integer :: iloc_block
  integer :: istat
  character(len=100) :: errmsg
  integer :: istep
  
  ! variables that will be used by both FIT and VIB
  integer :: titlen
  character(len=:), allocatable :: ctitel
  integer :: inofit
  integer :: nD
  integer :: inc,nc
  integer :: iprint
  ! FIT Block specific data
  integer :: np
  double precision, allocatable :: v(:),coord(:,:)
  integer :: iref
  double precision, allocatable :: ref(:)
  integer :: iscal
  double precision, allocatable :: scal(:)
  double precision :: ecut
  integer :: isym 
  integer, allocatable :: sym(:)
  ! VIB Block specific data
  double precision :: mass
  character(len=20) :: cmass
  integer :: ipot_type
  character(len=:), allocatable :: csolver
  integer :: isolver
  character(len=:), allocatable :: cdiag
  integer :: idiag
  integer :: neig
  integer :: iener
  integer :: inucopt
  character(len=:), allocatable :: cpot
  double precision, allocatable :: coeff(:)
  integer,          allocatable :: ipot(:,:)
  double precision, allocatable :: xfit(:,:)
  integer,          allocatable :: nfu(:),mpu(:)
  double precision, allocatable :: nmscale(:)
  integer,          allocatable :: ng(:)
  double precision, allocatable :: grid(:,:)
  integer :: autobas_target,autobas_conv
  integer :: autogrd_target,autogrd_conv
  integer :: ndens
  integer,          allocatable :: ng_dens(:)
  double precision, allocatable :: grid_dens(:,:)
  double precision, allocatable :: dir_dens(:)
  integer :: nat
  character(len=:), allocatable, dimension(:) :: cgeom
  integer,          allocatable :: states(:)
  integer :: iconst
  double precision, allocatable :: const(:)
  integer :: ipatch

  call initialize()
  call get_arg(1,cfile)
  call get_arg(2,cstep)
  call get_arg(3,crootd)
  open(unit=iunit,file=cfile,status='OLD')
  call find_line('*** TITEL',iloc_block,istat)
  call set_titel(istat)
  inofit=1
  iloc_block=-iloc_block
  call reset_head(iunit,iloc_block)
  call find_line('*** FIT',iloc_block,istat)
  if(istat.eq.0) inofit=0
  if(inofit.eq.1.and.cstep=="1") cstep="0"
  select case(cstep)
    case("1")
      call read_block_fit()
      call build_fit_input()
    case("2") ! generate NucVib input
      if(inofit.eq.0) then
        iloc_block=-iloc_block
      else
        iloc_block=-1
      endif
      call reset_head(iunit,iloc_block)
      call find_line('*** VIB',iloc_block,istat)
      call chk_required_block(istat,'*** VIB')
      call read_block_vib()
      call build_vib_input()
  end select
  close(unit=iunit)
  call exit(0)
  
contains

  subroutine initialize()
  
    implicit none

    nD=0
    nc=0
    np=0
    iref=0
    iscal=0
    ecut=0.0d0
    isym=0
    ipatch=1
    iconst=0
    iprint=0.d0
    autobas_target=0
    autobas_conv=0
    autogrd_target=0
    autogrd_conv=0
  
  end subroutine

  subroutine get_arg(idx,arg)
    implicit none
    integer, intent(in) :: idx
    character(len=:), allocatable, intent(inout) :: arg
    integer :: arglen
    call GET_COMMAND_ARGUMENT(idx,length=arglen)
    allocate(character(arglen) :: arg)
    call GET_COMMAND_ARGUMENT(idx,value=arg)
  end subroutine

  function upper(s1)  result (s2)
    character(len=*)       :: s1
    character(len=len(s1)) :: s2
    character              :: ch
    integer,     parameter :: duc = ichar('A') - ichar('a')
    integer                :: i

  s2=''
  do i = 1, len(s1)
    ch = s1(i:i)
    if (ch >= 'a' .AND. ch <= 'z') ch = char(ichar(ch)+duc)
    s2(i:i) = ch
  end do
  end function upper

  subroutine find_line(cblock,iloc,iline)

    implicit none

    character(len=*), intent(in) :: cblock
    integer, intent(out)   :: iline
    integer, intent(inout) :: iloc
    character(len=:), allocatable :: check
    integer :: ilen,jlen
    integer :: ilev,jlev
    integer :: jstat
    integer :: i
 
    iline=0
    ! First we count the number of leading asterisks in target
    ilen=len_trim(cblock)
    ilev=0
    do i=1,ilen
      if(cblock(i:i) == '*') ilev=ilev+1
    end do
    ! Now we search 
    allocate(character(len=ilen) :: check)
    do
      read(iunit,'(A200)',iostat=jstat,iomsg=errmsg) cbuf
      if(jstat.ne.0) then ! EOF protection
        iline=jstat
        exit
      endif
      check = upper(cbuf(1:ilen))
      iline=iline+1
      ! Are we still inside the current Block?
      jlev=0
      do i=1,ilen
        if(check(i:i) == '*') jlev=jlev+1
      enddo
      if(jlev.gt.ilev) then
        deallocate(check)
        return
      endif
      ! Have we found what we were looking for?
      if(check(1:ilen) == trim(cblock)) then
        iloc=iloc+iline
        iline=0
        deallocate(check)
        exit
      endif
      deallocate(check)
    enddo

  end subroutine 

  subroutine reset_head(iun,iloc)

    implicit none

    integer, intent(in)    :: iun
    integer, intent(inout) :: iloc
    integer :: i

    rewind(unit=iun,iostat=istat)
    if(istat.ne.0) then
      write(0,'(1x,A,I6,A,A)') "ERROR REWINDING: ",istat," MSG: ",errmsg
      call exit(istat)
    endif
    if(iloc.lt.0) then
      iloc=0
      return
    endif
    i=0
    do
      read(iun,'(A200)',iostat=istat,iomsg=errmsg) cbuf
      if(istat.ne.0) then
        write(0,'(1x,A,I6,A,A)') "ERROR SKIPPING AHEAD: ",istat," MSG: ",errmsg
        call exit(istat)
      endif
      i=i+1
      if(i.eq.iloc) exit
    enddo

  end subroutine 

  subroutine chk_required_block(ichk,cblock)
  
    implicit none

    integer, intent(in) :: ichk
    character(len=*), intent(in) :: cblock
    
    if(ichk.eq.0) return
    write(0,'(1x,A,A)') '!!! ERROR !!! Missing block in the input! BLOCK: ',cblock
    call exit(1) 
 
  end subroutine

  subroutine set_titel(ichk)

    implicit none

    integer, intent(in) :: ichk

    if(ichk.eq.0) then
      read(iunit,'(A200)') cbuf
      titlen=len_trim(cbuf)+8
      allocate(character(len=titlen) :: ctitel)
      write(ctitel,'("***",1x,A,1x,"***")') trim(cbuf)
    else
      titlen=3
      allocate(character(len=titlen) :: ctitel)
      write(ctitel,'("***")')
    endif

  end subroutine

  subroutine count_datavals(line,icnt,ierr)

    implicit none

    character(len=*), intent(in) :: line
    integer, intent(out) :: icnt
    integer, intent(out) :: ierr

    character(len=len_trim(line)) :: str
    integer :: n

    ierr=0
    icnt = 0
    str = trim(adjustl(line))
    do
      n = index(str,' ')
      if(n.eq.0.or.len_trim(str).eq.0) exit 
      str = adjustl(str(n+1:))
      if(len_trim(str) > 0) icnt = icnt + 1
    end do
    if(icnt.eq.0.and.len_trim(str).eq.0) ierr=1

  end subroutine

  subroutine count_float(line,count,ierr)

    implicit none

    character(len=*), intent(in) :: line
    integer, intent(out) :: count
    integer, intent(out) :: ierr

    character(len=len_trim(line)) :: temp_str
    integer :: n,i,j
    double precision :: float_val

    count = 0
    n = len_trim(line)
    i = 1
    do while (i <= n)
      j = 1
      temp_str = ""
      do while (i <= n .and. line(i:i) /= ' ')
        temp_str(j:j) = line(i:i)
        j = j + 1
        i = i + 1
      end do
  
      if (len_trim(temp_str) > 0) then
         read(temp_str, *, iostat=ierr) float_val
         if (ierr == 0) then
           count = count + 1
         else
           print *, "Invalid float value:", temp_str
           ierr=count+1
           return
         end if
      end if
  
      if (i <= n .and. line(i:i) == ' ') i = i + 1
    end do
    ierr=0

  end subroutine
  
  subroutine read_int_data(cname,n,idat)

    implicit none

    character(len=*), intent(in) :: cname
    integer, intent(in) :: n
    integer, allocatable, intent(inout) :: idat(:)
    
    integer :: i
  
    if(allocated(idat)) deallocate(idat) 
    allocate(idat(n))
    read(iunit,*,iostat=istat) (idat(i),i=1,n)
    if(istat.ne.0) then
      write(0,*) "!!! ERROR !!! While reading ",trim(cname),"."
      write(0,*) "              Integer input required!"
      CALL EXIT(istat)
    endif

  end subroutine
  
  subroutine read_int_val(cname,ival)

    implicit none

    character(len=*), intent(in) :: cname
    integer, intent(inout) :: ival
  
    read(iunit,*,iostat=istat) ival
    if(istat.ne.0) then
      write(0,*) "!!! ERROR !!! While reading ",trim(cname),"."
      write(0,*) "              Integer input required!"
      CALL EXIT(istat)
    endif

  end subroutine
  
  subroutine read_dp_data(cname,n,ddat)

    implicit none

    character(len=*), intent(in) :: cname
    integer, intent(in) :: n
    double precision, allocatable, intent(inout) :: ddat(:)
    
    integer :: i
  
    if(allocated(ddat)) deallocate(ddat) 
    allocate(ddat(n))
    read(iunit,*,iostat=istat) (ddat(i),i=1,n)
    if(istat.ne.0) then
      write(0,*) "!!! ERROR !!! While reading ",trim(cname),"."
      write(0,*) "              Float input required!"
      CALL EXIT(istat)
    endif
  end subroutine
  
  subroutine read_dp_val(cname,dval)

    implicit none

    character(len=*), intent(in) :: cname
    double precision, intent(inout) :: dval
  
    read(iunit,*,iostat=istat) dval
    if(istat.ne.0) then
      write(0,*) "!!! ERROR !!! While reading ",trim(cname),"."
      write(0,*) "              Float input required!"
      CALL EXIT(istat)
    endif

  end subroutine

  subroutine read_block_fit()

    implicit none

    integer :: iloc_section

    iloc_section=iloc_block 
    ! first we locate the potential subblock
    call find_line('** POTENTIAL',iloc_section,istat)
    call chk_required_block(istat,'** POTENTIAL') ! this is a necessary section
    call read_fit_section_potential(iloc_section)
    !
    ! The following sections are optional and if not set, defaults will be used
    call reset_head(iunit,iloc_block)
    iloc_section=iloc_block 
    call find_line('** REFERENCE',iloc_section,istat)
    if(istat.eq.0) then
      iref=1
      call read_dp_data('REFERENCE',nD,ref)
    end if
    !
    call reset_head(iunit,iloc_block)
    iloc_section=iloc_block 
    call find_line('** SCALING',iloc_section,istat)
    if(istat.eq.0) then
      iscal=1
      call read_dp_data('SCALING',nD,scal)
    end if
    !
    call reset_head(iunit,iloc_block)
    iloc_section=iloc_block 
    call find_line('** CUTOFF',iloc_section,istat)
    if(istat.eq.0)  call read_dp_val('CUTOFF',ecut)
    !
    call reset_head(iunit,iloc_block)
    call find_line('** SYMMETRY',iloc_section,istat)
    if(istat.eq.0) then
      isym=1
      call read_int_data('SYMMETRY',nD,sym)
    end if
    !
    call reset_head(iunit,iloc_block)
    iloc_section=iloc_block 
    call find_line('** PRINT',iloc_section,istat)
    if(istat.eq.0) call read_int_val('PRINT',iprint)

  end subroutine

  subroutine read_fit_section_potential(ihead)

    implicit none

    integer, intent(in) :: ihead ! in case we need to roll back the input to the
                                 ! beginning of the POTENTIAL section
    integer :: ihead_loc
    integer :: iloc_opt
    integer :: iun_pot,istat
    integer :: iD,ip

    ihead_loc=ihead
    ! check if a block POTDATA exists and if it does, read the potential
    call find_line('* POTDATA',iloc_opt,istat)
    call chk_required_block(istat,'* POTDATA')
    call read_potdata(iloc_opt) 
    ! Now we can check for optional field COUPLING which modifies the nc
    ! variable (overwrites value determined in POTDATA section)
    call reset_head(iunit,ihead_loc)
    call find_line('* COUPLING',iloc_opt,istat)
    if(istat.eq.0) then
      call read_int_val('COUPLING',inc)
      nc=-min(min(min(abs(nc),abs(inc)),nD),3)
    endif

  end subroutine

  subroutine read_potdata(ihead)

    implicit none

    integer, intent(in) :: ihead ! in case we need to roll back the input to the
                                 ! beginning of the POTDATA section
    character(len=:), allocatable :: cpotdat
    integer :: datlen
    integer :: ihead_loc
    integer :: iun_pot
    integer :: iD,ip
   
    ihead_loc=ihead 
    ! here we open a file named cpotdat and read its content 
    ! as our PES data 
    read(iunit,'(A200)') cbuf
    datlen=len(trim(adjustl(cbuf)))
    allocate(character(len=datlen) :: cpotdat)
    cpotdat=trim(adjustl(cbuf))
    ! check if cpotdat is an absolute path
    if(cpotdat(1:1).ne."/") then
      deallocate(cpotdat)
      datlen=len_trim(cbuf)+len_trim(crootd)+1
      allocate(character(len=datlen) :: cpotdat)
      write(cpotdat,'(A,"/",A)') trim(crootd),trim(adjustl(cbuf))
    endif
    open(newunit=iun_pot,file=cpotdat,status='OLD',iostat=istat)
    if(istat.ne.0) then
      write(0,'(1x,A,A)') "!!! ERROR !!! Could not open POTDATA: ",cpotdat
      call exit(istat)
    endif
    ! We need to check how many dimensions we are dealing with.
    ! We require the potdat file to be formatted as follows:
    ! x1 y1 y1 ... xn yn zn energy  (where xi,yi,zi are the x,y,z coords of moving atom i
    read(iun_pot,'(A200)') cbuf
    call count_datavals(cbuf,nD,istat)
    if(istat.ne.0) then
      print *,"!!! ERROR !!! While reading POTDATA."
      call exit(1)
    endif
    nc=-min(nD,3) ! by default either full coupling (nD<=3) or at max 3D terms are assumed
    ! determine the number of lines in file 
    np=1
    do 
      read(iun_pot,'(A200)',IOSTAT=istat) cbuf
      if(istat.ne.0) exit
      np=np+1
    enddo
    allocate(v(np),coord(nD,np))
    ! rewind and start reading the actual values for coordinates and energy
    ! the rewinding is different for POTDAT files and inserted data
    if(iun_pot.ne.iunit) then
      rewind(iun_pot)
    else
      call reset_head(iunit,ihead_loc)
    endif
    do ip=1,np
      read(iun_pot,*) (coord(iD,ip),iD=1,nD),v(ip)
    enddo
    if(iun_pot.ne.iunit) close(iun_pot) ! only for external files
    
  end subroutine

  subroutine build_fit_input()

    implicit none

    integer :: iD,iP

    open(unit=ounit,file='fit.inp',status='REPLACE')
    write(ounit,'(A)') trim(adjustl(ctitel))
    write(ounit,'(7F10.0)') dble(nd),dble(np),dble(nc),dble(iref), &
                            dble(iscal),ecut,dble(iprint)
    if(isym.eq.1) then
      write(ounit,'(10F10.0)') (dble(sym(iD)),iD=1,nD)
    else
      do iD=1,nD
        write(ounit,'(F10.0)',advance='NO') 0.d0
      end do
      write(ounit,*)
    endif 
    if(iref.eq.1) write(ounit,'(10F10.0)') (ref(iD),iD=1,nD)
    if(iscal.eq.1) write(ounit,'(10F10.0)') (scal(iD),iD=1,nD)
    do ip=1,np
      do iD=1,nD
        write(ounit,'(F10.6)',advance='NO') coord(iD,iP)
      end do
      write(ounit,'(F16.10,F10.4)') v(iP),1.0d0
    enddo
    close(unit=ounit)

  end subroutine

  subroutine read_block_vib()

    implicit none

    integer :: info
    integer :: iloc_section
    double precision :: val

    iloc_section=iloc_block 
    call find_line('** POTENTIAL',iloc_section,istat)
    call chk_required_block(istat,'** POTENTIAL')
    call read_vib_section_potential(iloc_section)
    ! now we know for certain how many dimensions we are handling so we can
    ! allocate nfu and mpu for potentially FBR as well as the grid def
    if(nD.eq.0) then
      write(0,*) "!!! ERROR !!! Dimensionality not set correctl in VIB."
      write(0,*) "              Programming error, pleas contact maintainer."
      call exit(1)
    endif
    allocate(nfu(nD),mpu(nD),nmscale(nD))
    nmscale=1.d0
    allocate(grid(2,nD),ng(nD))
    !
    call reset_head(iunit,iloc_block)
    iloc_section=iloc_block 
    call find_line('** MASS',iloc_section,istat)
    if(istat.eq.0) then
      call read_dp_val('MASS',mass)
    else
      ! use default mass for Hydrogen atom
      write(0,'(1x,A)') "!!! NOTE !!! No particle mass provided."
      write(0,'(1x,A)') "             Using default value corresponding to Hydrogen atom."
      mass=1.00782503207d0
    endif
    !
    call reset_head(iunit,iloc_block)
    iloc_section=iloc_block 
    call find_line('** SOLVER',iloc_section,istat)
    call read_vib_section_solver(istat)
    !
    call reset_head(iunit,iloc_block)
    iloc_section=iloc_block 
    call find_line('** VIBSTATES',iloc_section,istat)
    if(istat.eq.0) then
      call read_int_val('VIBSTATES',neig)
    else
      write(0,'(1x,A)') "!!! NOTE !!! No number of vibrational states set."
      write(0,'(1x,A)') "             Using default of 1 (= vibrational ground state only)."
      neig=1
    endif
    !
    call reset_head(iunit,iloc_block)
    iloc_section=iloc_block 
    call find_line('** CONSTRAINT',iloc_section,istat)
    if(istat.eq.0.and.isolver.eq.1) then
      iconst=1
      call read_dp_data('CONSTRAINT',nD,const)
      if(neig.gt.1) then
        write(0,'(1x,A)') "!!! NOTE !!! CONSTRAINT calculation only possible for vibrational ground state."
        write(0,'(1x,A)') "             Reset VIBSTATES to 1."
        neig=1
      endif
    else if(istat.eq.0) then
      write(0,'(1x,A)') "!!! ERROR !!! CONSTRAINT calculation only possible with FBR solver."
      call exit(1)
    endif
    !
    call reset_head(iunit,iloc_block)
    iloc_section=iloc_block 
    call find_line('** DIAG',iloc_section,istat)
    call read_vib_section_diag(istat)
    !
    call reset_head(iunit,iloc_block)
    iloc_section=iloc_block 
    call find_line('** NOPATCH',iloc_section,istat)
    if(istat.eq.0) ipatch=0
    !
    call reset_head(iunit,iloc_block)
    iloc_section=iloc_block 
    call find_line('** UNITS',iloc_section,istat)
    call read_vib_section_unit(istat)
    !
    call reset_head(iunit,iloc_block)
    if(isolver.eq.1) then 
      iloc_section=iloc_block 
      call find_line('** BASIS',iloc_section,istat)
      if(istat.eq.0) then
        call read_vib_section_basis(iloc_section)
      else if(isolver.eq.1) then ! set defaults
        write(0,'(1x,A)') "!!! NOTE !!! No basis set information provided."
        write(0,'(1x,A)') "             Using automatic basis construction with default settings."
        ! set defaults -> Autobasis targeting 1. overtone with 0.1 cm-1
        nfu=0
        mpu=0
        autobas_target=3 
        autobas_conv=1
      endif 
    else if(isolver.eq.2) then 
      iloc_section=iloc_block 
      call find_line('** GRID',iloc_section,istat)
      if(istat.eq.0) then
        call read_vib_section_grid(iloc_section)
      else if(isolver.eq.2) then ! set defaults
        write(0,'(1x,A)') "!!! NOTE !!! No DVR grid information provided."
        write(0,'(1x,A)') "             Using automatic grid construction with default settings."
        ! set defaults -> Autogrid targeting 1. overtone with 0.1 cm-1
        autogrd_target=3 
        autogrd_conv=1
      endif
    endif
    !
    call reset_head(iunit,iloc_block)
    iloc_section=iloc_block 
    call find_line('** DENSITY',iloc_section,istat)
    if(istat.eq.0) then
      call read_vib_section_dens(iloc_section)
    else
      ndens=0
    endif
    !
    call reset_head(iunit,iloc_block)
    iloc_section=iloc_block 
    call find_line('** PRINT',iloc_section,istat)
    if(istat.eq.0) call read_int_val('PRINT',iprint)

  end subroutine

  subroutine read_vib_section_potential(ihead)
  
    implicit none

    integer, intent(in) :: ihead ! in case we need to roll back the input to the
                                 ! beginning of the POTENTIAL section
    character(len=:), allocatable :: ctype
    integer :: ihead_loc
    integer :: iloc_opt

    ihead_loc=ihead
    iloc_opt=ihead
    call find_line('* TYPE',iloc_opt,istat)
    if(istat.eq.0) then
      read(iunit,'(A200)') cbuf
      allocate(character(len=len_trim(cbuf)) :: ctype)
      ctype=upper(trim(cbuf))
      select case(ctype)
        case("POLY")
          ipot_type=1
        case("GRID")
          ipot_type=2
        case("PROC")
          ipot_type=4
        case default
          write(0,'(1x,A,A)')'!!! ERROR !!! Unrecognized potential type requested! INPUT: ',ctype
          call exit(1)
      end select
    endif
    ! check if a block POTFILE exists and if it does, read the potential
    call reset_head(iunit,ihead_loc)
    iloc_opt=ihead_loc
    call find_line('* FILE',iloc_opt,istat)
    if(ipot_type.ne.4) then
      if(istat.eq.0) then
        call read_potfile(iloc_opt,0)
      else if(ipot_type.eq.2) then
        call chk_required_block(istat,'* FILE')
      else if(ipot_type.eq.1.and.inofit.eq.1) then
        call chk_required_block(istat,'* FILE')
      else 
        ! special case, since we know fit was run before so we can
        ! fetch from nmode.pot
        call read_potfile(iloc_opt,1)
      endif
    endif
    if(nD.ne.0) return
    !
    call reset_head(iunit,ihead_loc)
    iloc_opt=ihead_loc
    call find_line('* DIM',iloc_opt,istat)
    call chk_required_block(istat,'* DIM')
    if(istat.eq.0) call read_int_val('DIM',nD)

  end subroutine

  subroutine read_potfile(ihead,iopt)

    implicit none

    integer, intent(in) :: ihead ! in case we need to roll back the input to the
                                 ! beginning of the POTDATA section
    integer, intent(in) :: iopt  ! default file name to nmode.pot
    integer :: datlen
    integer :: ihead_loc
    integer :: iun_pot
    integer :: iD,ic
   
    ihead_loc=ihead
    ! here we either open a file named cpot
    if(iopt.eq.0) then
      read(iunit,'(A200)') cbuf
      datlen=len_trim(cbuf)
      allocate(character(len=datlen) :: cpot)
      cpot=trim(cbuf)
    else
      datlen=9
      allocate(character(len=datlen) :: cpot)
      cpot='nmode.pot'
    endif
    open(newunit=iun_pot,file=cpot,status='OLD',iostat=istat)
    if(istat.ne.0) then
      write(0,'(1x,A,A)') "!!! ERROR !!! Could not open POTFILE: ",cpot
      call exit(istat)
    endif
    ! We need to check how many dimensions we are dealing with.
    ! We require the potfile to be formatted as follows:
    !
    ! For POLY type potentials
    ! cv i1 i2 i3 ... in  
    ! where the i1,i2,...,in are the exponents of the polynomial
    ! expansion w.r.t. coordinates 1,2,3, etc. so... dimension is the number of
    ! whitespace once stripped down to add max 1 whitespace separators)
    !
    ! For GRID type potentials -> same situation as for FIT block
    ! x1 y1 y1 ... xn yn zn energy  (where xi,yi,zi are the x,y,z coords of moving atom i
    read(iun_pot,'(A200)') cbuf
    call count_datavals(cbuf,nD,istat) 
    if(istat.ne.0) then
      write(0,'(1x,A)') "!!! ERROR !!! While reading POTFILE."
      call exit(1)
    endif
    if(ipot_type.ne.1) return ! only for polynomials we need to read further here
    ! determine the number of lines in file 
    nc=1
    do 
      read(iun_pot,'(A200)',IOSTAT=istat) cbuf
      if(istat.ne.0) exit
      nc=nc+1
    enddo
    allocate(coeff(nc),ipot(nD,nc))
    ! rewind and start reading the actual values for coordinates and energy
    ! the rewinding is different for POTDAT files and inserted data
    if(iun_pot.ne.iunit) then
      rewind(iun_pot)
    else
      call reset_head(iunit,ihead_loc)
    endif
    do ic=1,nc
      read(iun_pot,*) coeff(ic),(ipot(iD,ic),iD=1,nD)
    enddo
    if(iun_pot.ne.iunit) then
      close(iun_pot) ! only for external files#
      open(newunit=iun_pot,file='xfit.dat',STATUS='OLD')
      allocate(xfit(2,nD))
      do iD = 1, nD
        read(iun_pot,*) xfit(:,iD)
      enddo
      close(unit=iun_pot,status='DELETE')
    endif
  end subroutine

  subroutine read_vib_section_solver(ichk)

    implicit none

    integer, intent(in) :: ichk                               
    character(len=:), allocatable :: csolver

    if(ichk.eq.0) then
      read(iunit,*) cbuf
      allocate(character (len=len_trim(cbuf)) :: csolver)
      csolver=upper(trim(cbuf))
      select case(csolver)
        case('FBR') 
          isolver=1
        case('DVR')
          isolver=2
        case default
          write(0,'(1x,A,A)') '!!! ERROR !!! Unrecognized solver requested! INPUT: ',csolver
          call exit(1)
      end select
      ! consolidate
      if(isolver.eq.1.and.ipot_type.eq.2) &
        write(0,'(1x,A,1x,A,A3,1x,A,A4)') '!!! ERROR !!! Solver not compatible with potential!', &
                                          'SOLVER: ',csolv_type(isolver),'POTENTIAL: ',cpot_type(ipot_type)
    else
      select case(ipot_type)
        case(1) ! Poly can be both but default to FBR
          isolver=1
        case(2) ! List only with DVR
          isolver=2
        case(4) ! Proc can be both but default to FBR 
          isolver=1
      end select
    endif

  end subroutine

  subroutine read_vib_section_diag(ichk)

    implicit none

    integer, intent(in) :: ichk                               
    character(len=:), allocatable :: cdiag

    if(ichk.eq.0) then
      read(iunit,*) cbuf
      allocate(character (len=len_trim(cbuf)) :: cdiag)
      cdiag=upper(trim(cbuf))
      select case(cdiag)
        case('DSYEV') 
          idiag=1
        case('DSYEVD') 
          idiag=2
        case('DSYEVR') 
          idiag=3
        case('DSYEVX') 
          idiag=4
        case default
          write(0,'(1x,A,A)') '!!! ERROR !!! Unrecognized diagonalizer requested! INPUT: ',cdiag
          call exit(1)
      end select
    else
      idiag=4 ! use DSYEVX per default
    endif

  end subroutine

  subroutine read_vib_section_unit(ichk)

    implicit none

    integer, intent(in) :: ichk                               
    character(len=:), allocatable :: cunit

    if(ichk.eq.0) then
      read(iunit,*) cbuf
      allocate(character (len=max(2,len_trim(cbuf))) :: cunit)
      cunit=upper(trim(cbuf))
      select case(cunit(1:2))
        case('HA')
          iener=0
        case('CM') 
          iener=1
        case('KC') 
          iener=2
        case('KJ')
          iener=3
        case('EV')
          iener=4
        case default
          write(0,'(1x,A,A)') '!!! ERROR !!! Unrecognized energy unit requested! INPUT: ',cunit
          call exit(1)
      end select
    else
      iener=1 ! use CM-1 per default
    endif

  end subroutine

  subroutine read_vib_section_basis(ihead)
    
    implicit none

    integer, intent(in) :: ihead ! in case we need to roll back the input to the
                                 ! beginning of the BASIS section
    integer :: ihead_loc,iloc_opt,iloc_var
    integer :: jstat
    integer :: iD,ic

    ihead_loc=ihead
    call reset_head(iunit,ihead_loc)
    iloc_opt=ihead_loc
    call find_line('* NFU',iloc_opt,istat)
    if(istat.eq.0) call read_int_data('NFU',nD,nfu)
    ! 
    call reset_head(iunit,ihead_loc)
    iloc_opt=ihead_loc
    call find_line('* MPU',iloc_opt,istat)
    if(istat.eq.0) call read_int_data('MPU',nD,mpu) 
    !
    call reset_head(iunit,ihead_loc)
    iloc_opt=ihead_loc
    call find_line('* AUTOBASIS',iloc_opt,istat)
    if(istat.eq.0) then
      iloc_var=iloc_opt
      call find_line('TARGET',iloc_var,istat)
      if(istat.eq.0) call read_int_val('TARGET',autobas_target)
      call reset_head(iunit,iloc_opt)
      iloc_var=iloc_opt
      call find_line('CONV',iloc_var,jstat)
      if(jstat.eq.0) call read_int_val('CONV',autobas_conv)
      ! fallback to default for unset parameters
      if(autobas_conv.eq.0.and.jstat.ne.0) then
        autobas_conv=1
        write(0,'(1x,A)') "!!! NOTE !!! No CONV for AUTOBAS set."
        write(0,'(1x,A)') "             Using default of 1."
      endif
      if(autobas_target.le.0) then
        autobas_target=3
        write(0,'(1x,A)') "!!! NOTE !!! No TARGET for AUTOBAS set."
        write(0,'(1x,A)') "             Using default of 3 for 1. overtone."
      endif
      nfu=0
      mpu=0
    endif
    !
    call reset_head(iunit,ihead_loc)
    iloc_opt=ihead_loc
    call find_line('* NMSCALE',iloc_opt,istat)
    if(istat.eq.0) call read_dp_data('NMSCALE',nD,nmscale) 
    !

  end subroutine

  subroutine read_vib_section_grid(ihead)
    
    implicit none

    integer, intent(in) :: ihead ! in case we need to roll back the input to the
                                 ! beginning of the BASIS section
    integer :: ihead_loc,iloc_opt,iloc_var
    integer :: jstat
    integer :: iD,ic
    double precision :: swp

    ihead_loc=ihead
    !
    iloc_opt=ihead_loc
    call find_line('* GRID',iloc_opt,istat)
    if(istat.eq.0) then 
      do iD=1,nD
        read(iunit,*,iostat=istat) grid(:,iD)
        if(istat.ne.0) then
          write(0,'(1x,A,I3)') "!!! ERROR !!! While reading GRID spacing for DVRGRID. Coordinate: ",iD
          call exit(1)
        endif
        swp=min(grid(1,iD),grid(2,iD))
        grid(2,iD)=max(grid(1,iD),grid(2,iD))
        grid(1,iD)=swp
      enddo
    endif
    ! 
    call reset_head(iunit,ihead_loc)
    iloc_opt=ihead_loc
    call find_line('* STRIDE',iloc_opt,istat)
    if(istat.eq.0) then 
      read(iunit,*,iostat=istat) ng(:)
      if(istat.ne.0) then
        write(0,*) "!!! ERROR !!! While reading NSTEPS for DVR grid."
        write(0,*) "              Integer input required!"
        call exit(1)
      endif
      if(any(ng.le.0)) then
        write(0,*) "!!! ERROR !!! While reading NSTEPS for DVR grid."
        write(0,*) "              Zero detected for NSTEPS!"
        call exit(1)
      endif
    endif
    !
    call reset_head(iunit,ihead_loc)
    iloc_opt=ihead_loc
    call find_line('* AUTOGRID',iloc_opt,istat)
    if(istat.eq.0) then
      iloc_var=iloc_opt
      call find_line('TARGET',iloc_var,istat)
      if(istat.eq.0) call read_int_val('TARGET',autogrd_target)
      call reset_head(iunit,iloc_opt)
      call find_line('CONV',iloc_var,istat)
      if(istat.eq.0) call read_int_val('CONV',autogrd_conv)
      ! fallback to default for unset parameters
      if(autogrd_conv.eq.0.and.jstat.ne.0) then
        autogrd_conv=1
        write(0,'(1x,A)') "!!! NOTE !!! No CONV for AUTOGRID set."
        write(0,'(1x,A)') "             Using default of 1."
      endif
      if(autogrd_target.le.0) then
        autogrd_target=3
        write(0,'(1x,A)') "!!! NOTE !!! No TARGET for AUTOGRID set."
        write(0,'(1x,A)') "             Using default of 3 for 1. overtone."
      endif
      grid=0.0d0
      ng=0
    endif

  end subroutine

  subroutine read_vib_section_dens(ihead)
  
    implicit none

    integer, intent(in) :: ihead ! in case we need to roll back the input to the
                                 ! beginning of the BASIS section
    integer :: ihead_loc,iloc_opt
    character(len=:), allocatable :: ctmp
    integer :: len_geom
    integer :: jstat
    integer :: iat,iD,ic
    double precision :: swp

    ihead_loc=ihead
    !
    iloc_opt=ihead_loc
    call find_line('* STATES',iloc_opt,istat)
    if(istat.eq.0) then
      read(iunit,'(A200)') cbuf
      call count_datavals(cbuf,ndens,istat) 
      ndens=ndens+1 ! we count whitespace so need to add 1 
      if(istat.ne.0) then
        write(0,*) "!!! ERROR !!! While reading STATES."
        write(0,*) "              Could not determine number of states."
        call exit(1)
      endif
      if(ndens.gt.neig) ndens = neig
      backspace(iunit)
      call read_int_data('STATES',ndens,states)
      do iD=1,ndens
        if(states(iD).gt.neig) states(iD)=0
      enddo
    else ! Default is just ground state
      write(0,'(1x,A)') "!!! NOTE !!! No STATES for density requested."
      write(0,'(1x,A)') "             Using default of vibrational ground state."
      ndens=1
      allocate(states(ndens))
      states(1)=1 
    endif
    ! 
    call reset_head(iunit,ihead_loc)
    iloc_opt=ihead_loc
    call find_line('* GEOMETRY',iloc_opt,istat)
    call chk_required_block(istat,'* GEOMETRY') ! Required block
    read(iunit,*,iostat=istat) nat
    if(istat.ne.0) then
      write(0,*) "!!! ERROR !!! While reading reading number of atoms for GEOMETRY."
      write(0,*) "              Integer input required."
      call exit(1)
    endif
    ! determine longest line in geometry 
    len_geom=0
    do iat=1,nat
      read(iunit,'(A200)') cbuf
      if(len_trim(cbuf).gt.len_geom) len_geom=len_trim(cbuf)
    enddo
    allocate(character(len=len_geom) :: cgeom(nat))
    ! read the geometry
    iloc_opt=iloc_opt+1 ! skip over NAT
    call reset_head(iunit,iloc_opt) ! reset to start of geometry
    do iat=1,nat
      read(iunit,'(A200)') cbuf
      cgeom(iat)=trim(cbuf)
    enddo
    !
    if(isolver.eq.2) return ! DVR already has grid definition at this point
    allocate(grid_dens(2,nD),ng_dens(nD),dir_dens(nD))
    !
    call reset_head(iunit,ihead_loc)
    iloc_opt=ihead_loc
    call find_line('* GRID',iloc_opt,istat)
    if(istat.eq.0) then 
      do iD=1,nD
        read(iunit,*,iostat=istat) grid_dens(:,iD)
        if(istat.ne.0) then
          write(0,'(1x,A,I3)') "!!! ERROR !!! While reading GRID spacing for DENSITY. Coordinate: ",iD
          call exit(1)
        endif
        ! ensure that 1 < 2 in the array
        swp=min(grid_dens(1,iD),grid_dens(2,iD))
        grid_dens(2,iD)=max(grid_dens(1,iD),grid_dens(2,iD))
        grid_dens(1,iD)=swp
      enddo
    else ! use a default grid (which might be inadequate or overkill)
      write(0,'(1x,A)') "!!! NOTE !!! No density grid extension provided."
      write(0,'(1x,A)') "             Using default grid extension."
      do iD=1,nD
        do ic=1,2
          grid_dens(ic,iD)=(-1.d0)**ic
        enddo
      enddo
    endif
    ! 
    call reset_head(iunit,ihead_loc)
    iloc_opt=ihead_loc
    call find_line('* STRIDE',iloc_opt,istat)
    if(istat.eq.0) then 
      read(iunit,*,iostat=istat) ng_dens(:)
      if(istat.ne.0) then
        write(0,'(1x,A)') "!!! ERROR !!! While reading STRIDE for DENSITY grid."
        write(0,'(1x,A)') "              Integer value expected."
        call exit(1)
      endif
    else
      write(0,'(1x,A)') "!!! NOTE !!! No step count for density grid provided."
      write(0,'(1x,A)') "             Using default number of steps per coordinate."
      ng_dens=11
    endif
    !
    call reset_head(iunit,ihead_loc)
    iloc_opt=ihead_loc
    call find_line('* DIRECTION',iloc_opt,istat)
    if(istat.eq.0) then 
      read(iunit,*,iostat=istat) dir_dens(:)
      if(istat.ne.0) then
        write(iunit,'(1x,A)') "!!! ERROR !!! While reading DIRECTION for DENSITY grid."
        call exit(1)
      endif
    else
      dir_dens=1.0d0
    endif

  end subroutine

  subroutine build_vib_input()

    implicit none

    double precision :: dat(8)
    integer :: iat,iD,ic,iP

    open(unit=ounit,file='vib.inp',status='REPLACE')
    ! Titel
    write(ounit,'(A)') trim(adjustl(ctitel))
    ! Form the First card
    dat(1) = dble(nD) + 0.1d0 ! default coordinate type (not yet fully supported, so 
                              ! simply set to default (cartesian displacements) and done.
    select case(ipot_type)
      case(1) ! Polynomial
        dat(2) = dble(nc)
      case(2) ! List based
        dat(2) = -1.0d0
      case(3) ! Cube based
        dat(2) = -2.0d0
      case(4) ! Procedure based
        dat(2) = -3.0d0 
    end select
    dat(3) = dble(isolver)
    dat(4) = dble(neig)+0.1d0*dble(idiag)
    dat(5) = dble(ndens)
    dat(6) = dble(iener)
    inucopt=iconst+(1-ipatch)*2
    dat(7) = dble(inucopt)
    dat(8) = dble(iprint)
    write(ounit,'(8F10.1)') dat
    write(cmass,'(F20.15)') mass
    write(ounit,'(A)') trim(adjustl(cmass))
    ! Constrained
    if(iconst.eq.1) then
      do iD = 1, nD
        write(ounit,'(F10.5)',advance='NO') const(iD)
      enddo
      write(ounit,*)
    endif
    ! solver specific line/section
    select case(isolver)
      case(1) !FBR
        ! Potential
        if(ipot_type.ne.4) then
          do ic=1,nc
            write(ounit,'(F20.15)',advance='NO') coeff(ic)
            do id=1,nd
              write(ounit,'(i3)',advance='NO') ipot(iD,ic)
            enddo
            write(ounit,*)
          enddo
          do id = 1, nd
            write(ounit,'(2F15.8)') xfit(:,iD)
          enddo
        endif
        ! Basis definition
        do iD=1,nD
          write(ounit,'(F10.0)',advance='NO') dble(nfu(iD))
        enddo
        do iD=1,nD
          write(ounit,'(F10.0)',advance='NO') dble(mpu(iD))
        enddo
        write(ounit,'(F10.0)',advance='NO') dble(autobas_target)
        write(ounit,'(F10.0)') dble(autobas_conv)
        do iD=1,nD
          write(ounit,'(F10.4)',advance='NO') dble(nmscale(iD))
        enddo
        write(ounit,*)
      case(2) ! DVR
        select case(ipot_type)
          case(1)
            do ic=1,nc
              write(ounit,'(F20.15)',advance='NO') coeff(ic)
              do id=1,nd
                write(ounit,'(i3)',advance='NO') ipot(iD,ic)
              enddo
              write(ounit,*)
            enddo
          case(2)
            write(ounit,'(A)') trim(adjustl(cpot))
        end select
        if(autogrd_target.ne.0) then
          write(ounit,'(2F10.0)') dble(-autobas_target),dble(autogrd_conv)
        else
          do iD=1,nD
            write(ounit,'(I5)',advance='NO') ng(iD)
            write(ounit,'(2F15.10)',advance='NO') grid(:,id)
            write(ounit,'(F15.10)',advance='NO') (grid(2,id)-grid(1,id))/(ng(iD)-1)
            write(ounit,'(F10.0)') 1.d0
          enddo
        endif
    end select
    ! geometry
    if(ndens.ne.0) then
      write(ounit,'(i3)') nat
      do iat=1,nat
        write(ounit,'(A)') cgeom(iat)
      enddo
      if(isolver.ne.2) then
        do iD=1,nD
          write(ounit,'(2F15.10)',advance='NO') grid_dens(:,id)
          write(ounit,'(I5)',advance='NO') ng_dens(iD)
          write(ounit,'(I5)') 1
        enddo
      endif
      ! states for density
      do id=1,ndens
        write(ounit,'(I5)',advance='NO') states(id)
      enddo
      write(ounit,*)
    endif
    close(ounit)

  end subroutine

end
