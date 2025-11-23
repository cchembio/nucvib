subroutine get_progpars()

  use mod_conversion
  use mod_vibctrl
  use mod_parallel
  use mod_pot_dat,     only: nc,Eref
  use mod_eig_dat,     only: neig
  use mod_constrained, only: R0
  use mod_den_dat,     only: ndens
 
  implicit none

  integer :: i

  double precision :: dat(8) 
 
  call get_env_parallel()
  read(5,'(A100)') ctitel
  read(5,'(8F10.8)') dat(1:8)
  nD=nint(abs(dat(1)))
  icoord=(abs(dat(1))-nD)*10.d0
  if(icoord.eq.0) icoord=1
  nc=nint(dat(2))
  select case(nc)
    case(1:)
      ipot=1  ! pre fitted polynomial
      nc=abs(nc)
    case(-1) 
      ipot=2  ! list based potential
    case(-2)
      ipot=3  ! cube file potential
    case(-3)
      ipot=4  ! potential is defined in potproc
  end select
  imethod=nint(abs(dat(3)))
  neig=int(abs(dat(4)))
  idiag=nint((abs(dat(4))-neig)*10.d0)
  if(idiag.eq.0) idiag=4
  ndens=nint(abs(dat(5)))
  if(ndens.gt.neig) ndens=neig
  iunit=nint(abs(dat(6)))
  select case(iunit)
    case(1)
      efakt=facte
    case(2)
      efakt=factkc 
    case(3)
      efakt=factkj
    case(4)
      efakt=factev
  end select
  i = nint(abs(dat(7)))
  ! Sum of Powers of 2 to control the following optional features
  iconst=0
  ipatch=1
  if(and(i,1).ne.0) iconst=1 ! 1: activate constrained calculation
  if(and(i,2).ne.0) ipatch=0 ! 2: deactivate PES patching
  iprt=nint(abs(dat(8)))
  read(5,*) mass
  xmass=mass
  mfakt=factm
  if(abs(mass).le.1.d-12) then
    xmass=1.d0
    mass=1.d0
    mfakt=1.d0
  else if(mass.lt.0.d0) then
    xmass=mass
    mass=1.d0
    mfakt=1.d0
  endif
  xmass=xmass*mfakt
  mass=mass*mfakt
  if(iconst.eq.1) then
    allocate(R0(nD))
    read(5,*) R0
  endif
  call print_progpars()
  Eref=0.d0
  return

end subroutine

subroutine print_progpars()

  use mod_version
  use mod_vibctrl
  use mod_parallel
  use mod_pot_dat, only: nc
  use mod_eig_dat, only: neig
  use mod_den_dat, only: ndens
  use mod_constrained, only: R0
  
  implicit none

  integer :: iD

  WRITE(6,'(/1x,49("="),/2x,14x,A,A,A,i4,A,/2x,A,/1x,49("="),/2x,A,A)') &
         "NucVIB ",trim(cver)," (",idat,")", &
  "C) Dr. Benjamin Schroeder <bschroe4 AT gwdg.de>","SHA1:  ",csha
  write(6,'(2x,"MODE:  ",A)') trim(cmode)
  write(6,'(2x,"BUILT: ",A,1x,A)') trim(cdate), trim(ctime) 
  write(6,'(2x,"FLAGS: ",A)') trim(cfflags)
  write(6,'(1x,49("="))')
  if(ncpu.eq.1) then
    write(6,'(1x,"Running serial execution")') 
  else
    write(6,'(1x,"Running parallel execution with ",A3," and ",I3," threads")') cblas,ncpu
  endif
  write(6,'(/1x,"   JOB NAME:  ",A)') trim(adjustl(ctitel))
  WRITE(6,'(/1x,"========")')
  WRITE(6,'(1x,"SETTINGS")')
  WRITE(6,'(1x,"========")')
  WRITE(6,'(/1x,"COORDINATES:  ",I4)') nD 
  WRITE(6,'(1x," COORD TYPE:  ")',advance='NO')
  select case(icoord)
    case(1)
      write(6,'(" CARTESIAN")') 
    case(2)
      write(6,'(" NORMAL COORDS")') 
    case(3)
      write(6,'(" DIM LESS NORMAL COORDS")') 
  end select
  if(xmass.gt.0) then
    WRITE(6,'(1x,"       MASS:  ",F14.10)') mass/mfakt
  else
    WRITE(6,'(1x,"    KINETIC:  ",F14.9)') 1.d0/abs(xmass)*efakt
    xmass=abs(xmass)
  endif
  WRITE(6,'(1x,"  POTENTIAL:  ")',advance='NO') 
  select case(ipot)
    case(1)
      write(6,'(" POLYNOMIAL")') 
      write(6,'(1x,"  POT-TERMS:  ",I4)') nc
    case(2)
      write(6,'(" GRID BASED (LIST)")') 
    case(3)
      write(6,'(" GRID BASED (CUBE)")') 
    case(4)
      write(6,'(" USER DEFINED")') 
  end select
  WRITE(6,'(1x,"     SOLVER:  ")',advance='NO')
  select case(imethod)
    case(1)
      write(6,'(" FBR")') 
    case(2)
      write(6,'(" Sinc-DVR")') 
    case(3)
      write(6,'(" FGH")') 
    case default
      imethod=1
      write(6,'(" FBR")') 
  end select
  WRITE(6,'(1x,"  EIGENVALS:  ",I4)') neig
  WRITE(6,'(1x,"DIAGONALIZE:  ",I4)',advance='NO') idiag
  select case(idiag)
    case(1)
      write(6,'(" DSYEV")') 
    case(2)
      write(6,'(" DSYEVD")') 
    case(3)
      write(6,'(" DSYEVR")') 
    case(4)
      write(6,'(" DSYEVX")') 
  end select
  WRITE(6,'(1x,"PATCHED PES:  ")',advance='NO') 
  if(ipatch.eq.1) then
    WRITE(6,'(" YES")') 
  else
    WRITE(6,'("  NO")') 
  endif
  WRITE(6,'(1x,"CONSTRAINED:  ")',advance='NO') 
  if(iconst.eq.1) then
    WRITE(6,'(" YES    REF:")',advance='NO') 
    do iD=1,nD
      write(6,'(F10.5)',advance='NO') R0(iD)
    enddo
    write(6,*)
  else
    WRITE(6,'("  NO")') 
  endif
  WRITE(6,'(1x,"  DENSITIES:  ")',advance='NO') 
  if(ndens.ne.0) then
    WRITE(6,'(" YES  NDENS:",I3)') ndens 
  else
    WRITE(6,'("  NO")') 
  endif
  WRITE(6,'(1x,"      UNITS:  ")',advance='NO') 
  select case(iunit)
    case(0)
      WRITE(6,'("Hartree")') 
    case(1)
      WRITE(6,'("cm-1")') 
    case(2)
      WRITE(6,'("kcal/mol")') 
    case(3)
      WRITE(6,'("kJ/mol")') 
    case(4)
      WRITE(6,'("eV")') 
  end select
  WRITE(6,'(1x,"       INFO:  ",I4)') iprt
  if(imethod.eq.3) then
    write(6,'(/1x,"!!!ERROR!!! FGH SOLVER NOT YET IMPLEMENTED")')
    call nvibterminate(imethod)
  endif
  if(ipot.eq.3) then
    write(6,'(/1x,"!!!ERROR!!! CUBE BASED POTENTIAL NOT YET IMPLEMENTED")')
    call nvibterminate(ipot)
  endif
  return

end subroutine   
