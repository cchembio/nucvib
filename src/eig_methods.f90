subroutine print_eigval_eigvec()

  use mod_parameters 
  use mod_tools, only: phase_convention
  use mod_basis
  use mod_eig_dat
  use mod_density, only: dstates,print_density_analysis

  implicit none

  integer          :: ieig
  integer          :: kmax
  double precision :: cmax

  call phase_convention(nbas,neig,xk(1,1))
  write(6,'(/1x,"EIGENVALUES AND EIGENVECTORS")')
  e0=ev(1)
  do ieig=1,min(neig,nbas)
    ! make assignment
    call make_assignment(nbas,xk(1,ieig),kmax,cmax)
    call print_eigval_assign(nko,nbas,bas,ieig,kmax,cmax,efakt)
    call print_eigvec(nko,nbas,bas,xk(1,ieig))
    if(any(dstates.eq.ieig)) call print_density_analysis(nko,nbas,bas,ieig,xk(1,ieig))
  enddo
  return

end subroutine

subroutine make_assignment(nbas,eigvec,kmax,cmax)

  implicit none

  integer,          intent(in)  :: nbas
  double precision, intent(in)  :: eigvec(nbas)
  integer,          intent(out) :: kmax
  double precision, intent(out) :: cmax

  integer :: ibas
  double precision :: cc 
 
  kmax=0
  cmax=0.d0
  do ibas=1,nbas
    cc=eigvec(ibas)
    if(cc*cc.lt.cmax*cmax) cycle
    kmax=ibas
    cmax=cc
  enddo
  cmax=cmax*cmax
  return

end subroutine

subroutine print_eigval_assign(nko,nbas,bas,ieig,kmax,cmax,ef)

  implicit none
 
  double precision, parameter :: thr_prt_assign=0.5
  
  integer,          intent(in) :: nko,nbas
  integer,          intent(in) :: bas(nko,nbas)
  integer,          intent(in) :: ieig
  integer,          intent(in) :: kmax
  double precision, intent(in) :: cmax
  double precision, intent(in) :: ef

  integer :: iko
  
  write(6,'(/I4,":",2F20.10)',advance='NO') ieig,ev(ieig)*ef,(ev(ieig)-e0)*ef
  if(cmax.lt.thr_prt_assign) then
    write(6,('(/1x)'))
    return
  endif
  write(6,'(6x,"(")',advance='NO')
  do iko=1,nko-1
    write(6,'(I2,",")',advance='NO') bas(iko,kmax)-1
  enddo
  write(6,'(I2,")",/1x)') bas(nko,kmax)-1
  write(6,'(2x,"(",F5.1,"%)")') cmax*100.d0
  return

end subroutine

subroutine print_eigvec(nko,nbas,bas,eigvec)

  implicit none
  double precision, parameter :: thr_prt_eigvec=0.01

  integer,          intent(in) :: nko,nbas
  integer,          intent(in) :: bas(nko,nbas)
  double precision, intent(in) :: eigvec(nbas)

  integer :: ibas,jbas
  integer :: iko
  
  double precision :: cc

  jbas=0
  write(6,'(2x)',advance='NO')
  do ibas=1,nbas
    cc=eigvec(ibas)*eigvec(ibas)
    if(cc.lt.thr_prt_eigvec) cycle
    jbas=jbas+1
    if(jbas.gt.5) then
      jbas=1
      write(6,'(/2x)',advance='NO')
    endif
    write(6,'("|")',advance='NO')
    do iko=1,nko
      write(6,'(I3)',advance='NO') bas(iko,ibas)-1
    enddo
    write(6,'("> : ",F8.6,2x)',advance='NO') eigvec(ibas)
  enddo
  write(6,*)

end subroutine
