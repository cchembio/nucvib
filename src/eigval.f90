subroutine init_eigval(nb,ne,iprt)

  use mod_memory
  use mod_eig_dat, only: ev,xk

  implicit none

  integer, intent(inout) :: nb,ne
  integer, intent(in)    :: iprt

  if(ne.gt.nb) ne=nb
  call malloc(ev,ne,"Ev")
  call malloc(Xk,nb,ne,"Xk")
  if(iprt.ne.0) call mem_report("EIGVAL")
  return

end subroutine

subroutine reset_eigval()

  use mod_eig_dat

  implicit none

  deallocate(ev)
  deallocate(xk)
  return

end subroutine

subroutine print_results()

  use mod_vibctrl

  implicit none

  select case(imethod)
    case(1)
      call print_fbr_eigval_eigvec(nD,efakt)
    case(2:3)
      call print_grid_eigval_eigvec(nD,efakt)
  end select
  return

end subroutine

subroutine print_fbr_eigval_eigvec(nD,efakt)

  use mod_tools, only: phase_convention
  use mod_fbr_dat
  use mod_eig_dat
  use mod_den_dat

  implicit none

  integer,          intent(in) :: nD  
  double precision, intent(in) :: efakt

  integer          :: ieig
  integer          :: kmax
  double precision :: cmax
 
! call phase_convention(nbas,neig,xk) 
  write(6,'(/1x,"============================")')
  write(6,'( 1x,"EIGENVALUES AND EIGENVECTORS")')
  write(6,'( 1x,"============================")')
  if(ndens.ne.0) then
    write(6,'(/1x,"DENSITY ANALYSIS REQUESTED FOR ",I3," STATES")') ndens
    write(6,'(1x,"STATES:")',advance='NO')
    kmax=0
    do ieig=1,ndens
      write(6,'(I3)',advance='NO') dstates(ieig)
      kmax=kmax+1
      if(mod(kmax,10).eq.0) write(6,'(/8x)',advance='NO')
    enddo
    write(6,*)
  endif
  e0=ev(1)
! write(6,'(/1x,"ZPE:",F10.2)') e0*efakt
  do ieig=1,min(neig,nbas)
    ! make assignment
    call make_fbr_assignment(nbas,xk(1,ieig),kmax,cmax)
    call print_fbr_eigval_assign(nD,nbas,bas,ieig,ev(ieig),e0,kmax,cmax,efakt)
    call print_fbr_eigvec(nD,nbas,bas,xk(1,ieig))
    if(ndens.eq.0) cycle
    if(any(dstates.eq.ieig)) call print_fbr_density_analysis(nD,nbas,bas,ieig,xk(1,ieig))
  enddo
  return

end subroutine

subroutine make_fbr_assignment(nbas,eigvec,kmax,cmax)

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

subroutine print_fbr_eigval_assign(nD,nbas,bas,ieig,eigval,e0,kmax,cmax,efakt)

  implicit none

  double precision, parameter :: thr_prt_assign = 0.5d0 
  
  integer,          intent(in) :: nD
  integer,          intent(in) :: nbas
  integer,          intent(in) :: bas(nD,nbas)
  integer,          intent(in) :: ieig
  integer,          intent(in) :: kmax
  double precision, intent(in) :: cmax
  double precision, intent(in) :: eigval
  double precision, intent(in) :: e0    
  double precision, intent(in) :: efakt

  integer :: iD
  
  write(6,'(/I4,":",2F20.10)',advance='NO') ieig,eigval*efakt,(eigval-e0)*efakt
  if(cmax.lt.thr_prt_assign) then
    write(6,('(/1x)'))
    return
  endif
  write(6,'(6x,"(")',advance='NO')
  do iD=1,nD-1
    write(6,'(I2,",")',advance='NO') bas(iD,kmax)-1
  enddo
  write(6,'(I2,")",/1x)') bas(nD,kmax)-1
  return

end subroutine

subroutine print_fbr_eigvec(nD,nbas,bas,eigvec)

  implicit none

  double precision, parameter :: thr_prt_eigvec = 0.05d0

  integer,          intent(in) :: nD,nbas
  integer,          intent(in) :: bas(nD,nbas)
  double precision, intent(in) :: eigvec(nbas)

  integer :: ibas,jbas
  integer :: iD
  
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
    do iD=1,nD
      write(6,'(I3)',advance='NO') bas(iD,ibas)-1
    enddo
    write(6,'("> : ",F9.6,2x)',advance='NO') eigvec(ibas)
  enddo
  write(6,*)

end subroutine

subroutine print_grid_eigval_eigvec(nD,efakt)

  use mod_tools, only: phase_convention
  use mod_grid_dat
  use mod_eig_dat
  use mod_den_dat
  use mod_pot_dat, only: Eref

  implicit none

  integer,          intent(in) :: nD  
  double precision, intent(in) :: efakt

  integer          :: ieig
  integer          :: assi(nD)
  
  call build_grid_map(nD,ngi)
  call phase_convention(ng,neig,xk) 
  write(6,'(/1x,"============================")')
  write(6,'( 1x,"EIGENVALUES AND EIGENVECTORS")')
  write(6,'( 1x,"============================")')
  if(ndens.ne.0) then
    write(6,'(/1x,"DENSITY ANALYSIS REQUESTED FOR ",I3," STATES")') ndens
    write(6,'(1x,"STATES:")',advance='NO') 
    do ieig=1,ndens
      write(6,'(I3)',advance='NO') dstates(ieig)
    enddo
    write(6,*)
  endif
! ev=ev-Eref
  e0=ev(1)
! write(6,'(/1x,"ZPE:",F10.2)') e0*efakt
  do ieig=1,min(neig,ng)
    ! make assignment
    call make_grid_assignment(nD,ngi,ng,xk(1,ieig),assi)
    call print_grid_eigval_assign(nD,ieig,ev(ieig),e0,assi,efakt)
    if(ndens.eq.0) cycle
    if(any(dstates.eq.ieig)) then
      call print_dvr_density_analysis(nD,ngi,ng,ieig,xk(1,ieig))
    endif
  enddo
  return

end subroutine

subroutine make_grid_assignment(nD,ngi,ng,eigvec,assig)

  use mod_eig_dat, only: grid_map

  implicit none

  double precision, parameter :: thr_fact_amp=1.d-5

  integer,          intent(in)  :: nD
  integer,          intent(in)  :: ngi(nD)
  integer,          intent(in)  :: ng
  double precision, intent(in)  :: eigvec(ng)
  integer,          intent(out) :: assig(nD)

  integer :: ig(3)
  integer :: iD
  integer :: idx
  integer :: nodes

  logical :: mask_prev,mask_curr
  logical :: done_inner,done_outer
 
  double precision :: wfu,wfum1,wfup1
  double precision :: amplitude_cutoff
  double precision :: thr_up,thr_low

  amplitude_cutoff = thr_fact_amp*maxval(abs(eigvec))
  assig=0
  do iD=1,nD 
    ! set thr_* dependent on the maximum amplitude
    thr_up = thr_fact_amp*maxval(abs(eigvec))
!   thr_low = 0.01d0*thr_up
    mask_prev = abs(eigvec(1)).ge.thr_up
    !
    ig=1
    ig(iD)=2
    nodes=0
    done_outer=.false.
    do
      ! get wfu value at current grid point
      idx=grid_map(ig(1),ig(2),ig(3))
      wfu=eigvec(idx)
      ! get wfu value at next grid point along iD-axis
!     ig(iD)=ig(id)+1
!     idx=grid_map(ig(1),ig(2),ig(3))
!     wfup1=eigvec(idx)
      ! get wfu value at previous grid point along iD-axis
!     ig(iD)=ig(id)-2
      ig(iD)=ig(id)-1
      idx=grid_map(ig(1),ig(2),ig(3))
      wfum1=eigvec(idx)
      ! reset ig to current grid point
      ig(iD)=ig(iD)+1
      ! check for nodes (Hysteresis with two thresholds)
      mask_curr = abs(wfum1).ge.thr_up
!     if(abs(wfum1).gt.amplitude_cutoff .and. abs(wfu).gt.amplitude_cutoff) then 
!     if(wfup1.ge.thr_up .and. wfum1.le.-thr_low) then
      if(mask_prev.and.mask_curr) then
        if(wfu*wfum1.lt.0.d0) nodes=nodes+1
!       nodes=nodes+1
!       ig(iD)=ig(id)+1
!     else if(wfup1.le.-thr_up .and. wfum1.gt.thr_low) then
!       nodes=nodes+1
!       ig(iD)=ig(id)+1
      endif
      ! move to next grid point along iD-axis
      call inner_iterate_grid(nD,iD,ig,ngi,done_inner)
      ! if all iD-axis points are done, check how many nodes
      ! were counted and store the largest value
      if(done_inner) then
        assig(iD)=max(assig(iD),nodes)
        nodes=0
        ! move to next grid point in product grid of all other directions
        call outer_iterate_grid(nD,iD,ig,ngi,done_outer)
      endif
      if(done_outer) exit
    enddo
  enddo
  return

end subroutine

subroutine build_grid_map(nD,ngi)

  use mod_eig_dat, only: grid_map

  implicit none

  integer,              intent(in)    :: nD
  integer,              intent(in)    :: ngi(nD)

  integer :: ig(3)
  integer :: icnt
  logical :: done

  select case(nD)
    case(1) 
      allocate(grid_map(ngi(1),1,1))
    case(2) 
      allocate(grid_map(ngi(1),ngi(2),1))
    case(3) 
      allocate(grid_map(ngi(1),ngi(2),ngi(3)))
  end select
  !
  ig=1
  icnt=0
  done=.false.
  do 
    icnt=icnt+1
    grid_map(ig(1),ig(2),ig(3))=icnt
    call iterate_grid(nD,ig(1),ngi,done)
    if(done) exit
  enddo
  return

end subroutine

subroutine iterate_grid(nD,ig,ng,done)

  implicit none

  integer, intent(in)    :: nD
  integer, intent(inout) :: ig(nD)
  integer, intent(in)    :: ng(nD)
  logical, intent(inout) :: done

  integer :: iD

  do iD=nD,1,-1
    if(ig(iD).lt.ng(iD)) then
      ig(iD)=ig(iD)+1
      return
    else
      ig(iD)=1
      if(iD.eq.1) then
        done=.true.
        return
      endif
    endif
  enddo

end subroutine

subroutine inner_iterate_grid(nD,iD,ig,ng,done)

  implicit none

  integer, intent(in)    :: nD
  integer, intent(in)    :: iD
  integer, intent(inout) :: ig(nD)
  integer, intent(in)    :: ng(nD)
  logical, intent(inout) :: done

  if(ig(iD).lt.ng(iD)-1) then
! if(ig(iD).lt.ng(iD)) then
    ig(iD)=ig(iD)+1
    done=.false.
  else
    ig(iD)=2
    done=.true.
  endif
  return

end subroutine

subroutine outer_iterate_grid(nD,iD,ig,ng,done)

  implicit none

  integer, intent(in)    :: nD
  integer, intent(in)    :: iD
  integer, intent(inout) :: ig(nD)
  integer, intent(in)    :: ng(nD)
  logical, intent(inout) :: done

  integer :: jD

  do jD=nD,1,-1
    if(jD.eq.iD) cycle
    if(ig(jD).lt.ng(jD)) then
      ig(jD)=ig(jD)+1
      return
    else
      ig(jD)=1
    endif
  enddo
  done=.true.
  return

end subroutine

subroutine print_grid_eigval_assign(nD,ieig,eigval,e0,assi,efakt)

  implicit none
  
  integer,          intent(in) :: nD
  integer,          intent(in) :: ieig
  double precision, intent(in) :: eigval
  double precision, intent(in) :: e0    
  integer,          intent(in) :: assi(nD)
  double precision, intent(in) :: efakt

  integer :: iD
  
  write(6,'(/I4,":",2F20.10)',advance='NO') ieig,eigval*efakt,(eigval-e0)*efakt
  write(6,'(6x,"(")',advance='NO')
  do iD=1,nD-1
    write(6,'(I2,",")',advance='NO') assi(iD)
  enddo
  write(6,'(I2,")")') assi(nD)
  return

end subroutine

