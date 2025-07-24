module mod_constrained
    
  use mod_tools, only: transpose_sqmat,vmult

  implicit none

  double precision, allocatable, dimension(:) :: R0
  double precision, allocatable, dimension(:) :: q0
  double precision, allocatable, dimension(:) :: f
  double precision, allocatable, dimension(:) :: fx

contains

  subroutine convert_constraint(nD,mass,ylam,qco)
 
    implicit none

    integer, intent(in) :: nD
    double precision, intent(in) :: mass
    double precision, intent(in) :: ylam(nD)
    double precision, intent(in) :: qco(nD,nD)

    double precision :: rco(nD,nD)
    double precision :: xlam(nD)
    double precision :: R(nD),q(nD)

    rco=qco
    call weigh_matrix(nD,rco,mass,0.5d0)
    call transpose_sqmat(nD,rco)
    xlam = 1.d0 / ylam
    R = R0
    call dscal(nD,sqrt(mass),R,1)
    call dgemv('N',nD,nD,1.d0,rco,nD,R,1,0.d0,Q,1)
    allocate(q0(nD))
    call vmult(nD,Q,xlam,q0)

  end subroutine

  subroutine convert_lagrange(nD,ylam,qco)
  
    implicit none

    integer,          intent(in) :: nD
    double precision, intent(in) :: ylam(nD)
    double precision, intent(in) :: qco(nD,nD)

    double precision :: fQ(nD)

    fQ = f / ylam
    allocate(fx(nD))
    call dgemv('N',nD,nD,1.d0,qco,nD,fQ,1,0.d0,fx,1)

  end subroutine

  subroutine constrained_opt(nD,f)

    use mod_harm_dat
   
    implicit none
 
    integer,                       intent(in)    :: nD
    double precision, allocatable, intent(inout) :: f(:)
 
    double precision :: f_trial(nD),fQ(nD),fpm(nD),df(nD)
    double precision :: q(nD),qref(nD),qy(nD),qpm(nD),dq(nD)
    double precision :: R(nD),RRef(nD)
    double precision :: Jac(nD,nD),JacTJac(nD,nD)
    double precision :: rhs(nD)
    double precision :: lambda
    double precision :: lam_fact,lam_min,lam_max
    double precision :: delta
    double precision :: dnrm2,nrmq,nrmq_trial,nrmdf

    character(len=6) :: step

    integer :: iD
    integer :: i,j,k
    integer :: iter,max_iter

    lambda=1.0d-3
    lam_fact = 10.0d0
    lam_min = 1.0d-10
    lam_max = 1.0d6
    delta=1.0d-4
    max_iter=100

    write(6,'(/1x,a)') '-------------------------------------------------------------------------------------------------------------------------'
    write(6,'(1x,a,i1,a )') 'Levenberg-Marquardt Constrained Optimization in ',nD,'D'
    write(6,'(1x,a,a)') 'Iter |   ||f||   |  ||dmu|| |  lambda  |  Step   |      ', &
                     'mu(1)      mu(2)      mu(3)   |   <q>_1     <q>_2     <q>_3'
    write(6,'(1x,a)')   '-----------------------------------------------------------------------------------------------------------------------'
  
    allocate(f(nD)) 
    f = 0.d0
    call evaluate_qexp_f(nD,f,qref)
    call vmult(nD,qref,ylam,qy)
    call convert_q2xyz(nD,qco,qy,rref)

    do iter = 1, max_iter

      ! evaluate current <q> and evaluate differenc w.r.t. target
      call evaluate_qexp_f(nD,f,q)
      dq = q - q0
      nrmq = dnrm2(nD,dq,1)
      if(nrmq < 1.d-6) then
        write(6,'(1x,a)')   '-----------------------------------------------------------------------------------------------------------------------'
        write(6,'(a,i3,a,f10.3)') 'Converged at iter ', iter, ' with residual = ',nrmq
        exit
      endif
     
      ! evaluate Jacobian at the current f with central differences 
      Jac=0.d0
      do j = 1, nD
        do k = 2, 1, -1
          fpm = f 
          fpm(j) = fpm(j) + (-1.d0)**k*delta
          call evaluate_qexp_f(nD,fpm,qpm)
          do i = 1, nD
            Jac(i,j) = Jac(i,j) + (-1.d0)**k*qpm(i)
          enddo
        enddo
      enddo
      Jac = Jac / (2.d0 * delta)    
 
      ! set up and solve system of equations
      ! (J^T J + lambda I) df = -J^T dq
      JacTJac = matmul(transpose(Jac),Jac)
      do i = 1, nD
        JacTJac(i,i) = JacTJac(i,i) + lambda
      enddo
      rhs = matmul(transpose(Jac),dq)
      call solve_linear(nD,JacTJac,-rhs,df)
      f_trial = f + df
      nrmdf = dnrm2(nD,df,1)
      call evaluate_qexp_f(nD,f_trial,q)
      dq = q - q0
      nrmq_trial = dnrm2(nD,dq,1)

      if(nrmq_trial < nrmq) then
        f = f_trial
        nrmq=nrmq_trial
        lambda = max(lambda / lam_fact, lam_min)
        step = 'accept'
      else 
        lambda = max(lambda * lam_fact, lam_max)
        step = 'reject'
      endif

      write(6,'(i4,2x,f8.4,2x,f8.4,2x,e9.2,2x,a,2x,3f10.4,3x,3f10.4)') &
        iter, nrmq, nrmdf, lambda, step, f(1), f(2), f(3), &
        q(1), q(2), q(3)

    enddo

    if(iter.gt.max_iter) then
      write(6,'(1x,a)')   '-----------------------------------------------------------------------------------------------------------------------'
      write(6,'(a,i3,a)') 'No convergence after ', iter-1, ' iterations.'
      call exit(0)
    endif
  
    write(6,'( 1x,a)',advance='NO') 'Final Lagrange multipliers (fq):      '
    do iD = 1, nD
      write(6,'(f12.6)',advance='NO') f(iD)
    enddo
    write(6,'(/1x,a)',advance='NO') 'Start q expectation value:            '
    do iD = 1, nD
      write(6,'(f12.6)',advance='NO') qref(iD)
    enddo
    write(6,'(/1x,a)',advance='NO') 'Final q expectation value:            '
    do iD = 1, nD
      write(6,'(f12.6)',advance='NO') q(iD)
    enddo
    write(*,'(/1x,a)',advance='NO') 'Target q value:                       ' 
    do iD = 1, nD
      write(6,'(f12.6)',advance='NO') q0(iD)
    enddo
    call convert_lagrange(nD,ylam,qco)
    call vmult(nD,q,ylam,qy)
    call convert_q2xyz(nD,qco,qy,r)
    write(6,'(/1x,a)',advance='NO') 'Final Lagrange multipliers (fx):       '
    do iD = 1, nD
      write(6,'(f12.6)',advance='NO') fx(iD)
    enddo
    write(6,'(/1x,a)',advance='NO') 'Start R expectation value:            '
    do iD = 1, nD
      write(6,'(f12.6)',advance='NO') rref(iD)
    enddo
    write(6,'(/1x,a)',advance='NO') 'Final R expectation value:            '
    do iD = 1, nD
      write(6,'(f12.6)',advance='NO') r(iD)
    enddo
    write(*,'(/1x,a)',advance='NO') 'Target R value:                       ' 
    do iD = 1, nD
      write(6,'(f12.6)',advance='NO') r0(iD)
    enddo
    write(6,*) 

  end subroutine 

  subroutine evaluate_qexp_f(nD,f,q)

    use mod_ham_dat, only: Hmat
    use mod_exp_dat, only: qexp

    implicit none

    integer,          intent(in)  :: nD
    double precision, intent(in)  :: f(nD)
    double precision, intent(out) :: q(nD)

    double precision, allocatable, dimension(:,:) :: Heff
    double precision, allocatable, dimension(:)   :: wfu
    double precision :: eig
    
    integer :: nB

    ! make a local copy of the Hamiltonian
    nB = size(Hmat,1)
    allocate(Heff(nB,nB))
    Heff = Hmat

    call add_constraint(nD,f,Heff)

    ! diagonalize and evaluate the expectation value 
    allocate(wfu(nB))
    call diagonalize(nB,Heff,1,eig,wfu(1),4)
    call eval_q_expect(nD,nB,wfu)
    q = qexp

    deallocate(Heff,wfu)

  end subroutine

  subroutine add_constraint(nD,f,H)

    use mod_exp_dat

    implicit none

    integer,          intent(in)    :: nD
    double precision, intent(in)    :: f(nD)
    double precision, intent(inout) :: H(:,:)

    integer :: iD

    do iD = 1, nD
      H = H - f(iD)*qop(:,:,iD)
    enddo

  end subroutine
 
end module mod_constrained
