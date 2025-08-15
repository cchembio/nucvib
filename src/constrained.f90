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

    write(6,'(1x,a,a)')  '--------------------------------------------------', &
                         '--------------------------------------------------------'
    write(6,'(2x,a,i1,a )') 'Levenberg-Marquardt Constrained Optimization in ',nD,'D'
    write(6,'(1x,a,a)')  ' Iter   ||dq||    ||df||    lambda    Step       f(x)      ', &
                         'f(y)      f(z)      <q>_x     <q>_y     <q>_z'
    write(6,'(1x,a,a)')  '--------------------------------------------------', &
                         '--------------------------------------------------------'
  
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
      write(6,'(1x,a,a)')  '--------------------------------------------------', &
                         '--------------------------------------------------------'
        write(6,'(1x,a,i3,a,f12.6/)') 'Converged at iter ', iter, ' with residual = ',nrmq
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

      write(6,'(1x,i4,2x,f8.4,2x,f8.4,2x,e9.2,2x,a,2x,3f10.4,3f10.4)') &
        iter, nrmq, nrmdf, lambda, step, f(1), f(2), f(3), &
        q(1), q(2), q(3)

    enddo

    if(iter.gt.max_iter) then
      write(6,'(1x,a,a)')  '--------------------------------------------------', &
                         '--------------------------------------------------------'
      write(6,'(1x,a,i3,a/)') 'No convergence after ', iter-1, ' iterations.'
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
    write(6,'(/1x,a)',advance='NO') 'Final Lagrange multipliers (fx):      '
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
    call constrained_potential(nD,qref,f,ylam,qco)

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
    
  subroutine constrained_potential(nD,qr,fq,ylam,qco)

    use mod_vibctrl,    only: efakt
    use mod_conversion, only: facte
    
    implicit none 

    double precision, parameter  :: eps=1.0d-8
    double precision, parameter  :: dq=0.05d0
    integer,          parameter  :: itmax=100

    integer,          intent(in) :: nD
    double precision, intent(in) :: qr(nD)
    double precision, intent(in) :: fq(nD)
    double precision, intent(in) :: ylam(nD)
    double precision, intent(in) :: qco(nD,nD)

    double precision :: q(nD),xq(nD),qm(nD)
    double precision :: coord(nD)
    double precision :: qlim(2,nD)
    double precision :: qval,qmin,qmax
    double precision :: V,V0,Vm,Vr(nD)
    double precision :: F(5)
    double precision :: df,dfg


    integer :: iD,iz,i

    q = 0.0d0
    call vmult(nD,q,ylam,xq)
    call convert_q2xyz(nD,qco,xq,coord)
    call eval_pot_poly(nD,coord,V0)
    ! now we do a search until we exceed 10,000 cm-1 along each q_i
    ! unconstrained
    qmin = 9.d9
    qmax = 0.d0
    do iD = 1, nD
      do iz = 1, 2  ! -/+ direction 
        q = 0.0d0
        do 
          q(iD) = q(iD) + (-1.0d0)**iz*dq
          call vmult(nD,q,ylam,xq)
          call convert_q2xyz(nD,qco,xq,coord)
          call eval_pot_poly(nD,coord,V)
          if((V-V0)*facte > 1.d4) exit
        end do 
        qlim(iz,iD) = q(iD)
      end do
      if(minval(qlim(:,iD),1) < qmin) qmin = minval(qlim(:,iD),1)
      if(maxval(qlim(:,iD),1) > qmax) qmax = maxval(qlim(:,iD),1)
    end do
    ! determine new Minimum of the effective potential
    Vm=V0
    qm=0.0d0
    iz=0
    write(*,'(/1x,a)') 'Effective minimum search ' 
    do
      dfg=0.0d0
      do iD = 1, nD
        q=qm
        q(iD) = q(iD) - 2.d0*dq
        do i = 1, 5
          call vmult(nD,q,ylam,xq)
          call convert_q2xyz(nD,qco,xq,coord)
          call eval_pot_poly(nD,coord,F(i))
          F(i) = F(i) - sum(fq*q) 
          q(iD)=q(iD)+dq
        enddo
        dF = -0.5d0*dq*(F(1)-8.d0*F(2)+8.d0*F(4)-F(5)) / &
                       (-F(1)+16.d0*F(2)-30.d0*F(3)+16.d0*F(4)-F(5))
        dFg = dFg + abs(df)
        qm(iD) = qm(iD) + dF
      enddo
      call vmult(nD,qm,ylam,xq)
      call convert_q2xyz(nD,qco,xq,coord)
      call eval_pot_poly(nD,coord,Vm)
      Vm = Vm - sum(fq*qm) 
      if(dfg.lt.eps) exit
      iz = iz +1
      if(iz.gt.itmax) call exit(1)
    enddo
    write(6,'(1x,I5)',advance='NO') iz
    do iD = 1, nD
      write(6,'(F12.6)',advance='NO') qm(iD)
    enddo
    write(6,'(F20.10,D20.10)') Vm,dfg
    ! now lets contrast V(q) and Vc(q)
    write(6,'(/1x)',advance='NO')
    do iD = 1, 3*nD+1
      write(6,'(10("-"))',advance='NO')
    enddo
    write(6,'(/2x,a)') 'Comparison of unconstrained and constrained potentials' 
    write(6,'(1x,10x)',advance='NO')
    do iD = 1, nD
      write(6,'("             V(q",I1,")            ")',advance='NO') iD
    enddo
    write(6,'(/1x,"       q  ")',advance='NO')
    do iD = 1, nD
      write(6,'("  unconstr"," constr-V0"," constr-Vm")',advance='NO')
    enddo
    write(6,'(/1x)',advance='NO')
    do iD = 1, 3*nD+1
      write(6,'(10("-"))',advance='NO')
    enddo
    write(6,*)
    qval = qmin - dq
    do 
      qval = qval + dq
      if(qval.gt.qmax) exit
      write(6,'(1x,F10.2)',advance='NO') qval
      do iD = 1, nD
        if(qval.lt.qlim(1,iD) .or. qval.gt.qlim(2,iD)) then
          write(6,'(3(7x,"-",2x))',advance='NO')
          cycle
        endif
        q = 0.d0
        q(iD) = qval
        call vmult(nD,q,ylam,xq)
        call convert_q2xyz(nD,qco,xq,coord)
        call eval_pot_poly(nD,coord,V)
        write(6,'(F10.2)',advance='NO') (V-V0)*efakt
        V = V - fq(iD)*q(iD)
        write(6,'(F10.2)',advance='NO') (V-V0)*efakt
        q = qm
        q(iD) = q(iD) + qval
        call vmult(nD,q,ylam,xq)
        call convert_q2xyz(nD,qco,xq,coord)
        call eval_pot_poly(nD,coord,V)
        V = V - sum(fq*q)
        write(6,'(F10.2)',advance='NO') (V-Vm)*efakt
      enddo 
      write(6,*)
    end do
    write(6,'(1x)',advance='NO')
    do iD = 1, 3*nD+1
      write(6,'(10("-"))',advance='NO')
    enddo
    write(6,*)

  end subroutine
 
end module mod_constrained
