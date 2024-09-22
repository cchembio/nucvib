program NucFit

  use mod_version
  use mod_tools
  use mod_nmode
  use mod_holes
  
  implicit none

  double precision, parameter :: facte=219474.63137054d0
  double precision, PARAMETER :: FACTM=1822.888484
  double precision, PARAMETER :: thr_dsig_1D= 1.d-10
  double precision, PARAMETER :: thr_ddsig_1D=1.d-11
  double precision, PARAMETER :: thr_dsig_2D= 1.d-8 
  double precision, PARAMETER :: thr_ddsig_2D=1.d-9 
  double precision, PARAMETER :: thr_dsig_3D= 1.d-6
  double precision, PARAMETER :: thr_ddsig_3D=1.d-7
  integer,          PARAMETER :: maxnc1D=15
  integer,          PARAMETER :: maxit1D=20
  integer,          PARAMETER :: maxit2D=30
  integer,          PARAMETER :: maxit3D=40

  logical :: lautofit

  character(len=100) :: ctitle
  character(len=100) :: rform1,rform2
  character(len=100) :: pform1,pform2
  character(len=5), dimension(2) :: cstep=(/'TEST ','TRAIN'/)

  integer :: nko,iko,jko,kko,lko,mko
  integer :: rko,sko,tko,uko,vko
  integer :: i,a
  integer :: ij,ab
  integer :: ijk,abc
  integer :: nijk,inijk
  integer :: nrs,nrst
  integer :: np,np0,npi,ip,jp,kp
  integer :: nc,ic,jc,kc,p,nord
  integer :: nref,nscal
  integer :: icnt,iter
  integer :: nchk,istat
  integer :: nCk
  integer :: isu
  integer :: icut(3)
  integer, allocatable, dimension(:)   :: ncl
  integer, allocatable, dimension(:)   :: sym
  integer, allocatable, dimension(:,:) :: ipot

  double precision :: sig,sigr,dsig,ddsig
  double precision :: su
  double precision :: ecut(3)
  double precision :: dat(8)
  double precision :: potfu,zref,z
  double precision, allocatable, dimension(:)   :: tmp
  double precision, allocatable, dimension(:)   :: refko
  double precision, allocatable, dimension(:)   :: scalko
  double precision, allocatable, dimension(:,:) :: koord
  double precision, allocatable, dimension(:)   :: en
  double precision, allocatable, dimension(:)   :: eni
  double precision, allocatable, dimension(:)   :: w
  double precision, allocatable, dimension(:)   :: wi
  double precision, allocatable, dimension(:,:) :: f
  double precision, allocatable, dimension(:)   :: coeff
  double precision, allocatable, dimension(:)   :: ef

  WRITE(6,'(/1x,49("="),/2x,14x,A,A,A,i4,A,/2x,A,/1x,49("="),/2x,A,A,/1x,49("="))') &
         "NucFIT ",trim(cver)," (",idat,")", &
  "C) Dr. Benjamin Schroeder <bschroe4 AT gwdg.de>","SHA1:  ",csha
  read(5,'(A100)') ctitle
  write(6,'(/1x,"JOB NAME:     ",A/)') trim(adjustl(ctitle))
  read(5,'(8F10.8)') dat
  write(6,'(/8F8.0/)') dat
  nko=dat(1)
  np=dat(2)
  nc=dat(3)
  lautofit=nc.lt.0 
  if(lautofit) nord=abs(nc)
  nref=dat(4)
  nscal=dat(5)
  ecut=0.d0
  icut=0
  do i=1,3
    if(dat(5+i).gt.1.d-9) then
      icut(i)=1
      ecut(i)=dat(5+i)/facte
    endif
  enddo
  if(lautofit) then
    allocate(sym(nko))
    read(5,'(8F10.8)') dat
    do iko=1,nko
      sym(iko)=dat(iko)
    enddo
  endif
  WRITE(6,'(1x,"SETTINGS")')
  WRITE(6,'(1x,"COORDINATES:   ",I8)') nko
  WRITE(6,'(1x,"POINTS:        ",I8)') np
  if(any(icut.eq.1)) then
    write(6,'(16x)',advance='NO') 
    do i=1,nko
      if(icut(i).eq.0) cycle
      write(6,'(5x,I1,"D",1x)',advance='NO') i
    enddo
    write(6,'(/1x,"ENERGY CUTOFFS:")') ecut*facte
    do i=1,nko
      if(icut(i).eq.0) cycle
      write(6,'(F8.1)') ecut(i)*facte
    enddo
  endif
  WRITE(6,'(1x,"COEFFICIENTS:  ")',advance='NO')
  if(lautofit) then
    write(6,'("AUTO")')
    WRITE(6,'(1x,"USE SYMMETRY: ",3I4)') sym
  else
    write(6,'(I8)') nc
  endif 
  allocate(refko(nko))
  refko=0.d0
  if(nref.ne.0) then
    read(5,*) refko
    write(6,'(1x,"SHIFT REF:     YES",/1x,"NEW REF COORD:",3F12.8)') refko
  else
    write(6,'(1x,"SHIFT REF:      NO")') 
  endif
  allocate(scalko(nko))
  scalko=1.d0
  if(nscal.ne.0) then
    read(5,*) scalko
    write(6,'(1x,"SCALE COORDS:  YES",/1x,"SCALING:      ",3F12.8)') scalko
  else
    write(6,'(1x,"SCALE COORDS:   NO")')
  endif
  if(.not.lautofit) then
    !read the user defined polynomials that are to be fitted
    allocate(ipot(nc,nko))
    do ic=1,nc
      read(5,*) ipot(ic,1:nko)
    enddo
  endif
  !read the polynomial potential that is to be fitted
  allocate(en(np))
  allocate(eni(np))
  allocate(ef(np))
  allocate(w(np))
  allocate(tmp(np))
  allocate(wi(np))
  allocate(koord(nko,np))
  if(.not.lautofit) allocate(f(np,nc),coeff(nc))
! write(6,'(/1x,"DATA POINTS"/)')
  write(rform2,'("(",I2,"F10.8,F16.10,F10.8",")")') nko
  do ip=1,np
    read(5,trim(rform2)) koord(1:nko,ip),en(ip),w(ip)
    do iko=1,nko
      koord(iko,ip)=(koord(iko,ip)-refko(iko))*scalko(iko)
    enddo
    if(w(ip).eq.0.d0) w(ip)=1.d0
    if(icut(3-count(abs(koord(:,ip)).lt.1.d-9)).eq.1.and. &
       en(ip).gt.ecut(3-count(abs(koord(:,ip)).lt.1.d-9))) w(ip)=0.d0
    if(.not.lautofit) call fitfu(nko,nc,nc,np,ip,koord(1,ip),ipot,f)
  enddo
  np0=np-nint(sum(w))
  WRITE(6,'(1x,"POINTS FILTER:",I8,F7.1," %")') np0,dble(np0)/dble(np)*100
  if(lautofit) then
    call nmode_transform(nko,np,scalko,sym,koord,en,w)
    write(6,'(/1x,"ITERATIVE OPTIMIZATION OF FITTING BASIS"/)')
    open(unit=20,file='nmode.pot',status='REPLACE')
    ! 1D optimization
    allocate(nc1D(nko))
    nc1D=0
    allocate(ncl(np))
    allocate(coeff1D(maxnc1D,nko))
    allocate(ipot1D(maxnc1D,nko,nko))
    do iko=1,nko
      sigr=0.d0
      iter=0
      nc1D(iko)=0
      do while (iter.le.maxit1D)
        iter=iter+1
        if(allocated(f)) deallocate(f)
        ipot1D(:,:,iko)=0
        icnt=0
        do p=1+sym(iko),(1+sym(iko))*nc1D(iko)+1+sym(iko),1+sym(iko)
          icnt=icnt+1
          ipot1D(icnt,iko,iko)=p
        enddo
        nc1D(iko)=icnt
        allocate(f(n1D(iko),nc1D(iko)))
        f=0.d0
        do ip=1,n1D(iko)
          eni(ip)=V1D(ip,iko)
          wi(ip)=w(co1D(ip,iko))
          call fitfu(nko,maxnc1D,nc1D(iko),n1D(iko),ip,koord(1,co1D(ip,iko)),ipot1D(1,1,iko),f)
        enddo
        call sfit(maxnc1D,nc1D(iko),np,n1D(iko),f,eni,wi,coeff1D(1,iko),ef,sig)
        dsig=(sig-sigr)*facte
        ddsig=(sig*sig-sigr*sigr)
        sigr=sig
        rko=iko
        call collect_nmode_pes(nko,1)
        call chk4holes_1D(rko,1.d0,nko,ncnD,coeffnD,ipotnD,0.d0,0)
        write(6,'(1x,"  ITER:",I3,"  NC:",I4,"  RMS:",F12.4," DEL:",F12.4,"  CONV:",2ES14.5E2)') &
        iter,nc1D(iko),sigr*facte,dsig,sigr*sigr,ddsig
!       write(6,'(1x,"  ITER:",I3,"  NC:",I4,"  RMS:",F12.4," DEL:",F12.4,"  CONV:",2ES17.10E2,"  HOLE:",I3)') &
!       iter,nc1D(iko),sigr*facte,dsig,sigr*sigr,thr_dsig_1D,abs(min(0,sign(1,rko)))
        if(coeff1D(nc1D(iko),iko).lt.0.d0) cycle
!       if(rko.lt.0) cycle
        if(iter.gt.1.and.sigr*sigr.lt.thr_dsig_1D) exit
        if(iter.gt.1.and.abs(ddsig).lt.thr_ddsig_1D) exit
      enddo
!     write(6,*)
!     write(6,'(1x," COORD:",I4,8x,"  ITER:",I3,"  NC:",I4,"  RMS:",F12.4,"  CONV:",2F12.4)') iko,iter,nc1D(iko),sigr*facte,abs(dsig),abs(ddsig)*facte
      write(6,'(/1x,"FITTED POTENTIAL"/)')
      do ic=1,nc1D(iko)
        isu=0
        do jko=1,nko
          isu=isu+ipot1D(ic,jko,iko)
        enddo
        write(6,'(F16.12,3I3)') coeff1D(ic,iko),(ipot1D(ic,jko,iko),jko=1,nko)
!       if(isu.eq.1) cycle
        write(20,'(F30.16,3I3)') coeff1D(ic,iko),(ipot1D(ic,jko,iko),jko=1,nko)
      enddo
      call vmult(n1D(iko),eni(:)-ef(:),wi,tmp)
      sig=sqrt(dble(sum(tmp(1:n1D(iko))*tmp(1:n1D(iko))))/dble(count(wi(1:n1D(iko)).gt.1.d-9)))
      write(6,'(/1X,"TRAIN STANDARD DEVIATION [A.U.] AND [CM-1]:",5X,F16.10,F12.4)') sig,sig*facte
      wi=1-wi
      call vmult(n1D(iko),eni(:)-ef(:),wi,tmp)
      if(count(wi(1:n1D(iko)).gt.1.d-9).ne.0) then
        sig=sqrt(dble(sum(tmp(1:n1D(iko))*tmp(1:n1D(iko))))/dble(count(wi(1:n1D(iko)).gt.1.d-9)))
        write(6,'(1X,"TEST  STANDARD DEVIATION [A.U.] AND [CM-1]:",5X,F16.10,F12.4/)') sig,sig*facte
      else
        write(6,*)
      endif
      wi=1-wi
      do ip=1,n1D(iko)
        jp=co1D(ip,iko)
        write(6,'(1x,2I8,":")',advance='NO') ip,jp
        do jko=1,nko
          write(6,'(F12.6)',advance='NO') koord(jko,jp)
        enddo
        write(6,'(3f16.10,F12.4,1x,A)') eni(ip),ef(ip),(eni(ip)-ef(ip)),(eni(ip)-ef(ip))*facte,cstep(nint(wi(ip)+1))
      enddo
      write(6,*)
      deallocate(f)
    enddo
    if(nord.ge.2) then
      sigr=0.d0
      allocate(nc2D(nCk(nko,2)))
      nc2D=0
      allocate(coeff2D(maxnc1D**2,nCk(nko,2)))
      allocate(ipot2D(maxnc1D**2,nko,nCk(nko,2)))
      ij=0
      sigr=0.d0
      do iko=1,nko-1
        do jko=iko+1,nko
          ij=ij+1
          iter=0
          do while (iter.le.maxit2D)
            iter=iter+1
            if(allocated(f)) deallocate(f)
            icnt=0
            do p=2+sym(iko)+sym(jko),2+sym(iko)+sym(jko)+(iter-1)*(1+sym(iko)*sym(jko))
              do ic=p-1,1,-1
                if(sym(iko).eq.1.and.mod(ic,2).eq.1) cycle
                jc=p-ic
                if(sym(jko).eq.1.and.mod(jc,2).eq.1) cycle
                icnt=icnt+1
                ipot2D(icnt,iko,ij)=ic
                ipot2D(icnt,jko,ij)=jc
              enddo
            enddo
            nc2D(ij)=icnt
!           do ic=1,nc2D(ij)
!             write(6,'(1x,I4,":",3I3)') ic,(ipot2D(ic,kko,ij),kko=1,nko)
!           enddo
            allocate(f(n2D(ij),nc2D(ij)))
            f=0.d0
            do ab=1,n2D(ij)
              eni(ab)=V2D(ab,ij)
              wi(ab)=w(co2D(ab,ij))
!             write(6,'(3F10.5,F20.10)') (koord(kko,co2D(ab,ij)),kko=1,nko),V2D(ab,ij)
              call fitfu(nko,maxnc1D**2,nc2D(ij),n2D(ij),ab,koord(1,co2D(ab,ij)),ipot2D(1,1,ij),f)
            enddo
            call sfit(maxnc1D**2,nc2D(ij),np,n2D(ij),f,eni,wi,coeff2D(1,ij),ef,sig)
            dsig=(sig-sigr)*facte
            ddsig=(sig*sig-sigr*sigr)
            sigr=sig
            rko=iko
            sko=jko
            call collect_nmode_pes(nko,2)
            call chk4holes_2D(rko,sko,1.d0,nko,ncnD,coeffnD,ipotnD,0.d0,0)
            write(6,'(1x,"  ITER:",I3,"  NC:",I4,"  RMS:",F12.4," DEL:",F12.4,"  CONV:",2ES14.5E2)') &
            iter,nc2D(ij),sigr*facte,dsig,sigr*sigr,ddsig
!           write(6,'(1x,"  ITER:",I3,"  NC:",I4,"  RMS:",F12.4," DEL:",F12.4,"  CONV:",2ES17.10E2,"  HOLE:",I3)') &
!           iter,nc2D(ij),sigr*facte,dsig,sigr*sigr,thr_dsig_2D,abs(min(0,sign(1,rko)))
!           do ic=1,nc2D(ij)
!             write(6,'(1x,I5,F20.10,2x,3I3)') ic,coeff2D(ic,ij),(ipot2D(ic,kko,ij),kko=1,nko)
!           enddo
            if(iter.eq.1) cycle
!           if(rko.lt.0) cycle
            if(sigr*sigr.lt.thr_dsig_2D) exit
            if(abs(ddsig).lt.thr_ddsig_2D) exit
 !          if(iter.gt.1.and.abs(dsig).lt.6*thr_dsig/5.and.abs(sigr)*facte.lt.1.d0) exit
          enddo
!         write(6,*)
!         write(6,'(1x," COORD:",2I4,4x,"  ITER:",I3,"  NC:",I4,"  RMS:",F12.4,"  CONV:",ES12.5E2)') iko,jko,iter,nc2D(ij),sigr*facte,sigr*sigr
          write(6,'(/1x,"FITTED POTENTIAL"/)')
          do ic=1,nc2D(ij)
            isu=0
            do kko=1,nko
              isu=isu+ipot2D(ic,kko,ij)
            enddo
            write(6,'(1x,I5,F20.10,2x,3I3)') ic,coeff2D(ic,ij),(ipot2D(ic,kko,ij),kko=1,nko)
!           if(isu.eq.2) cycle
            write(20,'(F30.16,3I3)') coeff2D(ic,ij),(ipot2D(ic,kko,ij),kko=1,nko)
          enddo
          ! eval RMSD ON TRAIN AND TEST
          call vmult(n2D(ij),eni(:)-ef(:),wi,tmp)
          sig=sqrt(dble(sum(tmp(1:n2D(ij))*tmp(1:n2D(ij))))/dble(count(wi(1:n2D(ij)).gt.1.d-9)))
          write(6,'(/1X,"TRAIN STANDARD DEVIATION [A.U.] AND [CM-1]:",5X,F16.10,F12.4)') sig,sig*facte
          wi=1-wi
          call vmult(n2D(ij),eni(:)-ef(:),wi,tmp)
          if(count(wi(1:n2D(ij)).gt.1.d-9).ne.0) then
            sig=sqrt(dble(sum(tmp(1:n2D(ij))*tmp(1:n2D(ij))))/dble(count(wi(1:n2D(ij)).gt.1.d-9)))
            write(6,'(1X,"TEST  STANDARD DEVIATION [A.U.] AND [CM-1]:",5X,F16.10,F12.4/)') sig,sig*facte
          else
            write(6,*)
          endif
          wi=1-wi
          do ip=1,n2D(ij)
            jp=co2D(ip,ij)
            write(6,'(1x,2I8,":")',advance='NO') ip,jp
            do kko=1,nko
              write(6,'(F12.6)',advance='NO') koord(kko,jp)
            enddo
            write(6,'(3f16.10,F12.4,1x,A)') eni(ip),ef(ip),(eni(ip)-ef(ip)),(eni(ip)-ef(ip))*facte,cstep(nint(1+wi(ip)))
          enddo
          write(6,*)
          deallocate(f)
        enddo
      enddo
    endif
    if(nord.ge.3) then
      sigr=0.d0
      allocate(nc3D(nCk(nko,3)))
      nc3D=0
      allocate(coeff3D(maxnc1D**3,nCk(nko,3)))
      allocate(ipot3D(maxnc1D**3,nko,nCk(nko,3)))
      ijk=0
      do iko=1,nko-2
        do jko=iko+1,nko-1
          do kko=jko+1,nko
            ijk=ijk+1
            iter=0
            sigr=0.d0
            do while (iter.le.maxit3D)
              iter=iter+1
              if(allocated(f)) deallocate(f)
              icnt=0
              do p=3+sum(sym),3+sum(sym)+(iter-1)*(1+sym(iko)*sym(jko)*sym(kko))
                do ic=p,1,-1
                  if(sym(iko).eq.1.and.mod(ic,2).eq.1) cycle
                  do jc=p,1,-1
                    if(sym(jko).eq.1.and.mod(jc,2).eq.1) cycle
                    do kc=p,1,-1
                      if(sym(kko).eq.1.and.mod(kc,2).eq.1) cycle
                      if(ic+jc+kc.ne.p) cycle
                      icnt=icnt+1
                      ipot3D(icnt,iko,ijk)=ic
                      ipot3D(icnt,jko,ijk)=jc
                      ipot3D(icnt,kko,ijk)=kc
                    enddo
                  enddo
                enddo
              enddo
              nc3D(ijk)=icnt
!             do ic=1,nc3D(ijk)
!               write(6,'(1x,I4,":",3I3)') ic,(ipot3D(ic,lko,ijk),lko=1,nko)
!             enddo
              allocate(f(n3D(ijk),nc3D(ijk)))
              f=0.d0
              do abc=1,n3D(ijk)
                eni(abc)=V3D(abc,ijk)
                wi(abc)=w(co3D(abc,ijk))
!               write(6,'(3F10.5,F20.10)') (koord(kko,co2D(ab,ij)),kko=1,nko),V2D(ab,ij)
                call fitfu(nko,maxnc1D**3,nc3D(ijk),n3D(ijk),abc,koord(1,co3D(abc,ijk)),ipot3D(1,1,ijk),f)
              enddo
              call sfit(maxnc1D**3,nc3D(ijk),np,n3D(ijk),f,eni,wi,coeff3D(1,ijk),ef,sig)
              dsig=(sig-sigr)*facte
              ddsig=(sig*sig-sigr*sigr)
              sigr=sig
!             write(6,'(1x,"  ITER:",I3,"  NC:",I4,"  RMS:",F12.4,"  CONV:",F12.4)') iter,nc2D(ij),sigr*facte,dsig
!             do ic=1,nc2D(ij)
!               write(6,'(1x,I5,F20.10,2x,3I3)') ic,coeff2D(ic,ij),(ipot2D(ic,kko,ij),kko=1,nko)
!             enddo
              rko=iko
              sko=jko
              tko=kko
              call collect_nmode_pes(nko,3)
              call chk4holes_3D(rko,sko,tko,1.d0,nko,ncnD,coeffnD,ipotnD,0.d0,0)
              write(6,'(1x,"  ITER:",I3,"  NC:",I4,"  RMS:",F12.4," DEL:",F12.4,"  CONV:",2ES14.5E2)') &
              iter,nc3D(ijk),sigr*facte,dsig,sigr*sigr,ddsig
!             write(6,'(1x,"  ITER:",I3,"  NC:",I4,"  RMS:",F12.4," DEL:",F12.4,"  CONV:",2ES17.10E2,"  HOLE:",I3)') &
!             iter,nc3D(ijk),sigr*facte,dsig,sigr*sigr,thr_dsig_3D,abs(min(0,sign(1,rko)))
!             if(iter.gt.1.and.abs(dsig).lt.10*thr_dsig.and.abs(sigr)*facte.lt.1.d0) exit
              if(iter.eq.1) cycle 
              if(rko.lt.0) cycle
              if(sigr*sigr.lt.thr_dsig_3D) exit
              if(abs(ddsig).lt.thr_ddsig_3D) exit
            enddo
!           write(6,*)
!           write(6,'(1x," COORD:",3I4,"  ITER:",I3,"  NC:",I4,"  RMS:",F12.4,"  CONV:",F12.4)') iko,jko,kko,iter,nc3D(ijk),sigr*facte,abs(dsig)
            write(6,'(/1x,"FITTED POTENTIAL"/)')
            do ic=1,nc3D(ijk)
              write(6,'(1x,I5,F20.10,2x,3I3)') ic,coeff3D(ic,ijk),(ipot3D(ic,lko,ijk),lko=1,nko)
              write(20,'(F30.16,3I3)') coeff3D(ic,ijk),(ipot3D(ic,lko,ijk),lko=1,nko)
            enddo
            ! eval RMSD ON TRAIN AND TEST
            call vmult(n3D(ijk),eni(:)-ef(:),wi,tmp)
            sig=sqrt(dble(sum(tmp(1:n3D(ijk))*tmp(1:n3D(ijk))))/dble(count(wi(1:n3D(ijk)).gt.1.d-9)))
            write(6,'(/1X,"TRAIN STANDARD DEVIATION [A.U.] AND [CM-1]:",5X,F16.10,F12.4)') sig,sig*facte
            wi=1-wi
            call vmult(n3D(ijk),eni(:)-ef(:),wi,tmp)
            if(count(wi(1:n3D(ijk)).gt.1.d-9).ne.0) then
              sig=sqrt(dble(sum(tmp(1:n3D(ijk))*tmp(1:n3D(ijk))))/dble(count(wi(1:n3D(ijk)).gt.1.d-9)))
              write(6,'(1X,"TEST  STANDARD DEVIATION [A.U.] AND [CM-1]:",5X,F16.10,F12.4/)') sig,sig*facte
            else
              write(6,*)
            endif
            wi=1-wi
            do ip=1,n3D(ijk)
              jp=co3D(ip,ijk)
              write(6,'(1x,2I8,":")',advance='NO') ip,jp
              do lko=1,nko
                write(6,'(F12.6)',advance='NO') koord(lko,jp)
              enddo
              write(6,'(3f16.10,F12.4,1x,A)') eni(ip),ef(ip),(eni(ip)-ef(ip)),(eni(ip)-ef(ip))*facte,cstep(nint(1+wi(ip)))
            enddo
            write(6,*)
            deallocate(f)
          enddo
        enddo
      enddo
    endif
    rewind(20)
    nc=0
    do iko=1,nko
      nc=nc+nc1D(iko)
    enddo
    ij=0
    do iko=1,nko-1
      do jko=iko+1,nko
        ij=ij+1
        nc=nc+nc2D(ij)
      enddo
    enddo
    ijk=0
    do iko=1,nko-2
      do jko=iko+1,nko-1
        do kko=jko+1,nko
          ijk=ijk+1
          nc=nc+nc3D(ijk)
        enddo
      enddo
    enddo
    allocate(coeff(nc))
    allocate(ipot(nc,nko))
    do ic=1,nc
      read(20,*) coeff(ic),(ipot(ic,iko),iko=1,nko)
    enddo
    goto 1
    allocate(f(np,nc))
    ip=0
    do i=1,nko
      do a=1,n1D(iko)
        ip=ip+1
        call fitfu(nko,nc,nc,np,ip,koord(1,co1D(a,i)),ipot,f)
        eni(ip)=en(co1D(a,i))
      enddo
    enddo
    ij=0
    do iko=1,nko-1
      do jko=iko+1,nko
        ij=ij+1
        do ab=1,n2D(ij)
          ip=ip+1
          call fitfu(nko,nc,nc,np,ip,koord(1,co2D(ab,ij)),ipot,f)
          eni(ip)=en(co2D(ab,ij))
        enddo
      enddo
    enddo
    ijk=0
    do iko=1,nko-2
      do jko=iko+1,nko-1
        do kko=jko+1,nko
          ijk=ijk+1
          do abc=1,n3D(ijk)
            ip=ip+1
            call fitfu(nko,nc,nc,np,ip,koord(1,co3D(abc,ijk)),ipot,f)
            eni(ip)=en(co3D(abc,ijk))
          enddo
        enddo
      enddo
    enddo
!   write(0,'(1x,"PREPARING FINAL OPTIMIZED FIT")')
  else
    jp=0
    allocate(ncl(np))
    do ip=1,np
      ncl(ip)=1
      jp=jp+1
      eni(ip)=en(ip)
    enddo
  endif
  call sfit(nc,nc,np,ip,f,eni,w,coeff,ef,sig)
  write(6,'(/1x,"FINAL FITTED POTENTIAL"/)')
  write(rform1,'("(",I2,"I3",")")') nko
  do ic=1,nc
    write(6,'(1x,I5,":")',advance='NO') ic
    do iko=1,nko
      write(6,'(I3)',advance='NO') ipot(ic,iko)
    enddo
    write(6,'(F17.12)') coeff(ic)
  enddo
  write(6,'(/1X,"STANDARD DEVIATION [A.U.] AND [CM-1]:",5X,F16.10,F12.4/)') sig,sig*facte
  ! eval RMSD ON TRAIN AND TEST
  call vmult(np,eni(:)-ef(:),w,tmp)
  sig=sqrt(sum(tmp*tmp)/dble(count(w.gt.1.d-9)))
  write(6,'(/1X,"TRAIN STANDARD DEVIATION [A.U.] AND [CM-1]:",5X,F16.10,F12.4)') sig,sig*facte
  w=1-w
  call vmult(np,eni(:)-ef(:),w,tmp)
  if(count(w.gt.1.d-9).ne.0) then
    sig=sqrt(sum(tmp*tmp)/dble(count(w.gt.1.d-9)))
    write(6,'(1X,"TEST  STANDARD DEVIATION [A.U.] AND [CM-1]:",5X,F16.10,F12.4/)') sig,sig*facte
  else
    write(6,*)
  endif
  w=1-w
! write(6,'(/1X,"COMPARISON"/)')
  jp=0
  do ip=1,np
    if(ncl(ip).ne.1) cycle
    jp=jp+1
    write(6,'(1x,I5,":")',advance='NO') jp
    do iko=1,nko
      write(6,'(F12.6)',advance='NO') koord(iko,ip)
    enddo
    write(6,'(3f16.10,F12.4,F6.2)') eni(jp),ef(jp),(eni(jp)-ef(jp)),(eni(jp)-ef(jp))*facte,w(ip)
  enddo
1 continue
  read(5,'(8F10.8)',iostat=istat) dat
  if(istat.ne.0) stop
  nchk=dat(1)+0.1d0
  if(nchk.ge.1) then
    write(rform2,'("(",I2,"F10.8,F16.10",")")') nko
    write(6,'(/1x,"TEST POINTS",/1x,11("-")/)')
    jp=0
    sig=0
    chkloop: do
      read(5,trim(rform2),iostat=istat) koord(1:nko,1),zref
      if(istat.ne.0) exit chkloop
      jp=jp+1
      do iko=1,nko
        koord(iko,1)=(koord(iko,1)-refko(iko))*scalko(iko)
      enddo
      z=potfu(nko,koord(1:nko,1),nc,coeff,ipot)
      do iko=1,nko
        write(6,'(F12.6)',advance='NO') koord(iko,1)
      enddo
      write(6,'(3f16.10,F12.4)') zref,z,(z-zref),(z-zref)*facte
      sig=sig+(z-zref)**2
    enddo chkloop
    sig=sqrt(sig/jp)
    write(6,'(/1X,"STANDARD DEVIATION [A.U.] AND [CM-1]:",5X,F16.10,F12.4/)') sig,sig*facte
  endif 
  nchk=dat(2)+0.1d0
  if(nchk.ge.1) call check4holes(nko,nc,coeff,ipot)
! call minimize(nko,refko,nc,coeff,ipot)
! call shifte(nko,nc,coeff,ipot,refko,scalko)

end program
