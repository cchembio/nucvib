program NucFit

  use mod_version
  use mod_tools
  use mod_conversion
  use mod_symmetry
  use mod_nmode
  use mod_sampling
  use mod_fitting
  use mod_holes
  
  implicit none

  logical :: lautofit,lonly_nmode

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
  integer :: np,np0,npi,npj,npk,npiter,ip,jp,kp
  integer :: nc,ic,jc,kc,p,nord
  integer :: nref,nscal
  integer :: icnt
  integer :: maciter,miciter,iter
  integer :: macconv,micconv
  integer :: nchk,istat
  integer :: info
  integer :: icut
  integer, allocatable, dimension(:)   :: ncl
  integer, allocatable, dimension(:,:) :: ipot

  double precision :: sig,dsig,chi,dchi
  double precision :: sig_all,sig_train,sig_test
  double precision :: su
  double precision :: ecut
  double precision :: dat(8)
  double precision :: potfu,zref,z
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

  WRITE(6,'(/1x,49("="),/2x,14x,A,A,A,i4,A,/2x,A,/1x,49("="),/2x,A,A)') &
         "NucFIT ",trim(cver)," (",idat,")", &
  "C) Dr. Benjamin Schroeder <bschroe4 AT gwdg.de>","SHA1:  ",csha
  write(6,'(2x,"MODE:  ",A)') trim(cmode)
  write(6,'(2x,"BUILT: ",A,1x,A)') trim(cdate), trim(ctime) 
  write(6,'(2x,"FLAGS: ",A)') trim(cfflags)
  write(6,'(1x,49("="))')
  call init_conversion()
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
  icut=0
  if(dat(6).gt.1.d-9) then
    icut=1
    ecut=dat(6)/facte
  endif
  info=dat(7)
  lonly_nmode=.false.
  if(info.lt.0) then
    info=0
    lonly_nmode=.true.
  endif
! icut=0
! ecut=0.d0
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
  if(icut.eq.1) then
    write(6,'(1x,"ENERGY CUTOFF: ")',advance='NO')
    write(6,'(F8.1)') ecut*facte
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
  WRITE(6,'(1x,"PRINT LEVEL:  ",3I4)') info
  allocate(en(np))
  allocate(eni(np))
  allocate(ef(np))
  allocate(w(np))
  allocate(wi(np))
  allocate(koord(nko,np))
  write(rform2,'("(",I2,"F10.8,F16.10,F10.8",")")') nko
  do ip=1,np
    read(5,trim(rform2)) koord(1:nko,ip),en(ip),w(ip)
    do iko=1,nko
      koord(iko,ip)=(koord(iko,ip)-refko(iko))*scalko(iko)
    enddo
    if(w(ip).eq.0.d0) w(ip)=1.d0
  enddo
  call nmode_transform(nko,np,scalko,koord,en,w,icut,ecut)
  if(lonly_nmode) stop
  call nmode_init_1D_pots(nko,i)
  call build_fine_grid_1D(nko)
  do iko=1,nko
    call sampling_1D_init(maciter,iko,i,maxval(n1d),n1d(iko),abs(min1d(iko)),ind1d)
    do while (maciter.lt.100) 
      call sampling_1D_update(maciter,nko,np,maxval(n1d), &
                              iko,i,abs(min1d(iko)),n1d(i),co1D, &
                              ind1d,w,wi,npi)
      call fit_pot_init(miciter,nc1D(i),sig,micconv)
      do while (micconv.eq.0)
        call nmode_build_pot_1D(miciter,i,sym(iko),npi)
        call fit_pot_1D(i,nko,np,koord,eni,ef,wi,sig,dsig,chi,dchi,facte)
        call fit_chk_conv(1,i,miciter,chi,dchi,micconv)
        if(nc1D(i).eq.(npi-1)/(merge(1,2,sym(iko).eq.1))) micconv=4
        if(info.ge.2.and.micconv.eq.0) call sampling_iter_fit_print(maciter,miciter,npi,nc1D(i), &
                                                                    sig,dsig,chi,dchi,crit,macconv,info)
      enddo
      call eval_fine_grid_1D(nko,maciter,iko,i,nc1D(i),coeff1D(1,i),ipot1D(1,1,i),maxnc1D,macconv)
      call sampling_iter_fit_print(maciter,miciter,npi,nc1D(i),sig,dsig,chi,dchi,crit,macconv,min(1,info))
      if(macconv.le.0) cycle
      call sampling_eval_train_test_sig(n1D(i),eni,ef,wi,sig_train,sig_test,0)
      call fit_print_results(1,nko,i,n1D(i),np,nc1D(i),coeff1D(1,i),ipot1D(1,1,i),maxnc1D, &
                             koord,eni,ef,wi,sig_train,sig_test,facte,info)
      exit
    enddo
  enddo
  call nmode_collect_PES(nko,1)
  if(nord.ge.2) then
    call nmode_init_2D_pots(nko,ij)
    call build_fine_grid_2D(nko)
    do iko=1,nko-1
      do jko=iko+1,nko
        call sampling_2D_init(maciter,iko,jko,ij,maxval(n1d)-1,n1d(iko)-1,n1d(jko)-1,ind2d)
        do
          call sampling_2D_update(maciter,nko,np,maxval(n1d),iko,jko,ij,abs(min1d(iko)),abs(min1d(jko)), &
                                  n1D(iko)-1,n1D(jko)-1,co2D,ind2d,w,wi,npi,npj,npiter)
          call fit_pot_init(miciter,nc2D(ij),sig,micconv)
          do while(micconv.eq.0)
            call nmode_build_pot_2D(miciter,iko,jko,ij,sym(iko),npi,sym(jko),npj)
            call fit_pot_2D(ij,nko,np,koord,eni,ef,wi,sig,dsig,chi,dchi,facte)
            call fit_chk_conv(2,ij,miciter,chi,dchi,micconv)
            if(maxpsum.eq.2*min(npi,npj)) micconv=4
            if(info.ge.2.and.micconv.eq.0) call sampling_iter_fit_print(maciter,miciter,npiter,nc2D(ij),sig, &
                                                                        dsig,chi,dchi,crit,macconv,info)
          enddo
          call eval_fine_grid_2D(nko,maciter,iko,jko,ij,nc2D(ij),coeff2D(1,ij),ipot2D(1,1,ij),maxnc1D,macconv)
          call sampling_iter_fit_print(maciter,miciter,npiter,nc2D(ij),sig,dsig,chi,dchi,crit,macconv,min(1,info))
          if(macconv.le.0) cycle
          call sampling_eval_train_test_sig(n2D(ij),eni,ef,wi,sig_train,sig_test,0)
          call fit_print_results(2,nko,ij,n2D(ij),np,nc2D(ij),coeff2D(1,ij),ipot2D(1,1,ij),maxnc1D**2,koord,eni,ef, &
                                 wi,sig_train,sig_test,facte,info)
          exit
        enddo
      enddo
    enddo
    call nmode_collect_PES(nko,2)
  endif
  if(nord.ge.3) then
    call nmode_init_3D_pots(nko,ijk)
    call build_fine_grid_3D(nko)
    do iko=1,nko-2
      do jko=iko+1,nko-1
        do kko=jko+1,nko
          call sampling_3D_init(maciter,iko,jko,kko,ijk,maxval(n1d)-1,n1d(iko)-1,n1d(jko)-1,n1d(kko)-1,ind3d)
          do
            call sampling_3D_update(maciter,nko,np,maxval(n1d),iko,jko,jko,ijk,abs(min1d(iko)), &
                                    abs(min1d(jko)),abs(min1d(kko)),n1D(iko)-1,n1D(jko)-1,n1D(kko)-1, &
                                    co3D,ind3d,w,wi,npi,npj,npk,npiter)
            call fit_pot_init(miciter,nc3D(ijk),sig,micconv)
            do while(micconv.eq.0)
              call nmode_build_pot_3D(miciter,iko,jko,kko,ijk,sym(iko),npi,sym(jko),npj,sym(kko),npk)
              call fit_pot_3D(ijk,nko,np,koord,eni,ef,wi,sig,dsig,chi,dchi,facte)
              call fit_chk_conv(3,ijk,miciter,chi,dchi,micconv)
              if(maxpsum.eq.3*min(npi,min(npj,npk))) micconv=4
              if(info.ge.2.and.micconv.eq.0) call sampling_iter_fit_print(maciter,miciter,npiter,nc3D(ijk), &
                                                                          sig,dsig,chi,dchi,crit,macconv,info)
            enddo
            call eval_fine_grid_3D(nko,maciter,iko,jko,kko,ijk,nc3D(ijk),coeff3D(1,ijk),ipot3D(1,1,ijk),maxnc1D,macconv)
            call sampling_iter_fit_print(maciter,miciter,npiter,nc3D(ijk),sig,dsig,chi,dchi,crit,macconv,min(1,info))
            if(macconv.le.0) cycle
            call sampling_eval_train_test_sig(n3D(ijk),eni,ef,wi,sig_train,sig_test,0)
            call fit_print_results(3,nko,ijk,n3D(ijk),np,nc3D(ijk),coeff3D(1,ijk),ipot3D(1,1,ijk),maxnc1D**3,koord, &
                                   eni,ef,wi,sig_train,sig_test,facte,info)
            exit
          enddo
        enddo
      enddo
    enddo
    call nmode_collect_PES(nko,3)
  endif
  call nmode_print_PES(nko)
  call nmode_eval_pot_nD(nko,np,koord,en,ef,sig_all,0)
  call sampling_eval_train_test_sig(np,en,ef,w,sig_train,sig_test,0)
  call fit_print_final_results(nko,np,ncnd,coeffnD,ipotnD,koord,en,ef,w,sig_all,sig_train,sig_test,facte,info)
! call check4holes(nko,1,nord,ncnd,coeffnd,ipotnd)

end program
