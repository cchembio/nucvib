module mod_holes

  implicit none

  double precision, parameter :: co=2.d0

contains

subroutine check4holes(nko,na,ne,nc,cv,ip)

  implicit none

  integer, intent(in) :: nko
  integer, intent(in) :: na,ne
  integer, intent(in) :: nc
  double precision, intent(in) :: cv(nc)
  integer, intent(in) :: ip(nc,nko)
  
  integer :: nD
  integer :: icnt,jcnt
  integer :: i,j,ip1,nmr
  integer :: comb(nko)
  integer :: ic,iko

  double precision :: coord(nko)
  double precision :: vref,vt

  coord=0.d0
  vref=0.d0
  do ic=1,nc
    vt=cv(ic)
    do iko=1,nko
      vt=vt*coord(iko)**ip(ic,iko)
    enddo
    vref=vref+vt
  enddo
  write(6,*) vref
  !
  icnt=nko-1
  comb=0
  do nD=na,ne
    jcnt=0
    nmr=nko-nD
    i = 1
    comb(1)=1
    iloop: do while (i.gt.0)
      if(i.ne.nD) then
        ip1 = i+1
        do j = ip1, nD
          comb(j) = comb(j-1)+1
        enddo
      endif
      ! WORK WITH COMB
      icnt=icnt+1
      jcnt=jcnt+1
      write(6,'(1x,"I:",I2,2x,I1,"D","  J:",I1," XYZ:",3I2)') icnt,nd,jcnt,comb(1:nd)
      select case (nD)
        case(1)
          call chk4holes_1D(comb(1),1.d0,nko,nc,cv,ip,vref,1)
        case(2)
          call chk4holes_2D(comb(1),comb(2),1.d0,nko,nc,cv,ip,vref,1)
        case(3)
          call chk4holes_3D(comb(1),comb(2),comb(3),1.d0,nko,nc,cv,ip,vref,1)
      end select
      if(nD.eq.ne.and.any(comb.lt.0)) write(6,'(1x,A)') "HOLE IN PES DETECTED!!!"
      comb=abs(comb)
      ! END WORK WITH COMB
      i=nD
      do while (i.gt.0)
        if(comb(i).lt.nmr+i) then
          comb(i) = comb(i) + 1
          cycle iloop
        else
          i=i-1
        endif
      enddo
    enddo iloop
  enddo

end subroutine check4holes

subroutine chk4holes_1D(i,fco,nko,nc,cv,ip,vr,iprt)
 
  implicit none

  integer, intent(inout) :: i
  integer, intent(in)    :: nko,nc,iprt
  integer, intent(in)    :: ip(nc,nko)
  double precision, intent(in) :: fco
  double precision, intent(in) :: cv(nc)
  double precision, intent(in) :: vr

  integer :: is,ic,iko
  double precision :: coord(nko)
  double precision :: sig
  double precision :: v,vt

  coord=0.d0
  do is=1,2
    !
    sig=(-1.d0)**is
    coord(abs(i))=sig*fco*co
    if(iprt.eq.1) write(6,'(3F10.5)',advance='NO') coord
    !
    v=0.d0
    do ic=1,nc
      vt=cv(ic)
      do iko=1,nko
        vt=vt*coord(iko)**ip(ic,iko)
      enddo
      v=v+vt
    enddo
    !
    if(i.gt.0.and.v-vr.lt.0.d0) i=-i
    if(iprt.eq.1) write(6,'(1x," POT:",3F20.10,2I4)') v,v,v-vr,i
    !
  enddo

end subroutine

subroutine chk4holes_2D(i,j,fco,nko,nc,cv,ip,vr,iprt)
 
  implicit none

  integer, intent(inout) :: i,j
  integer, intent(in)    :: nko,nc,iprt
  integer, intent(in)    :: ip(nc,nko)
  double precision, intent(in) :: fco
  double precision, intent(in) :: cv(nc)
  double precision, intent(in) :: vr

  integer :: is,js
  integer :: ic,iko
  double precision :: coord(nko)
  double precision :: sig
  double precision :: v,vt
  double precision :: v1d,v2d

  coord=0.d0
  do is=1,2
    !
    sig=(-1.d0)**is
    coord(abs(i))=sig*fco*co
    do js=1,2
      !
      sig=(-1.d0)**js
      coord(abs(j))=sig*fco*co
      if(iprt.ne.0) write(6,'(3F10.5)',advance='NO') coord
      !
      v1d=0.d0
      v2d=0.d0
      v=0.d0
      do ic=1,nc
        vt=cv(ic)
        do iko=1,nko
          vt=vt*coord(iko)**ip(ic,iko)
        enddo
        v=v+vt
        if(count(ip(ic,:).eq.0).eq.2) v1d=v1d+vt
        if(count(ip(ic,:).eq.0).eq.1) v2d=v2d+vt
      enddo
      !
      if(i+j.gt.0.and.v-vr.lt.0.d0) then 
        i=-i
        j=-j
      endif
      if(iprt.ne.0) write(6,'(1x," POT:",4F20.10,2I4)') v1d,v2d,v,v-vr,i,j
      !
    enddo
  enddo

end subroutine

subroutine chk4holes_3D(i,j,k,fco,nko,nc,cv,ip,vr,iprt)
 
  implicit none

  integer, intent(inout) :: i,j,k
  integer, intent(in)    :: nko,nc,iprt
  integer, intent(in)    :: ip(nc,nko)
  double precision, intent(in) :: fco
  double precision, intent(in) :: cv(nc)
  double precision, intent(in) :: vr

  integer :: is,js,ks
  integer :: ic,iko
  double precision :: coord(nko)
  double precision :: sig
  double precision :: v,vt
  double precision :: v1d,v2d,v3d

  coord=0.d0
  do is=1,2
    sig=(-1.d0)**is
    coord(abs(i))=sig*fco*co
    do js=1,2
      sig=(-1.d0)**js
      coord(abs(j))=sig*fco*co
      do ks=1,2 
        sig=(-1.d0)**ks
        coord(abs(k))=sig*fco*co
        if(iprt.ne.0) write(6,'(3F10.5)',advance='NO') coord
        !
        v=0.d0
        v1d=0.d0
        v2d=0.d0
        v3d=0.d0
        do ic=1,nc
          vt=cv(ic)
          do iko=1,nko
            vt=vt*coord(iko)**ip(ic,iko)
          enddo
          v=v+vt
          if(count(ip(ic,:).eq.0).eq.2) v1d=v1d+vt
          if(count(ip(ic,:).eq.0).eq.1) v2d=v2d+vt
          if(count(ip(ic,:).eq.0).eq.0) v3d=v3d+vt
        enddo
        !
        if(i+j+k.gt.0.and.v-vr.lt.0.d0) then 
          i=-i
          j=-j
          k=-k
        endif
        if(iprt.ne.0) write(6,'(1x," POT:",5F20.10,3I4)') v1d,v2d,v3d,v,v-vr,i,j,k
        !
      enddo
    enddo
  enddo

end subroutine

end module
