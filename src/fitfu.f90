subroutine fitfu(nko,nc,nci,np,ip,koord,ipot,f) 

  implicit none

  integer,          intent(in)    :: nko,nc,nci,np,ip
  double precision, intent(in)    :: koord(nko)
  integer,          intent(in)    :: ipot(nc,nko)
  double precision, intent(inout) :: f(np,nci)

  integer :: ic,iko

  double precision :: cc(nko)
  double precision :: prod

  
  do ic=1,nci
    do iko=1,nko
      if(koord(iko).eq.0.d0.and.ipot(ic,iko).eq.0) then
        cc(iko)=1.d0
      else
        cc(iko)=koord(iko)**ipot(ic,iko)
      endif
    enddo
    prod=cc(1)
    do iko=2,nko
      prod=prod*cc(iko)
    enddo
    f(ip,ic)=prod
!   write(6,'(I6," IPOT:",3I3," CC:",3F10.5," PROD:",F10.5)') ic,(ipot(ic,iko),iko=1,nko),cc(:),prod
  enddo
  return

end subroutine
