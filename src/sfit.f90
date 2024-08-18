subroutine sfit(nc,nci,np,npi,g,y,w,c,yf,sig)

  implicit none

  integer, intent(in) :: nc,nci,np,npi
  double precision,                     intent(out) :: sig
  double precision,      dimension(np), intent(in)  :: y,w
  double precision, dimension(npi,nci), intent(in)  :: g
  double precision,      dimension(nc), intent(out) :: c
  double precision,      dimension(np), intent(out) :: yf

  integer :: iko,ic,jc,kc,ip

  double precision :: s,so,uc
  double precision :: F(np,nc)
  double precision :: U(nc,nc)

  do ip=1,npi
    yf(ip)=y(ip)
    do ic=1,nci
      f(ip,ic)=g(ip,ic)
    enddo
  enddo
  do ic=1,nci
    do jc=1,ic
      so=0.d0
      do ip=1,npi
        so=so+f(ip,ic)**2*w(ip)
      enddo
      u(jc,ic)=0.d0
      s=0.d0
      do ip=1,npi
        S=s+f(ip,ic)*f(ip,jc)*w(ip)
      enddo
      if(jc.ne.ic) then
        do ip=1,npi
          f(ip,ic)=f(ip,ic)-s*f(ip,jc)
        enddo
        do kc=1,jc
          u(kc,ic)=u(kc,ic)-s*u(kc,jc)
        enddo
        cycle
      endif
      if(s.gt.so*1.d-6) s=1.d0/sqrt(s)
      u(ic,ic)=1.d0
      do ip=1,npi
        f(ip,ic)=f(ip,ic)*s
      enddo
      do kc=1,ic
        u(kc,ic)=u(kc,ic)*s
      enddo
    enddo
  enddo
  do ic=1,nci
    uc=0.d0
    c(ic)=0.d0
    do ip=1,npi
      uc=uc+yf(ip)*f(ip,ic)*w(ip)
    enddo
    do jc=1,ic
      c(jc)=c(jc)+uc*u(jc,ic)
    enddo
    do ip=1,npi
      yf(ip)=yf(ip)-f(ip,ic)*uc
    enddo
  enddo
  sig=0.d0
  do ip=1,npi
    sig=sig+yf(ip)**2*w(ip)
    yf(ip)=y(ip)-yf(ip)
  enddo
  sig=sqrt(sig/(npi-1))
  return

end subroutine
