module mod_basis

  implicit none
  
  integer :: nbas  
  integer, allocatable, dimension(:,:) :: bas

contains

subroutine build_basis1d(nf1)
 
  implicit none

  integer, intent(in)  :: nf1 

  integer :: nn
  integer :: n1,i1
  integer :: ib1

  nn=0
  do i1=0,abs(nf1)
    nn=nn+1
    bas(1,nn)=i1+1
  enddo
  return

end subroutine

subroutine count_basis2d(nf1,nf2)
 
  implicit none

  integer, intent(in)  :: nf1,nf2 

  integer :: nn
  integer :: n1,i1,n2,i2
  integer :: n12

  nn=0
  if(nf1.gt.0) then
    do i1=0,nf1
      do i2=0,nf2
        nn=nn+1
      enddo
    enddo
  else
    n1=abs(nf1)
    n2=nf2
    n12=n1*n2
    do i1=0,n1
      do i2=0,n2
        if((i1*n2+i2*n1).gt.n12) cycle
        nn=nn+1
      enddo
    enddo
  endif
  nbas=nn
  return

end subroutine

subroutine build_basis2d(nf1,nf2)
 
  implicit none

  integer, intent(in)  :: nf1,nf2 

  integer :: nn
  integer :: n1,i1,n2,i2
  integer :: n12

  nn=0
  if(nf1.gt.0) then
    do i1=0,nf1
      do i2=0,nf2
        nn=nn+1
        bas(1,nn)=i1+1
        bas(2,nn)=i2+1
      enddo
    enddo
  else
    n1=abs(nf1)
    n2=nf2
    n12=n1*n2
    do i1=0,n1
      do i2=0,n2
        if(i1*n2+i2*n1.gt.n12) cycle
        nn=nn+1
        bas(1,nn)=i1+1
        bas(2,nn)=i2+1
      enddo
    enddo
  endif
  return

end subroutine

subroutine count_basis3d(nf1,nf2,nf3)
 
  implicit none

  integer, intent(in)  :: nf1,nf2,nf3

  integer :: nn
  integer :: n1,i1,n2,i2,n3,i3
  integer :: n12,n13,n23,n123

  nn=0
  if(nf1.gt.0) then
    do i1=0,nf1
      do i2=0,nf2
        do i3=0,nf3
          nn=nn+1
        enddo
      enddo
    enddo
  else
    n1=abs(nf1)
    n2=nf2
    n3=nf3
    n123=n1*n2*n3
    n12=n1*n2
    n13=n1*n3
    n23=n2*n3
    do i1=0,n1
      do i2=0,n2
        do i3=0,n3
          if(i1*n23+i2*n13+i3*n12.gt.n123) cycle
          nn=nn+1
        enddo
      enddo
    enddo
  endif
  nbas=nn
  return

end subroutine

subroutine build_basis3d(nf1,nf2,nf3)
 
  implicit none

  integer, intent(in)  :: nf1,nf2,nf3

  integer :: nn
  integer :: n1,i1,n2,i2,n3,i3
  integer :: n12,n13,n23,n123

  nn=0
  if(nf1.gt.0) then
    do i1=0,nf1
      do i2=0,nf2
        do i3=0,nf3
          nn=nn+1
          bas(1,nn)=i1+1
          bas(2,nn)=i2+1
          bas(3,nn)=i3+1
        enddo
      enddo
    enddo
  else
    n1=abs(nf1)
    n2=nf2
    n3=nf3
    n123=n1*n2*n3
    n12=n1*n2
    n13=n1*n3
    n23=n2*n3
    do i1=0,n1
      do i2=0,n2
        do i3=0,n3
          if(i1*n23+i2*n13+i3*n12.gt.n123) cycle
          nn=nn+1
          bas(1,nn)=i1+1
          bas(2,nn)=i2+1
          bas(3,nn)=i3+1
        enddo
      enddo
    enddo
  endif
  return

end subroutine

end module
