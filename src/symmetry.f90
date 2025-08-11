module mod_symmetry

  implicit none
  
  integer, allocatable, dimension(:)   :: sym
  integer, allocatable, dimension(:,:) :: degen
  integer, allocatable, dimension(:,:) :: mult

contains

subroutine build_mult_tab()

  implicit none

  integer :: i,j
  integer :: symsum,degsum

  ! First we need to determine the case we are on
  symsum=sum(sym)     ! how many symmetric modes do we have?
  degsum=sum(degen)/2 ! how many degenerate pairs are there? 
                      ! For single particle case this will either be 1 or 3 
                      ! (how ever 3 is VERY unlikely, since it would be an
                      ! isotropic potential (think H+ in a C60 cage)
  select case(symsum)
    case(0) 
      ! Totally anistropic with no Symmetry. So this will be C1 symmetry 
      ! and then everything is totally symmetric
      sym=1
      allocate(mult(1,1))
      mult=1
    case(1)
      ! also an easy one, no check for degen necessary (likely Cs symmetry)
      ! the mode that is sym(i)=1 will get symmetry 2 
      !                    | A'  A''
      !                -------------
      !                A'  | A'  A''
      !                A'' ! A'' A'
      sym=sym+1
      allocate(mult(2,2))
      do i=1,2
        do j=1,2
          if(i.eq.j) then
            mult(j,i)=1
          else
            mult(j,i)=2
          endif
        enddo
      enddo
    case(2)
      ! here we can have 2 cases: either the 2 sym modes are also degen (linear Cinfv molecules like HCN/HNC)
      !                           or they are non-degenerate (H3O2- where the C2 axis coincides with the non-sym coord)
      if(degsum.eq.1) then
        ! This is likely a linear system and we need 3 irreps   A1, E1, E2 (Ex are the two components of the degenerate mode)
        ! and the Table looks like this:
        !                   | A1  E1  E2
        !                ---------------   examples:  q1 = A1, q2a = E1, q2b = E2 (order is immaterial)
        !                A1 | A1  E1  E2              q2a*q2b = E1xE2 = E2
        !                E1 ! E1  A1  E1              q1*q2a*q2a = A1x(E1xE1) = A1xA1 = A1
        !                E2 | E2  E2  A1              q2a*q2a*q2b*q2b = (E1xE1)x(E2xE2) = A1xA1 = A1
        allocate(mult(3,3))
        j=1
        do i=1,3
          mult(i,i) = 1
          if(sym(i).eq.1) then
            j = j + 1
            sym(i) = j
          else
            sym(i) = 1
          endif
        enddo
        mult(2,1) = 2
        mult(3,1) = 3
        mult(1,2) = 2
        mult(3,2) = 3
        mult(1,3) = 3
        mult(2,3) = 2
      else
        ! This can be a case like H3O2- where the C2 axis coincides with one coordinate and the other 2 are orthogonal and thus
        ! change sign under the C2 operation. This will lead to a similar Table as case 1
        !                    | A   B  
        !                -------------
        !                A   | A   B  
        !                B   ! B   A 
        sym=sym+1
        allocate(mult(2,2))
        do i=1,2
          do j=1,2
            if(i.eq.j) then
              mult(j,i)=1
            else
              mult(j,i)=2
            endif
          enddo
        enddo
      endif 
    case(3) 
      ! here we can have 3 cases: 1) two of the sym modes are also degen (linear Dinfv molecules like FHF-)
      !                           2) all are non-degenerate (Some wild arrangement with different pairs of ligands orthogonal aligned)
      !                           3) all are degenerate (once 2 pairs are degen, all must be degen), this is 3D isotropic anharm
      !                              Oscillator ... let numerics do the symmetry...
      if(degsum.eq.1) then
        ! This is likely a linear system and we need 4 irreps  Ag, Au, E1u, E2u (Ex are the two components of the degenerate mode)
        ! Since all 3 modes are ungerade, we can actually ignore that and the Table looks like this:
        !                    |  A1  A2  E1  E2
        !                --------------------- 
        !                 A1 |  A1  A2  E1  E2
        !                 A2 |  A2  A1  E1  E2
        !                 E1 !  E1  E1  A1  E1
        !                 E2 |  E2  E2  E2  A1
        allocate(mult(4,4))
        j=2
        do i=1,4
          mult(i,i) = 1
          if(i.gt.size(sym,1)) cycle
          if(any(degen(:,i).eq.1)) then
            j = j + 1
            sym(i) = j
          else
            sym(i)=sym(i)+1
          endif
        enddo
        mult(2,1) = 2
        mult(3,1) = 3
        mult(4,1) = 4
        mult(1,2) = 2
        mult(3,2) = 3
        mult(4,2) = 4
        mult(1,3) = 3
        mult(2,3) = 3
        mult(4,3) = 4
        mult(1,4) = 4
        mult(2,4) = 4
        mult(3,4) = 3
      else if(degsum.eq.0) then
        ! Here we are using the  D2 Symmetry and assign the Bn symmetry to xyz
        !                    |  B1  B2  B3
        !                ----------------- 
        !               z=B1 |  A1  B3  B2
        !               y=B2 !  B3  A1  B1
        !               x=B3 |  B2  B1  A1
        sym(3)=2
        sym(2)=3
        sym(1)=4 
        allocate(mult(4,4))
        mult(1,1) = 1
        mult(2,1) = 2
        mult(3,1) = 3
        mult(4,1) = 4
        mult(1,2) = 2
        mult(2,2) = 1
        mult(3,2) = 4
        mult(4,2) = 3
        mult(1,3) = 3
        mult(2,3) = 4
        mult(3,3) = 1
        mult(4,3) = 2
        mult(1,4) = 4
        mult(2,4) = 3
        mult(3,4) = 2
        mult(4,4) = 1
      else
        ! This is the 3D isotropic anharmonic oscillator
        sym=1
        allocate(mult(1,1))
        mult=1
      endif 
  end select

end subroutine

integer function sym_product_1D(isym,ip) result (jsym)

  implicit none

  integer, intent(in)  :: isym,ip

  integer :: i

  jsym=isym
  do i=1,ip-1
    jsym=mult(jsym,isym)
  enddo

end function sym_product_1D

integer function sym_product_2D(isym,ip,jsym,jp) result (ksym)

  implicit none

  integer, intent(in)  :: isym,ip,jsym,jp

  integer :: i,j

  ksym=isym
  do i=1,ip-1
    ksym=mult(ksym,isym)
  enddo
  do j=1,jp
    ksym=mult(ksym,jsym)
  enddo

end function sym_product_2D

integer function sym_product_3D(isym,ip,jsym,jp,ksym,kp) result (lsym)

  implicit none

  integer, intent(in)  :: isym,ip,jsym,jp,ksym,kp

  integer :: i,j,k

  lsym=isym
  do i=1,ip-1
    lsym=mult(lsym,isym)
  enddo
  do j=1,jp
    lsym=mult(lsym,jsym)
  enddo
  do k=1,kp
    lsym=mult(lsym,ksym)
  enddo

end function sym_product_3D

end module mod_symmetry
