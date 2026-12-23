subroutine adjust(ss)

use constant
use variable,only : value,np,cn
implicit none

real(dp),intent(inout) :: ss(3,npmax)
integer  :: i,j

do i=1,np
  !adjust a point on the boundary
  do j=1,3
    if(any(cn(1:2,i)==-j)) then
      ss(j,i) = sign(value%Box1(j),ss(j,i))
    endif
  enddo
enddo

! this do loop was added to prevent from ss going outside the periodic domain for FMM
! cf. pt_into_box.f90
do j=1,3
  if(value%bnd(j)==Prd) then
    forall(i=1:np,abs(ss(j,i))>value%Box1(j))
      ss(j,i) = ss(j,i)-sign(value%Box2(j),ss(j,i))
    end forall
  endif
enddo

! this do loop was added to prevent from ss going outside the solid boundary for FMM
!do j=1,3
!  if(value%bnd(j)==Sld) then
!    forall(i=1:np,abs(ss(j,i))>value%Box1(j))
!      ss(j,i) = sign(value%Box1(j),ss(j,i))
!    end forall
!  endif
!enddo

end subroutine adjust
