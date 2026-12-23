subroutine points_into_box

use constant
use variable
implicit none

integer :: i,j

do j=1,3
  if(value%bnd(j)==Prd) then
    forall(i=1:np,abs(ss(j,i))>value%Box1(j))
      ss(j,i) = ss(j,i)-sign(value%Box2(j),ss(j,i))
    end forall
  endif
enddo

end subroutine points_into_box