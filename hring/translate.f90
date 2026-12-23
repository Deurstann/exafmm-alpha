subroutine translate(np,ss,rr)

use constant
use variable,only : cn
implicit none

integer ,intent(in)    :: np
real(dp),intent(in)    :: rr(3)
real(dp),intent(inout) :: ss(3,npmax)
integer :: i

do i=1,np
  ss(1:3,i) = ss(1:3,i)+rr(1:3)
enddo
    
end subroutine translate