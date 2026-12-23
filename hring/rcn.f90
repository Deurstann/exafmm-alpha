subroutine rcn

use constant
use variable
use mpimod
implicit none

real(dp) :: rr(3)

vd(1:np) = maxval(value%box2(1:3))

call rcn_vor
if(myrank==0) call rcn_box

! vortex-vortex reconnection over periodic boundary
if(any(value%bnd(1:3)==Prd)) then
  if(myrank==0) then
    rr(1:3) = zero
    where(value%bnd(1:3)==Prd) rr(1:3) = value%Box1(1:3)
    call translate(np,ss, rr)
    call points_into_box
  endif
  call rcn_vor
  if(myrank==0) then
    call translate(np,ss,-rr)
    call points_into_box
  endif
endif

if(myrank==0) call remove_small_vortex

end subroutine rcn
