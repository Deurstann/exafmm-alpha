subroutine tt_nn(sm,si,sp,lm,lp,tt,nn,Ri)

use constant
use variable
implicit none

real(dp),intent(in)  :: sm(3),si(3),sp(3)
real(dp),intent(out) :: lm,lp,tt(3),nn(3),Ri
real(dp) :: llm(3),llp(3),am,ap,deno,lm2,lp2

llm = si-sm
llp = sp-si
lm2 = sum(llm**2)
lp2 = sum(llp**2)
lm  = sqrt(lm2)
lp  = sqrt(lp2)

deno = sqrt(sum((llp*lm2+llm*lp2)**2))
tt   = (llp*lm2+llm*lp2)/deno
deno = two*(lm2*lp2-(sum(llm*llp))**2)
if (deno > 1d-12*lm2*lp2) then
   am   = (lm2+sum(llm*llp))*lp2/deno
   ap   = (lp2+sum(llm*llp))*lm2/deno
   deno = sum((ap*llp-am*llm)**2)
   nn   = (llp*ap-llm*am)/deno
else
   nn   = zero
endif

Ri = one/max(sqrt(sum(nn**2)),value%CURVmin)

end subroutine tt_nn
