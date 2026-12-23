! variable
! rr  : position of center
! aa  : vector normal to ring
! R   : radius of ring
! npt : the number of points
subroutine make_ring(rr,aa,R,npt)

use constant
use variable,only : np,cn,ss
implicit none

integer ,intent(in) :: npt
real(dp),intent(in) :: rr(3),aa(3),R
real(dp) :: a,nn(3),xx(3),the,phi
integer  :: i

a = sqrt(sum(aa(1:3)**2))
if(a<epsilon(a)) then
  write(*,*)'Wrong value is invoked as variable.'
  stop
endif
nn(1:3) = aa(1:3)/a

if(nn(3)>one-tny) then
  the = zero
  phi = zero
else
  the = acos(nn(3))
  phi = acos(nn(1)/sin(the))
  if(0>nn(2))phi=two*Pi-phi
endif

do i=1,npt
  xx(1) = R*cos(2*Pi/npt*i)
  xx(2) = R*sin(2*Pi/npt*i)
  xx(3) = zero

  ss(1,i+np) = rr(1)+xx(1)*cos(the)*cos(phi)-xx(2)*sin(phi)
  ss(2,i+np) = rr(2)+xx(1)*cos(the)*sin(phi)+xx(2)*cos(phi)
  ss(3,i+np) = rr(3)-xx(1)*sin(the)

  cn(1,i+np) = i+np-1
  cn(2,i+np) = i+np+1
enddo
cn(1,np+1  ) = np+npt
cn(2,np+npt) = np+1
np = np+npt

end subroutine make_ring
