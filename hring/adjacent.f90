subroutine adjacent_points(ss,i,sm,si,sp)

use constant
use variable,only : value,np,cn
implicit none

real(dp),intent(in)  :: ss(3,npmax)
real(dp),intent(out) :: sm(3),si(3),sp(3)
integer ,intent(in)  :: i
integer :: j

si(1:3) = ss(1:3,i)

if(cn(1,i)<0) then
  if(abs(cn(1,i))<=3) then !if the point is on a solid boundary
    j       = -cn(1,i)
    sm(1:3) =  ss(1:3,cn(2,i))
    where(abs(sm-si)>value%Box1)
      sm = sm-sign(value%Box2,sm-si)
    endwhere
    sm(j  ) = -sm(j)+sign(value%Box2(j),sm(j))
  endif
else
  sm(1:3) = ss(1:3,cn(1,i))
  ! translate a point lying on a periodic boundary
  where(abs(sm-si)>value%Box1)
    sm = sm-sign(value%Box2,sm-si)
  end where
endif

if(cn(2,i)<0) then
  if(abs(cn(2,i))<=3) then !if the point is on a solid boundary
    j       = -cn(2,i)
    sp(1:3) =  ss(1:3,cn(1,i))
    where(abs(sp-si)>value%Box1)
      sp = sp-sign(value%Box2,sp-si)
    endwhere
    sp(j  ) = -sp(j)+sign(value%Box2(j),sp(j))
  endif
else
  sp(1:3) = ss(1:3,cn(2,i))
  ! translate a point lying on a periodic boundary
  where(abs(sp-si)>value%Box1)
    sp = sp-sign(value%Box2,sp-si)
  end where
endif

end subroutine adjacent_points
