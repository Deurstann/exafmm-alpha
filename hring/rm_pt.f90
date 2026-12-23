!This subroutine moves 'np'-th point to 'i'-th place
!in order to remove 'i'-th point.
subroutine remove_point(i)

use variable,only : np,cn,ss,vd
implicit none

integer,intent(in) :: i
integer            :: bw,fw

bw = cn(1,i) !previous point from 'i'
fw = cn(2,i) !next     point from 'i'

!connect adjacent points if 'i' is not on boundary
if(bw>0) cn(2,bw) = fw
if(fw>0) cn(1,fw) = bw

if(i/=np) then !move 'np' to 'i'
  ss(1:3,i) = ss(1:3,np)
  vd(    i) = vd(    np)
  cn(1:2,i) = cn(1:2,np)
  if(cn(1,i)==np) cn(1,i) = i
  if(cn(2,i)==np) cn(2,i) = i
  !update connection between adjacent points
  !if 'np' is not on boundary
  bw = cn(1,np)
  fw = cn(2,np)
  if(bw>0) cn(2,bw) = i
  if(fw>0) cn(1,fw) = i
endif
np = np-1

end subroutine remove_point