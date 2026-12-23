! variable
! rr     : 
! nplane : normal plane must be (xy_plane,yz_plane,zx_plane)
! sgn    : sgn, which is sign of vortex line, must be 1 or -1  
! npt    : the number of vortex point 
! bc     : boundary condition
! ierr   : error output
subroutine make_line(rr,nplane,sgn,bc,npt,ierr)

use constant
use variable
implicit none

integer ,intent(in ) :: sgn,npt,nplane,bc
integer ,intent(out) :: ierr
real(dp),intent(in ) :: rr(3)

integer  :: i
real(dp) :: delta

if(1/=abs(sgn))then
  write(*,*)''
  stop
endif

if(value%bnd(abs(nplane))/=bc)then
  write(*,*)'icchi sitenai yo!'
  stop
else
  if(Sld==bc)then
    delta=value%Box2(abs(nplane))/real((npt-1),dp)
  elseif(Prd==bc)then
    delta=value%Box2(abs(nplane))/real((npt  ),dp)
  else
    write(*,*)'senntaku ga machigatteru yo!'
    stop
  endif
endif

do i=1,npt
  ss(1:3,i+np)=rr(1:3)
  ss(abs(nplane),i+np)=sgn*(-value%Box1(abs(nplane))+(i-1)*delta)

  cn(1,i+np)=i+np-1
  cn(2,i+np)=i+np+1
enddo

if(Sld==bc)then
  cn(1,np+1  )=nplane
  cn(2,np+npt)=nplane
elseif(Prd==bc)then
  cn(1,np+1  )=np+npt
  cn(2,np+npt)=np+1
endif
np=np+npt

ierr=0
return

end subroutine make_line



