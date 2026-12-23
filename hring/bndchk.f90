subroutine bndcheck

use constant
use variable
use functions
use iomod,only : bndchk,bndfile
implicit none

!character(20) :: fmt1 = '(f10.5)'
character(20) :: fmt2 = '(3es12.3)'
character(20) :: fmt3 = '(a12)'


if(any(value%bnd(1:3)==Sld)) then
  open(bndchk,file=bndfile,status='replace')
  call bndcheck_box
  close(bndchk)
endif

contains
!!!!!!!!!!

subroutine bndcheck_box

real(dp),dimension(3) :: rr,vs,BS
integer :: i1,i2,i3,j2,j3,k,bnd(3),npimage

bnd(1:3) = value%bnd(1:3)
do i1=1,3
  i2 = i1+1
  i3 = i1+2
  if(i2>3) i2 = i2-3
  if(i3>3) i3 = i3-3
  if(value%bnd(i1)==Sld) then

    do k=1,2!do-loop for boundaries at negative and positive region
      if(i1==1.and.k==1) write(bndchk,*)'boundary at x = -Box(1)'
      if(i1==1.and.k==2) write(bndchk,*)'boundary at x =  Box(1)'
      if(i1==2.and.k==1) write(bndchk,*)'boundary at y = -Box(2)'
      if(i1==2.and.k==2) write(bndchk,*)'boundary at y =  Box(2)'
      if(i1==3.and.k==1) write(bndchk,*)'boundary at z = -Box(3)'
      if(i1==3.and.k==2) write(bndchk,*)'boundary at z =  Box(3)'
    
      do j3=-5,5,2
        do j2=-5,5,2
          rr(i1) = value%Box1(i1)*(-1)**k
          rr(i2) = value%Box1(i2)/five*j2
          rr(i3) = value%Box1(i3)/five*j3

          !velocity field without solid boundary
          value%bnd(i1) = No
          call make_image_vortex(npimage,ss)
          BS(1:3) = BiotSavart(npimage,ss,rr)

          !velocity field with all the vortices
          value%bnd(i1) = bnd(i1)
          call make_image_vortex(npimage,ss)
          vs(1:3) = BiotSavart(npimage,ss,rr)

          if(abs(BS(i1))>epsilon(BS(i1))) then
            write(bndchk,fmt2,advance='no')vs(i1)/BS(i1)
          else
            write(bndchk,fmt3,advance='no')'    infinity'
          endif

        enddo! j2-loop
        write(bndchk,*)
      enddo! j3-loop
    enddo! k-loop

  endif
enddo

end subroutine bndcheck_box

!!!!!!!!!!

end subroutine bndcheck
