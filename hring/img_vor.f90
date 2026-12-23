!This entire subroutine makes image vortices
!in unused region of ss.
subroutine make_image_vortex(npimage,ss)

use constant
use variable,only : value,np,cn
implicit none

integer ,intent(out)   :: npimage
real(dp),intent(inout) :: ss(3,npmax)

call make_image_vortex_box

contains
!!!!!!!!!!

subroutine make_image_vortex_box

!integer  :: ii,i,j1,j2,j3,k,reverse
integer  :: ii,j1,j2,j3,reverse
real(dp) :: sgn(3)

!set sign that decides whether image vortices should be reversed
where(value%bnd(1:3)==Sld) sgn(1:3) = -one !      reverse the sign of coordinates
where(value%bnd(1:3)==Prd) sgn(1:3) =  one !don't reverse the sign of coordinates

ii = np
do j1=1,3
  j2 = j1+1
  j3 = j1+2
  if(j2>3) j2 = j2-3
  if(j3>3) j3 = j3-3

  if(value%bnd(j1)==Sld.or.value%bnd(j1)==Prd) then
    !image vortices over faces
    if(sgn(j1)>0) reverse = No
    if(sgn(j1)<0) reverse = Yes

    call check_the_number_of_points(ii+2*np)
    ss(j1,ii+1:ii+np) = ss(j1,1:np)*sgn(j1)+value%Box2(j1)
    ss(j2,ii+1:ii+np) = ss(j2,1:np)
    ss(j3,ii+1:ii+np) = ss(j3,1:np)
    call cn_for_image_vortex(ii,reverse)

    ss(j1,ii+1:ii+np) = ss(j1,1:np)*sgn(j1)-value%Box2(j1)
    ss(j2,ii+1:ii+np) = ss(j2,1:np)
    ss(j3,ii+1:ii+np) = ss(j3,1:np)
    call cn_for_image_vortex(ii,reverse)

    if(value%bnd(j2)==Sld.or.value%bnd(j2)==Prd) then
      !image vortices over sides
      if(sgn(j1)*sgn(j2)>0) reverse = No
      if(sgn(j1)*sgn(j2)<0) reverse = Yes

      call check_the_number_of_points(ii+4*np)
      ss(j1,ii+1:ii+np) = ss(j1,1:np)*sgn(j1)+value%Box2(j1)
      ss(j2,ii+1:ii+np) = ss(j2,1:np)*sgn(j2)+value%Box2(j2)
      ss(j3,ii+1:ii+np) = ss(j3,1:np)
      call cn_for_image_vortex(ii,reverse)

      ss(j1,ii+1:ii+np) = ss(j1,1:np)*sgn(j1)-value%Box2(j1)
      ss(j2,ii+1:ii+np) = ss(j2,1:np)*sgn(j2)+value%Box2(j2)
      ss(j3,ii+1:ii+np) = ss(j3,1:np)
      call cn_for_image_vortex(ii,reverse)

      ss(j1,ii+1:ii+np) = ss(j1,1:np)*sgn(j1)+value%Box2(j1)
      ss(j2,ii+1:ii+np) = ss(j2,1:np)*sgn(j2)-value%Box2(j2)
      ss(j3,ii+1:ii+np) = ss(j3,1:np)
      call cn_for_image_vortex(ii,reverse)

      ss(j1,ii+1:ii+np) = ss(j1,1:np)*sgn(j1)-value%Box2(j1)
      ss(j2,ii+1:ii+np) = ss(j2,1:np)*sgn(j2)-value%Box2(j2)
      ss(j3,ii+1:ii+np) = ss(j3,1:np)
      call cn_for_image_vortex(ii,reverse)

    endif
  endif
enddo

!image vortices over vertices
if(all(value%bnd(1:3)==Sld.or.value%bnd(1:3)==Prd)) then
  if(sgn(1)*sgn(2)*sgn(3)>0) reverse = No
  if(sgn(1)*sgn(2)*sgn(3)<0) reverse = Yes

  call check_the_number_of_points(ii+8*np)
  ss(1,ii+1:ii+np) = ss(1,1:np)*sgn(1)+value%Box2(1)
  ss(2,ii+1:ii+np) = ss(2,1:np)*sgn(2)+value%Box2(2)
  ss(3,ii+1:ii+np) = ss(3,1:np)*sgn(3)+value%Box2(3)
  call cn_for_image_vortex(ii,reverse)

  ss(1,ii+1:ii+np) = ss(1,1:np)*sgn(1)-value%Box2(1)
  ss(2,ii+1:ii+np) = ss(2,1:np)*sgn(2)+value%Box2(2)
  ss(3,ii+1:ii+np) = ss(3,1:np)*sgn(3)+value%Box2(3)
  call cn_for_image_vortex(ii,reverse)

  ss(1,ii+1:ii+np) = ss(1,1:np)*sgn(1)+value%Box2(1)
  ss(2,ii+1:ii+np) = ss(2,1:np)*sgn(2)-value%Box2(2)
  ss(3,ii+1:ii+np) = ss(3,1:np)*sgn(3)+value%Box2(3)
  call cn_for_image_vortex(ii,reverse)

  ss(1,ii+1:ii+np) = ss(1,1:np)*sgn(1)-value%Box2(1)
  ss(2,ii+1:ii+np) = ss(2,1:np)*sgn(2)-value%Box2(2)
  ss(3,ii+1:ii+np) = ss(3,1:np)*sgn(3)+value%Box2(3)
  call cn_for_image_vortex(ii,reverse)

  ss(1,ii+1:ii+np) = ss(1,1:np)*sgn(1)+value%Box2(1)
  ss(2,ii+1:ii+np) = ss(2,1:np)*sgn(2)+value%Box2(2)
  ss(3,ii+1:ii+np) = ss(3,1:np)*sgn(3)-value%Box2(3)
  call cn_for_image_vortex(ii,reverse)

  ss(1,ii+1:ii+np) = ss(1,1:np)*sgn(1)-value%Box2(1)
  ss(2,ii+1:ii+np) = ss(2,1:np)*sgn(2)+value%Box2(2)
  ss(3,ii+1:ii+np) = ss(3,1:np)*sgn(3)-value%Box2(3)
  call cn_for_image_vortex(ii,reverse)

  ss(1,ii+1:ii+np) = ss(1,1:np)*sgn(1)+value%Box2(1)
  ss(2,ii+1:ii+np) = ss(2,1:np)*sgn(2)-value%Box2(2)
  ss(3,ii+1:ii+np) = ss(3,1:np)*sgn(3)-value%Box2(3)
  call cn_for_image_vortex(ii,reverse)

  ss(1,ii+1:ii+np) = ss(1,1:np)*sgn(1)-value%Box2(1)
  ss(2,ii+1:ii+np) = ss(2,1:np)*sgn(2)-value%Box2(2)
  ss(3,ii+1:ii+np) = ss(3,1:np)*sgn(3)-value%Box2(3)
  call cn_for_image_vortex(ii,reverse)
endif

npimage = ii

end subroutine make_image_vortex_box

!!!!!!!!!!

!This subroutine stops the execution if the number
!of points exceeds the maximum.
subroutine check_the_number_of_points(i)

integer,intent(in) :: i

if(i>npmax) then
  write(*,*)'The number of points exceeds its maxium.'
  stop
endif

end subroutine check_the_number_of_points

!!!!!!!!!!

!This subroutine sets value of cn for image vortex.
subroutine cn_for_image_vortex(ii,reverse)

integer,intent(inout) :: ii
integer,intent(in)    :: reverse
integer :: k,bw,fw

where(cn(1:2,1:np)>0)
  cn(1:2,ii+1:ii+np) = cn(1:2,1:np)+ii
elsewhere
  cn(1:2,ii+1:ii+np) = cn(1:2,1:np)
end where

if(reverse==Yes) then
!reverse vortex
  do k=ii+1,ii+np
    bw = cn(1,k)
    fw = cn(2,k)
    cn(1,k) = fw
    cn(2,k) = bw
  enddo
endif

ii = ii+np

end subroutine cn_for_image_vortex

!!!!!!!!!!

end subroutine make_image_vortex
