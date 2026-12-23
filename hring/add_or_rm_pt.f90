subroutine add_or_remove_points

use constant
use variable
use functions
implicit none

real(dp),dimension(3) :: ti,tp,nni,nnp
real(dp),dimension(3) :: sm,si,sp,spp
real(dp) :: amax,amin,hm,hp,hpp,Ri,Rp
real(dp) :: limitmax,limitmin
integer  :: i,bw,fw
integer  :: j

amax = two*Pi/thirty
amin = two*Pi/sixty

i = 1
do while(i<=np)
  if(cn(2,i)>0) then
    call adjacent_points(ss,     i ,sm,si,sp )
    call adjacent_points(ss,cn(2,i),si,sp,spp)
    call tt_nn(sm,si,sp ,hm,hp ,ti,nni,Ri)
    call tt_nn(si,sp,spp,hp,hpp,tp,nnp,Rp)

    limitmax = amax*min(Ri,Rp)
    limitmin = amin*min(Ri,Rp)
    limitmax = min(limitmax,value%hmax)
    limitmin = max(limitmin,value%hmin)
    if(limitmax<limitmin) then
      limitmax = value%hmax
      limitmin = value%hmin
    endif

    if(hp>limitmax) then !add point
      if(i>=npmax) then
        write(*,*)'The number of vortex points exceeds its maximum.'
        stop
      endif
      np = np+1
      ss(1:3,np) = add(si,sp,nni,nnp)
      vd(    np) = half*(vd(i)+vd(cn(2,i)))
      bw       = i       !previous point from np
      fw       = cn(2,i) !next     point from np
      cn(1,np) = bw
      cn(2,np) = fw
      cn(2,bw) = np
      cn(1,fw) = np
!      if(ss(2,np)>value%Box1(2))then
!        write(*,*) np
!        write(*,*) ss(2,np)
!        write(*,*) ss(2,cn(1,np)), ss(2,cn(2,np))
!      endif
    elseif(cn(1,i)>0.and.hp<limitmin.and.hm<limitmin) then !remove point
      call remove_point(i)
      i = i-1
    endif
  endif
  i = i+1
enddo

call adjust(ss)
call remove_small_vortex

end subroutine add_or_remove_points
