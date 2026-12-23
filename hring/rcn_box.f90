subroutine rcn_box

use constant
use variable
implicit none

integer,parameter :: rcnmax = 500
integer  :: ii(rcnmax),i,j,k,l,nrcn,fw
real(dp) :: dist,si(3),sm(3),sp(3),ss1(3),ss2(3)

do j=1,3
  !find reconnection point
  nrcn = 0
  if(value%bnd(j)==Sld) then
    do i=1,np
      dist  = value%box1(j)-abs(ss(j,i))
      vd(i) = min(vd(i),dist)

      if(dist<value%hmin.and.all(cn(1:2,i)/=-j)) then
        if(nrcn>=rcnmax) then
          write(*,*)'nrcn exceeds its maximum in ''rcn_box''.'
          stop
        endif
        nrcn     = nrcn+1
        ii(nrcn) = i
      endif

    enddo
  endif

  !make reconnection
  do k=1,nrcn
    i  = ii(k)
    fw = cn(2,i) !next point from i

    if(    cn(1,i)<0) then
      !start point of vortex jumps to other plane of box
      l = -cn(1,i)!boundary on which vortex was connected
      cn(1,i) = -j!boundary on which vortex will be connected
      ss(l,i) = sign(value%box1(l)-value%hmin,ss(l,i))
      ss(j,i) = sign(value%box1(j)           ,ss(j,i))
    elseif(cn(2,i)<0) then
      !end point of vortex jumps to other plane of box
      l = -cn(2,i)!boundary on which vortex was connected
      cn(2,i) = -j!boundary on which vortex will be connected
      ss(l,i) = sign(value%box1(l)-value%hmin,ss(l,i))
      ss(j,i) = sign(value%box1(j)           ,ss(j,i))
    else
      !normal reconnection to box
      call adjacent_points(ss,i,sm,si,sp)
      ss1(1:3) = half*(si(1:3)+sm(1:3))
      ss2(1:3) = half*(si(1:3)+sp(1:3))

      ss(1:3,i) = ss1(1:3)
      cn(2  ,i) = -j

      np         = np+1
      ss(1:3,np) = ss2(1:3)
      cn(1  ,np) = -j
      cn(2  ,np) = fw
      cn(1  ,fw) = np
    endif
  enddo!loop for nrcn

enddo !loop for coordinates

call adjust(ss)
call remove_small_vortex

end subroutine rcn_box