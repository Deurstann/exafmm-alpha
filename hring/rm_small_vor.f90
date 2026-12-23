subroutine remove_small_vortex

use constant
use variable
implicit none

real(dp) :: vlen,sm(3),si(3),sp(3)
integer  :: i,l,n,fw,np_vor,lmin
logical,allocatable :: done(:)

allocate(done(1:np))
done(1:np) = .false.
!find point starting from slid boundary
i=1
do
  if(i>np) exit
  if(cn(1,i)<0.and.(.not.done(i))) then

    !measure length and the number of points
    l      = i
    vlen   = zero
    np_vor = 0
    do n=1,npmax
      fw      = cn(2,l) !next point from 'l'
      np_vor  = np_vor+1
      done(l) = .true.
      if(fw<0) exit
      call adjacent_points(ss,l,sm,si,sp)
      vlen = vlen+sqrt(sum((si(1:3)-sp(1:3))**2))
      l    = fw
    enddo

    if(np_vor<3.or.vlen<five*value%hmin) then
    !remove small vortex
      lmin = npmax
      l    = i
      do n=1,np_vor
        lmin = min(l,lmin)
        fw   = cn(2,l)
        if(fw==np) fw = l !because 'np' will be moved to 'l'
        done(l) = done(np)
        call remove_point(l)
        l = fw
        if(l<0) exit
      enddo
      i = lmin-1
    endif

  endif
  i = i+1
enddo


!find point of loop
i=1
do
  if(i>np) exit
  if(.not.done(i)) then

    !measure length and the number of points
    l      = i
    vlen   = zero
    np_vor = 0
    do n=1,npmax
      fw      = cn(2,l)
      np_vor  = np_vor+1
      done(l) = .true.
      call adjacent_points(ss,l,sm,si,sp)
      vlen = vlen+sqrt(sum((si(1:3)-sp(1:3))**2))
      l    = fw
      if(l==i) exit
    enddo

    if(np_vor<3.or.vlen<five*value%hmin) then
    !remove small vortex
      lmin = npmax
      l    = i
      do n=1,np_vor
        lmin = min(l,lmin)
        fw   = cn(2,l)
        if(fw==np) fw = l !because 'np' will be moved to 'l'
        done(l) = done(np)
        call remove_point(l)
        l = fw
        if(l==i.and.n/=1) exit
        !condition 'n/=1' prevents removal procedure
        !from terminating with not-removed points unfinished
        !when cn(2,i) = np
      enddo
      i = lmin-1
    endif

  endif
  i = i+1
enddo
deallocate(done)

end subroutine remove_small_vortex
