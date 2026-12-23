subroutine rcn_vor

!$ use omp_lib
use constant
use variable
implicit none

!integer,parameter  :: rcnmax=500
integer,parameter  :: rcnmax=5000
integer,parameter  :: i1peri2max=10
real(dp) :: lmb(2,rcnmax),dist,lambda1,lambda2
integer  :: cn1(2),cn2(2)
integer  :: ii(2,rcnmax)
integer  :: i1,i2,i3,k
logical  :: lg1,lg2
integer  :: nrcn
integer  :: ii_i1i2(npmax,i1peri2max)

real(dp)    ::  chmin
real(dp)    ::  cbox1(3), cbox2(3)
real(dp)    ::  css(3*npmax)
integer     ::  ccn(2*npmax)
integer     ::  cii_i1i2(i1peri2max*npmax)

real     :: clock_start, clock_finish
integer  :: i,j,ij

do i=1, np
  do j=1, 3
    ij =  3*(i-1) + j
    css(ij) = ss(j,i)
  end do
end do
do i=1, np
  do j=1, 2
    ij =  2*(i-1) + j
    ccn(ij) = cn(j,i)
  end do
end do
chmin = value%hmin
cbox1 = value%box1
cbox2 = value%box2
cii_i1i2 = 0

!call cpu_time (clock_start)

if( np.gt.0 ) call find_rcn_point_cuda_wrapper(np,i1peri2max,chmin,cbox1,cbox2,css,ccn,cii_i1i2)

!call cpu_time(clock_finish)
!write(*,*) "find_rcn_point CPU Time = ", &
!           (clock_finish - clock_start), " seconds"

!write(*,*) "n, np ",n, np
!do i=1, 2*np
! write(111,'(i0)') ccn(i)
!end do
!do i=1, np*i1peri2max
! write(112,'(i0)') cii_i1i2(i)
!end do
!do i=1, np
!do j=1, i1peri2max
! ij = (i-1)*i1peri2max+j
! if(cii_i1i2(ij)>0) write(114,'(3i7)') i,j,cii_i1i2(ij)
!end do
!end do

do i=1, np
do j=1, i1peri2max
 ij = (i-1)*i1peri2max+j
 ii_i1i2(i,j) = cii_i1i2(ij)
end do
end do

!call cpu_time (clock_start)
nrcn = 0
do k=1,np
 do j=1,i1peri2max
  if(ii_i1i2(k,j) /= 0) then
    nrcn = nrcn + 1
    ii(1,nrcn) = k
    ii(2,nrcn) = ii_i1i2(k,j)
  endif
 enddo
enddo
!call cpu_time(clock_finish)
!write(*,*) "get i1 and i2  CPU Time = ", &
!           (clock_finish - clock_start), " seconds"

!write(*,*) "nrcn ", nrcn

!stop "rcn_vor CUDA C"


if(nrcn>=rcnmax) then
  print*, 'nrcn exceeds its maximum in ''rcn_vor''.'
  stop
endif 

!make reconnection
if(nrcn>0) then

  do k=1,nrcn
    i1  = ii(1,k)
    i2  = ii(2,k)
    lg1 = cn(1,i1)<0.and.cn(2,cn(2,i2))<0
    lg2 = cn(1,i2)<0.and.cn(2,cn(2,i1))<0
    !reconnection between legs of vortices
    if(lg1.or.lg2) then
      if(lg1) then
        i3 = cn(2,i2)
        ss(1:3,i1) = (ss(1:3,i1)+ss(1:3,cn(2,i1)) &
                     +ss(1:3,i2)+ss(1:3,cn(2,i2)))/four
        cn(2  ,i2) = i1
        cn(1  ,i1) = i2
        cn(2  ,i3) = i1
      else
        i3 = cn(2,i1)
        ss(1:3,i2) = (ss(1:3,i1)+ss(1:3,cn(2,i1)) &
                     +ss(1:3,i2)+ss(1:3,cn(2,i2)))/four
        cn(2  ,i1) = i2
        cn(1  ,i2) = i1
        cn(2  ,i3) = i2
      endif

      !remove a point
      call remove_point(i3)

      !update reconnection points
      where(ii(1:2,1:nrcn)==np+1) ii(1:2,1:nrcn) = i3

    !normal reconnection
    !elseif(all(lmb(1:2,k)>zero.and.lmb(1:2,k)<one)) then
    else
      cn1(1:2) = cn(1:2,i1)
      cn2(1:2) = cn(1:2,i2)
      cn(2,i1) = cn2(2)
      cn(2,i2) = cn1(2)
      cn(1,cn2(2)) = i1
      cn(1,cn1(2)) = i2
    endif
  enddo
endif

if(nrcn>0) call adjust(ss)

end subroutine rcn_vor

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine distance(i1,i2,dist,lambda1,lambda2)

use constant
use variable
implicit none

integer ,intent(in)   :: i1,i2
real(dp),intent(out)  :: dist,lambda1,lambda2
real(dp),dimension(3) :: ss1,ss2,ss1a,ss1b,ss2a,ss2b,ss1m,ss2m
real(dp)              :: det,a,b,c,d,e,f

call adjacent_points(ss,i1,ss1m,ss1a,ss1b)
call adjacent_points(ss,i2,ss2m,ss2a,ss2b)

a  = sum((ss1b-ss1a)*(ss1b-ss1a))
b  = sum((ss2b-ss2a)*(ss1a-ss1b))
c  = b !sum((ss1b-ss1a)*(ss2a-ss2b))
d  = sum((ss2b-ss2a)*(ss2b-ss2a))
e  = sum((ss2a-ss1a)*(ss1b-ss1a))
f  = sum((ss1a-ss2a)*(ss2b-ss2a))

det = a*d-b*c
if(det<tny*a*d) then
  ss1m  = half*(ss1a+ss1b)
  ss2m  = half*(ss2a+ss2b)
else
  lambda1 = (d*e-b*f)/det
  lambda2 = (a*f-c*e)/det
endif
lambda1 = max(min(lambda1,one),zero)
lambda2 = max(min(lambda2,one),zero)

ss1  = (one-lambda1)*ss1a+lambda1*ss1b
ss2  = (one-lambda2)*ss2a+lambda2*ss2b
dist = sqrt(sum((ss1-ss2)**2))

end subroutine distance

