subroutine config

use constant
use variable
use iomod
implicit none

real(dp)  ::  nn(3),rr(3)
real(dp)  ::  distance_of_loops
integer   ::  i,j,k
integer   ::  sig1, sig2, sig3
integer   ::  number_of_loops(3)
integer   ::  m
integer   ::  mmax_0
integer   ::  mmax_p1
integer   ::  mmax_m1
integer   ::  ii
integer   ::  ii_min
integer   ::  np_b1
integer   ::  nr, nt, nrt
real(dp)  ::  a0, da
real(dp)  ::  ss_dx, ss_dz
real(dp)  ::  space_line

integer,allocatable::seed(:)

np = 0
!if(value%continue/=0) then! one ring
if(value%continue==0) then! one ring
  if(value%fig==1) then
    nn(1:3)   = zero
    nn(1)     = one
    rr(1:3)   = zero
    call make_ring(rr,nn,value%Rring,50)

  elseif(value%fig==2) then! ring and line
    nn(1:3)   = zero
    nn(1  )   = one
    rr(1:3)   = zero
    rr(1)     = -0.10d0*value%box1(1)
    call make_ring(rr,nn,value%Rring,50)

!    np = np + 50
!    do i=51,np
!      ss(:,i) = zero
!      ss(3,i) = (i-50)*value%Box2(3)/(np-50) - value%Box1(3)
!      ss(1,i) = -value%dist
!      cn(1,i) = i-1
!      cn(2,i) = i+1
!    enddo
!    cn(1,51) = np
!    cn(2,np) = 51

    nn(1:3) =  zero
    nn(1  ) = -one
    rr(1:3) =  zero
    rr(1  ) =  0.10d0*value%box1(1)
    rr(3  ) =  0.4*value%Rring
    call make_ring(rr,nn,value%Rring,50)

  elseif(value%fig==3) then! six rings
    do j=1,3
      nn(1:3) =  zero
      nn(j  ) = -one
      rr(1:3) =  zero
      rr(j  ) =  value%Rring+value%Rring/ten
      call make_ring(rr,nn,value%Rring,50)

      nn(j) = -nn(j)
      rr(j) = -rr(j)
      call make_ring(rr,nn,value%Rring,50)
    enddo

  elseif(value%fig==4) then! two strafght vortex along y-axis
!  elseif(value%fig==4) then! one strafght vortex along y-axis
    !! avarable when the vortex direction is periodic boundary.
    np = 50
    do i=1,np
      ss(:,i) = zero
      ss(2,i) = i*value%Box2(2)/np - value%Box1(2)
      ss(1,i) = value%dist
      cn(1,i) = i-1
      cn(2,i) = i+1
    enddo
    cn(1,1)  = np
    cn(2,np) = 1

    np = np + 50
    do i=51,np
      ss(:,i) = zero
      ss(3,i) = (i-50)*value%Box2(3)/(np-50) - value%Box1(3)
      ss(1,i) = -value%dist
      cn(1,i) = i-1
      cn(2,i) = i+1
    enddo
    cn(1,51) = np
    cn(2,np) = 51

!  elseif(value%fig==4) then! straight vortex along z-axis
!
!    rr(1:3)=zero
!    rr(2  )=value%Box1(2)/two
!    call make_line(rr,xy_plane,1,Sld,50,ierr)
!

  elseif(value%fig==5) then ! half ring on z-x plane propagate to -x
    np = 25
    do i=1,np
      ss(1,i) = zero
      ss(2,i) = -value%Rring*cos(half*Pi+Pi*(i-1)/(np-1)) -value%Box1(2)
      ss(3,i) =  value%Rring*sin(half*Pi+Pi*(i-1)/(np-1))
      cn(1,i) = i+1
      cn(2,i) = i-1
    enddo
    cn(1,np)  = zx_plane
    cn(2,1)   = zx_plane

!  elseif(value%fig==5) then!half ring on y-z plane
!    np = 25
!    do i=1,np
!      ss(1,i) = value%Rring*cos(half*Pi+Pi*(i-1)/(np-1))+value%Box1(1)
!      ss(2,i) = value%Rring*sin(half*Pi+Pi*(i-1)/(np-1))
!      ss(3,i) = zero
!
!      cn(1,i) = i-1
!      cn(2,i) = i+1
!    enddo
!    cn(1,1 ) = yz_plane
!    cn(2,np) = yz_plane

  elseif(value%fig==6) then!randomly oriented loops
!Get same "seed". 
!!      seed=3
!Set "seed" to produce random number obey to system time.
!!      call random_seed(put=seed)
!    number_of_loops(1) = aint(value%Box1(1) / value%Rring /2)
    number_of_loops(1) = aint(value%Box1(1) / value%Rring /2)
    number_of_loops(2) = aint(value%Box1(2) / value%Rring /2)
    number_of_loops(3) = aint(value%Box1(3) / value%Rring /2)
    distance_of_loops = maxval(value%Box1(:)) / maxval(number_of_loops(:))
    rr(1:3) = zero
    do i=1,number_of_loops(1)
    do j=1,number_of_loops(2)
    do k=1,number_of_loops(3)
      do sig1=-1,1,2; do sig2=-1,1,2; do sig3=-1,1,2
        rr(1) = (i-0.5) * distance_of_loops
        rr(2) = (j-0.5) * distance_of_loops
        rr(3) = (k-0.5) * distance_of_loops
        rr(1) = rr(1) * sig1
        rr(2) = rr(2) * sig2
        rr(3) = rr(3) * sig3
        call random_number(nn(1:3))
        call make_ring(rr,nn,value%Rring,40)
      end do; end do; end do
    end do
    end do
    end do
  elseif(value%fig==7)then
    np = 50
    do i=1,np
      ss(:,i) = zero
      ss(3,i) = i*value%Box2(3)/np - value%Box1(3)
      ss(1,i) = value%Rring*cos( 4*ss(3,i)*2*pi/value%box1(3) )
      ss(2,i) = value%Rring*sin( 4*ss(3,i)*2*pi/value%box1(3) )
      cn(1,i) = i-1
      cn(2,i) = i+1
    enddo
    cn(1,1)  = np
    cn(2,np) = 1
  elseif(value%fig==8) then! bundle of strafght vortex along y-axis
    !! avarable when the vortex direction is periodic boundary.
!    space_line = value%box2(1)/20
    space_line = value%box2(1)/10
    mmax_0=3
    mmax_p1=2
    mmax_m1=2
    np = 0
    ! y=0
    do m=1,mmax_0
      ss_dx = (m-2)*space_line
      ss_dz = zero
      np = np + 50
      ii_min = 50*(m-1)
      do i=1,50
        ii = i + ii_min
        ss(:,ii) = zero
        ss(2,ii) = i*value%Box2(2)/50 - value%Box1(2)
        ss(1,ii) = value%dist
        ss(1,ii) = ss(1,ii) + ss_dx
        ss(3,ii) = ss(3,ii) + ss_dz
        cn(1,ii) = ii-1
        cn(2,ii) = ii+1
      enddo
      cn(1,1+ii_min)  = np
      cn(2,np) = 1 + ii_min
    enddo
    ! y=sqrt(3)/2
    do m=1,mmax_p1
      ss_dx = (m-1-half)*space_line
      ss_dz = half*1.7320508d0*space_line
      np = np + 50
      ii_min = 50*(m+mmax_0-1)
      do i=1,50
        ii = i + ii_min
        ss(:,ii) = zero
        ss(2,ii) = i*value%Box2(2)/50 - value%Box1(2)
        ss(1,ii) = value%dist
        ss(1,ii) = ss(1,ii) + ss_dx
        ss(3,ii) = ss(3,ii) + ss_dz
        cn(1,ii) = ii-1
        cn(2,ii) = ii+1
      enddo
      cn(1,1+ii_min)  = np
      cn(2,np) = 1 + ii_min
    enddo
    ! y=-sqrt(3)/2
    do m=1,mmax_m1
      ss_dx = (m-1-half)*space_line
      ss_dz = -half*1.7320508d0*space_line
      np = np + 50
      ii_min = 50*(m+mmax_0+mmax_p1-1)
      do i=1,50
        ii = i + ii_min
        ss(:,ii) = zero
        ss(2,ii) = i*value%Box2(2)/50 - value%Box1(2)
        ss(1,ii) = value%dist
        ss(1,ii) = ss(1,ii) + ss_dx
        ss(3,ii) = ss(3,ii) + ss_dz
        cn(1,ii) = ii-1
        cn(2,ii) = ii+1
      enddo
      cn(1,1+ii_min)  = np
      cn(2,np) = 1 + ii_min
    enddo
  elseif(value%fig==9) then! 2 bundles of strafght vortex along y-axis and z-axis
    !! avarable when the vortex direction is periodic boundary.
    space_line = value%box2(1)/40
    ! y-axis
    mmax_0=3
    mmax_p1=2
    mmax_m1=2
    np = 0
    ! y=0
    do m=1,mmax_0
      ss_dx = (m-2)*space_line
      ss_dz = zero
      np = np + 50
      ii_min = 50*(m-1)
      do i=1,50
        ii = i + ii_min
        ss(:,ii) = zero
        ss(2,ii) = i*value%Box2(2)/50 - value%Box1(2)
        ss(1,ii) = value%dist
        ss(1,ii) = ss(1,ii) + ss_dx
        ss(3,ii) = ss(3,ii) + ss_dz
        cn(1,ii) = ii-1
        cn(2,ii) = ii+1
      enddo
      cn(1,1+ii_min)  = np
      cn(2,np) = 1 + ii_min
    enddo
    ! y=sqrt(3)/2
    do m=1,mmax_p1
      ss_dx = (m-1-half)*space_line
      ss_dz = half*1.7320508d0*space_line
      np = np + 50
      ii_min = 50*(m+mmax_0-1)
      do i=1,50
        ii = i + ii_min
        ss(:,ii) = zero
        ss(2,ii) = i*value%Box2(2)/50 - value%Box1(2)
        ss(1,ii) = value%dist
        ss(1,ii) = ss(1,ii) + ss_dx
        ss(3,ii) = ss(3,ii) + ss_dz
        cn(1,ii) = ii-1
        cn(2,ii) = ii+1
      enddo
      cn(1,1+ii_min)  = np
      cn(2,np) = 1 + ii_min
    enddo
    ! y=-sqrt(3)/2
    do m=1,mmax_m1
      ss_dx = (m-1-half)*space_line
      ss_dz = -half*1.7320508d0*space_line
      np = np + 50
      ii_min = 50*(m+mmax_0+mmax_p1-1)
      do i=1,50
        ii = i + ii_min
        ss(:,ii) = zero
        ss(2,ii) = i*value%Box2(2)/50 - value%Box1(2)
        ss(1,ii) = value%dist
        ss(1,ii) = ss(1,ii) + ss_dx
        ss(3,ii) = ss(3,ii) + ss_dz
        cn(1,ii) = ii-1
        cn(2,ii) = ii+1
      enddo
      cn(1,1+ii_min)  = np
      cn(2,np) = 1 + ii_min
    enddo
    ! z-axis
    np_b1 = np
    mmax_0=3
    mmax_p1=2
    mmax_m1=2
    ! y=0
    do m=1,mmax_0
      ss_dx = (m-2)*space_line
      ss_dz = zero
      np = np + 50
      ii_min = 50*(m-1) + np_b1
      do i=1,50
        ii = i + ii_min
        ss(:,ii) = zero
        ss(3,ii) = i*value%Box2(2)/50 - value%Box1(2)
        ss(1,ii) = - value%dist
        ss(1,ii) = ss(1,ii) + ss_dx
        ss(2,ii) = ss(2,ii) + ss_dz
        cn(1,ii) = ii-1
        cn(2,ii) = ii+1
      enddo
      cn(1,1+ii_min)  = np
      cn(2,np) = 1 + ii_min
    enddo
    ! y=sqrt(3)/2
    do m=1,mmax_p1
      ss_dx = (m-1-half)*space_line
      ss_dz = half*1.7320508d0*space_line
      np = np + 50
      ii_min = 50*(m+mmax_0-1) + np_b1
      do i=1,50
        ii = i + ii_min
        ss(:,ii) = zero
        ss(3,ii) = i*value%Box2(2)/50 - value%Box1(2)
        ss(1,ii) = - value%dist
        ss(1,ii) = ss(1,ii) + ss_dx
        ss(2,ii) = ss(2,ii) + ss_dz
        cn(1,ii) = ii-1
        cn(2,ii) = ii+1
      enddo
      cn(1,1+ii_min)  = np
      cn(2,np) = 1 + ii_min
    enddo
    ! y=-sqrt(3)/2
    do m=1,mmax_m1
      ss_dx = (m-1-half)*space_line
      ss_dz = -half*1.7320508d0*space_line
      np = np + 50
      ii_min = 50*(m+mmax_0+mmax_p1-1) + np_b1
      do i=1,50
        ii = i + ii_min
        ss(:,ii) = zero
        ss(3,ii) = i*value%Box2(2)/50 - value%Box1(2)
        ss(1,ii) = - value%dist
        ss(1,ii) = ss(1,ii) + ss_dx
        ss(2,ii) = ss(2,ii) + ss_dz
        cn(1,ii) = ii-1
        cn(2,ii) = ii+1
      enddo
      cn(1,1+ii_min)  = np
      cn(2,np) = 1 + ii_min
    enddo
  elseif(value%fig==10) then! no vortex
    np = 0
  elseif(value%fig==11) then! bundle ring
    ! a center ring
    nn(1:3)   = zero
    nn(1)     = one
    rr(1:3)   = zero
    call make_ring(rr,nn,value%Rring,50)
    ! rings at ith layer
!    nr = 3                     ! number of bundle layers
!    nrt = 8                    ! radius ratio nrt = R0/a0
    nr = 7                     ! number of bundle layers
    nrt = 3.5                    ! radius ratio nrt = R0/a0
    a0 = value%Rring/dble(nrt) ! inner radius
    da = a0/dble(nr)           ! interval of ring
    do i=1, nr
      nt = 6*i ! numbe of rings at ith layer
      do j=1, nt
        rr(1:3)   = zero
        rr(1  )   = i*da*cos(dble(j-1)*2*Pi/dble(nt))
        call make_ring(rr,nn,value%Rring+i*da*sin(dble(j-1)*2*Pi/dble(nt)),50)
      end do
    end do
  else
    write(*,*)'incorrect configuration is set.'
    stop
  end if


else !if you start calculation from "result1.txt"
  call read_result(value%continue)
end if

call points_into_box
call adjust(ss)

end subroutine config
