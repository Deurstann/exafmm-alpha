module RKmod

use constant
use variable,only : value,np,cn,ss,meshed_vn
implicit none
private
public :: RungeKutta,vor_velocity,vs_applied,vn_applied

contains
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine RungeKutta

use variable
use mpimod

real(dp),dimension(:,:),allocatable :: ss2,k1,k2,k3,k4
real(dp) :: dt,dt_2,dt_6
real(dp) :: sum_vn

allocate(ss2(3,npmax))
allocate(k1(3,npmax),k2(3,npmax),k3(3,npmax),k4(3,npmax))
dt   = value%dt
dt_2 = dt/two
dt_6 = dt/six

!send data of vortices to all the computers
call mpi_bcast(np     ,1   ,mpi_integer,0,mpi_comm_world,ierr)
call mpi_bcast(cn(1,1),2*np,mpi_integer,0,mpi_comm_world,ierr)
call mpi_bcast(ss(1,1),3*np,mpi_real8  ,0,mpi_comm_world,ierr)
!determine amount of calculation for each computer
!call deliver_task(np,3)

call vor_velocity(ss ,k1)
!if(myrank==0) then!get result from each computer
!  call mpi_gatherv(mpi_in_place,task(myrank)*3,mpi_real8 &
!                  ,k1(1,1)     ,task*3   ,ladr,mpi_real8 &
!                  ,0,mpi_comm_world,ierr)
!else
!  call mpi_gatherv(k1(1,lbnd(myrank)),task(myrank)*3,mpi_real8 &
!                  ,k1(1,1)           ,task*3   ,ladr,mpi_real8 &
!                  ,0,mpi_comm_world,ierr)
!endif

if(myrank==0) then
  ss2(1:3,1:np) = ss(1:3,1:np)+dt_2*k1(1:3,1:np)
  call adjust(ss2)
endif

!!!!!

call mpi_bcast(ss2(1,1),3*np,mpi_real8,0,mpi_comm_world,ierr)
call vor_velocity(ss2,k2)
!if(myrank==0) then!get result from each computer
!  call mpi_gatherv(mpi_in_place,task(myrank)*3,mpi_real8 &
!                  ,k2(1,1)     ,task*3   ,ladr,mpi_real8 &
!                  ,0,mpi_comm_world,ierr)
!else
!  call mpi_gatherv(k2(1,lbnd(myrank)),task(myrank)*3,mpi_real8 &
!                  ,k2(1,1)           ,task*3   ,ladr,mpi_real8 &
!                  ,0,mpi_comm_world,ierr)
!endif

if(myrank==0) then
  ss2(1:3,1:np) = ss(1:3,1:np)+dt_2*k2(1:3,1:np)
  call adjust(ss2)
endif

!!!!!

call mpi_bcast(ss2(1,1),3*np,mpi_real8,0,mpi_comm_world,ierr)
call vor_velocity(ss2,k3)
!if(myrank==0) then!get result from each computer
!  call mpi_gatherv(mpi_in_place,task(myrank)*3,mpi_real8 &
!                  ,k3(1,1)     ,task*3   ,ladr,mpi_real8 &
!                  ,0,mpi_comm_world,ierr)
!else
!  call mpi_gatherv(k3(1,lbnd(myrank)),task(myrank)*3,mpi_real8 &
!                  ,k3(1,1)           ,task*3   ,ladr,mpi_real8 &
!                  ,0,mpi_comm_world,ierr)
!endif

if(myrank==0) then
  ss2(1:3,1:np) = ss(1:3,1:np)+dt  *k3(1:3,1:np)
  call adjust(ss2)
endif

!!!!!

call mpi_bcast(ss2(1,1),3*np,mpi_real8,0,mpi_comm_world,ierr)
call vor_velocity(ss2,k4)
!if(myrank==0) then!get result from each computer
!  call mpi_gatherv(mpi_in_place,task(myrank)*3,mpi_real8 &
!                  ,k4(1,1)     ,task*3   ,ladr,mpi_real8 &
!                  ,0,mpi_comm_world,ierr)
!else
!  call mpi_gatherv(k4(1,lbnd(myrank)),task(myrank)*3,mpi_real8 &
!                  ,k4(1,1)           ,task*3   ,ladr,mpi_real8 &
!                  ,0,mpi_comm_world,ierr)
!endif

if(myrank==0) then
  ss(1:3,1:np) = ss(1:3,1:np)              &
          +dt_6*(k1(1:3,1:np)+k4(1:3,1:np) &
          +two *(k2(1:3,1:np)+k3(1:3,1:np)))
  call adjust(ss)
endif

time = time+value%dt
deallocate(ss2,k1,k2,k3,k4)

end subroutine RungeKutta

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine vor_velocity(ss1,vv)
!$ use omp_lib
use functions
use mpimod
use fmm_nodes,only : node_velocity
!use variable,only : value,cn
use variable,only : value,cn,ss,time,meshed_vn
real(dp),intent(inout) :: ss1(3,npmax)
real(dp),intent(out)   :: vv(3,npmax)
real(dp),dimension(3)  :: sm,si,sp,tt,nn,vc,vs
real(dp),dimension(3)  :: ttxnn,ttxvc,ttxttxvc
real(dp) :: c,lm,lp,Ri,beta
integer  :: i
logical  :: flow,temp0K
real(dp),allocatable :: ui(:,:)
real(dp) :: start_time, end_time
integer  :: stepr
common /bbstepr/ stepr

c      = two/(coresize*e4)
flow   = value%flowpattern>0
temp0K = value%temp<one/ten

! --- Biot-Savart integral by FMM ---

allocate( ui(3,np) )
start_time = MPI_Wtime()
call node_velocity(ss1,ui)
end_time = MPI_Wtime()

if( mod(stepr,50*4).eq.0 .and. myrank==0 ) then
  open(92, file="cputime_RK.txt", form="formatted", position="append")
  write(92,*) "step ", stepr/4, "(SUBR) FMM Biot Time = ", (end_time - start_time), " seconds"
  close(92)
end if

!write(*,*) 'rank lbnd ', myrank, lbnd(myrank),lbnd(myrank)+task(myrank)-1
!$omp   parallel do default(none) &
!$omp & shared(np,ss1,vv,kappa4pi,c) &
!$omp & shared(flow,temp0K,alpha,alphap) &
!$omp & shared(myrank,lbnd,task,ui) &
!$omp & private(i,sm,si,sp,lm,lp,tt,nn,Ri,beta) &
!$omp & private(ttxnn,vs,vc,ttxvc,ttxttxvc)
!do i=lbnd(myrank),lbnd(myrank)+task(myrank)-1
do i=1, np
  call adjacent_points(ss1,i,sm,si,sp)
  call tt_nn(sm,si,sp,lm,lp,tt,nn,Ri)
  beta  = kappa4pi*log(c*sqrt(lp*lm))
  ttxnn = cross(tt,nn)

!  vs(1:3) = beta*ttxnn(1:3)+BiotSavart(npimage,ss1,si)
  vs(1) = beta*ttxnn(1)+ui(1,i)
  vs(2) = beta*ttxnn(2)+ui(2,i)
  vs(3) = beta*ttxnn(3)+ui(3,i)
  if(flow) vs(1:3) = vs(1:3)+vs_applied(si)

  if(.not.temp0K) then
    if(flow) then
      vc(1:3) = vn_applied(si)-vs(1:3)! applied normal flow
    else
      vc(1:3) = -vs(1:3)! normal fluid is at rest
    endif
    ttxvc(   1:3) = cross(tt,vc)
    ttxttxvc(1:3) = cross(tt,ttxvc)

    vv(1:3,i) = vs(1:3)+alpha*ttxvc(1:3)-alphap*ttxttxvc(1:3)
  else
    vv(1:3,i) = vs(1:3)
  endif

end do
!$omp end parallel do

!write(*,'(a,1p,i3,3e15.6)') 'rank, vv(1:3,1)   ', myrank, vv(1:3,1)
!write(*,'(a,1p,i3,3e15.6)') 'rank, vv(1:3,161) ', myrank, vv(1:3,161)

!-- check vv compared with the previous vv along the quantized vortex.
!-- if vv is too fast, vv is obtained from Bio-Savart integration instead of FMM.
!-- because xi is close to the vortex line and then ui has large error.
!do i=1,np
!  if(cn(2,i)>0) then
!    if(sqrt(vv(1,i)**2+vv(2,i)**2+vv(3,i)**2)>100*sqrt(vv(1,cn(2,i))**2+vv(2,cn(2,i))**2+vv(3,cn(2,i))**2)) then
!!      write(*,'(a,1p,2i7,4e11.2)') 'bf stepr,  i-1  ,vv(1:3),|vv| ',stepr,cn(2,i),vv(1,cn(2,i)),&
!!        vv(2,cn(2,i)),vv(3,cn(2,i)),sqrt(vv(1,cn(2,i))**2+vv(2,cn(2,i))**2+vv(3,cn(2,i))**2)
!      write(*,'(a,1p,2i7,4e11.2)') 'bf stepr,   i   ,vv(1:3),|vv| ',stepr,i,vv(1,i),vv(2,i),vv(3,i),&
!        sqrt(vv(1,i)**2+vv(2,i)**2+vv(3,i)**2)
!!      write(*,'(a,1p,2i7,4e11.2)') 'bf stepr,  i+1  ,vv(1:3),|vv| ',stepr,cn(1,i),vv(1,cn(1,i)),&
!!        vv(2,cn(1,i)),vv(3,cn(1,i)),sqrt(vv(1,cn(1,i))**2+vv(2,cn(1,i))**2+vv(3,cn(1,i))**2)
!!      write(*,'(a,1p,2i7,3e11.2)') 'bf stepr,  i-1  ,ss1(1:3,i)   ',stepr,cn(2,i),ss1(1,cn(2,i)),ss1(2,cn(2,i)),ss1(3,cn(2,i))
!      write(*,'(a,1p,2i7,3e11.2)') 'bf stepr,   i   ,ss1(1:3,i)   ',stepr,i,ss1(1,i),ss1(2,i),ss1(3,i)
!!      write(*,'(a,1p,2i7,3e11.2)') 'bf stepr,  i+1  ,ss1(1:3,i)   ',stepr,cn(1,i),ss1(1,cn(1,i)),ss1(2,cn(1,i)),ss1(3,cn(1,i))
!
!      call make_image_vortex(npimage,ss1)
!
!      call adjacent_points(ss1,i,sm,si,sp)
!      call tt_nn(sm,si,sp,lm,lp,tt,nn,Ri)
!      beta  = kappa4pi*log(c*sqrt(lp*lm))
!      ttxnn = cross(tt,nn)
!      vs(1:3) =  beta*ttxnn(1:3)+BiotSavart(npimage,ss1,si)
!      if(flow) vs(1:3) = vs(1:3)+vs_applied(si)
!
!      if(.not.temp0K) then
!        if(flow) then
!          vc(1:3) = vn_applied(si)-vs(1:3)! applied normal flow
!        else
!          vc(1:3) = -vs(1:3)! normal fluid is at rest
!        endif
!        ttxvc(   1:3) = cross(tt,vc)
!        ttxttxvc(1:3) = cross(tt,ttxvc)
!
!        vv(1:3,i) = vs(1:3)+alpha*ttxvc(1:3)-alphap*ttxttxvc(1:3)
!      else
!        vv(1:3,i) = vs(1:3)
!      endif
!!      write(*,'(a,1p,2i7,4e15.6)') 'af stepr,   i   ,vv(1:3),|vv| ',stepr,i,vv(1,i),vv(2,i),vv(3,i),sqrt(vv(1,i)**2+vv(2,i)**2+vv(3,i)**2)
!      write(*,'(a,1p,2i7,4e11.2)') 'af stepr,   i   ,vv(1:3),|vv| ',stepr,i,vv(1,i),vv(2,i),vv(3,i),&
!         sqrt(vv(1,i)**2+vv(2,i)**2+vv(3,i)**2)
!    end if
!  end if
!end do

stepr = stepr + 1

deallocate( ui )

end subroutine vor_velocity

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

function vs_applied(rr) result(vs)

real(dp),intent(in) :: rr(3)
real(dp) :: vs(3)

if(value%flowpattern==1) then !counter flow
  vs(1:3) = -rho_ns*value%vn(1:3)
elseif(value%flowpattern==2) then !counterflow
  vs(1:3) = -rho_ns*value%vn(1:3)
elseif(value%flowpattern==3) then !counterflow
  vs(1:3) = -rho_ns*value%vn(1:3)
elseif(value%flowpattern==4) then !pure normal
  vs(1:3) = zero
elseif(value%flowpattern==5) then !pure super
  vs(1:3) = -value%vn(1:3)
elseif(value%flowpattern==6) then !counterflow
  vs(1:3) = -rho_ns*value%vn(1:3)
else
  vs(1:3) = zero
endif

end function vs_applied

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
function vn_applied(rr) result(vn)

use variable,only : time
use profiles

real(dp),intent(in) :: rr(3)
real(dp) :: vn(3)

if(value%flowpattern==1) then! uniform flow
  vn(1:3) = value%vn(1:3)
elseif(value%flowpattern==2) then !Poiseuille flow
  vn(1:3) = value%vn(1:3) * Poiseuille(rr,pro_ave)
elseif(value%flowpattern==3) then !flattened_Poiseuille
  vn(1:3) = value%vn(1:3) * flattened_Poiseuille(rr,pro_ave)
elseif(value%flowpattern==4) then !Poiseuille (two plates)
  vn(1:3) = value%vn(1:3) * Poiseuille_plate(rr)
elseif(value%flowpattern==5) then !pure super
  vn(1:3) = zero
elseif(value%flowpattern==6) then !meshed velocity
  call interpolated_vn(rr,vn)
else
  vn(1:3) = zero
endif

end function vn_applied

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!**********************************************************************
subroutine point_to_mesh(rr,bn)
  real(dp),intent(in)   ::  rr(3)
  integer,intent(out)   ::  bn(3)
  integer   ::  iix, iiy, iiz
  bn=7
  do iix=0,Nx-1
    if(x(iix)<=rr(1).and.rr(1)<x(iix+1)) bn(1)=iix
  enddo
  do iiy=-1,Ny-1
    if(y(iiy)<=rr(2).and.rr(2)<y(iiy+1)) bn(2)=iiy
  enddo
  do iiz=-1,Nz-1
    if(z(iiz)<=rr(3).and.rr(3)<z(iiz+1)) bn(3)=iiz
  enddo
endsubroutine point_to_mesh

!**********************************************************************

subroutine interpolated_vn(rr,vv)
  real(dp),intent(in)   ::  rr(3)
  real(dp),intent(out)  ::  vv(3)
  integer   ::  bn(3)
  real(dp)  ::  r(3)
  real(dp)  ::  v000_111
  real(dp)  ::  v001_110
  real(dp)  ::  v010_101
  real(dp)  ::  v100_011
  real(dp)  ::  v011_100
  real(dp)  ::  v101_010
  real(dp)  ::  v110_001
  real(dp)  ::  v111_000

  r(1:3) = rr(1:3) + value%Box1(1:3)
  call point_to_mesh(r,bn)

  vv = zero

  ! x direction
  v000_111 = meshed_vn(1,bn(1)  ,bn(2)  ,bn(3)  )
  v001_110 = meshed_vn(1,bn(1)  ,bn(2)  ,bn(3)+1)
  v010_101 = meshed_vn(1,bn(1)  ,bn(2)+1,bn(3)  )
  v100_011 = meshed_vn(1,bn(1)+1,bn(2)  ,bn(3)  )
  v011_100 = meshed_vn(1,bn(1)  ,bn(2)+1,bn(3)+1)
  v110_001 = meshed_vn(1,bn(1)+1,bn(2)+1,bn(3)  )
  v101_010 = meshed_vn(1,bn(1)+1,bn(2)  ,bn(3)+1)
  v111_000 = meshed_vn(1,bn(1)+1,bn(2)+1,bn(3)+1)
  v000_111 = v000_111*( r(1)-x(bn(1)+1) )*( r(2)-y(bn(2)+1) )*( r(3)-y(bn(3)+1) )
  v001_110 = v001_110*( r(1)-x(bn(1)+1) )*( r(2)-y(bn(2)+1) )*( r(3)-y(bn(3)  ) )
  v010_101 = v010_101*( r(1)-x(bn(1)+1) )*( r(2)-y(bn(2)  ) )*( r(3)-y(bn(3)+1) )
  v100_011 = v100_011*( r(1)-x(bn(1)  ) )*( r(2)-y(bn(2)+1) )*( r(3)-y(bn(3)+1) )
  v011_100 = v011_100*( r(1)-x(bn(1)+1) )*( r(2)-y(bn(2)  ) )*( r(3)-y(bn(3)  ) )
  v101_010 = v101_010*( r(1)-x(bn(1)  ) )*( r(2)-y(bn(2)+1) )*( r(3)-y(bn(3)  ) )
  v110_001 = v110_001*( r(1)-x(bn(1)  ) )*( r(2)-y(bn(2)  ) )*( r(3)-y(bn(3)+1) )
  v111_000 = v111_000*( r(1)-x(bn(1)  ) )*( r(2)-y(bn(2)  ) )*( r(3)-y(bn(3)  ) )
  vv(1) = -v000_111+v001_110+v010_101+v100_011-v011_100-v101_010-v110_001+v111_000
  vv(1) = vv(1) / ( dx*dy(bn(2))*dz(bn(3)) )

  ! y direction
  v000_111 = meshed_vn(2,bn(1)  ,bn(2)  ,bn(3)  )
  v001_110 = meshed_vn(2,bn(1)  ,bn(2)  ,bn(3)+1)
  v010_101 = meshed_vn(2,bn(1)  ,bn(2)+1,bn(3)  )
  v100_011 = meshed_vn(2,bn(1)+1,bn(2)  ,bn(3)  )
  v011_100 = meshed_vn(2,bn(1)  ,bn(2)+1,bn(3)+1)
  v110_001 = meshed_vn(2,bn(1)+1,bn(2)+1,bn(3)  )
  v101_010 = meshed_vn(2,bn(1)+1,bn(2)  ,bn(3)+1)
  v111_000 = meshed_vn(2,bn(1)+1,bn(2)+1,bn(3)+1)
  v000_111 = v000_111*( r(1)-x(bn(1)+1) )*( r(2)-y(bn(2)+1) )*( r(3)-y(bn(3)+1) )
  v001_110 = v001_110*( r(1)-x(bn(1)+1) )*( r(2)-y(bn(2)+1) )*( r(3)-y(bn(3)  ) )
  v010_101 = v010_101*( r(1)-x(bn(1)+1) )*( r(2)-y(bn(2)  ) )*( r(3)-y(bn(3)+1) )
  v100_011 = v100_011*( r(1)-x(bn(1)  ) )*( r(2)-y(bn(2)+1) )*( r(3)-y(bn(3)+1) )
  v011_100 = v011_100*( r(1)-x(bn(1)+1) )*( r(2)-y(bn(2)  ) )*( r(3)-y(bn(3)  ) )
  v101_010 = v101_010*( r(1)-x(bn(1)  ) )*( r(2)-y(bn(2)+1) )*( r(3)-y(bn(3)  ) )
  v110_001 = v110_001*( r(1)-x(bn(1)  ) )*( r(2)-y(bn(2)  ) )*( r(3)-y(bn(3)+1) )
  v111_000 = v111_000*( r(1)-x(bn(1)  ) )*( r(2)-y(bn(2)  ) )*( r(3)-y(bn(3)  ) )
  vv(2) = -v000_111+v001_110+v010_101+v100_011-v011_100-v101_010-v110_001+v111_000
  vv(2) = vv(2) / ( dx*dy(bn(2))*dz(bn(3)) )

  ! z direction
  v000_111 = meshed_vn(3,bn(1)  ,bn(2)  ,bn(3)  )
  v001_110 = meshed_vn(3,bn(1)  ,bn(2)  ,bn(3)+1)
  v010_101 = meshed_vn(3,bn(1)  ,bn(2)+1,bn(3)  )
  v100_011 = meshed_vn(3,bn(1)+1,bn(2)  ,bn(3)  )
  v011_100 = meshed_vn(3,bn(1)  ,bn(2)+1,bn(3)+1)
  v110_001 = meshed_vn(3,bn(1)+1,bn(2)+1,bn(3)  )
  v101_010 = meshed_vn(3,bn(1)+1,bn(2)  ,bn(3)+1)
  v111_000 = meshed_vn(3,bn(1)+1,bn(2)+1,bn(3)+1)
  v000_111 = v000_111*( r(1)-x(bn(1)+1) )*( r(2)-y(bn(2)+1) )*( r(3)-y(bn(3)+1) )
  v001_110 = v001_110*( r(1)-x(bn(1)+1) )*( r(2)-y(bn(2)+1) )*( r(3)-y(bn(3)  ) )
  v010_101 = v010_101*( r(1)-x(bn(1)+1) )*( r(2)-y(bn(2)  ) )*( r(3)-y(bn(3)+1) )
  v100_011 = v100_011*( r(1)-x(bn(1)  ) )*( r(2)-y(bn(2)+1) )*( r(3)-y(bn(3)+1) )
  v011_100 = v011_100*( r(1)-x(bn(1)+1) )*( r(2)-y(bn(2)  ) )*( r(3)-y(bn(3)  ) )
  v101_010 = v101_010*( r(1)-x(bn(1)  ) )*( r(2)-y(bn(2)+1) )*( r(3)-y(bn(3)  ) )
  v110_001 = v110_001*( r(1)-x(bn(1)  ) )*( r(2)-y(bn(2)  ) )*( r(3)-y(bn(3)+1) )
  v111_000 = v111_000*( r(1)-x(bn(1)  ) )*( r(2)-y(bn(2)  ) )*( r(3)-y(bn(3)  ) )
  vv(3) = -v000_111+v001_110+v010_101+v100_011-v011_100-v101_010-v110_001+v111_000
  vv(3) = vv(3) / ( dx*dy(bn(2))*dz(bn(3)) )

endsubroutine interpolated_vn

!**********************************************************************

end module RKmod
