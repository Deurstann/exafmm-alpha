program vortex

use variable
use RKmod
use iomod
use mpimod
use profiles
use LES_QT
use fric_mod
!$use omp_lib

implicit none
integer  :: i,j
integer  :: images
  integer,dimension (3) :: image_dim
integer  :: icouple
integer  :: ii,jj,kk
!integer, parameter :: nstart_les=50
!integer, parameter :: nskip_les=1
!integer, parameter :: nskip_les=10
real(dp) :: af(ny+1,nz+1)
real(dp) :: vs(ny+1,nz+1)
!real(dp) :: fns(nx+1,ny+1,nz+1)
real(dp) :: fns(3,nx+1,ny+1,nz+1)
real(dp) :: vn(3,nx+3,ny+2,nz+2)
real(dp) :: sum_vn

real     :: clock_start, clock_finish
real     :: start_time, end_time

icouple = 1 ! icouple = 0 VFM w/o NS, icouple = 1 2way-coupling

call start_mpi
images=1
image_dim(1) = 1
image_dim(2) = 0
image_dim(3) = 0
!call fmm_init(images)
call fmm_init(images,image_dim)

if(myrank==0) call time_elapse(1)
do i=0,nprocs-1!read parameter file in order
  call mpi_barrier(mpi_comm_world,ierr)
  if(myrank==i) call read_param
enddo

call initialize
call profile_average
if( icouple.ne.0 ) then
 if(myrank==0) then
  call LES_pre(value%dt,value%nstart_les,value%vn(1),vn,value%rho*rho_n0,value%myu)
  call grid_slide(vn,meshed_vn)
 end if
end if

if(myrank==0) then
  call config
!  call bndcheck
  call write_result
endif

if( icouple.ne.0 ) then
 call send_vorvn_data !send data of vortices and vn to all the computers for geting fns
 call obtain_fns(af,vs,fns)
 if(myrank==0) then
   !call write_res_fric(0,af,vs,fns)
 endif
endif

call rcn
if(myrank==0) call add_or_remove_points
do i=1,value%repeat-1
  do j=1,value%output
    call RungeKutta
    if(myrank==0) call points_into_box

    if( mod((i-1)*value%output+j-1,value%output).eq.0 ) then
     if(myrank==0) call cpu_time (clock_start)
     start_time = MPI_Wtime()
    end if

    if( np.gt.0 ) call rcn

    if( mod((i-1)*value%output+j-1,value%output).eq.0 ) then
     end_time = MPI_Wtime()
     if(myrank==0) then
      call cpu_time(clock_finish)
      open(93, file="cputime_rcn.txt", form="formatted", position="append")
      write(93,*) "step ", (i-1)*value%output, "(SUBR) rcn CPU Time = ", &
                   !(clock_finish - clock_start), " seconds"
                   (end_time - start_time), " seconds"
      close(93)
     end if
    end if

    if(myrank==0) call add_or_remove_points

   if( icouple.ne.0 ) then
    if( (i+1).gt.value%nstart_les ) then
     ! call send_vor_data
     if(myrank==0) then
      call LES_main(af,vs,fns,vn,value%vn(1))
      call grid_slide(vn,meshed_vn)
     endif
     call send_vorvn_data !send data of vortices and vn to all the computers for geting fns
     call obtain_fns(af,vs,fns)
    endif
   endif
  enddo
  if(myrank==0) then
!    call bndcheck
    call write_result
    !call write_res_fric(i,af,vs,fns)
    call time_elapse(2)
  endif
enddo

if(myrank==0) call time_elapse(3)
call fmm_finalize()
call end_mpi

contains

subroutine grid_slide(vn1,vn2)
  use qt_duct, only : iwall
  real(dp),intent(in)   :: vn1(3,nx+3,ny+2,nz+2)
  real(dp),intent(out)  :: vn2(3,-1:nx+1,-1:ny,-1:nz)

  vn2 = zero
!  do ii=1,nx+3
  do ii=1,nx+2
  do jj=1,ny
  do kk=1,nz
    vn2(1:3,ii-1,jj-1,kk-1) = vn1(1:3,ii+1,jj+1,kk+1)
  enddo
  enddo
  enddo

!=== x-y and x-z solid boundaries ===
    if( iwall.eq.1 ) then

  !! solid boundary
  do ii=-1,nx+1
  do jj=-1,ny
    vn2(1:3,ii,jj,-1) = -vn2(1:3,ii,jj,0)
    vn2(1:3,ii,jj,nz) = -vn2(1:3,ii,jj,nz-1)
  enddo
  enddo

  do ii=-1,nx+1
  do kk=-1,nz
    vn2(1:3,ii,-1,kk) = -vn2(1:3,ii,0,kk)
    vn2(1:3,ii,ny,kk) = -vn2(1:3,ii,ny-1,kk)
  enddo
  enddo

  !! periodic boundary
  do jj=-1,ny
  do kk=-1,nz
    vn2(1:3,-1,jj,kk) = vn2(1:3,nx-1,jj,kk)
    vn2(1:3,nx,jj,kk) = vn2(1:3,0,jj,kk)
  enddo
  enddo

!=== periodic boundaries ===
    else

  !! periodic boundary
  do ii=-1,nx+1
  do jj=-1,ny
    vn2(1:3,ii,jj,-1) = vn2(1:3,ii,jj,nz-1)
    vn2(1:3,ii,jj,nz) = vn2(1:3,ii,jj,0)
  enddo
  enddo

  do ii=-1,nx+1
  do kk=-1,nz
    vn2(1:3,ii,-1,kk) = vn2(1:3,ii,ny-1,kk)
    vn2(1:3,ii,ny,kk) = vn2(1:3,ii,0,kk)
  enddo
  enddo

  do jj=-1,ny
  do kk=-1,nz
    vn2(1:3,-1,jj,kk) = vn2(1:3,nx-1,jj,kk)
    vn2(1:3,nx,jj,kk) = vn2(1:3,0,jj,kk)
  enddo
  enddo

!=== end if of boudary cond. ===
    end if

endsubroutine grid_slide

subroutine send_vor_data
  integer  :: proc
  integer  :: mstat(mpi_status_size)
  do proc=1,nprocs-1
    if(myrank==0)then
      call mpi_send(np     ,1   ,mpi_integer,proc,0,mpi_comm_world,ierr)
      call mpi_send(cn(1,1),2*np,mpi_integer,proc,0,mpi_comm_world,ierr)
      call mpi_send(ss(1,1),3*np,mpi_real8  ,proc,0,mpi_comm_world,ierr)
    endif
    if(myrank==proc)then
      call mpi_recv(np     ,1   ,mpi_integer,0,0,mpi_comm_world,mstat,ierr)
      call mpi_recv(cn(1,1),2*np,mpi_integer,0,0,mpi_comm_world,mstat,ierr)
      call mpi_recv(ss(1,1),3*np,mpi_real8  ,0,0,mpi_comm_world,mstat,ierr)
    endif
  enddo
endsubroutine send_vor_data

subroutine send_vorvn_data
  integer  :: proc
  integer  :: mstat(mpi_status_size)
  call mpi_bcast(np     ,1   ,mpi_integer,0,mpi_comm_world,ierr)
  call mpi_bcast(cn(1,1),2*np,mpi_integer,0,mpi_comm_world,ierr)
  call mpi_bcast(ss(1,1),3*np,mpi_real8  ,0,mpi_comm_world,ierr)
  call mpi_bcast(vn(1,1,1,1),3*(nx+3)*(ny+2)*(nz+2),mpi_real8  ,0,mpi_comm_world,ierr)
endsubroutine send_vorvn_data

end program vortex
