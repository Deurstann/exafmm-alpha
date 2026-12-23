module mpimod

use constant
use variable,only : np,cn,ss
use mpi
implicit none

public  :: ierr,nprocs,myrank,lbnd,ladr,task
integer :: ierr,nprocs,myrank
integer,allocatable :: lbnd(:),ladr(:),task(:)

contains
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine start_mpi

call mpi_init(ierr)!initialize mpi
call mpi_comm_size(mpi_comm_world,nprocs,ierr)!get the number of nodes
call mpi_comm_rank(mpi_comm_world,myrank,ierr)!get nodes ID

allocate(lbnd(0:nprocs-1),ladr(0:nprocs-1),task(0:nprocs-1))

end subroutine start_mpi

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine end_mpi

deallocate(lbnd,ladr,task)
call mpi_finalize(ierr)

end subroutine end_mpi

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine deliver_task(nt,cmp)

!nt  : number of task
!cmp : number of components

integer,intent(in) :: nt,cmp
integer :: num1,num2,rem,i

num1 = 1
num2 = 0
rem  = mod(nt,nprocs)
task(0:nprocs-1) = nt/nprocs
if(rem>0) task(0:rem-1) = task(0:rem-1)+1
do i=0,nprocs-1
  lbnd(i) = num1
  ladr(i) = num2
  num1    = num1+task(i)
  num2    = num2+task(i)*cmp
enddo

end subroutine deliver_task

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

end module mpimod