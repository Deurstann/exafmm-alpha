program main
  implicit none
  include 'mpif.h'
  integer i,ni,nj,images,ierr,mpisize,mpirank
   integer nioff,npimage,ibody,ni0,nj0,ipattern
  integer,dimension (3) :: image_dim
  integer,dimension (128) :: iseed
  real(8) diff,norm
  real(8),parameter :: pi=3.14159265358979312d0
  real(8),allocatable,dimension(:) :: xi,ui,ud,xj,gj
   real(8),allocatable,dimension(:) :: bxi,bxj,bgj
  call mpi_init(ierr)
  call mpi_comm_size(mpi_comm_world,mpisize,ierr)
  call mpi_comm_rank(mpi_comm_world,mpirank,ierr)
!  ni = 10000
!  nj = 20000
  ni = 100
  nj = 800
  ni = 1920
  nj = 15360
!  nj = 100
!  ni = 18740
!  nj = 146656
!  ni = 4998
!  nj = 38920
  nioff = 0
  npimage = nj
  ni0 = ni
  nj0 = nj
  allocate( xi(6*ni),ui(6*ni),ud(6*ni),xj(6*nj),gj(6*nj) )
  allocate( bxi(6*ni),bxj(6*nj),bgj(6*nj) )
  do i = 1,128
   !  iseed(i) = mpirank+1
     iseed(i) = 1
  enddo
  call random_seed(put=iseed)
  call random_number(xi)
  call random_number(xj)
  call random_number(gj)
  do i = 1,nj
     xj(3*i-2) = (xj(3*i-2) - 0.5) * pi
     xj(3*i-1) = (xj(3*i-1) - 0.5) * pi
     xj(3*i-0) = (xj(3*i-0) - 0.5) * pi
     gj(3*i-2) = (gj(3*i-2) - 0.5) / ni
     gj(3*i-1) = (gj(3*i-1) - 0.5) / ni
     gj(3*i-0) = (gj(3*i-0) - 0.5) / ni
  enddo
  do i = 1,ni
     xi(3*i-2) = (xi(3*i-2) - 0.5) * pi
     xi(3*i-1) = (xi(3*i-1) - 0.5) * pi
     xi(3*i-0) = (xi(3*i-0) - 0.5) * pi
     ui(3*i-2) = 0
     ui(3*i-1) = 0
     ui(3*i-0) = 0
     ud(3*i-2) = 0
     ud(3*i-1) = 0
     ud(3*i-0) = 0
  enddo

  open(10,file="xi_input.txt")
  do i = 1,ni
    read(10,*) xi(3*i-2),xi(3*i-1),xi(3*i)
  end do
  do i = 1,ni
    write(20,*) xi(3*i-2),xi(3*i-1),xi(3*i)
  end do
  open(11,file="xj_output.txt")
!  open(11,file="xi_input.txt")
  open(12,file="gj_output.txt")
  do i = 1,nj
    read(11,*) xj(3*i-2),xj(3*i-1),xj(3*i)
  end do
  do i = 1,nj
    read(12,*) gj(3*i-2),gj(3*i-1),gj(3*i)
!   gj=1.0
  end do
  do i = 1,nj
    write(21,*) xj(3*i-2),xj(3*i-1),xj(3*i)
  end do
  do i = 1,nj
    write(22,*) gj(3*i-2),gj(3*i-1),gj(3*i)
  end do

   !xi = xi * 2.0*3.14159/(0.00628*2)
   !xj = xj * 2.0*3.14159/(0.00628*2)
   !gj = gj * 2.0*3.14159/(0.00628*2)
   xi = xi * 2.0*3.14159/(0.0015*2)
   xj = xj * 2.0*3.14159/(0.0015*2)
   gj = gj * 2.0*3.14159/(0.0015*2)

   do i=1, ni*3
   if(abs(xi(i)).gt.2.0*3.14159) then
    write(*,*) "xi > 2pi"
    stop
   end if
   end do
   do i=1, nj*3
   if(abs(xj(i)).gt.2.0*3.14159) then
    write(*,*) "xj > 2pi"
    stop
   end if
   end do

  do i = 1,nj
     xj(3*i-2) = xj(3*i-2)
     xj(3*i-1) = xj(3*i-1)
     xj(3*i-0) = xj(3*i-0)
  end do

  do i = 1,nj
     bxj(3*i-2) = xj(3*i-2)
     bxj(3*i-1) = xj(3*i-1)
     bxj(3*i-0) = xj(3*i-0)
     bgj(3*i-2) = gj(3*i-2)
     bgj(3*i-1) = gj(3*i-1)
     bgj(3*i-0) = gj(3*i-0)
  enddo
  do i = 1,ni
     bxi(3*i-2) = xi(3*i-2)
     bxi(3*i-1) = xi(3*i-1)
     bxi(3*i-0) = xi(3*i-0)
  enddo
  images = 1
  image_dim(1) = 1
  image_dim(2) = 0
  image_dim(3) = 0
  call fmm_init(images,image_dim)

! ipattern = 1: original fmm_part, fmm_biot, direct_biot
! ipattern = 2: 1 pack  fmm_part, fmm_biot, direct_biot

  ipattern = 2

  if( ipattern.eq.1 ) then
   write(*,*) "orignal     mpirank, ni, nj ", mpirank, ni, nj 
   call fmm_partition(ni,xi,nj,xj,gj)
   write(*,*) "after part  mpirank, ni, nj ", mpirank, ni, nj 
   call fmm_biot_savart(ni,xi,ui,nj,xj,gj)
   write(*,*) "after fmm   mpirank, ni, nj ", mpirank, ni, nj 
   call direct_biot_savart(ni,xi,ud,nj,xj,gj)
   write(*,*) "after dirct mpirank, ni, nj ", mpirank, ni, nj 

  else if( ipattern.eq.2 ) then
   write(*,*) "orignal     mpirank, ni, nj ", mpirank, ni, nj 
   call part_fmm_biot_unpart_order(ni,nioff,xi,ui,nj,xj,gj)
   ! note: ni -> nir in myrank=0 and ni -> 0 for myrank > 0 after fmm_get_imap
   write(*,*) "after 1pfmm mpirank, ni, nj ", mpirank, ni, nj 
   ni = ni0
   nj = nj0
   do i = 1,nj
      xj(3*i-2) = bxj(3*i-2)
      xj(3*i-1) = bxj(3*i-1)
      xj(3*i-0) = bxj(3*i-0)
      gj(3*i-2) = bgj(3*i-2)
      gj(3*i-1) = bgj(3*i-1)
      gj(3*i-0) = bgj(3*i-0)
   enddo
   do i = 1,ni
      xi(3*i-2) = bxi(3*i-2)
      xi(3*i-1) = bxi(3*i-1)
      xi(3*i-0) = bxi(3*i-0)
   enddo
   write(*,*) "before 1pdirct mpirank, ni, nj ", mpirank, ni, nj 
   call part_direct_biot_unpart_order(ni,nioff,xi,ud,nj,xj,gj)
   ! note: ni -> nir in myrank=0 and ni -> 0 for myrank > 0 after fmm_get_imap
   write(*,*) "after  1pdirct mpirank, ni, nj ", mpirank, ni, nj 
  end if

   !ui = ui * 2.0*3.14159/(0.00628*2)
   !ud = ud * 2.0*3.14159/(0.00628*2)
   !xi = xi / (2.0*3.14159/(0.00628*2))
   ui = ui * 2.0*3.14159/(0.0015*2)
   ud = ud * 2.0*3.14159/(0.0015*2)
   xi = xi / (2.0*3.14159/(0.0015*2))

  diff = 0
  norm = 0
  do i = 1,ni
     diff = diff + (ui(3*i-2) - ud(3*i-2)) ** 2
     diff = diff + (ui(3*i-1) - ud(3*i-1)) ** 2
     diff = diff + (ui(3*i-0) - ud(3*i-0)) ** 2
     norm = norm + ud(3*i-2) ** 2
     norm = norm + ud(3*i-1) ** 2
     norm = norm + ud(3*i-0) ** 2
  enddo
  call mpi_allreduce(diff,diff,1,mpi_double_precision,mpi_sum,mpi_comm_world,ierr)
  call mpi_allreduce(norm,norm,1,mpi_double_precision,mpi_sum,mpi_comm_world,ierr)
  if (mpirank.eq.0) print '(a,es12.5)',"error         :",sqrt(diff/norm)
  if (mpirank.eq.0) then 
   !do i=1, ni
   !  write(30,*) ui(3*i-2),ui(3*i-1),ui(3*i)
   !  write(112,'(a,i3,6es13.5)') "i, xi, ui :", i,xi(3*i-2),xi(3*i-1),xi(3*i),ui(3*i-2),ui(3*i-1),ui(3*i)
   !end do
   do i=1, ni
     write(30,*) xi(3*i-2),xi(3*i-1),xi(3*i),ui(3*i-2),u(3*i-1),u(3*i)
     write(40,*) xi(3*i-2),xi(3*i-1),xi(3*i),ud(3*i-2),ud(3*i-1),ud(3*i)
   end do
ni=1
   do i=1, ni
     print '(a,i3,6es13.5)',"i, xi, ui :", i,xi(3*i-2),xi(3*i-1),xi(3*i),ui(3*i-2),ui(3*i-1),ui(3*i)
     print '(a,i3,6es13.5)',"i, xi, ud :", i,xi(3*i-2),xi(3*i-1),xi(3*i),ud(3*i-2),ud(3*i-1),ud(3*i)
     write(*,*)
   end do
  end if
  call mpi_finalize(ierr)
  call fmm_finalize()
  deallocate( xi,ui,ud,xj,gj )
  deallocate( bxi,bxj,bgj )
end program main
