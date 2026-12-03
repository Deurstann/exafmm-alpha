program main
  implicit none
  include 'mpif.h'
  interface
    subroutine set_box_values_cpp(b1, b2, trans_fmm, npl, njm, xx2, ww2) bind(C, name="set_box_values_cpp")
    !subroutine set_box_values_cpp(b1, b2, trans_fmm) bind(C, name="set_box_values_cpp")
    !subroutine set_box_values_cpp(b1, b2) bind(C, name="set_box_values_cpp")
      use iso_c_binding
      real(c_double), intent(in) :: b1(3), b2(3)
      real(c_double), intent(in) :: trans_fmm  ! スカラー値
      integer(c_int), intent(in) :: npl, njm
      real(c_double), intent(in) :: xx2(npl), ww2(npl)  ! nplをサイズとして指定
    end subroutine set_box_values_cpp
  end interface
  real(8),dimension (3) ::  Box1,Box2
  real(8) ::  trans_fmm_box
  integer,allocatable,dimension(:) :: cn
  integer npl,njm
  real(8),allocatable,dimension(:) :: xx2,ww2

  integer i,n,images,ierr,mpisize,mpirank
  integer ni,nj
  integer,dimension (3) :: image_dim
  integer,dimension (128) :: iseed
  real(8) diff,norm
!KO  real(8),parameter :: pi=3.14159265358979312d0
  real(8),parameter :: pi= 3.1415926535897932d0
  real(8),allocatable,dimension(:) :: x,g,u,ud
  call mpi_init(ierr)
  call mpi_comm_size(mpi_comm_world,mpisize,ierr)
  call mpi_comm_rank(mpi_comm_world,mpirank,ierr)
  n = 10000
  n = 100
!  n = 102
!  n = 49
  n = 1920
!n=25
!  n = 960
!  n = 18740
!  n = 4998
  ni = n
  nj = n
  allocate( x(6*n),g(6*n),u(6*n),ud(6*n) )
  allocate( cn(6*n) )

x=0.0d0
g=0.0d0
cn=0

  do i = 1,128
     iseed(i) = mpirank+1
  enddo
  call random_seed(put=iseed)
  call random_number(x)
  call random_number(g)
  do i = 1,n
     x(3*i-2) = (x(3*i-2) - 0.5) * pi
     x(3*i-1) = (x(3*i-1) - 0.5) * pi
     x(3*i-0) = (x(3*i-0) - 0.5) * pi
     g(3*i-2) = (g(3*i-2) - 0.5) / n
     g(3*i-1) = (g(3*i-1) - 0.5) / n
     g(3*i-0) = (g(3*i-0) - 0.5) / n
     u(3*i-2) = 0
     u(3*i-1) = 0
     u(3*i-0) = 0
     ud(3*i-2) = 0
     ud(3*i-1) = 0
     ud(3*i-0) = 0
  enddo

  open(10,file="xi_input.txt")
  do i = 1,ni
    !read(10,*) x(3*i-2),x(3*i-1),x(3*i)
    read(10,*) x(3*i-2),x(3*i-1),x(3*i),cn(3*i-2),cn(3*i-1)
  end do
  do i = 1,ni
    !write(20,*) x(3*i-2),x(3*i-1),x(3*i)
    write(20,*) x(3*i-2),x(3*i-1),x(3*i),cn(3*i-2),cn(3*i-1)
  end do
  do i = 1,nj
   !g=1.0
   g(3*i-2)=dble(cn(3*i-2))
   g(3*i-1)=dble(cn(3*i-1))
   g(3*i)=1.0d0
  end do

!  x = x * 2.0*3.1415/0.001

  ! 値をセットするタイミングで呼び出す
  !Box1(1)=0.00628
  Box1(1)=0.0015d0
  Box1(2)=0.0005d0
  Box1(3)=0.0005d0
  Box2(1)=Box1(1)*2.0d0
  Box2(2)=Box1(2)*2.0d0
  Box2(3)=Box1(3)*2.0d0
  trans_fmm_box = pi/Box1(1) 
  !trans_fmm_box = 3.14159/Box1(1) 

  njm = 9
  !njm = 1
  npl = 8
  allocate( xx2(npl),ww2(npl) )
  xx2(1) = -0.96028985647228249
  xx2(2) = -0.79666647739676466
  xx2(3) = -0.52553240990292349
  xx2(4) = -0.18343464251973923
  xx2(5) =  0.18343464251973923
  xx2(6) =  0.52553240990292349
  xx2(7) =  0.79666647739676466
  xx2(8) =  0.96028985647228249

  ww2(1) =  0.10122853635344867
  ww2(2) =  0.22238103446972909
  ww2(3) =  0.31370664588399411
  ww2(4) =  0.36268378337504503
  ww2(5) =  0.36268378337504503
  ww2(6) =  0.31370664588399411
  ww2(7) =  0.22238103446972909
  ww2(8) =  0.10122853635344867

  !call set_box_values_cpp(Box1, Box2)
  !call set_box_values_cpp(value%Box1, value%Box2)
  !call set_box_values_cpp(Box1, Box2, trans_fmm_box)
  call set_box_values_cpp(Box1, Box2, trans_fmm_box, npl, njm, xx2, ww2)

  images = 1
  !images = 0
  image_dim(1) = 1
  !image_dim(1) = 0
  image_dim(2) = 0
  image_dim(3) = 0
  call fmm_init(images,image_dim)
  call fmm_partition(n,x,g,u)
  call fmm_biot_savart(n,x,g,u)
  call direct_biot_savart(n,x,g,ud)

  u  = u  * trans_fmm_box
  ud = ud * trans_fmm_box

  diff = 0
  norm = 0
  do i = 1,n
     diff = diff + (u(3*i-2) - ud(3*i-2)) ** 2
     diff = diff + (u(3*i-1) - ud(3*i-1)) ** 2
     diff = diff + (u(3*i-0) - ud(3*i-0)) ** 2
     norm = norm + ud(3*i-2) ** 2
     norm = norm + ud(3*i-1) ** 2
     norm = norm + ud(3*i-0) ** 2
  enddo
  call mpi_allreduce(diff,diff,1,mpi_double_precision,mpi_sum,mpi_comm_world,ierr)
  call mpi_allreduce(norm,norm,1,mpi_double_precision,mpi_sum,mpi_comm_world,ierr)
  if (mpirank.eq.0) print '(a,es12.5)',"error         :",sqrt(diff/norm)
  if (mpirank.eq.0) then 
   do i=1, ni
     !write(30,*) u(3*i-2),u(3*i-1),u(3*i)
     !write(40,*) ud(3*i-2),ud(3*i-1),ud(3*i)
     diff = 0
     norm = 0
     diff = diff + (u(3*i-2) - ud(3*i-2)) ** 2
     diff = diff + (u(3*i-1) - ud(3*i-1)) ** 2
     diff = diff + (u(3*i-0) - ud(3*i-0)) ** 2
     norm = norm + ud(3*i-2) ** 2
     norm = norm + ud(3*i-1) ** 2
     norm = norm + ud(3*i-0) ** 2
     write(30,*) x(3*i-2),x(3*i-1),x(3*i),u(3*i-2),u(3*i-1),u(3*i), sqrt(diff/norm)
     write(40,*) x(3*i-2),x(3*i-1),x(3*i),ud(3*i-2),ud(3*i-1),ud(3*i), sqrt(diff/norm)
   end do

!   x = x / (2.0*3.1415/0.001)
ni=1
   do i=1, ni
     print '(a,i3,6es13.5)',"i, xi, ui :", i,x(3*i-2),x(3*i-1),x(3*i),u(3*i-2),u(3*i-1),u(3*i)
     print '(a,i3,6es13.5)',"i, xi, ud :", i,x(3*i-2),x(3*i-1),x(3*i),ud(3*i-2),ud(3*i-1),ud(3*i)
     write(*,*)
   end do
  end if
  call mpi_finalize(ierr)
  call fmm_finalize()
  deallocate( x,g,u,ud )
  deallocate( cn )
end program main
