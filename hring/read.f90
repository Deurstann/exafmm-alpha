module iomod

use constant
implicit none

private
public :: read_param,read_prmfile1,read_prmfile2
public :: write_result,read_result,time_elapse
public :: bndchk,bndfile,res1,res2,last
public :: time_disp,lfact,tfact,vfact,ofact

integer,parameter :: ascii  = 1, binary = 2
integer,parameter :: res1   = 1
integer,parameter :: res2   = 2
integer,parameter :: res3   = 3
integer,parameter :: res4   = 10
integer,parameter :: param1 = 4
integer,parameter :: param2 = 5
!koba integer,parameter :: bndchk = 6
integer,parameter :: bndchk = 666
integer,parameter :: wtime  = 7
integer,parameter :: last   = 8

character(30) :: prmfile1 = 'parameter1.txt'
character(30) :: prmfile2 = 'parameter2.txt'
character(30) :: bndfile  = 'bnd.txt'
character(30) :: wrtfile  = 'time.txt'

real(dp)    ,dimension(4),parameter :: l_unit    = (/1.d0,1.d-2,1.d-3,1.d-6/)
real(dp)    ,dimension(2),parameter :: t_unit    = (/1.d0,1.d-3/)
character(2),dimension(2),parameter :: time_disp = (/'s ','ms'/)
real(dp) :: lfact,tfact,vfact,ofact

contains
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine read_param

use variable

call read_prmfile1
call read_prmfile2

value%Box2    = value%Box1*two
value%CURVmin = maxval(value%Box1(1:3))/ten**3

end subroutine read_param

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine read_prmfile1

use variable,only : value

integer  :: io = 0

open(param1,file=prmfile1,status='old',iostat=io)
if(io/=0) then
  write(*,*)prmfile1,' doesn''t exist.'
  stop
endif

read(param1,*)value%dir1
read(param1,*)value%filetype1
read(param1,*)value%l_unit
read(param1,*)value%t_unit
lfact = l_unit(value%l_unit) !length
tfact = t_unit(value%t_unit) !time
vfact = lfact/tfact          !velocity
ofact = one  /tfact          !angular velocity
read(param1,*)value%He
read(param1,*)value%output
read(param1,*)value%repeat
read(param1,*)value%temp
read(param1,*)value%dt
read(param1,*)value%hmin
read(param1,*)value%hmax
read(param1,*)value%bnd(1)
read(param1,*)value%bnd(2)
read(param1,*)value%bnd(3)
read(param1,*)value%Box1(1)
read(param1,*)value%Box1(2)
read(param1,*)value%Box1(3)
read(param1,*)value%flowpattern
read(param1,*)value%vn(1)
read(param1,*)value%vn(2)
read(param1,*)value%vn(3)
read(param1,*)value%dist
read(param1,*)value%Rring
read(param1,*)value%t_int
read(param1,*)value%fig
read(param1,*)value%nstart_les
read(param1,*)value%rho
read(param1,*)value%myu

!convert values to standard unit
value%dt    = tfact*value%dt
value%hmin  = lfact*value%hmin
value%hmax  = lfact*value%hmax
value%Box1  = lfact*value%Box1
value%vn    = vfact*value%vn
value%dist  = lfact*value%dist
value%Rring = lfact*value%Rring
value%t_int = tfact*value%t_int

close(param1)

end subroutine read_prmfile1

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine read_prmfile2

use variable,only : value

integer :: io = 0

open(param2,file=prmfile2,status='old',iostat=io)
if(io/=0) then
  write(*,*)prmfile2,' doesn''t exist.'
  stop
endif

read(param2,*)value%continue
if(value%continue>0) then
  read(param2,*)value%dir2
  read(param2,*)value%filetype2
  read(param2,*)value%output
  read(param2,*)value%repeat
  read(param2,*)value%dt
  read(param2,*)value%hmin
  read(param2,*)value%hmax
  read(param2,*)value%vn(1)
  read(param2,*)value%vn(2)
  read(param2,*)value%vn(3)

  !convert values to standard unit
  value%dt   = tfact*value%dt
  value%hmin = lfact*value%hmin
  value%hmax = lfact*value%hmax
  value%vn   = vfact*value%vn
endif

close(param2)

end subroutine read_prmfile2

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine write_result

  use variable

  integer,save :: step,filetype
  logical,save :: init = .true.

  if(init) then
    step = max(value%continue,0)
    if(step==0) filetype = value%filetype1
    if(step> 0) filetype = value%filetype2
    init = .false.
  endif

  if(filetype==ascii) then
    call write_ascii
  else
    call write_binary
  endif

  step = step+1

  contains

  subroutine write_ascii
    integer       :: i
    integer       :: ix, iy, iz
    character(30) :: dir
    character(50) :: npfile,ssfile,cnfile,vnfile

    if(value%continue==0) then
      dir = value%dir1
    else
      dir = value%dir2
    endif

    write(npfile,'(a,i6.6,a)')trim(dir)//'/',step,'np.txt'
    write(ssfile,'(a,i6.6,a)')trim(dir)//'/',step,'ss.txt'
    write(cnfile,'(a,i6.6,a)')trim(dir)//'/',step,'cn.txt'
    write(vnfile,'(a,i6.6,a)')trim(dir)//'/',step,'vn.txt'
    open(res1,file=npfile,status='replace',form='formatted')
    open(res2,file=ssfile,status='replace',form='formatted')
    open(res3,file=cnfile,status='replace',form='formatted')
    open(res4,file=vnfile,status='replace',form='formatted')

    write(res1,*)time,np
    do i=1,np
      write(res2,*)ss(1:3,i)
      write(res3,*)cn(1:2,i)
    enddo

    do iz=-1,nz
    do iy=-1,ny
    do ix=-1,nx+1
      !write(res4,'(3e)') meshed_vn(1,ix,iy,iz), meshed_vn(2,ix,iy,iz), meshed_vn(3,ix,iy,iz)
      write(res4,*) meshed_vn(1,ix,iy,iz), meshed_vn(2,ix,iy,iz), meshed_vn(3,ix,iy,iz)
    enddo
    enddo
    enddo

    close(res1)
    close(res2)
    close(res3)
    close(res4)

  end subroutine write_ascii

  subroutine write_binary

    character(30) :: dir
    character(50) :: npfile,ssfile,cnfile,vnfile

    if(value%continue==0) then
      dir = value%dir1
    else
      dir = value%dir2
    endif

    write(npfile,'(a,i6.6,a)')trim(dir)//'/',step,'np.dat'
    write(ssfile,'(a,i6.6,a)')trim(dir)//'/',step,'ss.dat'
    write(cnfile,'(a,i6.6,a)')trim(dir)//'/',step,'cn.dat'
    write(vnfile,'(a,i6.6,a)')trim(dir)//'/',step,'vn.dat'
    open(res1,file=npfile,status='replace',form='unformatted')
    open(res2,file=ssfile,status='replace',form='unformatted')
    open(res3,file=cnfile,status='replace',form='unformatted')
    open(res4,file=vnfile,status='replace',form='unformatted')

    write(res1) time,np
    write(res2) ss(1:3,1:np)
    write(res3) cn(1:2,1:np)
    write(res4) meshed_vn(1:3,-1:nx+1,-1:ny,-1:nz)

    close(res1)
    close(res2)
    close(res3)
    close(res4)

  end subroutine write_binary

end subroutine write_result

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine read_result(step)

  use variable

  integer,intent(in) :: step

  if(value%filetype1==ascii) then
    call read_ascii
  else
    call read_binary
  endif

  contains

  subroutine read_ascii

    integer       :: i,io1,io2,io3,io4
    character(50) :: npfile,ssfile,cnfile,vnfile

    write(npfile,'(a,i6.6,a)')trim(value%dir1)//'/',step,'np.txt'
    write(ssfile,'(a,i6.6,a)')trim(value%dir1)//'/',step,'ss.txt'
    write(cnfile,'(a,i6.6,a)')trim(value%dir1)//'/',step,'cn.txt'
    write(vnfile,'(a,i6.6,a)')trim(value%dir1)//'/',step,'vn.txt'
    open(res1,file=npfile,status='old',form='formatted',iostat=io1)
    open(res2,file=ssfile,status='old',form='formatted',iostat=io2)
    open(res3,file=cnfile,status='old',form='formatted',iostat=io3)
    open(res4,file=vnfile,status='old',form='formatted',iostat=io4)

    if(io1/=0.or.io2/=0.or.io3/=0.or.io4/=0) then
      if(io1/=0) write(*,*)'''',trim(npfile),''' is not opened properly.'
      if(io2/=0) write(*,*)'''',trim(ssfile),''' is not opened properly.'
      if(io3/=0) write(*,*)'''',trim(cnfile),''' is not opened properly.'
      if(io4/=0) write(*,*)'''',trim(vnfile),''' is not opened properly.'
      stop
    endif

    read(res1,*)time,np
    if(np>npmax) then
      write(*,*)'The number of points exceeds its maximum.'
      stop
    endif

    do i=1,np
      read(res2,*)ss(1:3,i)
      read(res3,*)cn(1:2,i)
    enddo

    do iz=-1,nz
    do iy=-1,ny
    do ix=-1,nx+1
      read(res4,*) meshed_vn(1,ix,iy,iz), meshed_vn(2,ix,iy,iz), meshed_vn(3,ix,iy,iz)
    enddo
    enddo
    enddo

    close(res1)
    close(res2)
    close(res3)
    close(res4)

  end subroutine read_ascii

  subroutine read_binary

    integer       :: io1,io2,io3,io4
    character(50) :: npfile,ssfile,cnfile,vnfile

    write(npfile,'(a,i6.6,a)')trim(value%dir1)//'/',step,'np.dat'
    write(ssfile,'(a,i6.6,a)')trim(value%dir1)//'/',step,'ss.dat'
    write(cnfile,'(a,i6.6,a)')trim(value%dir1)//'/',step,'cn.dat'
    write(vnfile,'(a,i6.6,a)')trim(value%dir1)//'/',step,'vn.dat'
    open(res1,file=npfile,status='old',form='unformatted',iostat=io1)
    open(res2,file=ssfile,status='old',form='unformatted',iostat=io2)
    open(res3,file=cnfile,status='old',form='unformatted',iostat=io3)
    open(res4,file=vnfile,status='old',form='unformatted',iostat=io4)

    if(io1/=0.or.io2/=0.or.io3/=0.or.io4/=0) then
      if(io1/=0) write(*,*)'''',trim(npfile),''' is not opened properly.'
      if(io2/=0) write(*,*)'''',trim(ssfile),''' is not opened properly.'
      if(io3/=0) write(*,*)'''',trim(cnfile),''' is not opened properly.'
      if(io4/=0) write(*,*)'''',trim(vnfile),''' is not opened properly.'
      stop
    endif

    read(res1)time,np
    if(np>npmax) then
      write(*,*)'The number of points exceeds its maximum.'
      stop
    endif

    read(res2) ss(1:3,1:np)
    read(res3) cn(1:2,1:np)
    read(res4) meshed_vn(1:3,-1:nx+1,-1:ny,-1:nz)

    close(res1)
    close(res2)
    close(res3)
    close(res4)

  end subroutine read_binary

end subroutine read_result

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine time_elapse(i)

integer,intent(in) :: i
real(dp),save      :: t1,t2
integer ,save      :: date1(8),date2(8)
integer            :: t3,ch,rh,cmin,rmin,csec,rsec
integer            :: ryear,rmonth,rday,rhour,rminute,rsecond
character(len=80)  :: fmt(5),dum1,dum2,dum3

fmt(1) = '(i0,a)'
fmt(2) = '(i5," h",i3," min.",i3," sec. has passed",a)'
fmt(3) = '(a)'
fmt(4) = '(a,i4,2("/",i2),x,i2,2(":",i2.2))'

!variable 'i' means...
! i=1 : record starting time
! i=2 : calculate time-elapse, and continue calculation
! i=3 : calculate time-elapse, and program stops normaly

if(i==1) then !record starting time
  call cpu_time(t1)
  call date_and_time(dum1,dum2,dum3,date1)
else !calculate time-elapse and display massage
  call cpu_time(t2)
  call date_and_time(dum1,dum2,dum3,date2)
  open(wtime,file=wrtfile,status='replace')

  !CPU time
  t3  = int(t2-t1)
  ch   = t3/3600
  cmin = t3/60-ch*60
  csec = mod(t3,60)

  !real time
  ryear   = date2(1)-date1(1)
  rmonth  = ryear  *12+date2(2)-date1(2)
  rday    = rmonth *30+date2(3)-date1(3)
  rhour   = rday   *24+date2(5)-date1(5)
  rminute = rhour  *60+date2(6)-date1(6)
  rsecond = rminute*60+date2(7)-date1(7)

  rh   = rsecond/3600
  rmin = rsecond/60-rh*60
  rsec = mod(rsecond,60)

  write(wtime,fmt(4))'start : ',date1(1:3),date1(5:7)
  write(wtime,fmt(4))'now   : ',date2(1:3),date2(5:7)
  write(wtime,fmt(2))ch,cmin,csec,' in CPU  time'
  write(wtime,fmt(2))rh,rmin,rsec,' in real time'
  if(    i==2) then
    write(wtime,fmt(3))'calculation continues...'
  elseif(i==3) then
    write(wtime,fmt(3))'calculation done'
  endif
  close(wtime)
endif

end subroutine time_elapse

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

end module iomod
