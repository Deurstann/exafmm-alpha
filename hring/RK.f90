module RKmod

use constant
use variable,only : value,np,cn,ss,meshed_vn
implicit none
private
public :: RungeKutta,vor_velocity,vs_applied,vn_applied,serial_ij,parallel_ij
public :: mirror_image_vortex_FMM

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
!use variable,only : value,cn
use variable,only : value,cn,ss,time,meshed_vn
real(dp),intent(inout) :: ss1(3,npmax)
real(dp),intent(out)   :: vv(3,npmax)
real(dp),dimension(3)  :: sm,si,sp,tt,nn,vc,vs
real(dp),dimension(3)  :: ttxnn,ttxvc,ttxttxvc
real(dp) :: c,lm,lp,Ri,beta
integer  :: npimage,i
logical  :: flow,temp0K

integer  :: ii,njm
real(dp) :: sgn(3)

integer,parameter :: nmaxpl=200
real(8),dimension(nmaxpl) :: xx2,ww2
common /bbxx2ww2/ xx2,ww2
! nlp: number of quadrature point for Gauss Legendre formula
integer,parameter :: npl=8
integer  :: ni, nj
integer  :: j,k,ij
real(8),dimension(nmaxpl) :: xx1,yy1,zz1
real(8) :: sj(3),sjp(3),sjm(3)
real(8) :: xa,ya,za
real(8) :: norm, diff
real(8) :: diffmax
real(8) :: xi_min,xi_max,xj_min,xj_max,gj_min,gj_max
real(8) :: trans_fmm_box
integer  :: imaxp, ineg_cn
real(8),allocatable,dimension(:) :: xi,ui,ud,xj,gj
integer,allocatable,dimension(:) :: imap
integer,allocatable,dimension(:) :: ibody
real(8),allocatable,dimension(:) :: xit,uit,udt
real     :: clock_start, clock_finish
real     :: start_time, end_time
integer  :: stepr
common /bbstepr/ stepr
integer  :: mpisize,mpirank,nir,njr,nioff,njoff,nib,ipack_order
!real(8) :: kappa
logical  :: bnd(3)
bnd(1:3) = value%bnd(1:3)==Prd

c      = two/(coresize*e4)
flow   = value%flowpattern>0
temp0K = value%temp<one/ten

!call make_image_vortex(npimage,ss1)

! --- Biot-Savart integral by FMM ---

!-- count cn(2,j) < 0 for reducing xj outside solid boundary --
ineg_cn = 0
do j=1, np
  if(cn(2,j)<0) ineg_cn = ineg_cn + 1
end do
!write(*,*) 'ineg_cn ', ineg_cn

ni=np
!nj=ni*npl
nj=(ni-ineg_cn)*npl


!-- make image vortices of xi and xj --
!set sign that decides whether image vortices should be reversed
where(value%bnd(1:3)==Sld) sgn(1:3) = -one !      reverse the sign of coordinates
where(value%bnd(1:3)==Prd) sgn(1:3) =  one !don't reverse the sign of coordinates

!get njm, the number of mirror region
njm = 0
if(any(value%bnd(1:3)==Sld)) then
  if(sgn(1)*sgn(2)*sgn(3)<0) njm = 2 ! one-direction boundary is solid
  if(sgn(1)*sgn(2)*sgn(3)>0) njm = 8 ! two-direction boundaries are solid
end if
if(all(value%bnd(1:3)==Sld)) njm = 26 ! three-direction boundaries are solid
if( (nj+nj*njm) > npmax ) then
  stop 'stop here. The number of points nj+nj*njm exceeds its maxium'
end if

!allocate( xi(3*ni),ui(3*ni),ud(3*ni),xj(3*nj+3*nj*njm),gj(3*nj+3*nj*njm) )

! nir, njr     : total number of ni or nj
! nioff, njoff : number in partitin for ni or nj
! ni, nj       : nioff or njoff (last rank has remainder)

nir=ni
!njr=nj
njr=nj+nj*njm
mpisize = nprocs
mpirank = myrank
!nioff=ni/mpisize
!njoff=nj/mpisize
nioff=nir/mpisize
njoff=njr/mpisize

!if( myrank==mpisize-1 ) then
!  ni = ni/mpisize + mod(ni,mpisize)
!  nj = nj/mpisize + mod(nj,mpisize)
!else
!  ni = ni/mpisize
!  nj = nj/mpisize
!end if

! === CHECK ni or nir is better ===
!allocate( xi(3*ni),ui(3*ni),ud(3*ni),xj(3*nj),gj(3*nj) )
allocate( xi(3*nir),ui(3*nir),ud(3*nir),xj(3*njr),gj(3*njr) )
allocate( imap(nir) )
allocate( ibody(nir) )
allocate( xit(3*nir),uit(3*nir),udt(3*nir) )

xi=0.0D0
xj=0.0D0
gj=0.0D0

! ipack_order: 1 then use 1 package of partition, biot-parallel, unpartition with order of VFM
!              otherwise use separate functions

ipack_order = 1

! === begin ipack_order ne 1 ===
if( ipack_order .ne. 1 ) then
! --- get global index by target location xi with imap array ---
  do i=1,nir
    xi(3*i-2) = ss1(1,i)
    xi(3*i-1) = ss1(2,i)
    xi(3*i-0) = ss1(3,i)
  end do

! --- move xi to head for each process ---
  do i = 1,ni
    xi(3*i-2) = xi(3*i-2+3*nioff*myrank)
    xi(3*i-1) = xi(3*i-1+3*nioff*myrank)
    xi(3*i-0) = xi(3*i-0+3*nioff*myrank)
  enddo

  trans_fmm_box = 2.0D0*pi/value%Box2(1)
  do i = 1,ni
    xi(3*i-2) = xi(3*i-2) * trans_fmm_box
    xi(3*i-1) = xi(3*i-1) * trans_fmm_box
    xi(3*i-0) = xi(3*i-0) * trans_fmm_box
  enddo
  call fmm_get_imap(ni,nioff,xi,imap)

! note: ni -> nir in myrank=0 and ni -> 0 for myrank > 0 after fmm_get_imap

  ni=np
  if( myrank==mpisize-1 ) then
    ni = ni/mpisize + mod(ni,mpisize)
  else
    ni = ni/mpisize
  end if

end if
! === end ipack_order ne 1 ===


! --- get target location xi ---
!do i=1,ni
do i=1,nir
  ui(3*i-2) = 0.0D0
  ui(3*i-1) = 0.0D0
  ui(3*i-0) = 0.0D0
  ud(3*i-2) = 0.0D0
  ud(3*i-1) = 0.0D0
  ud(3*i-0) = 0.0D0
  xi(3*i-2) = ss1(1,i)
  xi(3*i-1) = ss1(2,i)
  xi(3*i-0) = ss1(3,i)
end do

! get xx2 and ww2 for FMM with Gauss Legendre formula of quadrature point npl

if( stepr.eq.0 ) then
  call xx2ww2(xx2,ww2,npl)
end if

! --- get source location xj and weight gj ---
k = 0
!do j=1,ni
do j=1,nir
  call adjacent_points(ss1,j,sjm,sj,sjp)
!  write(*,'(a,1p,2i7,3e15.6)') 'stepr,i,xi(1:3) ',stepr,j,sjm(2),sj(2),sjp(2)

  if(cn(2,j)<0) then
    k = k + 1
  else
    do i=1,npl
 !     ij = (j-1)*npl + i
      ij = (j-1-k)*npl + i
      xa=0.5D0*(sjp(1)-sj(1))
      ya=0.5D0*(sjp(2)-sj(2))
      za=0.5D0*(sjp(3)-sj(3))
      xx1(i)=xa*(xx2(i)+1.0D0)+sj(1)
      yy1(i)=ya*(xx2(i)+1.0D0)+sj(2)
      zz1(i)=za*(xx2(i)+1.0D0)+sj(3)
    !translate xj points by using a periodic boundary
      if(bnd(1)) then
        if( abs(xx1(i))>value%Box1(1) ) then
          xj(3*ij-2) = xx1(i)-sign(value%Box2(1),xx1(i))
        else
          xj(3*ij-2) = xx1(i)
        endif
      else
        xj(3*ij-2) = xx1(i)
      endif
      if(bnd(2)) then
        if( abs(yy1(i))>value%Box1(2) ) then
          xj(3*ij-1) = yy1(i)-sign(value%Box2(2),yy1(i))
        else
          xj(3*ij-1) = yy1(i)
        endif
      else
        xj(3*ij-1) = yy1(i)
      endif
      if(bnd(3)) then
        if( abs(zz1(i))>value%Box1(3) ) then
          xj(3*ij-0) = zz1(i)-sign(value%Box2(3),zz1(i))
        else
          xj(3*ij-0) = zz1(i)
        endif
      else
        xj(3*ij-0) = zz1(i)
      endif
      gj(3*ij-2) = -ww2(i)*xa
      gj(3*ij-1) = -ww2(i)*ya
      gj(3*ij-0) = -ww2(i)*za
    end do
  end if
end do


! --- move xi, xj and gj to head for each process ---
!  do i = 1,ni
!     xi(3*i-2) = xi(3*i-2+3*nioff*myrank)
!     xi(3*i-1) = xi(3*i-1+3*nioff*myrank)
!     xi(3*i-0) = xi(3*i-0+3*nioff*myrank)
!  enddo
!  do i = 1,nj
!     xj(3*i-2) = xj(3*i-2+3*njoff*myrank)
!     xj(3*i-1) = xj(3*i-1+3*njoff*myrank)
!     xj(3*i-0) = xj(3*i-0+3*njoff*myrank)
!     gj(3*i-2) = gj(3*i-2+3*njoff*myrank)
!     gj(3*i-1) = gj(3*i-1+3*njoff*myrank)
!     gj(3*i-0) = gj(3*i-0+3*njoff*myrank)
!  enddo


!-- enlarge VFM box into 2pi for FMM
  trans_fmm_box = 2.0D0*pi/value%Box2(1)
  !do i = 1,ni*3
  do i = 1,nir*3
   xi(i) = xi(i) * trans_fmm_box
  enddo
  !do i = 1,nj*3
  do i = 1,(nir-ineg_cn)*npl*3
   xj(i) = xj(i) * trans_fmm_box
   gj(i) = gj(i) * trans_fmm_box
  enddo


!-- check xi, xj outside domain --
!write(*,*) 'stepr ',stepr
!do i=1,np
do i=1,nir
 if( abs(xi(3*i-2))>pi .or. abs(xi(3*i-1))>pi .or. abs(xi(3*i))>pi ) then
  write(*,'(a,1p,2i7,3e11.2)') 'stepr,i,xi(1:3) ',stepr,i,xi(3*i-2)/trans_fmm_box,xi(3*i-1)/trans_fmm_box,xi(3*i)/trans_fmm_box
  stop 'stop here RK xi'
 end if
 if( abs(xi(3*i-1))>pi*value%Box2(2)/value%Box2(1) .or. &
     abs(xi(3*i))>pi*value%Box2(3)/value%Box2(1) ) then
  write(*,'(a,1p,2i7,3e11.2)') 'stepr,i,xi(1:3) ',stepr,i,xi(3*i-2)/trans_fmm_box,xi(3*i-1)/trans_fmm_box,xi(3*i)/trans_fmm_box
 end if
end do
!do j=1,np
!do j=1,np-ineg_cn
do j=1,nir-ineg_cn
 do i=1,npl
  ij = (j-1)*npl + i
  if( abs(xj(3*ij-2))>pi .or. abs(xj(3*ij-1))>pi .or. abs(xj(3*ij))>pi ) then
   write(*,'(a,1p,2i7,3e11.2)') 'stepr,ij,xj(1:3) ',stepr,ij,xj(3*ij-2)/trans_fmm_box,&
              xj(3*ij-1)/trans_fmm_box,xj(3*ij)/trans_fmm_box
   stop 'stop here RK xj'
  end if
  if( abs(xj(3*ij-1))>pi*value%Box2(2)/value%Box2(1) .or. &
      abs(xj(3*ij))>pi*value%Box2(3)/value%Box2(1) ) then
   write(*,'(a,1p,2i7,3e11.2)') 'stepr,ij,xj(1:3) ',stepr,ij,xj(3*ij-2)/trans_fmm_box,&
              xj(3*ij-1)/trans_fmm_box,xj(3*ij)/trans_fmm_box
  end if
 end do
end do


!-- get xj and gj in the mirror region --
if(any(value%bnd(1:3)==Sld)) then
  !call mirror_image_vortex_FMM(nj,njm,ii,xj,gj,trans_fmm_box,sgn)
  call mirror_image_vortex_FMM((nir-ineg_cn)*npl,njm,ii,xj,gj,trans_fmm_box,sgn)
  npimage = ii
end if


! --- load balancing for each process ---
if( myrank==mpisize-1 ) then
  !ni = ni/mpisize + mod(ni,mpisize)
  !nj = nj/mpisize + mod(nj,mpisize)
  ni = nir/mpisize + mod(nir,mpisize)
 if(any(value%bnd(1:3)==Sld)) then
   !nj = npimage/mpisize + mod(npimage,mpisize)
   nj = njr/mpisize + mod(njr,mpisize)
 else
   nj = njr/mpisize + mod(njr,mpisize)
 end if
else
  !ni = ni/mpisize
  !nj = nj/mpisize
  ni = nir/mpisize
 if(any(value%bnd(1:3)==Sld)) then
   !nj = npimage/mpisize
   nj = njr/mpisize
 else
   nj = njr/mpisize
 end if
end if


! --- move xi, xj and gj to head for each process ---
  do i = 1,ni
     xi(3*i-2) = xi(3*i-2+3*nioff*myrank)
     xi(3*i-1) = xi(3*i-1+3*nioff*myrank)
     xi(3*i-0) = xi(3*i-0+3*nioff*myrank)
  enddo
  do i = 1,nj
     xj(3*i-2) = xj(3*i-2+3*njoff*myrank)
     xj(3*i-1) = xj(3*i-1+3*njoff*myrank)
     xj(3*i-0) = xj(3*i-0+3*njoff*myrank)
     gj(3*i-2) = gj(3*i-2+3*njoff*myrank)
     gj(3*i-1) = gj(3*i-1+3*njoff*myrank)
     gj(3*i-0) = gj(3*i-0+3*njoff*myrank)
  enddo


! --- Biot-Savart integral by FMM ---

! ipack_order: 1 then use 1 package of partition, biot-parallel, unpartition with order of VFM
!              otherwise use separate functions

if( mod(stepr,50*4).eq.0 ) then
 if(myrank==0) call cpu_time (clock_start)
 start_time = MPI_Wtime()
end if

if( ipack_order == 1 ) then


  if( ni.gt.0 ) then
    if(any(value%bnd(1:3)==Sld)) then
      !call part_fmm_biot_unpart_order(ni,nioff,xi,ui,npimage,xj,gj)
      call part_fmm_biot_unpart_order(ni,nioff,xi,ui,nj,xj,gj)
     !  call part_direct_biot_unpart_order(ni,nioff,xi,ud,npimage,xj,gj)
       kappa = 1.003078798D-7
       ui = ui*kappa
     !  ud = ud*kappa
    else
      !call part_fmm_biot_unpart_order(ni,nioff,xi,ui,nj,xj,gj)
      call part_fmm_biot_unpart_order(ni,nioff,xi,ui,nj,xj,gj)
     !  call part_direct_biot_unpart_order(ni,nioff,xi,ud,nj,xj,gj)
       kappa = 1.003078798D-7
       ui = ui*kappa
     !  ud = ud*kappa
    end if
  end if

else

  if( ni.gt.0 ) then
    if(any(value%bnd(1:3)==Sld)) then
      !call fmm_partition(ni,xi,npimage,xj,gj)
      call fmm_partition_ibody(ni,nioff,ibody,xi,npimage,xj,gj)
   !  if(myrank==0) then
   !   do i=1, ni
   !    write(801,*) i, ibody(i)
   !   end do
   !  end if
   !  if(myrank==1) then
   !   do i=1, ni
   !    write(802,*) i, ibody(i)
   !   end do
   !  end if

      call parallel_ij(ni,npimage,xi,ui,ud,xj,gj)

      ! save ni after partition
      nib = ni

      ! note: ni -> nir in myrank=0 and ni -> 0 for myrank > 0 after fmm_get_imap
  
      !call fmm_unpartition_disorder(ni,xi,nj,xj,gj)
      !call fmm_unpartition_disorder_xi_ui(ni,xi,ui,nj,xj,gj)
      call fmm_unpartition_disorder_xi_ui_ibody(ni,ibody,xi,ui,npimage,xj,gj)

    !  if(myrank==0) then
    !   do i=1, ni
    !    write(803,*) i, ibody(i)
    !   end do
    !  end if

      ! use ni after partition for fmm_unpartion_disorder_ud 
      ni = nib
      call fmm_unpartition_disorder_ud(ni,ud)


      ! sort xi, ui, ud by global index
      if(myrank==0) then
       do i=1, ni
        j = imap(i)
        xit(3*i-2)=xi(3*j-2)
        xit(3*i-1)=xi(3*j-1)
        xit(3*i-0)=xi(3*j-0)
        uit(3*i-2)=ui(3*j-2)
        uit(3*i-1)=ui(3*j-1)
        uit(3*i-0)=ui(3*j-0)
        udt(3*i-2)=ud(3*j-2)
        udt(3*i-1)=ud(3*j-1)
        udt(3*i-0)=ud(3*j-0)
       end do
       do i=1, ni
        xi(3*i-2)=xit(3*i-2)
        xi(3*i-1)=xit(3*i-1)
        xi(3*i-0)=xit(3*i-0)
        ui(3*i-2)=uit(3*i-2)
        ui(3*i-1)=uit(3*i-1)
        ui(3*i-0)=uit(3*i-0)
        ud(3*i-2)=udt(3*i-2)
        ud(3*i-1)=udt(3*i-1)
        ud(3*i-0)=udt(3*i-0)
       end do
      end if

    else

      !call fmm_partition(ni,xi,nj,xj,gj)
      call fmm_partition_ibody(ni,nioff,ibody,xi,nj,xj,gj)
   !  if(myrank==0) then
   !   do i=1, ni
   !    write(801,*) i, ibody(i)
   !   end do
   !  end if
   !  if(myrank==1) then
   !   do i=1, ni
   !    write(802,*) i, ibody(i)
   !   end do
   !  end if

      call parallel_ij(ni,nj,xi,ui,ud,xj,gj)

      ! save ni after partition
      nib = ni

      ! note: ni -> nir in myrank=0 and ni -> 0 for myrank > 0 after fmm_get_imap
  
      !call fmm_unpartition_disorder(ni,xi,nj,xj,gj)
      !call fmm_unpartition_disorder_xi_ui(ni,xi,ui,nj,xj,gj)
      call fmm_unpartition_disorder_xi_ui_ibody(ni,ibody,xi,ui,nj,xj,gj)

    !  if(myrank==0) then
    !   do i=1, ni
    !    write(803,*) i, ibody(i)
    !   end do
    !  end if

      ! use ni after partition for fmm_unpartion_disorder_ud 
      ni = nib
      call fmm_unpartition_disorder_ud(ni,ud)


      ! sort xi, ui, ud by global index
      if(myrank==0) then
       do i=1, ni
        j = imap(i)
        xit(3*i-2)=xi(3*j-2)
        xit(3*i-1)=xi(3*j-1)
        xit(3*i-0)=xi(3*j-0)
        uit(3*i-2)=ui(3*j-2)
        uit(3*i-1)=ui(3*j-1)
        uit(3*i-0)=ui(3*j-0)
        udt(3*i-2)=ud(3*j-2)
        udt(3*i-1)=ud(3*j-1)
        udt(3*i-0)=ud(3*j-0)
       end do
       do i=1, ni
        xi(3*i-2)=xit(3*i-2)
        xi(3*i-1)=xit(3*i-1)
        xi(3*i-0)=xit(3*i-0)
        ui(3*i-2)=uit(3*i-2)
        ui(3*i-1)=uit(3*i-1)
        ui(3*i-0)=uit(3*i-0)
        ud(3*i-2)=udt(3*i-2)
        ud(3*i-1)=udt(3*i-1)
        ud(3*i-0)=udt(3*i-0)
       end do
      end if

    end if
  end if

end if


! note: ni -> nir in myrank=0 and ni -> 0 for myrank > 0 after part_fmm_biot_unpart_order

ni=nir

  if( mod(stepr,50*4).eq.0 ) then
   end_time = MPI_Wtime()
   if(myrank==0) then
    call cpu_time(clock_finish)
    open(92, file="cputime_RK.txt", form="formatted", position="append")
    write(92,*) "step ", stepr/4, "(SUBR) FMM Biot CPU Time = ",                      &
                 !(clock_finish - clock_start), " seconds"
                 (end_time - start_time), " seconds"
    close(92)
   end if
  end if


!-- enlarge the FMM velocity due to enlarging box to 2pi
ui=ui*trans_fmm_box
ud=ud*trans_fmm_box

!write(*,'(a,1p,i3,3e15.6)') 'rank, ui(1:3,1)   ', myrank, ui(3*1-2),ui(3*1-1),ui(3*1)
!write(*,'(a,1p,i3,3e15.6)') 'rank, ui(1:3,161) ', myrank, ui(3*161-2),ui(3*161-1),ui(3*161)


!write(*,*) 'rank lbnd ', myrank, lbnd(myrank),lbnd(myrank)+task(myrank)-1
!$omp   parallel do default(none) &
!$omp & shared(np,npimage,ss1,vv,kappa4pi,c) &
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
  vs(1) = beta*ttxnn(1)+ui(3*i-2)
  vs(2) = beta*ttxnn(2)+ui(3*i-1)
  vs(3) = beta*ttxnn(3)+ui(3*i-0)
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

deallocate( xi,ui,ud,xj,gj )
deallocate( imap )
deallocate( ibody )
deallocate( xit,uit,udt )

end subroutine vor_velocity

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!This subroutine sets value of xj and gj for image vortex using FMM.
subroutine mirror_image_vortex_FMM(nj,njm,ii,xj,gj,trans_fmm_box,sgn)

integer,intent(in)     :: nj,njm
integer,intent(out)    :: ii
real(dp),intent(inout) :: xj(3*nj+3*nj*njm),gj(3*nj+3*nj*njm)
real(dp),intent(in)    :: trans_fmm_box,sgn(3)
integer                :: i,j1,j2,j3

  ii = nj
  do j1=1,3
    j2 = j1+1
    j3 = j1+2
    if(j2>3) j2 = j2-3
    if(j3>3) j3 = j3-3

    if(value%bnd(j1)==Sld) then
      !image vortices over faces

      do i=1, nj
        xj(3*(ii+i)-(3-j1)) = xj(3*i-(3-j1))*sgn(j1)+value%Box2(j1)*trans_fmm_box
        xj(3*(ii+i)-(3-j2)) = xj(3*i-(3-j2))
        xj(3*(ii+i)-(3-j3)) = xj(3*i-(3-j3))
        gj(3*(ii+i)-(3-j1)) =  gj(3*i-(3-j1))
        gj(3*(ii+i)-(3-j2)) = -gj(3*i-(3-j2))
        gj(3*(ii+i)-(3-j3)) = -gj(3*i-(3-j3))
      end do
      ii = ii+nj

      do i=1, nj
        xj(3*(ii+i)-(3-j1)) = xj(3*i-(3-j1))*sgn(j1)-value%Box2(j1)*trans_fmm_box
        xj(3*(ii+i)-(3-j2)) = xj(3*i-(3-j2))
        xj(3*(ii+i)-(3-j3)) = xj(3*i-(3-j3))
        gj(3*(ii+i)-(3-j1)) =  gj(3*i-(3-j1))
        gj(3*(ii+i)-(3-j2)) = -gj(3*i-(3-j2))
        gj(3*(ii+i)-(3-j3)) = -gj(3*i-(3-j3))
      end do
      ii = ii+nj

      if(value%bnd(j2)==Sld) then
        !image vortices over sides

        do i=1, nj
          xj(3*(ii+i)-(3-j1)) = xj(3*i-(3-j1))*sgn(j1)+value%Box2(j1)*trans_fmm_box
          xj(3*(ii+i)-(3-j2)) = xj(3*i-(3-j2))*sgn(j2)+value%Box2(j2)*trans_fmm_box
          xj(3*(ii+i)-(3-j3)) = xj(3*i-(3-j3))
          gj(3*(ii+i)-(3-j1)) = -gj(3*i-(3-j1))
          gj(3*(ii+i)-(3-j2)) = -gj(3*i-(3-j2))
          gj(3*(ii+i)-(3-j3)) =  gj(3*i-(3-j3))
        end do
        ii = ii+nj

        do i=1, nj
          xj(3*(ii+i)-(3-j1)) = xj(3*i-(3-j1))*sgn(j1)-value%Box2(j1)*trans_fmm_box
          xj(3*(ii+i)-(3-j2)) = xj(3*i-(3-j2))*sgn(j2)+value%Box2(j2)*trans_fmm_box
          xj(3*(ii+i)-(3-j3)) = xj(3*i-(3-j3))
          gj(3*(ii+i)-(3-j1)) = -gj(3*i-(3-j1))
          gj(3*(ii+i)-(3-j2)) = -gj(3*i-(3-j2))
          gj(3*(ii+i)-(3-j3)) =  gj(3*i-(3-j3))
        end do
        ii = ii+nj

        do i=1, nj
          xj(3*(ii+i)-(3-j1)) = xj(3*i-(3-j1))*sgn(j1)+value%Box2(j1)*trans_fmm_box
          xj(3*(ii+i)-(3-j2)) = xj(3*i-(3-j2))*sgn(j2)-value%Box2(j2)*trans_fmm_box
          xj(3*(ii+i)-(3-j3)) = xj(3*i-(3-j3))
          gj(3*(ii+i)-(3-j1)) = -gj(3*i-(3-j1))
          gj(3*(ii+i)-(3-j2)) = -gj(3*i-(3-j2))
          gj(3*(ii+i)-(3-j3)) =  gj(3*i-(3-j3))
        end do
        ii = ii+nj

        do i=1, nj
          xj(3*(ii+i)-(3-j1)) = xj(3*i-(3-j1))*sgn(j1)-value%Box2(j1)*trans_fmm_box
          xj(3*(ii+i)-(3-j2)) = xj(3*i-(3-j2))*sgn(j2)-value%Box2(j2)*trans_fmm_box
          xj(3*(ii+i)-(3-j3)) = xj(3*i-(3-j3))
          gj(3*(ii+i)-(3-j1)) = -gj(3*i-(3-j1))
          gj(3*(ii+i)-(3-j2)) = -gj(3*i-(3-j2))
          gj(3*(ii+i)-(3-j3)) =  gj(3*i-(3-j3))
        end do
        ii = ii+nj

      end if
    end if
  end do


  if(all(value%bnd(1:3)==Sld)) then
    !image vortices over vertices
    do i=1, nj
      xj(3*(ii+i)-2) = xj(3*i-2)*sgn(1)+value%Box2(1)*trans_fmm_box
      xj(3*(ii+i)-1) = xj(3*i-1)*sgn(2)+value%Box2(2)*trans_fmm_box
      xj(3*(ii+i)-0) = xj(3*i-0)*sgn(3)+value%Box2(3)*trans_fmm_box
      gj(3*(ii+i)-2) = gj(3*i-2)
      gj(3*(ii+i)-1) = gj(3*i-1)
      gj(3*(ii+i)-0) = gj(3*i-0)
    end do
    ii = ii+nj

    do i=1, nj
      xj(3*(ii+i)-2) = xj(3*i-2)*sgn(1)-value%Box2(1)*trans_fmm_box
      xj(3*(ii+i)-1) = xj(3*i-1)*sgn(2)+value%Box2(2)*trans_fmm_box
      xj(3*(ii+i)-0) = xj(3*i-0)*sgn(3)+value%Box2(3)*trans_fmm_box
      gj(3*(ii+i)-2) = gj(3*i-2)
      gj(3*(ii+i)-1) = gj(3*i-1)
      gj(3*(ii+i)-0) = gj(3*i-0)
    end do
    ii = ii+nj

    do i=1, nj
      xj(3*(ii+i)-2) = xj(3*i-2)*sgn(1)+value%Box2(1)*trans_fmm_box
      xj(3*(ii+i)-1) = xj(3*i-1)*sgn(2)-value%Box2(2)*trans_fmm_box
      xj(3*(ii+i)-0) = xj(3*i-0)*sgn(3)+value%Box2(3)*trans_fmm_box
      gj(3*(ii+i)-2) = gj(3*i-2)
      gj(3*(ii+i)-1) = gj(3*i-1)
      gj(3*(ii+i)-0) = gj(3*i-0)
    end do
    ii = ii+nj

    do i=1, nj
      xj(3*(ii+i)-2) = xj(3*i-2)*sgn(1)-value%Box2(1)*trans_fmm_box
      xj(3*(ii+i)-1) = xj(3*i-1)*sgn(2)-value%Box2(2)*trans_fmm_box
      xj(3*(ii+i)-0) = xj(3*i-0)*sgn(3)+value%Box2(3)*trans_fmm_box
      gj(3*(ii+i)-2) = gj(3*i-2)
      gj(3*(ii+i)-1) = gj(3*i-1)
      gj(3*(ii+i)-0) = gj(3*i-0)
    end do
    ii = ii+nj

    do i=1, nj
      xj(3*(ii+i)-2) = xj(3*i-2)*sgn(1)+value%Box2(1)*trans_fmm_box
      xj(3*(ii+i)-1) = xj(3*i-1)*sgn(2)+value%Box2(2)*trans_fmm_box
      xj(3*(ii+i)-0) = xj(3*i-0)*sgn(3)-value%Box2(3)*trans_fmm_box
      gj(3*(ii+i)-2) = gj(3*i-2)
      gj(3*(ii+i)-1) = gj(3*i-1)
      gj(3*(ii+i)-0) = gj(3*i-0)
    end do
    ii = ii+nj

    do i=1, nj
      xj(3*(ii+i)-2) = xj(3*i-2)*sgn(1)-value%Box2(1)*trans_fmm_box
      xj(3*(ii+i)-1) = xj(3*i-1)*sgn(2)+value%Box2(2)*trans_fmm_box
      xj(3*(ii+i)-0) = xj(3*i-0)*sgn(3)-value%Box2(3)*trans_fmm_box
      gj(3*(ii+i)-2) = gj(3*i-2)
      gj(3*(ii+i)-1) = gj(3*i-1)
      gj(3*(ii+i)-0) = gj(3*i-0)
    end do
    ii = ii+nj

    do i=1, nj
      xj(3*(ii+i)-2) = xj(3*i-2)*sgn(1)+value%Box2(1)*trans_fmm_box
      xj(3*(ii+i)-1) = xj(3*i-1)*sgn(2)-value%Box2(2)*trans_fmm_box
      xj(3*(ii+i)-0) = xj(3*i-0)*sgn(3)-value%Box2(3)*trans_fmm_box
      gj(3*(ii+i)-2) = gj(3*i-2)
      gj(3*(ii+i)-1) = gj(3*i-1)
      gj(3*(ii+i)-0) = gj(3*i-0)
    end do
    ii = ii+nj

    do i=1, nj
      xj(3*(ii+i)-2) = xj(3*i-2)*sgn(1)-value%Box2(1)*trans_fmm_box
      xj(3*(ii+i)-1) = xj(3*i-1)*sgn(2)-value%Box2(2)*trans_fmm_box
      xj(3*(ii+i)-0) = xj(3*i-0)*sgn(3)-value%Box2(3)*trans_fmm_box
      gj(3*(ii+i)-2) = gj(3*i-2)
      gj(3*(ii+i)-1) = gj(3*i-1)
      gj(3*(ii+i)-0) = gj(3*i-0)
    end do
    ii = ii+nj
  end if

end subroutine mirror_image_vortex_FMM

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

subroutine serial_ij(ni,nj,xi,ui,ud,xj,gj)
  implicit none
  integer i,ni,nj
  real(8) diff,norm
  real(8) :: xi(3*ni),ui(3*ni),ud(3*ni),xj(3*nj),gj(3*nj)
  real(8) kappa

  kappa = 1.003078798D-7

  call fmm_biot_savart(ni,xi,ui,nj,xj,gj)
!  call direct_biot_savart(ni,xi,ud,nj,xj,gj)

  ui = ui*kappa
  ud = ud*kappa

!!  call fmm_finalize()

end subroutine serial_ij

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine parallel_ij(ni,nj,xi,ui,ud,xj,gj)
  implicit none
  integer i,ni,nj
  real(8) diff,norm
  real(8) :: xi(3*ni),ui(3*ni),ud(3*ni),xj(3*nj),gj(3*nj)
  real(8) kappa

  kappa = 1.003078798D-7

!  call fmm_partition(ni,xi,nj,xj,gj)
  call fmm_biot_savart(ni,xi,ui,nj,xj,gj)
!  call direct_biot_savart(ni,xi,ud,nj,xj,gj)

  ui = ui*kappa
  ud = ud*kappa

end subroutine parallel_ij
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
