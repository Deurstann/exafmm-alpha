module fric_mod
  use constant
  use variable
  use RKmod
  implicit none
  private
  public obtain_fns
  public write_res_fric
  contains

!**********************************************************************
  subroutine point_to_grid(rr,bn)
    real(dp),intent(in)   ::  rr(3)
    integer,intent(out)   ::  bn(3)
    real(dp)    ::  r(3)
    integer     ::  iix, iiy, iiz
    r(1:3) = rr(1:3) + value%Box1(1:3)
    do iix=0,Nx-1
      if(x2(iix)<=r(1).and.r(1)<x2(iix+1)) bn(1)=iix
    enddo
    do iiy=0,Ny-1
      if(y2(iiy)<=r(2).and.r(2)<y2(iiy+1)) bn(2)=iiy
    enddo
    do iiz=0,Nz-1
      if(z2(iiz)<=r(3).and.r(3)<z2(iiz+1)) bn(3)=iiz
    enddo
    if(r(1)==x2(Nx)) bn(1)=Nx-1
    if(r(2)==y2(Ny)) bn(2)=Ny-1
    if(r(3)==z2(Nz)) bn(3)=Nz-1
  endsubroutine point_to_grid

!**********************************************************************
  subroutine friction(fric_ave,npimage)
    !$use omp_lib
    use functions
    use variable
    use mpimod


!    use RKmod

    real(dp),intent(out)   :: fric_ave(3,0:nx-1,0:ny-1,0:nz-1)
    integer                :: npimage
!    real(dp),dimension(3)  :: sm,si,sp,tt,nn,vc,vs,vv
    real(dp),dimension(3)  :: sm,si,sp,tt,nn,vc,vs
    real(dp)               :: vv(3,npmax)
    real(dp),dimension(3)  :: ttxnn,ttxvc,ttxttxvc
    real(dp) :: c,lm,lp,Ri,beta
    real(dp) :: rr(3)
    real(dp) :: fric_on_vol(1:3,1:np)
    integer  :: i
    integer  :: bn(3)

    integer  :: ii,njm,ineg_cn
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
    integer  :: imaxp
    real(8),allocatable,dimension(:) :: xi,ui,ud,xj,gj
    integer,allocatable,dimension(:) :: imap
    integer,allocatable,dimension(:) :: ibody
    real(8),allocatable,dimension(:) :: xit,uit,udt
    real     :: clock_start, clock_finish
    real     :: start_time, end_time
    integer  :: stepf
    common /bbstepf/ stepf
    integer  :: mpisize,mpirank,nir,njr,nioff,njoff,nib,ipack_order
    logical  :: bnd(3)
    bnd(1:3) = value%bnd(1:3)==Prd

    c      = two/(coresize*e4)


! --- Biot-Savart integral by FMM ---
    ineg_cn = 0
    do j=1, np
      if(cn(2,j)<0) ineg_cn = ineg_cn + 1
    end do
    !write(*,*) 'ineg_cn ', ineg_cn

    ni=np
    !nj=ni*npl
    nj=(ni-ineg_cn)*npl
    !write(*,*) 'np ',np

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

! ipack_order: 1 then use 1 package of partition, parallel, unpartition with order of VFM
!              otherwise use separate functions

ipack_order = 1

! === begin ipack_order ne 1 ===
if( ipack_order .ne. 1 ) then
! --- get global index by target location xi with imap array ---
  do i=1,nir
    xi(3*i-2) = ss(1,i)
    xi(3*i-1) = ss(2,i)
    xi(3*i-0) = ss(3,i)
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
      xi(3*i-2) = ss(1,i)
      xi(3*i-1) = ss(2,i)
      xi(3*i-0) = ss(3,i)
    end do

! get xx2 and ww2 for FMM with Gauss Legendre formula of quadrature point npl

    if( stepf.eq.0 ) then
      call xx2ww2(xx2,ww2,npl)
    end if

! --- get source location xj and weight gj ---
    k = 0
    !do j=1,ni
    do j=1,nir
      call adjacent_points(ss,j,sjm,sj,sjp)
    !  write(*,'(a,1p,2i7,3e15.6)') 'stepf,i,xi(1:3) ',stepf,j,sjm(2),sj(2),sjp(2)
    
      if(cn(2,j)<0) then
        k = k + 1
      else
        do i=1,npl
      !    ij = (j-1)*npl + i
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
    !write(*,*) 'stepf ',stepf
    !do i=1,np
    do i=1,nir
     if( abs(xi(3*i-2))>pi .or. abs(xi(3*i-1))>pi .or. abs(xi(3*i))>pi ) then
      write(*,'(a,1p,2i7,3e11.2)') 'stepf,i,xi(1:3) ',stepf,i,xi(3*i-2)/trans_fmm_box,xi(3*i-1)/trans_fmm_box,xi(3*i)/trans_fmm_box
      stop 'stop here fric xi'
     end if
     if( abs(xi(3*i-1))>pi*value%Box2(2)/value%Box2(1) .or. &
         abs(xi(3*i))>pi*value%Box2(3)/value%Box2(1) ) then
      write(*,'(a,1p,2i7,3e11.2)') 'stepf,i,xi(1:3) ',stepf,i,xi(3*i-2)/trans_fmm_box,xi(3*i-1)/trans_fmm_box,xi(3*i)/trans_fmm_box
     end if
    end do
    !do j=1,np
    !do j=1,np-ineg_cn
    do j=1,nir-ineg_cn
     do i=1,npl
      ij = (j-1)*npl + i
      if( abs(xj(3*ij-2))>pi .or. abs(xj(3*ij-1))>pi .or. abs(xj(3*ij))>pi ) then
       write(*,'(a,1p,2i7,3e11.2)') 'stepf,ij,xj(1:3) ',stepf,ij,xj(3*ij-2)/trans_fmm_box,&
         xj(3*ij-1)/trans_fmm_box,xj(3*ij)/trans_fmm_box
       stop 'stop here fric xj'
      end if
      if( abs(xj(3*ij-1))>pi*value%Box2(2)/value%Box2(1) .or. &
          abs(xj(3*ij))>pi*value%Box2(3)/value%Box2(1) ) then
       write(*,'(a,1p,2i7,3e11.2)') 'stepf,ij,xj(1:3) ',stepf,ij,xj(3*ij-2)/trans_fmm_box,&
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

! ipack_order: 1 then use 1 package of partition, parallel, unpartition with order of VFM
!              otherwise use separate functions

if( mod(stepf,50).eq.0 ) then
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

  if( mod(stepf,50).eq.0 ) then
   end_time = MPI_Wtime()
   if(myrank==0) then
    call cpu_time(clock_finish)
    open(95, file="cputime_fric.txt", form="formatted", position="append")
    write(95,*) "step ", stepf, "(SUBR) fric FMM Biot CPU Time = ",                      &
                 !(clock_finish - clock_start), " seconds"
                 (end_time - start_time), " seconds"
    close(95)
   end if
  end if


!-- enlarge the FMM velocity due to enlarging box to 2pi
    ui=ui*trans_fmm_box
    ud=ud*trans_fmm_box

    !write(*,'(a,1p,3e15.6)') 'ui(1:3,1)   ', ui(3*1-2),ui(3*1-1),ui(3*1)
    !write(*,'(a,1p,3e15.6)') 'ui(1:3,161) ', ui(3*161-2),ui(3*161-1),ui(3*161)



    !$omp   parallel do default(none) &
    !$omp & shared(np,npimage,ss,vv,kappa4pi,c) &
    !$omp & shared(alpha,alphap) &
    !$omp & shared(ui,fric_on_vol) &
    !$omp & private(i,sm,si,sp,lm,lp,tt,nn,Ri,beta) &
    !$omp & private(ttxnn,vc,ttxvc,ttxttxvc) &
    !$omp & reduction(+:vs)
    do i=1,np
      call adjacent_points(ss,i,sm,si,sp)
      call tt_nn(sm,si,sp,lm,lp,tt,nn,Ri)
      beta  = kappa4pi*log(c*sqrt(lp*lm))
      ttxnn = cross(tt,nn)
!      vs(1:3) = beta*ttxnn(1:3) + BiotSavart(npimage,ss,si) + vs_applied(si)
      vs(1:3) = beta*ttxnn(1:3) + vs_applied(si)
      vs(1) = vs(1) + ui(3*i-2)
      vs(2) = vs(2) + ui(3*i-1)
      vs(3) = vs(3) + ui(3*i-0)
      vc(1:3) = vn_applied(si)  - vs(1:3)
      ttxvc(1:3)    = cross(tt,vc)
      ttxttxvc(1:3) = cross(tt,ttxvc)
!      vv = alpha*ttxttxvc + alphap*ttxvc
      vv(1:3,i) = alpha*ttxttxvc(1:3) + alphap*ttxvc(1:3)
      lp = half*(lp+lm)
!      fric_on_vol(1:3,i) = vv(1:3)*lp
      fric_on_vol(1:3,i) = vv(1:3,i)*lp
    enddo
    !$omp end parallel do

!-- check vv compared with the previous vv along the quantized vortex.
    !-- if vv is too fast, vv is obtained from Bio-Savart integration instead of FMM.
    !-- because xi is close to the vortex line and then ui has large error.
!    do i=1,np
!      if(cn(2,i)>0) then
!        if(sqrt(vv(1,i)**2+vv(2,i)**2+vv(3,i)**2)>100*sqrt(vv(1,cn(2,i))**2+vv(2,cn(2,i))**2+vv(3,cn(2,i))**2)) then
!!          write(*,'(a,1p,2i7,4e11.2)') 'bf stepf,  i-1  ,vv(1:3),|vv| ',stepf,cn(2,i),vv(1,cn(2,i)),&
!!             vv(2,cn(2,i)),vv(3,cn(2,i)),sqrt(vv(1,cn(2,i))**2+vv(2,cn(2,i))**2+vv(3,cn(2,i))**2)
!          write(*,'(a,1p,2i7,4e11.2)') 'bf stepf,   i   ,vv(1:3),|vv| ',stepf,i,vv(1,i),vv(2,i),vv(3,i),&
!             sqrt(vv(1,i)**2+vv(2,i)**2+vv(3,i)**2)
!!          write(*,'(a,1p,2i7,4e11.2)') 'bf stepf,  i+1  ,vv(1:3),|vv| ',stepf,cn(1,i),vv(1,cn(1,i)),&
!!             vv(2,cn(1,i)),vv(3,cn(1,i)),sqrt(vv(1,cn(1,i))**2+vv(2,cn(1,i))**2+vv(3,cn(1,i))**2)
!!          write(*,'(a,1p,2i7,3e11.2)') 'bf stepf,  i-1  ,ss(1:3,i)   ',stepf,cn(2,i),ss(1,cn(2,i)),ss(2,cn(2,i)),ss(3,cn(2,i))
!          write(*,'(a,1p,2i7,3e11.2)') 'bf stepf,   i   ,ss(1:3,i)   ',stepf,i,ss(1,i),ss(2,i),ss(3,i)
!!          write(*,'(a,1p,2i7,3e11.2)') 'bf stepf,  i+1  ,ss(1:3,i)   ',stepf,cn(1,i),ss(1,cn(1,i)),ss(2,cn(1,i)),ss(3,cn(1,i))
!
!          call make_image_vortex(npimage,ss)
!
!          call adjacent_points(ss,i,sm,si,sp)
!          call tt_nn(sm,si,sp,lm,lp,tt,nn,Ri)
!          beta  = kappa4pi*log(c*sqrt(lp*lm))
!          ttxnn = cross(tt,nn)
!          vs(1:3) = beta*ttxnn(1:3) + BiotSavart(npimage,ss,si) + vs_applied(si)
!          vc(1:3) = vn_applied(si)  - vs(1:3)
!          ttxvc(1:3)    = cross(tt,vc)
!          ttxttxvc(1:3) = cross(tt,ttxvc)
!    !      vv = alpha*ttxttxvc + alphap*ttxvc
!          vv(1:3,i) = alpha*ttxttxvc(1:3) + alphap*ttxvc(1:3)
!          lp = half*(lp+lm)
!    !      fric_on_vol(1:3,i) = vv(1:3)*lp
!          fric_on_vol(1:3,i) = vv(1:3,i)*lp
!    !      write(*,'(a,1p,2i7,4e15.6)') 'af stepf,   i   ,vv(1:3),|vv| ',stepf,i,vv(1,i),vv(2,i),vv(3,i),sqrt(vv(1,i)**2+vv(2,i)**2+vv(3,i)**2)
!          write(*,'(a,1p,2i7,4e11.2)') 'af stepf,   i   ,vv(1:3),|vv| ',stepf,i,vv(1,i),vv(2,i),vv(3,i),&
!            sqrt(vv(1,i)**2+vv(2,i)**2+vv(3,i)**2)
!        end if
!      end if
!    end do

    fric_ave=zero
    do i=1,np
      call adjacent_points(ss,i,sm,si,sp)
      call point_to_grid(si,bn)
      fric_ave(1:3,bn(1),bn(2),bn(3)) = fric_ave(1:3,bn(1),bn(2),bn(3)) + fric_on_vol(1:3,i)
    enddo

    !write(*,'(a,1p,3e15.6)') 'fric(1:3,1)   ', fric_on_vol(1:3,1)
    !write(*,'(a,1p,3e15.6)') 'fric(1:3,161) ', fric_on_vol(1:3,161)

    stepf = stepf + 1

    deallocate( xi,ui,ud,xj,gj )
    deallocate( imap )
    deallocate( ibody )
    deallocate( xit,uit,udt )

  endsubroutine friction

!**********************************************************************
  subroutine obtain_vns(npimage,vns_ave,vs_ave)
    !$ use omp_lib
    use functions
    use variable
    real(dp),intent(out)   :: vns_ave(3,0:ny-1,0:nz-1)
    real(dp),intent(out)   :: vs_ave(3,0:ny-1,0:nz-1)
    integer,intent(in)     :: npimage
    real(dp)    ::  rr(3)
    real(dp)    ::  vns(3,0:nx-1,0:ny-1,0:nz-1)
    real(dp)    ::  vs(3,0:nx-1,0:ny-1,0:nz-1)
    integer     ::  iix, iiy, iiz

    !$omp   parallel do default(shared) &
    !$omp & private(iix) &
    !$omp & private(iiy) &
    !$omp & private(iiz) &
    !$omp & private(rr)
    do iiz=0,nz-1
    do iiy=0,ny-1
    do iix=0,nx-1
      rr(1) = x(iix) - value%Box1(1)
      rr(2) = y(iiy) - value%Box1(2)
      rr(3) = z(iiz) - value%Box1(3)
      vs(1:3,iix,iiy,iiz)  = BiotSavart(npimage,ss,rr) + vs_applied(rr)
      vns(1:3,iix,iiy,iiz) = vn_applied(rr) - vs(1:3,iix,iiy,iiz)
    enddo
    enddo
    enddo
    !$omp end parallel do

    do iiz=0,nz-1
    do iiy=0,ny-1
      vs_ave(1:3,iiy,iiz)   = vs(1:3,0,iiy,iiz)
      vns_ave(1:3,iiy,iiz)  = vns(1:3,0,iiy,iiz)
    enddo
    enddo

  endsubroutine obtain_vns

!**********************************************************************
  subroutine write_res_fric(step,af,vs,fns)
    integer,intent(in)     ::  step
    real(dp),intent(in)    ::  af(1:ny+1,1:nz+1)
    real(dp),intent(in)    ::  vs(1:ny+1,1:nz+1)
    real(dp),intent(in)    ::  fns(1:ny+1,1:nz+1)
    character(30)   ::  filename

!    open(101,file='af.txt',status='replace')
!    open(102,file='vs.txt',status='replace')
!    open(103,file='fric.txt',status='replace')
!
!    do iz=2,nz+1
!      do iy=2,ny+1
!        write(101,*) y(iy-2)/value%Box1(1)-1, z(iz-2)/value%Box1(3)-1, af(iy,iz)
!      enddo
!      write(101,*) ""
!    enddo
!
!    do iz=2,nz+1
!      do iy=2,ny+1
!        write(102,*) y(iy-2)/value%Box1(1)-1, z(iz-2)/value%Box1(3)-1, vs(iy,iz)
!      enddo
!      write(102,*) ""
!    enddo
!
!    do iz=2,nz+1
!      do iy=2,ny+1
!        write(103,*) y(iy-2)/value%Box1(2)-1, z(iz-2)/value%Box1(3)-1, fns(iy,iz)
!      enddo
!      write(103,*) ""
!    enddo
!
!    close(101)
!    close(102)
!    close(103)

    write(filename,'("./vel/vx_",i6.6,".vtk")')  step
    open(137,file=trim(filename),status='replace')
    write(137,'(a)')"# vtk DataFile Version 3.0"
    write(137,'(a)')"test"
    write(137,'(a)')"ASCII"
    write(137,'(a)')"DATASET STRUCTURED_GRID"
    !write(137,'(a,3i)')"DIMENSIONS", 1, ny, nz
    write(137,'(a,3i10)')"DIMENSIONS", 1, ny, nz
    !write(137,'(a,i,a)')"POINTS", ny*nz, " float"
    write(137,'(a,i10,a)')"POINTS", ny*nz, " float"
!    do iz=0,nz-1
!    do iy=0,ny-1
!      write(137,*) -value%Box1(1), y(iy)-value%Box1(2), z(iz)-value%Box1(3)
!    enddo
!    enddo
    do iy=0,ny-1
    do ix=0,nx-1
      write(137,*) x(ix)-value%Box1(1), y(iy)-value%Box1(2), -value%Box1(3)
    enddo
    enddo
    write(137,*) "POINT_DATA", ny*nz
    write(137,*) "SCALARS velocity_x float"
    write(137,*) "LOOKUP_TABLE default"
    do iy=0,ny-1
    do ix=0,nx-1
      write(137,*) meshed_vn(1,ix,iy,nz/2)
    enddo
    enddo
!    do iz=0,nz-1
!    do iy=0,ny-1
!      write(137,*) meshed_vn(1,nx/2,iy,iz)
!    enddo
!    enddo
    close(137)

  endsubroutine write_res_fric

!**********************************************************************
  subroutine obtain_fns(af_out,vs_out,fns_out)
    implicit none
    integer     ::  npimage
    real(dp),intent(out)    ::  af_out(ny+1,nz+1)
    real(dp),intent(out)    ::  vs_out(ny+1,nz+1)
!    real(dp),intent(out)    ::  fns_out(nx+1,ny+1,nz+1)
    real(dp),intent(out)    ::  fns_out(3,nx+1,ny+1,nz+1)
    real(dp)    ::  fric(3,0:nx-1,0:ny-1,0:nz-1)
    real(dp)    ::  subvolume
    real(dp)    ::  vns(3,0:ny-1,0:nz-1)
    real(dp)    ::  vs(3,0:ny-1,0:nz-1)

!    call make_image_vortex(npimage,ss)
    npimage = np ! for FMM
    call friction(fric,npimage)
!    call obtain_vns(npimage,vns,vs)
    vns  = one ! dummy
    vs   = one ! dummy

    do iz=0,nz-1
    do iy=0,ny-1
    do ix=0,nx-1
      subvolume = dx*dy2(iy)*dz2(iz)
!      fric(1:3,ix,iy,iz) = -rho_sn*kappa*fric(1:3,ix,iy,iz)/subvolume ! m/s^2 ?
      fric(1:3,ix,iy,iz) = rho_sn*kappa*fric(1:3,ix,iy,iz)/subvolume ! m/s^2 ?
    enddo
    enddo
    enddo

    do iz=0,nz-1
    do iy=0,ny-1
      af_out(iy+2,iz+2)   = fric(1,0,iy,iz)/vns(1,iy,iz)
      vs_out(iy+2,iz+2)   = vs(1,iy,iz)
    enddo
    enddo

    do iz=0,nz-1
    do iy=0,ny-1
    do ix=0,nx-1
      fns_out(1:3,ix+2,iy+2,iz+2)  = fric(1:3,ix,iy,iz)
    enddo
    enddo
    enddo

  endsubroutine obtain_fns

!**********************************************************************
endmodule fric_mod
