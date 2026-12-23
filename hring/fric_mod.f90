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
    use fmm_nodes,only : node_velocity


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

    real(dp),allocatable :: ui(:,:)
    real(dp) :: start_time, end_time
    integer  :: stepf
    common /bbstepf/ stepf

    c      = two/(coresize*e4)

! --- Biot-Savart integral by FMM ---
    allocate( ui(3,np) )
    start_time = MPI_Wtime()
    call node_velocity(ss,ui)
    end_time = MPI_Wtime()

    if( mod(stepf,50).eq.0 .and. myrank==0 ) then
      open(95, file="cputime_fric.txt", form="formatted", position="append")
      write(95,*) "step ", stepf, "(SUBR) fric FMM Biot Time = ", (end_time - start_time), " seconds"
      close(95)
    end if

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
      vs(1) = vs(1) + ui(1,i)
      vs(2) = vs(2) + ui(2,i)
      vs(3) = vs(3) + ui(3,i)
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

    deallocate( ui )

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
