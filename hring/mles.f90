module double
  integer, parameter    ::  dp = kind(1.d0)
end module double

module qt_duct
  use double
  use constant, only : nx, ny, nz
  implicit none
  integer :: is, ie, js, je, ks, ke 

  real(dp) :: lx
  real(dp) :: ly
  real(dp) :: lz
  real(dp) :: lx2
  real(dp) :: ly2
  real(dp) :: lz2

  real(dp) uin, vin, pin, uin2, vin2
  real(dp) umin
  real(dp) utau0, t0
  real(dp)  :: ret
  integer :: nintrvl

  integer, parameter :: ixcenter = (nx+3)/2 
  integer, parameter :: jycenter = (ny+3)/2 
  integer, parameter :: kzcenter = (nz+3)/2

  !: -- set poisson --
  integer, parameter :: nxprs1  = 1
  integer, parameter :: nxprs2  = nx+2
  integer, parameter :: nyprs1  = 1
  integer, parameter :: nyprs2  = ny+2
  integer, parameter :: nzprs1  = 1
  integer, parameter :: nzprs2  = nz+2

  integer, parameter :: nxprs   = nxprs2 - nxprs1 + 1
  integer, parameter :: nyprs   = nyprs2 - nyprs1 + 1
  integer, parameter :: nzprs   = nzprs2 - nzprs1 + 1
  integer, parameter :: nxyzprs = nxprs * nyprs * nzprs
!Y  integer, parameter :: nnprs1  = 1 - nxprs * nyprs
!Y  integer, parameter :: nnprs2  = nxyzprs + nxprs * nyprs
  integer, parameter :: nnprs1  = 1 - nxprs*nyprs*nzprs
  integer, parameter :: nnprs2  = nxyzprs + nxprs*nyprs*nzprs

  integer, parameter :: STDIN  = 5
  integer, parameter :: STDOUT = 6
  integer, parameter :: STDERR = 0

  integer           :: jxprs, jyprs, jzprs, jxyzprs
  real(dp) AA, AD, AA4

  real(dp) dx, dy, dz, dyp, dzp
  real(dp) x, y, z, xc

  real(dp) Pg1, Pg2
  real(dp) ux1, uy1, uz1, ux2, uy2, uz2
  real(dp) uxp1,uyp1, uzp1, uxp2, uyp2, uzp2
  real(dp) uxc, uyc, uzc
  real(dp) uxu, uyu, uxf, uzf, uys, uzs
  real(dp) nu, nup1, nup2, nup3
  real(dp) nuturc

  integer          :: i, j, k
  integer          :: ntime, itime
  real(dp) dt, time0, time1
  real(dp) ro, myu0, nu0, pi
  real(dp) Pout, umax
  real(dp) c0, c1, c2, c3, c4, c1f2, c1f4

  !: -- flag
  integer  :: ikzoku, itec, iforce, icoarse,           &
              iSGS, iCSM, Lam, ipFFT, iwall
  common /flag/    ikzoku, itec, iforce, icoarse,      &
                   iSGS, iCSM, Lam, ipFFT, iwall
  common /number/  is, ie, js, je, ks, ke
  common /ijk/     i, j, k
  common /ptime/   ntime, itime, nintrvl
  common /qtime/   dt, time0, time1
  common /physics/ ro, myu0, nu0, pi, utau0, t0
  common /bound/   Pout, umax
  common /calc/    c0, c1, c2, c3, c4, c1f2, c1f4
  common /uout/    umin
  common /jprsxy/  jxyzprs(nxprs1:nxprs2,                     &
                           nyprs1:nyprs2,nzprs1:nzprs2)
  common /jprs/    jxprs(nxyzprs), jyprs(nxyzprs),            &
                   jzprs(nxyzprs)
  common /Aprs/    AA(nnprs1:nnprs2,1:13), AA4(nnprs1:nnprs2)
  common /Aprsd/   AD(nnprs1:nnprs2)

  common /xyz/     x(nx+3), y(ny+3), z(nz+3), xc(nx+3)
  !common /dxyz1/   dx
  common /dxyz1/   dx,lx,ly,lz,lx2,ly2,lz2
  common /dxyz2/   dy(ny+2), dz(nz+2),dyp(ny+2), dzp(nz+2)

  common /prs1/    Pg1(nx+2,ny+1,nz+1)
  common /prs2/    Pg2(nx+2,ny+1,nz+1)

  common /vx1/     ux1(nx+3,ny+2,nz+2)
  common /vx2/     ux2(nx+3,ny+2,nz+2)
  common /vy1/     uy1(nx+3,ny+2,nz+2)
  common /vy2/     uy2(nx+3,ny+2,nz+2)
  common /vz1/     uz1(nx+3,ny+2,nz+2)
  common /vz2/     uz2(nx+3,ny+2,nz+2)

  common /vxp1/    uxp1(nx+3,ny+2,nz+2)
  common /vxp2/    uxp2(nx+3,ny+2,nz+2)
  common /vyp1/    uyp1(nx+2,ny+2,nz+2)
  common /vyp2/    uyp2(nx+2,ny+2,nz+2)
  common /vzp1/    uzp1(nx+2,ny+2,nz+2)
  common /vzp2/    uzp2(nx+2,ny+2,nz+2)

  common /vxc/     uxc(nx+3,ny+2,nz+2)
  common /vyc/     uyc(nx+2,ny+2,nz+2)
  common /vzc/     uzc(nx+2,ny+2,nz+2)

  common /vxu/     uxu(nx+2,ny+2,nz+2)
  common /vyu/     uyu(nx+2,ny+2,nz+2)
  common /vxf/     uxf(nx+2,ny+2,nz+2)
  common /vzf/     uzf(nx+2,ny+2,nz+2)
  common /vys/     uys(nx+2,ny+2,nz+2)
  common /vzs/     uzs(nx+2,ny+2,nz+2)

  common /vis/     nu(nx+1,ny+1,nz+1)
  common /visp1/   nup1(nx+2,ny+2,nz+1)
  common /visp2/   nup2(nx+2,ny+1,nz+2)
  common /visp3/   nup3(nx+1,ny+2,nz+2)
  common /visLES/  nuturc(nx+1,ny+1,nz+1)

end module qt_duct

module les_qt
  implicit none

  contains

  ! -------------------------------------------------------------------
  !
  !                      Quantum turbulent duct flow 
  !
  !               X-Y-Z  3 dimensional simulation program
  !               Periodic in x direction, no-slip in y, z direction
  !
  !
  !
  ! --------------------------------------------------------------------

    subroutine LES_pre(dt_in,nstart_les,u_ave_in,vn,rho_in,myu_in)
      use double
      use qt_duct
      use constant, only : nx, ny, nz
      use variable, only : value
      implicit none
      real(dp), intent(in)    ::  dt_in
      real(dp), intent(in)    ::  u_ave_in
      real(dp), intent(out)   ::  vn(3,nx+3,ny+2,nz+2)
      integer, intent(in) ::  nstart_les
      real(dp), intent(in)    ::  rho_in
      real(dp), intent(in)    ::  myu_in
      real(dp)    ::  u_ave

      real             :: clock_start, clock_finish
      character*3  ct(0:100)
      character(30)   ::  filename
      DATA ct/'000',                                                   &
      '001','002','003','004','005','006','007','008','009','010',     &
      '011','012','013','014','015','016','017','018','019','020',     &
      '021','022','023','024','025','026','027','028','029','030',     &
      '031','032','033','034','035','036','037','038','039','040',     &
      '041','042','043','044','045','046','047','048','049','050',     &
      '051','052','053','054','055','056','057','058','059','060',     &
      '061','062','063','064','065','066','067','068','069','070',     &
      '071','072','073','074','075','076','077','078','079','080',     &
      '081','082','083','084','085','086','087','088','089','090',     &
      '091','092','093','094','095','096','097','098','099','100'/


      dt = dt_in
      u_ave = u_ave_in + 1.d-13 ! for u_ave = 0

      lx = value%box2(1)
      ly = value%box2(2)
      lz = value%box2(3)
      lx2 = lx*0.5d0
      ly2 = ly*0.5d0
      lz2 = lz*0.5d0


!: -- if iwall = 1 then x-y and x-z solid boundaries. iwall = 0 periodic boundaries. ---
      iwall = 1

!: -- if Lam = 1 then laminar initial profile (Poiseuille flow) + dist,
!     Lam = 2 log-law + dist,, Lam = 3 uniform flow + dist.,
!     Lam = 4 Oseen vortex on uniform flow
      Lam = 3
      if( iwall.eq.1 ) Lam = 1
      !if( iwall.eq.1 ) Lam = 2

!: -- if ikzoku = 1 then read kzoku.dat ---
      ikzoku = 0
      if( value%continue > 0 ) ikzoku = 1
!      ikzoku = 1

!: -- if ipFFT = 1 by FFT, ipFFT = 0 by BiCGSTAB ipFFT both for poisson ---
      ipFFT = 1
      if( iwall.eq.1 ) ipFFT = 0

!: -- if icoarse = 1 then coarse mesh for Ret=360 LES ---
      icoarse = 1
!: -- if iSGS = 1 then with SGS term, iSGS = 0 then no SGS term ---
      iSGS = 0
!: -- if iCSM = 1 then NRCSM, iCMS = 2 then CSM, iCSM = 0 then SM ---
!        iCSM = 3 then Inagaki
      iCSM = 2
!: -- if itec = 1 then output anim for tecplot ---
!:    if itec = 2 then output anime (-average) for tecplot
      itec = 0
!: -- if iforce = 0, no forcing, if iforce = 1, forcing to x-NS eq. ---
      iforce = 0
      if( iwall.eq.1 ) iforce = 1

!      ntime = 1000
      ntime = (value%repeat-1)*value%output
!      nintrvl = 20
      nintrvl = value%output

      time1 = c0 + nstart_les*dt
      itime = 0

      is = 1
      ie = nx
      js = 1
      je = ny
      ks = 1
      ke = nz

      call flopen
      call math
      call const(rho_in,myu_in)
      call setmesh
      call initial(u_ave)

      write(*,*) 'y(je+1)= ', y(je+1)
      write(*,*) 'yp(je)= ', y(je)+c1f2*dy(je)
      write(*,*) 'yp(js+1)= ', y(js+1)+c1f2*dy(js+1)
      write(*,*) 'y(js+1)= ', y(js+1)
      write(*,*) 'yp(js)= ', y(js)+c1f2*dy(js)
      write(*,*) 'y(js)= ', y(js)

      if( ikzoku.eq.1 ) call kzokuin

      call U1Pboundary
      call getUp12cfsu
      call setLES
      call LES
      call viscosity
      if( iwall.eq.1 ) then
        call setpoissonwall
      else
        call setpoisson
      end if

      if( itec.eq.1 .or. itec.eq.2 ) call outtecplot(ct(itime))

      write(*,*) 'ikzoku= ',ikzoku,'icoarse=',icoarse
      write(*,*) 'iwall= ',iwall
      write(*,*) 'ipFFT= ',ipFFT
      write(*,*) 'iSGS= ',iSGS, 'iCSM= ',iCSM
      write(*,*) 'itec= ',itec,'iforce= ',iforce

      write(*,*) ' '
      write(*,*) 'dt= ',dt, 'step= ', ntime, 'interval=',nintrvl
      write(*,*) 'time ', dt*dble(ntime)
      write(*,*) 'start time - end time ',time1,'-',                   &
                 dt*dble(ntime) + time1
      write(*,*) 't0= ', t0
      write(*,*) 'time*', dt*dble(ntime)/t0
      write(*,*) 'start time* - end time*',time1/t0,'-',               &
                 (dt*dble(ntime) + time1)/t0
      write(*,*) 'Ret= ',ret, 'utau= ',utau0

      write(*,*) ' '
      write(*,*) '(ie,je,ke)= ',ie,je,ke
      write(*,*) 'lx= ',lx, 'ly= ', ly, 'lz= ', lz 
      write(*,*) 'dx= ',dx
      write(*,*) 'dymin= ',dy(js+1), 'dymax= ',dy(jycenter)
      write(*,*) 'dzmin= ',dz(ks+1), 'dzmax= ',dz(kzcenter)
      write(*,*) 'dt*= ',dt/t0
      write(*,*) 'lx*= ',lx/ly, 'ly*= ', ly/ly, 'lz*= ', lz/ly  
      write(*,*) 'dx+= ',dx*ret/ly
      write(*,*) 'dymin+= ',dy(js+1)*ret/ly,                           &
                 'dymax+= ',dy(jycenter)*ret/ly
      write(*,*) 'dzmin+= ',dz(ks+1)*ret/ly,                           &
                 'dzmax+= ',dz(kzcenter)*ret/ly

      call flclose

      do k=1,ke+2
      do j=1,je+2
      do i=1,ie+3
        vn(1,i,j,k) = ux1(i,j,k)
        vn(2,i,j,k) = uy1(i,j,k)
        vn(3,i,j,k) = uz1(i,j,k)
      enddo
      enddo
      enddo

  endsubroutine LES_pre

  !!!!

  subroutine LES_main(af,vs,fns,vn,u_ave_in)
    use double
    use qt_duct
    use constant, only : nx, ny, nz
    implicit none
    real(dp), intent(in)    ::  af(ny+1,nz+1)
    real(dp), intent(in)    ::  vs(ny+1,nz+1)
    real(dp), intent(in)    ::  fns(3,nx+1,ny+1,nz+1)
    real(dp), intent(in)    ::  u_ave_in
!    real(dp), intent(out)   ::  vn(nx+3,ny+2,nz+2)
    real(dp), intent(out)   ::  vn(3,nx+3,ny+2,nz+2)
    real    :: clock_start, clock_finish
    character*3  ct(0:100)
    DATA ct/'000',                                                   &
    '001','002','003','004','005','006','007','008','009','010',     &
    '011','012','013','014','015','016','017','018','019','020',     &
    '021','022','023','024','025','026','027','028','029','030',     &
    '031','032','033','034','035','036','037','038','039','040',     &
    '041','042','043','044','045','046','047','048','049','050',     &
    '051','052','053','054','055','056','057','058','059','060',     &
    '061','062','063','064','065','066','067','068','069','070',     &
    '071','072','073','074','075','076','077','078','079','080',     &
    '081','082','083','084','085','086','087','088','089','090',     &
    '091','092','093','094','095','096','097','098','099','100'/
    character(30)   ::  filename

    itime = itime + 1

    time0 = dt * dble(itime) + time1

    call flopen

    call euler(fns,u_ave_in)
    call U2Pboundary

    if( itime.eq.1 .or. mod(itime,nintrvl).eq.0 ) call cpu_time (clock_start)
    if( iwall.eq.1 ) then
      call poissonwall
    else
      call poisson
    end if
    if( itime.eq.1 ) then
      call cpu_time(clock_finish)
      write(91,*) "step ", itime-1, "poisson CPU Time = ", &
                   (clock_finish - clock_start), " seconds"
    end if
    if( mod(itime,nintrvl).eq.0 ) then
      call cpu_time(clock_finish)
      write(91,*) "step ", itime, "poisson CPU Time = ", &
                   (clock_finish - clock_start), " seconds"
    end if
    call U1Pboundary

    call getUp12cfsu
    call LES
    call viscosity

    if( mod(itime,nintrvl).eq.0 ) then
      open(5000, file="t-pg1center.txt", form="formatted",     &
           position="append")
      write(5000,9000) time0, Pg1(ixcenter,jycenter,kzcenter)

      close(5000)
      call getdiverr
      call checkcfl

    end if

    if( (itec.eq.1 .or. itec.eq.2) .and. ntime.ge.100              &
        .and. mod(itime,ntime/100).eq.0 ) then
      call outtecplot(ct(itime*100/ntime))
    end if


    if( mod(itime,nintrvl).eq.0 ) then
      open(137,file="ux2.txt",status="replace")
      i=ks+1
      do k=ks+1,ke+1
        do j=js+1,je+1
          write(137,*) ( y(j)+c1f2*dy(j)-y(js+1) )/ly2, ( z(k)+c1f2*dz(k)-z(ks+1) )/lz2, ux1(i,j,k)
        enddo
        write(137,*) ""
      enddo
      close(137)
      call kzokuout
    end if

    if( itime.eq.ntime ) then
      call output
!      call kzokuout
    end if

    if( mod(itime,nintrvl).eq.0 ) then
      open(123)
      open(223)
      open(323)
      open(124)
      open(224)
      open(324)
      open(125)
      open(225)
      open(325)
  !    do i=is+1, ie+1
      do i=is, ie+3
        write(123,*) x(i),                 ux1(i,jycenter,kzcenter)
        write(223,*) x(i)+c1f2*dx-x(is+1), uy1(i,jycenter,kzcenter)
        write(323,*) x(i)+c1f2*dx-x(is+1), uz1(i,jycenter,kzcenter)
      end do
  !    do j=js+1, je+1
      do j=js, je+2
        write(24,*) y(j)+c1f2*dy(j)-y(js+1), ux1(is+1,j,kzcenter)
        write(124,*) y(j)+c1f2*dy(j)-y(js+1), ux1(ixcenter,j,kzcenter)
        write(224,*) y(j),                    uy1(ixcenter,j,kzcenter)
        write(324,*) y(j)+c1f2*dy(j)-y(js+1), uz1(ixcenter,j,kzcenter)
      end do
  !    do k=ks+1, ke+1
      do k=ks, ke+2
        write(25,*) z(k)+c1f2*dz(k)-z(ks+1), ux1(is+1,jycenter,k)
        write(125,*) z(k)+c1f2*dz(k)-z(ks+1), ux1(ixcenter,jycenter,k)
        write(225,*) z(k)+c1f2*dz(k)-z(ks+1), uy1(ixcenter,jycenter,k)
        write(325,*) z(k),                    uz1(ixcenter,jycenter,k)
      end do
      close(123)
      close(223)
      close(323)
      close(124)
      close(224)
      close(324)
      close(125)
      close(225)
      close(325)
    end if

    call flclose

9000 format(' ',1x,e14.7,2x,e14.7,2x,e14.7)

    do k=1,nz+2
    do j=1,ny+2
    do i=1,nx+3
      vn(1,i,j,k) = ux1(i,j,k)
      vn(2,i,j,k) = uy1(i,j,k)
      vn(3,i,j,k) = uz1(i,j,k)
    enddo
    enddo
    enddo

  endsubroutine LES_main

  !!!!

    subroutine flopen
! ---------------------------------------------------------------------
!     file open
! ---------------------------------------------------------------------
      use qt_duct
      implicit none
    
      open(91, file="cputime.txt", form="formatted", position="append")
      open(3, file="visloss-floss.txt", form="formatted")
      open(22, file="ini-y-uxcenter.txt", form="formatted")
      open(23, file="ini-z-uxcenter.txt", form="formatted")
      open(24, file="last-y-uxcenter.txt", form="formatted")
      open(25, file="last-z-uxcenter.txt", form="formatted")
      open(10, file="otec3d-u.txt", form="formatted")
      open(20, file="otec3d-p.txt", form="formatted")
      open(90, file="otec3d-nu.txt", form="formatted")
      open(100, file="otec3d-f.txt", form="formatted")
      open(12, file="i-pg2pg1center.txt", form="formatted")
      open(13, file="otec3d-pg2poi.txt", form="formatted")
      open(15, file="otec3d-divu.txt", form="formatted")
      open(35, file="otec3d-cfl.txt", form="formatted")

      return
      end



      subroutine flclose
! ---------------------------------------------------------------------
!     file close
! ---------------------------------------------------------------------
      use qt_duct
      
      close(91)
      close(3)
      close(22)
      close(23)
      close(24)
      close(25)
      close(10)
      close(20)
      close(90)
      close(100)
      close(12)
      close(13)
      close(51)
      close(15)
      close(85)
      close(35)

      return
      end

    !!!!

    subroutine math
      use qt_duct

      c0 = 0.0D+0
      c1 = 1.0D+0
      c2 = 2.0D+0
      c3 = 3.0D+0
      c4 = 4.0D+0

      c1f2 = 5.00D-1
      c1f4 = 2.50D-1

      return
    end

    !!!!

    subroutine const(rho_in,myu_in)
      use qt_duct
      real(dp), intent(in)    ::  rho_in
      real(dp), intent(in)    ::  myu_in

!      !:He2 1.6 K
!      ro =  23.9d0 !kg/m^3
!      myu0 =  1.27d-6
      !:He2 1.9 K
!      ro =  61.9d0
!      myu0 =  1.31d-6
      ro = rho_in
      myu0 = myu_in
      nu0 = myu0/ro
      ret = 10.d0 ! Re_tau using ly not ly/2
      !ret = 360.d0 ! Re_tau using ly not ly/2
      !: u_tau = ret*nu0/ly = 1.40D-3 at Ret=360
      utau0 = ret*nu0/ly
      !  t0 is normalized parameter of time, t* = t / t0, t* is normalized time
      !: t0 = ly/utau0 = 57.1 at Ret=360
      t0 = ly/utau0

      Pout = c0

      !: umax for initial condition of a laminar flow
      !!      umax = 1.0D+0
      umax = 2.38D-4

      pi = 3.14159265358D+0

      return

    end

    !!!!

    subroutine setmesh
! --------------------------------------------------------------------
      use qt_duct
      use constant, only : nx, ny, nz
      
      double precision :: alg,atg,eta
      double precision,dimension(ny+1) :: yv
      double precision,dimension(nz+1) :: zv

!=== x-y and x-z solid boundaries ===
    if( iwall.eq.1 ) then

! ret : Reynolds Number based on wall friction velocity.
!
!: To make finer near-wall stretched mesh

! ly : channel height
      if(ret.eq.360.0D0) then
        alg=0.95D0
      else if( ret.eq.1180.0D0.or.ret.eq.790.0D0 ) then
        alg=0.99D0
      else
        alg=0.95D0
      end if
      atg=log((1.0D0+alg)/(1.0D0-alg))/2.0D0
      write(*,*) "alg_y= ", alg

      do j=js+1, je
         eta=atg*(-1.0D0+2.0D0*dble(j-1)/dble(je))
!:  0<y<1
         yv(j)=(tanh(eta)/alg+1.0D0)/2.0D0 * ly
      end do

      yv(js)   = 0.0D0
      yv(je+1) = 1.0D0 * ly

! old I have no idea why I did this definition..
!      y(js) = 0.0D0
!      do j=js+1, je+2
!        y(j) = yv(j-1) + (yv(js+1)-yv(js))
!      end do
!      y(je+3) = y(je+2) + (yv(je+1)-yv(je))

! new same as the definition in init.f90
! Note: alg = 0.95 is independently defined in init.f90
! y(je+2) and y(je+3) are set to be symmetry on the y(je+1)=ly

      y(js) = 0.0D0
      do j=js+1, je+1
        y(j) = yv(j)
      end do
      y(je+2) = y(je+1) + (yv(je+1)-yv(je))
      y(je+3) = y(je+1) + (yv(je+1)-yv(je-1))

      do j=js, je+2
        dy(j) = y(j+1) - y(j)
      end do

      dyp(js) = dy(js)
      do j=js+1, je+2
        dyp(j) = (y(j+1) - y(j-1))*c1f2
      end do

! lz : channel width

      if(ret.eq.360.0D0) then
        alg=0.95D0
      else if( ret.eq.1180.0D0.or. ret.eq.790.0D0) then
        alg=0.99D0
      else
        alg=0.95D0
      end if
      write(*,*) "alg_z= ", alg
      atg=log((1.0D0+alg)/(1.0D0-alg))/2.0D0
      
      do k=ks+1, ke
         eta=atg*(-1.0D0+2.0D0*dble(k-1)/dble(ke))
!:  0<z<1
         zv(k)=(tanh(eta)/alg+1.0D0)/2.0D0 * lz
      end do

      zv(ks)   = 0.0D0
      zv(ke+1) = 1.0D0 * lz

! old I have no idea why I did this definition..
!      z(ks) = 0.0D0
!      do k=ks+1, ke+2
!        z(k) = zv(k-1) + (zv(ks+1)-zv(ks))
!      end do
!      z(ke+3) = z(ke+2) + (zv(ke+1)-zv(ke))

! new same as the definition in init.f90
! Note: alg = 0.95 is independently defined in init.f90
! z(ke+2) and z(ke+3) are set to be symmetry on the z(ke+1)=lz

      z(ks) = 0.0D0
      do k=ks+1, ke+1
        z(k) = zv(k)
      end do
      z(ke+2) = z(ke+1) + (zv(ke+1)-zv(ke))
      z(ke+3) = z(ke+1) + (zv(ke+1)-zv(ke-1))

      do k=ks, ke+2
        dz(k) = z(k+1) - z(k)
      end do

      dzp(ks) = dz(ks)
      do k=ks+1, ke+2
        dzp(k) = (z(k+1) - z(k-1))*c1f2
      end do

!: set X mesh for LES
!      if( ret.eq.360.0D0 .and. icoarse.eq.1 ) then
!        dx = 2.0D0 * pi / dble(32) * ly
!      else if(ret.eq.1180.0D0 .and. icoarse.eq.1 ) then
!        dx =  pi  / dble(64) * ly
!      else if(ret.eq.790.0D0 .and. icoarse.eq.1 ) then
!        dx =  pi  / dble(64) * ly
!      else
!        dx = 18.D0/ret * ly
!!        dx = 10*ly/dble(ie-is+1)
!      end if
!      lx = (ie-is+1)*dx
!
!      do i = is, ie+3
!       x(i) = dx * dble(i-is)
!      end do

      dx = lx / nx
      do i=is,ie+3
        x(i) = dx * (i-is)
      enddo


!=== periodic boundaries ===
    else

      yv(js) = 0.d0
      zv(ks) = 0.d0
      do j=js+1,je
        yv(j) = (j-js)*(ly/ny) + yv(js)
      enddo
      do k=ks+1,ke
        zv(k) = (k-ks)*(lz/nz) + zv(ks)
      enddo
      yv(je+1) = ly
      zv(ke+1) = lz

      y(js) = 0.d0
      z(ks) = 0.d0
      do j=js+1,je+2
        y(j) = yv(j-1) + (yv(js+1)-yv(js))
      enddo
      do k=ks+1,ke+2
        z(k) = zv(k-1) + (zv(ks+1)-zv(ks))
      enddo
      y(je+3) = y(je+2) + (yv(je+1)-yv(je))
      z(ke+3) = z(ke+2) + (zv(ke+1)-zv(ke))

      do j=js,je+2
        dy(j) = y(j+1) - y(j)
      enddo
      do k=ks,ke+2
        dz(k) = z(k+1) - z(k)
      enddo

      ! grid for poison eq.
      dyp(js) = dy(js)
      do j=js+1,je+2
        dyp(j) = (y(j+1)-y(j-1))*0.5d0
      enddo
      dzp(ks) = dz(ks)
      do k=ks+1,ke+2
        dzp(k) = (z(k+1)-z(k-1))*0.5d0
      enddo

      dx = lx / nx
      do i=is,ie+3
        x(i) = dx * (i-is)
      enddo

!=== end if of boudary cond. ===
    end if

      return
    end

    !!!!

    subroutine initial(u_ave)
! --------------------------------------------------------------------
!     set initial condition
! --------------------------------------------------------------------
      use double
      use qt_duct
      use constant, only : nx, ny, nz
      implicit none
      real(dp), intent(in)    ::  u_ave
      double precision,dimension(2:ny+1)            :: uini
      double precision,dimension(3*(nx+1)*ny*nz+ny) :: xx
      double precision :: yplus, zplus
      integer          :: irand0, l, m
      double precision,dimension(ny+2)            :: yp
      double precision,dimension(nz+2)            :: zp
!      real(dp),parameter    ::  gamma_oseen = 1.d-6 ! m^2/s
      real(dp),parameter    ::  gamma_oseen = 1.d-5 ! m^2/s
      real(dp)      ::  r2
      real(dp)      ::  exp_oseen
      real(dp)      ::  Reb

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks, ke+1
      do j = js, je+1
      do i = is, ie+2
       Pg1(i,j,k) = Pout
       Pg2(i,j,k) = c0
! if err of alfa=0 in (SUBR) BCGSTAB occurs at itime=1, 
! Pg2 = 1.0 is better. This happens divu = 0 at itime=0. 
!ko       Pg2(i,j,k) = c1
      end do
      end do
      end do

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks, ke+2
      do j = js, je+2
      do i = is, ie+3
       ux1(i,j,k) = c0
       ux2(i,j,k) = c0
      end do
      end do
      end do

      do j = js, je+2
        yp(j) = y(j)+c1f2*dy(j)
      end do
      do k = ks, ke+2
        zp(k) = z(k)+c1f2*dz(k)
      end do

      if( Lam.eq.1 ) then
! --- laminar flow (Poiseuille flow) -----------------------------
        do l=1, 10
          m=2*l-1
          do i=is,   ie+3
          do j=js+1, je+1
          do k=ks+1, ke+1
            ux1(i,j,k) = ux1(i,j,k) + umax*(-1)**((m-1)/2)        &
             *(1.0D0-cosh(m*pi*(zp(k)-z(ks+1)-lz/2)/lz)           &
                    /cosh(m*pi*lz/2/ly))                          &
             *cos(m*pi*(yp(j)-y(js+1)-ly/2)/ly)/m**3
          end do
          end do
          end do
        end do

        irand0 = 0
        call rnun2(irand0,3*(ie-is+2)*je*ke,xx)
        do k=ks+1, ke+1
        do i=is, ie+1
        do j=js+1, je+1
          l = ((k-2)*(ie-is+2)+i-is)*je+(j-1)
! for U-alloy
!          ux1(i,j,k) = ux1(i,j,k) + ( xx(l) - 0.5D0 ) * 1.0D-6
!          uy1(i,j,k) = ( xx(l+(ie-is+2)*je*ke) - 0.5D0 ) * 1.0D-6
!          uz1(i,j,k) = ( xx(l+2*(ie-is+2)*je*ke) - 0.5D0 ) * 1.0D-6
! for He2
          ux1(i,j,k) = ux1(i,j,k) + ( xx(l) - 0.5D0 ) * 2.0D-7
          uy1(i,j,k) = ( xx(l+(ie-is+2)*je*ke) - 0.5D0 ) * 2.0D-7
          uz1(i,j,k) = ( xx(l+2*(ie-is+2)*je*ke) - 0.5D0 ) * 2.0D-7
        end do
        end do
        end do

        umin = c0
        do k=ks+1,ke+1
        do i=is+1,ie+1
        do j=js+1,je+1
          umin = umin + ux1(i,j,k)*dx*dy(j)*dz(k)
        enddo
        enddo
        enddo
        umin =  umin / ( lx*ly*lz )

        ux1 = u_ave * (ux1/umin)

        do j=js+1, je+1
          write(22,*) yp(j)-y(js+1), ux1(is+1,j,kzcenter)
        end do
        do k=ks+1, ke+1
          write(23,*) zp(k)-z(ks+1), ux1(is+1,jycenter,k)
        end do
! --- log-law ----------------------------------------------------
      elseif(Lam==2) then

        Reb = u_ave*ly/2.d0/nu0 ! Reb is defined by half-width of duct.
        ! Relation between Reb and Ret with Ly/2, validated over Ret=150.
        ret = -3.84435603d+01+8.63651297d-02*Reb           &
              -4.11133004d-06*Reb**2+1.49392708d-10*Reb**3
        ret = 2.d0*ret ! Re_tau using ly not ly/2

        !: u_tau = ret*nu0/ly = 1.40D-3 at Ret=360
        utau0 = ret*nu0/ly
        !  t0 is normalized parameter of time, t* = t / t0, t* is normalized time
        !: t0 = ly/utau0 = 57.1 at Ret=360
        t0 = ly/utau0

        !if( ret.lt.300.d0 ) then 
        !  write(*,*) "Re_tau*2 = ", ret
        !  write(*,*) "Re_tau*2 is less than 300. Lam=1 using Poiseuille flow is better."
        !  stop
        !end if

        do j=js+1, jycenter
          if((y(j)+c1f2*dy(j)-y(js+1))/ly*ret.le.                    &
             log((y(j)+c1f2*dy(j)-y(js+1))/ly*ret)/0.41D0+5.5D0)     &
          then
            uini(j) = (y(j)+c1f2*dy(j)-y(js+1))/ly*ret
          else
            uini(j) = log((y(j)+c1f2*dy(j)-y(js+1))/ly*ret)          &
                      /0.41D0+5.5D0
          end if
        end do
        do j=jycenter+1, je+1
          uini(j) = uini(je+3-j)
        end do

        irand0 = 0
        call rnun2(irand0,3*(ie-is+2)*je*ke,xx)

!: give the disturbance of 10% to u and w
! note: uy1, uz1 are forced to be zeo at the end of this subroutine
!       because of avoiding CFL>0.5 
!       with increasing dt for initial several steps

        do k=ks+1, ke+1
        do i=is, ie+1
        do j=js+1, je+1
          l = ((k-2)*(ie-is+2)+i-is)*je+(j-1)
          zplus = min((z(k)+c1f2*dz(k)-z(ks+1))/lz*ret                 &
                     ,(z(ke+2)-(z(k)+c1f2*dz(k)))/lz*ret)
          ux1(i+1,j,k) = ( uini(j)*(1.0D0-exp(-zplus/25.0D0))          &
         !                + 20.0D0*( xx(l) - 0.5D0 )                    &
                         )* utau0
          uy1(i,j,k) = 20.0D0*( xx(l+(ie-is+2)*je*ke) - 0.5D0 ) * utau0
          uz1(i,j,k) = 20.0D0*( xx(l+2*(ie-is+2)*je*ke) - 0.5D0 ) *utau0
        end do
        end do
        end do

        umin = c0
        do k=ks+1,ke+1
        do i=is+1,ie+1
        do j=js+1,je+1
          umin = umin + ux1(i,j,k)*dx*dy(j)*dz(k)
        enddo
        enddo
        enddo
        umin =  umin / ( lx*ly*lz )

        ux1 = u_ave * (ux1/umin)

        do j=js+1, je+1
          yplus = (y(j)+c1f2*dy(j)-y(js+1))/ly*ret
          write(22,*) yplus, ux1(is+1,j,kzcenter)/utau0
        end do
        do k=ks+1, ke+1
          zplus = (z(k)+c1f2*dz(k)-z(ks+1))/lz*ret
          write(23,*) zplus, ux1(is+1,jycenter,k)/utau0
        end do
! -------------------------------------------------------------------
      elseif(Lam==3)then ! uniform flow with random noise
        do i=is, ie+3
        do j=js, je+1
        do k=ks, ke+1
          ux1(i,j,k) = 1.d0
        end do
        end do
        end do

        irand0 = 0
        call rnun2(irand0,3*(ie-is+2)*je*ke,xx)
        do k=ks+1, ke+1
        do i=is, ie+1
        do j=js+1, je+1
          l = ((k-2)*(ie-is+2)+i-is)*je+(j-1)
          ux1(i,j,k) = ux1(i,j,k) + ( xx(l) - 0.5D0 ) * 2.0D-6
          uy1(i,j,k) = ( xx(l+(ie-is+2)*je*ke) - 0.5D0 ) * 2.0D-6
          uz1(i,j,k) = ( xx(l+2*(ie-is+2)*je*ke) - 0.5D0 ) * 2.0D-6
        end do
        end do
        end do

        umin = c0
        do k=ks+1,ke+1
        do i=is+1,ie+1
        do j=js+1,je+1
          umin = umin + ux1(i,j,k)*dx*dy(j)*dz(k)
        enddo
        enddo
        enddo
        umin =  umin / ( lx*ly*lz )

        ux1 = u_ave * (ux1/umin)
        
        do j=js+1, je+1
          yplus = (y(j)+c1f2*dy(j)-y(js+1))/ly*ret
          write(22,*) yplus, ux1(is+1,j,kzcenter)/utau0
        end do
        do k=ks+1, ke+1
          zplus = (z(k)+c1f2*dz(k)-z(ks+1))/lz*ret
          write(23,*) zplus, ux1(is+1,jycenter,k)/utau0
        end do
! -------------------------------------------------------------------
      elseif(Lam==4)then ! Oseen vortex on uniform flow
        do i=is, ie+3
        do j=js, je+1
        do k=ks, ke+1
!          ux1(i,j,k) = u_ave
          ux1(i,j,k) = 0.d0
          uy1(i,j,k) = 0.d0
          uz1(i,j,k) = 0.d0
        end do
        end do
        end do

        ! along y-axiz
        do k=ks+1,ke+1
        do j=js+1,je+1
        do i=is+1,ie+3
          r2 = (z(k)-lz2+1.d-8)**2 + (x(i)-lx2)**2
          exp_oseen = 1.d0 - dexp(-r2/(4.d0*nu0*1.d-4))
          uz1(i,j,k) = uz1(i,j,k) - gamma_oseen/(2.d0*pi)*((x(i)-lx2)/r2)*exp_oseen
          ux1(i,j,k) = ux1(i,j,k) + gamma_oseen/(2.d0*pi)*((z(k)-lz2+1.d-8)/r2)*exp_oseen
        enddo
        enddo
        enddo

!        ! along z-axiz
!        do k=ks+1,ke+1
!        do j=js+1,je+1
!        do i=is+1,ie+3
!          r2 = (x(i)-lx2+1.d-8)**2 + (y(j)-ly2)**2
!          exp_oseen = 1.d0 - dexp(-r2/(4.d0*nu0*1.d-4))
!          ux1(i,j,k) = ux1(i,j,k) - gamma_oseen/(2.d0*pi)*((y(j)-ly2)/r2)*exp_oseen
!          uy1(i,j,k) = uy1(i,j,k) + gamma_oseen/(2.d0*pi)*((x(i)-lx2+1.d-8)/r2)*exp_oseen
!        enddo
!        enddo
!        enddo

        ux2 = ux1
        uy2 = uy1
        uz2 = uz1
      else
        print*,"Error in initial normal flow. See line ~740 in mles.f90."
        stop
      end if

! note: uy1, uz1 are forced to be zeo because of avoiding CFL>0.5 
!       with increasing dt for initial several steps
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks, ke+2
      do j = js, je+2
      do i = is, ie+2
!       uy1(i,j,k) = c0
!       uy2(i,j,k) = c0
!       uz1(i,j,k) = c0
!       uz2(i,j,k) = c0
       uxu(i,j,k) = c0
       uyu(i,j,k) = c0
       uxf(i,j,k) = c0
       uzf(i,j,k) = c0
       uys(i,j,k) = c0
       uzs(i,j,k) = c0
       uxc(i,j,k) = c0
       uyc(i,j,k) = c0
       uzc(i,j,k) = c0
       uxp1(i,j,k) = c0
       uxp2(i,j,k) = c0
       uyp1(i,j,k) = c0
       uyp2(i,j,k) = c0
       uzp1(i,j,k) = c0
       uzp2(i,j,k) = c0
      end do 
      end do 
      end do 

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
       nuturc(i,j,k) = c0
      end do 
      end do 
      end do 

      return
    end

    !!!!

    subroutine rnun2(ix,nmax,x)
! ======================================================================
!
!     purpose    :  Uniform (0,1) pseudorandom numbers
!
!     CPU        :  pentium
!     date       :  August  11, 1999
!     programmer :  H. Kobayashi
!
! ----------------------------------------------------------------------
      implicit real*8(a-h,o-z)
      integer :: nmax,ix
      integer :: i,ja,jb,c30
      real*8 c
      double precision,dimension(nmax) :: x
!
      ja=843314861
      jb=453816693
      c=2.0**31
      c30=2**30
!
!      write(50,*) 'step: ',istep,' ix: ',ix
      write(*,*) ' ix: ',ix
      do i=1,nmax
       ix=ja*ix+jb
       if(ix.lt.0) ix=(ix+c30)+c30
       x(i)=dble(ix)/c
      end do

      return
    end

    !!!!

    subroutine kzokuin
! --------------------------------------------------------------------
!     read keizoku file
! --------------------------------------------------------------------
      use qt_duct

      double precision,dimension(nx+1,ny+1,nz+1) :: Fxn
      double precision,dimension(nx+1,ny+1,nz+1) :: Fyn
      double precision,dimension(nx+1,ny+1,nz+1) :: Fzn
      common /AB2/  Fxn, Fyn, Fzn

      open(3000, file='kzoku.dat')

      read(3000,*) time1

      do k = ks, ke+2
      do j = js, je+2
      do i = is, ie+3
       read(3000,*) ux1(i,j,k)
      end do
      end do
      end do

      open(42, file="kini-y-uxcenter.txt", form="formatted")
      open(43, file="kini-z-uxcenter.txt", form="formatted")
        do j=js+1, je+1
          write(42,*) y(j)+c1f2*dy(j)-y(js+1), ux1(is+1,j,kzcenter)
        end do
        do k=ks+1, ke+1
          write(43,*) z(k)+c1f2*dz(k)-z(ks+1), ux1(is+1,jycenter,k)
        end do
      close(42)
      close(43)

      do k = ks, ke+2
      do j = js, je+2
      do i = is, ie+3
       read(3000,*) uy1(i,j,k)
      end do
      end do
      end do

      do k = ks, ke+2
      do j = js, je+2
      do i = is, ie+3
       read(3000,*) uz1(i,j,k)
      end do
      end do
      end do

      do k = ks, ke+1
      do j = js, je+1
      do i = is, ie+2
       read(3000,*) Pg1(i,j,k)
      end do
      end do
      end do

      do k = ks, ke+1
      do j = js, je+1
      do i = is, ie+1
       read(3000,*) nuturc(i,j,k)
      end do
      end do
      end do

      do k = ks, ke+1
      do j = js, je+1
      do i = is, ie+1
       read(3000,*) Fxn(i,j,k), Fyn(i,j,k), Fzn(i,j,k)
      end do
      end do
      end do

      close(3000)

      return
    end

    !!!!

    subroutine kzokuout
! --------------------------------------------------------------------
!     make keizoku file
! --------------------------------------------------------------------
      use qt_duct

      double precision,dimension(nx+1,ny+1,nz+1) :: Fxn
      double precision,dimension(nx+1,ny+1,nz+1) :: Fyn
      double precision,dimension(nx+1,ny+1,nz+1) :: Fzn
      common /AB2/  Fxn, Fyn, Fzn

      open(3000, file='kzoku.dat')
!      REWIND(3000)

       write(3000,*) time0

      do k = ks, ke+2
      do j = js, je+2
      do i = is, ie+3
       write(3000,*) ux1(i,j,k)
      end do
      end do
      end do

      do k = ks, ke+2
      do j = js, je+2
      do i = is, ie+3
       write(3000,*) uy1(i,j,k)
      end do
      end do
      end do

      do k = ks, ke+2
      do j = js, je+2
      do i = is, ie+3
       write(3000,*) uz1(i,j,k)
      end do
      end do
      end do

      do k = ks, ke+1
      do j = js, je+1
      do i = is, ie+2
       write(3000,*) Pg1(i,j,k)
      end do
      end do
      end do

      do k = ks, ke+1
      do j = js, je+1
      do i = is, ie+1
       write(3000,*) nuturc(i,j,k)
      end do
      end do
      end do

      do k = ks, ke+1
      do j = js, je+1
      do i = is, ie+1
       write(3000,*) Fxn(i,j,k), Fyn(i,j,k), Fzn(i,j,k)
      end do
      end do
      end do

      close(3000)

      return
    end

    !!!!

    subroutine kzokuin_bak
! --------------------------------------------------------------------
!     read keizoku file
! --------------------------------------------------------------------
      use qt_duct

      double precision,dimension(nx+1,ny+1,nz+1) :: Fxn
      double precision,dimension(nx+1,ny+1,nz+1) :: Fyn
      double precision,dimension(nx+1,ny+1,nz+1) :: Fzn
      common /AB2/  Fxn, Fyn, Fzn

      open(3000, file='kzoku.dat')

      read(3000,9000) time1

      do i = is+1, ie+3
      do j = js, je+2
      do k = ks, ke+2
       read(3000,9000) ux1(i,j,k)
      end do
      end do
      end do

      open(42, file="kini-y-uxcenter.txt", form="formatted")
      open(43, file="kini-z-uxcenter.txt", form="formatted")
        do j=js+1, je+1
          write(42,*) y(j)+c1f2*dy(j)-y(js+1), ux1(is+1,j,kzcenter)
        end do
        do k=ks+1, ke+1
          write(43,*) z(k)+c1f2*dz(k)-z(ks+1), ux1(is+1,jycenter,k)
        end do
      close(42)
      close(43)

      do i = is, ie+2
      do j = js+1, je+2
      do k = ks, ke+2
       read(3000,9000) uy1(i,j,k)
      end do
      end do
      end do

      do i = is, ie+2
      do j = js, je+2
      do k = ks+1, ke+2
       read(3000,9000) uz1(i,j,k)
      end do
      end do
      end do

      do i = is+1, ie+2
      do j = js+1, je+1
      do k = ks+1, ke+1
       read(3000,9000) Pg1(i,j,k)
      end do
      end do
      end do

      do i = is+1, ie+1
      do j = js+1, je+1
      do k = ks+1, ke+1
       read(3000,9000) nuturc(i,j,k)
      end do
      end do
      end do

      do i = is, ie+1
      do j = js, je+1
      do k = ks, ke+1
       read(3000,8500) Fxn(i,j,k), Fyn(i,j,k), Fzn(i,j,k)
      end do
      end do
      end do

      close(3000)

 8500 format(' ',2x,e14.7,2x,e14.7,2x,e14.7)
 9000 format(' ',2x,e14.7)
 9500 format(' ',2x,e14.7,2x,e14.7)

      return
    end

    !!!!

    subroutine kzokuout_bak
! --------------------------------------------------------------------
!     make keizoku file
! --------------------------------------------------------------------
      use qt_duct

      double precision,dimension(nx+1,ny+1,nz+1) :: Fxn
      double precision,dimension(nx+1,ny+1,nz+1) :: Fyn
      double precision,dimension(nx+1,ny+1,nz+1) :: Fzn
      common /AB2/  Fxn, Fyn, Fzn

      open(3000, file='kzoku.dat')
!      REWIND(3000)

       write(3000,9000) time0

      do i = is+1, ie+3
      do j = js, je+2
      do k = ks, ke+2
       write(3000,9000) ux1(i,j,k)
      end do
      end do
      end do

      do i = is, ie+2
      do j = js+1, je+2
      do k = ks, ke+2
       write(3000,9000) uy1(i,j,k)
      end do
      end do
      end do

      do i = is, ie+2
      do j = js, je+2
      do k = ks+1, ke+2
       write(3000,9000) uz1(i,j,k)
      end do
      end do
      end do

      do i = is+1, ie+2
      do j = js+1, je+1
      do k = ks+1, ke+1
       write(3000,9000) Pg1(i,j,k)
      end do
      end do
      end do

      do i = is+1, ie+1
      do j = js+1, je+1
      do k = ks+1, ke+1
       write(3000,9000) nuturc(i,j,k)
      end do
      end do
      end do

      do i = is, ie+1
      do j = js, je+1
      do k = ks, ke+1
       write(3000,8500) Fxn(i,j,k), Fyn(i,j,k), Fzn(i,j,k)
      end do
      end do
      end do

      close(3000)

 8500 format(' ',2x,e14.7,2x,e14.7,2x,e14.7)
 9000 format(' ',2x,e14.7)
 9500 format(' ',2x,e14.7,2x,e14.7)

      return
    end

    !!!!

    subroutine kzokuin_old
! --------------------------------------------------------------------
!     read keizoku file
! --------------------------------------------------------------------
      use qt_duct

      open(3000, file='kzoku.dat')

      read(3000,9000) time1

      do i = is+1, ie+3
      do j = js, je+2
      do k = ks, ke+2
       read(3000,9500) ux1(i,j,k),ux2(i,j,k)
      end do
      end do
      end do

      open(42, file="kini-y-uxcenter.txt", form="formatted")
      open(43, file="kini-z-uxcenter.txt", form="formatted")
        do j=js+1, je+1
          write(42,*) y(j)+c1f2*dy(j)-y(js+1), ux1(is+1,j,kzcenter)
        end do
        do k=ks+1, ke+1
          write(43,*) z(k)+c1f2*dz(k)-z(ks+1), ux1(is+1,jycenter,k)
        end do
      close(42)
      close(43)

      do i = is, ie+2
      do j = js+1, je+2
      do k = ks, ke+2
       read(3000,9500) uy1(i,j,k), uy2(i,j,k)
      end do
      end do
      end do

      do i = is, ie+2
      do j = js, je+2
      do k = ks+1, ke+2
       read(3000,9500) uz1(i,j,k),uz2(i,j,k)
      end do
      end do
      end do

      do i = is+1, ie+2
      do j = js+1, je+1
      do k = ks+1, ke+1
       read(3000,9500) Pg1(i,j,k),Pg2(i,j,k)
      end do
      end do
      end do

      do i = is+1, ie+1
      do j = js+1, je+1
      do k = ks+1, ke+1
       read(3000,9000) nuturc(i,j,k)
      end do
      end do
      end do

      close(3000)

 8500 format(' ',2x,e14.7,2x,e14.7,2x,e14.7)
 9000 format(' ',2x,e14.7)
 9500 format(' ',2x,e14.7,2x,e14.7)

      return
    end

    !!!!

    subroutine kzokuout_old
! --------------------------------------------------------------------
!     make keizoku file
! --------------------------------------------------------------------
      use qt_duct

      open(3000, file='kzoku.dat')
!      REWIND(3000)

       write(3000,9000) time0

      do i = is+1, ie+3
      do j = js, je+2
      do k = ks, ke+2
       write(3000,9500) ux1(i,j,k),ux2(i,j,k)
      end do
      end do
      end do

      do i = is, ie+2
      do j = js+1, je+2
      do k = ks, ke+2
       write(3000,9500) uy1(i,j,k), uy2(i,j,k)
      end do
      end do
      end do

      do i = is, ie+2
      do j = js, je+2
      do k = ks+1, ke+2
       write(3000,9500) uz1(i,j,k),uz2(i,j,k)
      end do
      end do
      end do

      do i = is+1, ie+2
      do j = js+1, je+1
      do k = ks+1, ke+1
       write(3000,9500) Pg1(i,j,k),Pg2(i,j,k)
      end do
      end do
      end do

      do i = is+1, ie+1
      do j = js+1, je+1
      do k = ks+1, ke+1
       write(3000,9000) nuturc(i,j,k)
      end do
      end do
      end do

      close(3000)

 8500 format(' ',2x,e14.7,2x,e14.7,2x,e14.7)
 9000 format(' ',2x,e14.7)
 9500 format(' ',2x,e14.7,2x,e14.7)

      return
    end

    !!!!

    subroutine U1Pboundary
! --------------------------------------------------------------------
!     Ux1, Uy1, Uz1 boundary condition
! --------------------------------------------------------------------
      use qt_duct

!=== x-y and x-z solid boundaries ===
    if( iwall.eq.1 ) then

!: Ux1 boundary condition
! non-slip condition on the y-wall for Ux1
!!$OMP PARALLEL DO PRIVATE(i)
      do k = ks+1, ke+1
      do i = is, ie+3
        ux1(i,js,k)   = -ux1(i,js+1,k)
        ux1(i,je+2,k) = -ux1(i,je+1,k)
      end do
      end do
! non-slip condition on the z-wall for Ux1
!!$OMP PARALLEL DO PRIVATE(i)
      do j = js+1, je+1
      do i = is, ie+3
        ux1(i,j,ks)   = -ux1(i,j,ks+1)
        ux1(i,j,ke+2) = -ux1(i,j,ke+1)
      end do
      end do
! periodic condition in x for Ux1
!!$OMP PARALLEL DO PRIVATE(j)
      do k = ks, ke+2
      do j = js, je+2
        ux1(is,j,k)   = ux1(ie+1,j,k)
        ux1(ie+2,j,k) = ux1(is+1,j,k)
        ux1(ie+3,j,k) = ux1(is+2,j,k)
      end do
      end do

!: Uy1 boundary condition
! non-slip condition on the y-wall for Uy1
!!$OMP PARALLEL DO PRIVATE(i)
      do k = ks+1, ke+1
      do i = is, ie+2
        uy1(i,js+1,k) = c0
        uy1(i,je+2,k) = c0
      end do
      end do
! non-slip condition on the z-wall for Uy1
!!$OMP PARALLEL DO PRIVATE(i)
      do j = js+2, je+1
      do i = is, ie+2
        uy1(i,j,ks)   = -uy1(i,j,ks+1)
        uy1(i,j,ke+2) = -uy1(i,j,ke+1)
      end do
      end do
! periodic condition in x for Uy1
!!$OMP PARALLEL DO PRIVATE(j)
      do k = ks, ke+2
      do j = js, je+2
        uy1(is,j,k)   = uy1(ie+1,j,k)
        uy1(ie+2,j,k) = uy1(is+1,j,k)
      end do
      end do

!: Uz1 boundary condition
!: non-slip condition on the y-wall for Uz1
!!$OMP PARALLEL DO PRIVATE(i)
      do k = ks+2, ke+1
      do i = is, ie+2
        uz1(i,js,k)   = -uz1(i,js+1,k)
        uz1(i,je+2,k) = -uz1(i,je+1,k)
      end do
      end do
!: non-slip condition on the z-wall for Uz1
!!$OMP PARALLEL DO PRIVATE(i)
      do j = js+1, je+1
      do i = is, ie+2
        uz1(i,j,ks+1) = c0
        uz1(i,j,ke+2) = c0
      end do
      end do
! periodic condition in x for Uy1
!!$OMP PARALLEL DO PRIVATE(j)
      do k = ks, ke+2
      do j = js, je+2
        uz1(is,j,k)   = uz1(ie+1,j,k)
        uz1(ie+2,j,k) = uz1(is+1,j,k)
      end do
      end do

!=== periodic boundaries ===
    else

!: Ux1 boundary condition
! all periodic
      do k = ks, ke+2
      do i = is, ie+3
        ux1(i,js,k)   = ux1(i,je+1,k)
        ux1(i,je+2,k) = ux1(i,js+1,k)
      end do
      end do
      do j = js, je+2
      do i = is, ie+3
        ux1(i,j,ks)   = ux1(i,j,ke+1)
        ux1(i,j,ke+2) = ux1(i,j,ks+1)
      end do
      end do
      do k = ks, ke+2
      do j = js, je+2
        ux1(is,j,k)   = ux1(ie+1,j,k)
        ux1(ie+2,j,k) = ux1(is+1,j,k)
        ux1(ie+3,j,k) = ux1(is+2,j,k)
      end do
      end do

!: Uy1 boundary condition
! periodic condition on the y-wall for Uy1
!!$OMP PARALLEL DO PRIVATE(i)
      do k = ks, ke+2
      do i = is, ie+3
        uy1(i,js,k)   = uy1(i,je+1,k)
        uy1(i,je+2,k) = uy1(i,js+1,k)
      end do
      end do
! periodic condition on the z-wall for Uy1
!!$OMP PARALLEL DO PRIVATE(i)
      do j = js, je+2
      do i = is, ie+3
        uy1(i,j,ks)   = uy1(i,j,ke+1)
        uy1(i,j,ke+2) = uy1(i,j,ks+1)
      end do
      end do
! periodic condition in x for Uy1
!!$OMP PARALLEL DO PRIVATE(j)
      do k = ks, ke+2
      do j = js, je+2
        uy1(is,j,k)   = uy1(ie+1,j,k)
        uy1(ie+2,j,k) = uy1(is+1,j,k)
        uy1(ie+3,j,k) = uy1(is+2,j,k)
      end do
      end do

!: Uz1 boundary condition
!: periodic-slip condition on the y-wall for Uz1
!!$OMP PARALLEL DO PRIVATE(i)
      do k = ks, ke+2
      do i = is, ie+3
        uz1(i,js,k)   = uz1(i,je+1,k)
        uz1(i,je+2,k) = uz1(i,js+1,k)
      end do
      end do
!: periodic condition on the z-wall for Uz1
!!$OMP PARALLEL DO PRIVATE(i)
      do j = js, je+2
      do i = is, ie+3
        uz1(i,j,ks)   = uz1(i,j,ke+1)
        uz1(i,j,ke+2) = uz1(i,j,ks+1)
      end do
      end do
! periodic condition in x for Uy1
!!$OMP PARALLEL DO PRIVATE(j)
      do k = ks, ke+2
      do j = js, je+2
        uz1(is,j,k)   = uz1(ie+1,j,k)
        uz1(ie+2,j,k) = uz1(is+1,j,k)
        uz1(ie+3,j,k) = uz1(is+2,j,k)
      end do
      end do

!=== end if of boudary cond. ===
   end if

      return
    end

    !!!!

    subroutine U2Pboundary
! --------------------------------------------------------------------
!     Ux2, Uy2, Uz2 boundary condition
! --------------------------------------------------------------------
      use qt_duct

!=== x-y and x-z solid boundaries ===
    if( iwall.eq.1 ) then

!: non-slip condition on the y-wall for Ux2
!!$OMP PARALLEL DO PRIVATE(i)
      do k = ks+1, ke+1
      do i = is, ie+3
        ux2(i,js,k)   = -ux2(i,js+1,k)
        ux2(i,je+2,k) = -ux2(i,je+1,k)
      end do
      end do
!: non-slip condition on the z-wall for Ux2
!!$OMP PARALLEL DO PRIVATE(i)
      do j = js+1, je+1
      do i = is, ie+3
        ux2(i,j,ks)   = -ux2(i,j,ks+1)
        ux2(i,j,ke+2) = -ux2(i,j,ke+1)
      end do
      end do
! Ux2 periodic boundary condition in x direction
!!$OMP PARALLEL DO PRIVATE(j)
      do k = ks, ke+2
      do j = js, je+2
        ux2(is,j,k)   = ux2(ie+1,j,k)
        ux2(ie+2,j,k) = ux2(is+1,j,k)
        ux2(ie+3,j,k) = ux2(is+2,j,k)
      end do
      end do

!: non-slip condition on the y-wall for Uy2
!!$OMP PARALLEL DO PRIVATE(i)
      do k = ks+1, ke+1
      do i = is, ie+2
        uy2(i,js+1,k) = c0
        uy2(i,je+2,k) = c0
      end do
      end do
!: non-slip condition on the z-wall for Uy2
!!$OMP PARALLEL DO PRIVATE(i)
      do j = js+2, je+1
      do i = is, ie+2
        uy2(i,j,ks)   = -uy2(i,j,ks+1)
        uy2(i,j,ke+2) = -uy2(i,j,ke+1)
      end do
      end do
!: Uy2 periodic boundary condition in x direction
      do k = ks, ke+2
      do j = js, je+2
        uy2(is,j,k)   = uy2(ie+1,j,k)
        uy2(ie+2,j,k) = uy2(is+1,j,k)
      end do
      end do

!: non-slip condition on the y-wall for Uz2
!!$OMP PARALLEL DO PRIVATE(i)
      do k = ks+2, ke+1
      do i = is, ie+2
        uz2(i,js,k)   = -uz2(i,js+1,k)
        uz2(i,je+2,k) = -uz2(i,je+1,k)
      end do
      end do
!: non-slip condition on the z-wall for Uz2
!!$OMP PARALLEL DO PRIVATE(i)
      do j = js+1, je+1
      do i = is, ie+2
        uz2(i,j,ks+1) = c0
        uz2(i,j,ke+2) = c0
      end do
      end do
!: Uz2 periodic boundary condition in x direction
      do k = ks, ke+2
      do j = js, je+2
        uz2(is,j,k)   = uz2(ie+1,j,k)
        uz2(ie+2,j,k) = uz2(is+1,j,k)
      end do
      end do

!: umin is mean velocity
      umin = c0
!!$OMP PARALLEL DO PRIVATE(j), REDUCTION(+:umin)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
        umin = umin + ux2(i,j,k)*dx*dy(j)*dz(k)
      end do
      end do
      end do
      umin = umin / lx / ly / lz
      if( itime.eq.1 ) then
        open(101, file="t-uminuc.txt", form="formatted",          &
             position="append")
        !write(101,*) '   itime      umin          uc            Re            Ret' ! old
        write(101,*) '   itime      umin          uc            Reh           Reth' ! half h
        write(101,9004) itime, umin, ux2(ixcenter,jycenter, kzcenter), &
                        !umin*ly/nu0, ret !old
                        umin*ly/nu0/2.0, ret/2.0 ! for half-width h of Kawahara definition
        close(101)
      end if
      if( mod(itime,nintrvl).eq.0 ) then
        open(101, file="t-uminuc.txt", form="formatted",          &
             position="append")
        write(101,9004) itime, umin, ux2(ixcenter,jycenter, kzcenter), &
                        !umin*ly/nu0, ret !old
                        umin*ly/nu0/2.0, ret/2.0 ! for half-width h of Kawahara definition
        close(101)
      end if

!=== periodic boundaries ===
    else

!: periodic condition on the y-wall for Ux2
!!$OMP PARALLEL DO PRIVATE(i)
      do k = ks, ke+2
      do i = is, ie+3
        ux2(i,js,k)   = ux2(i,je+1,k)
        ux2(i,je+2,k) = ux2(i,js+1,k)
      end do
      end do
!: periodic-slip condition on the z-wall for Ux2
!!$OMP PARALLEL DO PRIVATE(i)
      do j = js, je+2
      do i = is, ie+3
        ux2(i,j,ks)   = ux2(i,j,ke+1)
        ux2(i,j,ke+2) = ux2(i,j,ks+1)
      end do
      end do
! Ux2 periodic boundary condition in x direction
!!$OMP PARALLEL DO PRIVATE(j)
      do k = ks, ke+2
      do j = js, je+2
        ux2(is,j,k)   = ux2(ie+1,j,k)
        ux2(ie+2,j,k) = ux2(is+1,j,k)
        ux2(ie+3,j,k) = ux2(is+2,j,k)
      end do
      end do

!: non-slip condition on the y-wall for Uy2
!!$OMP PARALLEL DO PRIVATE(i)
      do k = ks, ke+2
      do i = is, ie+3
        uy2(i,js,k)   = uy2(i,je+1,k)
        uy2(i,je+2,k) = uy2(i,js+1,k)
      end do
      end do
!: non-slip condition on the z-wall for Uy2
!!$OMP PARALLEL DO PRIVATE(i)
      do j = js, je+2
      do i = is, ie+3
        uy2(i,j,ks)   = uy2(i,j,ke+1)
        uy2(i,j,ke+2) = uy2(i,j,ks+1)
      end do
      end do
!: Uy2 periodic boundary condition in x direction
      do k = ks, ke+2
      do j = js, je+2
        uy2(is,j,k)   = uy2(ie+1,j,k)
        uy2(ie+2,j,k) = uy2(is+1,j,k)
        uy2(ie+3,j,k) = uy2(is+2,j,k)
      end do
      end do

!: non-slip condition on the y-wall for Uz2
!!$OMP PARALLEL DO PRIVATE(i)
      do k = ks, ke+2
      do i = is, ie+3
        uz2(i,js,k)   = uz2(i,je+1,k)
        uz2(i,je+2,k) = uz2(i,js+1,k)
      end do
      end do
!: non-slip condition on the z-wall for Uz2
!!$OMP PARALLEL DO PRIVATE(i)
      do j = js, je+2
      do i = is, ie+3
        uz2(i,j,ks)   = uz2(i,j,ke+1)
        uz2(i,j,ke+2) = uz2(i,j,ks+1)
      end do
      end do
!: Uz2 periodic boundary condition in x direction
      do k = ks, ke+2
      do j = js, je+2
        uz2(is,j,k)   = uz2(ie+1,j,k)
        uz2(ie+2,j,k) = uz2(is+1,j,k)
        uz2(ie+3,j,k) = uz2(is+2,j,k)
      end do
      end do

!: umin is mean velocity
      umin = c0
!!$OMP PARALLEL DO PRIVATE(j), REDUCTION(+:umin)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
        umin = umin + ux2(i,j,k)*dx*dy(j)*dz(k)
      end do
      end do
      end do
      umin = umin / lx / ly / lz
      if( itime.eq.1 ) then
        open(101, file="t-uminuc.txt", form="formatted",          &
             position="append")
        write(101,*) '   itime      umin          uc'
        write(101,9004) itime, umin, ux2(ixcenter,jycenter, kzcenter)
        close(101)
      end if
      if( mod(itime,nintrvl).eq.0 ) then
        open(101, file="t-uminuc.txt", form="formatted",          &
             position="append")
        write(101,9004) itime, umin, ux2(ixcenter,jycenter, kzcenter)
        close(101)
      end if

!=== end if of boudary cond. ===
    end if

 9004 format(' ',i8,1p14e14.5)

      return
    end

    !!!!

    subroutine getUp12cfsu !!  boundary changed
! --------------------------------------------------------------------
!     get ( uxp1,uyp1,uzp1 )
!     get ( uxp2,uyp2,uzp2 )
!     get ( Uxc,Uyc,Uzc )
!     get ( Uxf,Uxu,Uys,Uyu,Uzs,Uzf )
! --------------------------------------------------------------------
      use qt_duct

!=== x-y and x-z solid boundaries ===
    if( iwall.eq.1 ) then

!: get Uxp1
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+2
      do i = is, ie+2
        uxp1(i,j,k) = ( dy(j)*ux1(i,j-1,k) + dy(j-1)*ux1(i,j,k) )    &
                    / ( dy(j-1) + dy(j) )
      end do
      end do
      end do

!: get Uxc, Uyc, Uzc
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is, ie+2
        uxc(i,j,k)  = ( ux1(i,j,k) + ux1(i+1,j,k) ) * c1f2
        uyc(i,j,k)  = ( uy1(i,j,k) + uy1(i,j+1,k) ) * c1f2
        uzc(i,j,k)  = ( uz1(i,j,k) + uz1(i,j,k+1) ) * c1f2
      end do
      end do
      end do
! periodic boundary
      do k = ks+1, ke+1
      do j = js+1, je+1
        uxc(ie+3,j,k) = uxc(is+2,j,k)
      end do
      end do

!: get Uyp1
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+2
      do i = is+1, ie+2
        uyp1(i,j,k) = ( uy1(i,j,k) + uy1(i-1,j,k) ) * c1f2
      end do
      end do
      end do
! periodic boundary
      do k = ks+1, ke+1
      do j = js+1, je+2
        uyp1(is,j,k) = uyp1(ie+1,j,k)
      end do
      end do

!: get Uzp1
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+2
      do j = js+1, je+2
      do i = is, ie+2
        uzp1(i,j,k) = ( dy(j)*uz1(i,j-1,k) + dy(j-1)*uz1(i,j,k) )    &
                    / ( dy(j-1) + dy(j) )
      end do
      end do
      end do

!: get Uxp2, Uzp2
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+2
      do j = js+1, je+1
      do i = is+1, ie+2
        uxp2(i,j,k) = ( dz(k)*ux1(i,j,k-1) + dz(k-1)*ux1(i,j,k) )    &
                    / ( dz(k-1) + dz(k) )
        uzp2(i,j,k) = ( uz1(i,j,k) + uz1(i-1,j,k) ) * c1f2
      end do
      end do
      end do
! periodic boundary
      do k = ks+1, ke+2
      do j = js+1, je+1
        uxp2(is,j,k) = uxp2(ie+1,j,k)
        uzp2(is,j,k) = uzp2(ie+1,j,k)
      end do
      end do

!: get Uyp2
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+2
      do j = js+1, je+2
      do i = is, ie+2
        uyp2(i,j,k) = ( dz(k)*uy1(i,j,k-1) + dz(k-1)*uy1(i,j,k) )    &
                    / ( dz(k-1) + dz(k) )
      end do
      end do
      end do

!: get Uxf, Uzf
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+2, je+1
      do i = is, ie+2
        uxf(i,j,k) = ( dy(j-1)*uxc(i,j,k) + dy(j)*uxc(i,j-1,k) )     &
                   / ( dy(j) + dy(j-1))                              
        uzf(i,j,k) = ( dy(j-1)*uzc(i,j,k) + dy(j)*uzc(i,j-1,k) )     &
                   / ( dy(j) + dy(j-1) )
      end do
      end do
      end do

!!$OMP PARALLEL DO PRIVATE(i)
      do k = ks+1, ke+1
      do i = is, ie+2
        uxf(i,js+1,k) = c0
        uxf(i,je+2,k) = c0
        uzf(i,js+1,k) = c0
        uzf(i,je+2,k) = c0
      end do
      end do

!: get Uxu, Uyu
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+2, ke+1
      do j = js+1, je+1
      do i = is, ie+2
        uxu(i,j,k) = ( dz(k)*uxc(i,j,k-1) + dz(k-1)*uxc(i,j,k) )     &
                   / ( dz(k-1) + dz(k) )
        uyu(i,j,k) = ( dz(k)*uyc(i,j,k-1) + dz(k-1)*uyc(i,j,k) )     &
                   / ( dz(k-1) + dz(k) )
      end do
      end do
      end do

!!$OMP PARALLEL DO PRIVATE(i)
      do j = js+1, je+1
      do i = is, ie+2
        uxu(i,j,ks+1) = c0
        uxu(i,j,ke+2) = c0
        uyu(i,j,ks+1) = c0
        uyu(i,j,ke+2) = c0
      end do
      end do

!: get Uys, Uzs
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+2
       uys(i,j,k) = ( uyc(i,j,k) + uyc(i-1,j,k) ) * c1f2
       uzs(i,j,k) = ( uzc(i,j,k) + uzc(i-1,j,k) ) * c1f2
      end do
      end do
      end do
! periodic boundary
      do k = ks+1, ke+1
      do j = js+1, je+1
       uys(is,j,k) = uys(ie+1,j,k)
       uzs(is,j,k) = uzs(ie+1,j,k)
      end do
      end do

!=== periodic boundaries ===
    else

!: get Uxp1
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks, ke+2
      do j = js+1, je+2
      do i = is, ie+3
        uxp1(i,j,k) = ( dy(j)*ux1(i,j-1,k) + dy(j-1)*ux1(i,j,k) )    &
                    / ( dy(j-1) + dy(j) )
      end do
      end do
      end do
! periodic boundary
      do k = ks, ke+2
      do i = is, ie+3
        uxp1(i,js,k) = uxp1(i,je+1,k)
      end do
      end do

!: get Uxc, Uyc, Uzc
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks, ke+2
      do j = js, je+2
      do i = is, ie+2
        uxc(i,j,k)  = ( ux1(i,j,k) + ux1(i+1,j,k) ) * c1f2
      end do
      end do
      end do
! periodic boundary
      do k = ks, ke+2
      do j = js, je+2
        uxc(ie+3,j,k) = uxc(is+2,j,k)
      end do
      end do

      do k = ks, ke+2
      do j = js, je+1
      do i = is, ie+2
        uyc(i,j,k)  = ( uy1(i,j,k) + uy1(i,j+1,k) ) * c1f2
      end do
      end do
      end do
! periodic boundary
      do k = ks, ke+2
      do i = is, ie+2
        uyc(i,je+2,k)  = uyc(i,js+1,k)
      end do
      end do

      do k = ks, ke+1
      do j = js, je+2
      do i = is, ie+2
        uzc(i,j,k)  = ( uz1(i,j,k) + uz1(i,j,k+1) ) * c1f2
      end do
      end do
      end do
! periodic boundary
      do j = js, je+2
      do i = is, ie+2
        uzc(i,j,ke+2) = uxc(is,j,ks+1)
      end do
      end do

!: get Uyp1
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks, ke+2
      do j = js, je+2
      do i = is+1, ie+2
        uyp1(i,j,k) = ( uy1(i,j,k) + uy1(i-1,j,k) ) * c1f2
      end do
      end do
      end do
! periodic boundary
      do k = ks, ke+2
      do j = js, je+2
        uyp1(is,j,k) = uyp1(ie+1,j,k)
      end do
      end do

!: get Uzp1
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks, ke+2
      do j = js+1, je+2
      do i = is, ie+2
        uzp1(i,j,k) = ( dy(j)*uz1(i,j-1,k) + dy(j-1)*uz1(i,j,k) )    &
                    / ( dy(j-1) + dy(j) )
      end do
      end do
      end do
! periodic boundary
      do k = ks, ke+2
      do i = is, ie+2
        uzp1(i,js,k) = uzp1(i,je+1,k)
      end do
      end do

!: get Uxp2
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+2
      do j = js, je+2
      do i = is, ie+3
        uxp2(i,j,k) = ( dz(k)*ux1(i,j,k-1) + dz(k-1)*ux1(i,j,k) )    &
                    / ( dz(k-1) + dz(k) )
      end do
      end do
      end do
! periodic boundary
      do j = js, je+2
      do i = is, ie+3
        uxp2(i,j,ks) = uxp2(i,j,ke+1)
      end do
      end do
!: get Uzp2
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks, ke+2
      do j = js, je+2
      do i = is+1, ie+2
        uzp2(i,j,k) = ( uz1(i,j,k) + uz1(i-1,j,k) ) * c1f2
      end do
      end do
      end do
! periodic boundary
      do k = ks, ke+2
      do j = js, je+2
        uzp2(is,j,k) = uzp2(ie+1,j,k)
      end do
      end do

!: get Uyp2
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+2
      do j = js, je+2
      do i = is, ie+2
        uyp2(i,j,k) = ( dz(k)*uy1(i,j,k-1) + dz(k-1)*uy1(i,j,k) )    &
                    / ( dz(k-1) + dz(k) )
      end do
      end do
      end do
! periodic boundary
      do j = js, je+2
      do i = is, ie+2
        uyp2(i,j,ks) = uyp2(i,j,ke+1)
      end do
      end do

!: get Uxf, Uzf
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks, ke+2
      do j = js+1, je+2
      do i = is, ie+2
        uxf(i,j,k) = ( dy(j-1)*uxc(i,j,k) + dy(j)*uxc(i,j-1,k) )     &
                   / ( dy(j) + dy(j-1))                              
        uzf(i,j,k) = ( dy(j-1)*uzc(i,j,k) + dy(j)*uzc(i,j-1,k) )     &
                   / ( dy(j) + dy(j-1) )
      end do
      end do
      end do
! periodic boundary
      do k = ks, ke+2
      do i = is, ie+2
        uxf(i,js,k) = uxf(i,je+1,k)
        uzf(i,js,k) = uzf(i,je+1,k)
      end do
      end do

!: get Uxu, Uyu
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+2
      do j = js, je+2
      do i = is, ie+2
        uxu(i,j,k) = ( dz(k)*uxc(i,j,k-1) + dz(k-1)*uxc(i,j,k) )     &
                   / ( dz(k-1) + dz(k) )
        uyu(i,j,k) = ( dz(k)*uyc(i,j,k-1) + dz(k-1)*uyc(i,j,k) )     &
                   / ( dz(k-1) + dz(k) )
      end do
      end do
      end do
! periodic boundary
      do j = js, je+2
      do i = is, ie+2
        uxu(i,j,ks) = uxu(i,j,ke+1)
        uyu(i,j,ks) = uyu(i,j,ke+1)
      end do
      end do

!: get Uys, Uzs
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks, ke+2
      do j = js, je+2
      do i = is+1, ie+2
       uys(i,j,k) = ( uyc(i,j,k) + uyc(i-1,j,k) ) * c1f2
       uzs(i,j,k) = ( uzc(i,j,k) + uzc(i-1,j,k) ) * c1f2
      end do
      end do
      end do
! periodic boundary
      do k = ks, ke+2
      do j = js, je+2
       uys(is,j,k) = uys(ie+1,j,k)
       uzs(is,j,k) = uzs(ie+1,j,k)
      end do
      end do

!=== end if of boudary cond. ===
    end if

    return
    end

    !!!!

    subroutine setLES
! --------------------------------------------------------------------
!     get LES-Smagorinsky model invariant value
!     ywallc : distance from x-z plane to mesh center
!     zwallc : distance from y-z plane to mesh center
! --------------------------------------------------------------------
      use qt_duct
      double precision,dimension(2:ny+1)         :: ywallc
      double precision,dimension(2:nz+1)         :: zwallc
      double precision,dimension(2:ny+1)         :: fywallc
      double precision,dimension(2:nz+1)         :: fzwallc
      double precision,dimension(2:nx+1,2:ny+1,2:nz+1) :: delta
      double precision                           :: fdys1, fdys2
      double precision                           :: fdzs1, fdzs2
      common / LESyw /  fywallc
      common / LESzw /  fzwallc
      common / LESv  /  delta
      common / LESdy /  fdys1, fdys2
      common / LESdz /  fdzs1, fdzs2

      fdys1 = nu0 * c2 / ( dy(js+1) + dy(js)   )
      fdys2 = nu0 * c2 / ( dy(je+2) + dy(je+1) )
      fdzs1 = nu0 * c2 / ( dz(ks+1) + dz(ks)   )
      fdzs2 = nu0 * c2 / ( dz(ke+2) + dz(ke+1) )

      do j = js+1, jycenter
       ywallc(j) = y(j) + c1f2*dy(j) - y(js+1)
      end do

      do j = jycenter+1, je+1
       ywallc(j) = y(je+2) - y(j) + c1f2*dy(j)
      end do

      do k =ks+1, kzcenter
       zwallc(k) = z(k) + c1f2*dz(k) - z(ks+1)
      end do

      do k = kzcenter+1, ke+1
       zwallc(k) = z(ke+2) - z(k) + c1f2*dz(k)
      end do

      do j = js+1, je+1
       fywallc(j) = c1f2 * ywallc(j) / nu0
      end do

      do k = ks+1, ke+1
       fzwallc(k) = c1f2 * zwallc(k) / nu0
      end do
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
       delta(i,j,k) = ( dx * dy(j) * dz(k) )**(c1/c3)
      end do
      end do
      end do

      return
      end




      subroutine LES
! --------------------------------------------------------------------
!     get turbulent viscosity
!     LES-Smagorinsky model
! --------------------------------------------------------------------
      use qt_duct
      use constant, only : nx, ny, nz
      double precision,parameter ::  Cs = 1.00D-1

      double precision,dimension(2:nx+2)             :: Utauup, Utaulow
      double precision,dimension(2:nx+1,2:ny+1,2:nz+1) :: yplus
      double precision,dimension(2:nx+1,2:ny+1,2:nz+1) :: zplus
      double precision,dimension(2:nx+2)                       :: Utau
      double precision  yplusw, dles
      double precision  uxdxc, uxdyc, uxdzc
      double precision  uydxc, uydyc, uydzc
      double precision  uzdxc, uzdyc, uzdzc
      double precision  Sijc, Wijc
      double precision  S12c
      double precision,dimension(2:nx+1,2:ny+1,2:nz+1) :: tau12c
      double precision,dimension(2:nx+1,2:ny+1,2:nz+1) :: tautemp12
      double precision,dimension(2:nx+1,2:ny+1,2:nz+1) :: tau12
      double precision  S13c
      double precision,dimension(2:nx+1,2:ny+1,2:nz+1) :: tau13c
      double precision,dimension(2:nx+1,2:ny+1,2:nz+1) :: tautemp13
      double precision,dimension(2:nx+1,2:ny+1,2:nz+1) :: tau13
      
      double precision,dimension(2:ny+1)               :: fywallc
      double precision,dimension(2:nz+1)               :: fzwallc
      double precision,dimension(2:nx+1,2:ny+1,2:nz+1) :: delta
      double precision  fdys1, fdys2
      double precision  fdzs1, fdzs2
      common / LESyw /  fywallc
      common / LESzw /  fzwallc
      common / LESdy /  fdys1, fdys2
      common / LESdz /  fdzs1, fdzs2
      common / LESv  /  delta

      double precision,dimension(nx+2,2:ny+1,nz+1) ::  Q
      common /Q / Q

      integer :: icnt
      double precision,dimension(2:nx+1,2:ny+1,2:nz+1) :: aveyplus, aveypplus
      double precision,dimension(2:nx+1,2:ny+1,2:nz+1) :: avezplus, avezpplus
      double precision,dimension(2:nx+1,2:ny+1,2:nz+1) :: aveUplus, aveVplus, aveWplus
      double precision,dimension(2:nx+3,2:ny+1,2:nz+1) :: aveuc, avevc, avewc
      double precision,dimension(2:nx+1,2:ny+1,2:nz+1) :: aveurms, avevrms, avewrms
      double precision,dimension(2:nx+1,2:ny+1,2:nz+1) :: avesqu, avesqv, avesqw
      double precision,dimension(2:nx+1,2:ny+1,2:nz+1) :: aveuv, aveuw
      double precision,dimension(2:nx+1,2:ny+1,2:nz+1) :: avetau12,avetau13
      double precision,dimension(2:nx+1,2:ny+1,2:nz+1) :: aveuvtau,aveuwtau
      double precision                                         :: aveUmplus
      double precision,dimension(2:nx+1,2:ny+1)       :: aveUplus2D
      double precision  :: xaveUplus(2:ny+1,2:nz+1)
      double precision  :: xaveurms(2:ny+1,2:nz+1)
      double precision  :: xavevrms(2:ny+1,2:nz+1)
      double precision  :: xavewrms(2:ny+1,2:nz+1)
      double precision  :: xaveuv(2:ny+1,2:nz+1)
      double precision  :: xaveuw(2:ny+1,2:nz+1)
      double precision,dimension(2:ny+1,2:nz+1) :: xavetau12,xavetau13
      double precision,dimension(2:ny+1,2:nz+1) :: xaveuvtau,xaveuwtau
      common / LESave1  /  icnt
      common / LESave2  /  aveyplus, aveypplus, avezplus, avezpplus,    &
                           aveUplus, aveVplus, aveWplus,                &
                           !aveurms, avevrms, avewrms,                   &
                           avesqu, avesqv, avesqw,                      &
                           aveuv, aveuw, avetau12, avetau13,            &
                           aveuvtau, aveuwtau                     
      common / LESave3  /  aveUplus2D

      double precision  :: sgsk, usgs
      double precision,dimension(nx+3,ny+2,nz+2) :: tuxc
      double precision,dimension(nx+2,ny+2,nz+2) :: tuyc, tuzc

      do i=is+1, ie+2
        Utaulow(i) = utau0
        Utauup(i) = utau0
      end do

      do k = ks+1, ke+1
      do j = js+1, je+1
        if( fywallc(j).le.fzwallc(k) ) then

! : distance from x-z wall is nearer than distance from y-z wall 
          if( j.le.jycenter ) then
           do i = is+1, ie+2
            Utau(i) = sqrt( abs( fdys1 *                                   &
                         ( ux1(i,js+1,k) - ux1(i,js,k) ) ) ) 
           end do
          else
           do i = is+1, ie+2
            Utau(i) = sqrt( abs( fdys2 *                                   &
                         ( ux1(i,je+1,k) - ux1(i,je+2,k) ) ) )
           end do
          end if

          do i = is+1, ie+1
           yplus(i,j,k) = (y(j) + c1f2*dy(j) - y(js+1))*Utaulow(i)/nu0
           zplus(i,j,k) = (z(k) + c1f2*dz(k) - z(ks+1))*Utaulow(i)/nu0
           yplusw = fywallc(j)*( Utau(i) + Utau(i+1) )
           dles  = delta(i,j,k)                                            &
                  * ( c1 - exp( -yplusw / 25.0D+0 ) )
           uxdxc = ( ux1(i+1,j,k) - ux1(i,j,k) ) / dx
           uxdyc = ( uxf(i,j+1,k) - uxf(i,j,k) ) / dy(j)
           uxdzc = ( uxu(i,j,k+1) - uxu(i,j,k) ) / dz(k)
           uydxc = ( uys(i+1,j,k) - uys(i,j,k) ) / dx
           uydyc = ( uy1(i,j+1,k) - uy1(i,j,k) ) / dy(j)
           uydzc = ( uyu(i,j,k+1) - uyu(i,j,k) ) / dz(k)
           uzdxc = ( uzs(i+1,j,k) - uzs(i,j,k) ) / dx
           uzdyc = ( uzf(i,j+1,k) - uzf(i,j,k) ) / dy(j)
           uzdzc = ( uz1(i,j,k+1) - uz1(i,j,k) ) / dz(k)
           Sijc  = c2*( uxdxc**2 + uydyc**2 + uzdzc**2 )                   &
                   + ( uxdyc + uydxc )**2                                  &
                   + ( uxdzc + uzdxc )**2                                  &
                   + ( uydzc + uzdyc )**2
           Wijc  =   ( uxdyc - uydxc )**2                                  &
                   + ( uxdzc - uzdxc )**2                                  &
                   + ( uydzc - uzdyc )**2
           Q(i,j,k) = (Wijc-Sijc)/c4
           nuturc(i,j,k) = ( Cs*dles )**2 * sqrt( Sijc )
          end do


        else


! : distance from y-z wall is nearer than distance from x-z wall 
          if( k.le.kzcenter ) then
           do i = is+1, ie+2
           Utau(i) = sqrt( abs( fdzs1 *                                    &
                         ( ux1(i,j,ks+1) - ux1(i,j,ks) ) ) )
           end do
          else
           do i = is+1, ie+2
           Utau(i) = sqrt( abs( fdzs2 *                                    &
                         ( ux1(i,j,ke+1) - ux1(i,j,ke+2) ) ) )
           end do
          end if

          do i = is+1, ie+1
           yplus(i,j,k) = (y(j) + c1f2*dy(j) - y(js+1))*Utaulow(i)/nu0
           zplus(i,j,k) = (z(k) + c1f2*dz(k) - z(ks+1))*Utaulow(i)/nu0
           yplusw = fzwallc(k)*( Utau(i) + Utau(i+1) )
           dles  = delta(i,j,k)                                            &
                   * ( c1 - exp( -yplusw / 25.0D+0 ) )
           uxdxc = ( ux1(i+1,j,k) - ux1(i,j,k) ) / dx
           uxdyc = ( uxf(i,j+1,k) - uxf(i,j,k) ) / dy(j)
           uxdzc = ( uxu(i,j,k+1) - uxu(i,j,k) ) / dz(k)
           uydxc = ( uys(i+1,j,k) - uys(i,j,k) ) / dx
           uydyc = ( uy1(i,j+1,k) - uy1(i,j,k) ) / dy(j)
           uydzc = ( uyu(i,j,k+1) - uyu(i,j,k) ) / dz(k)
           uzdxc = ( uzs(i+1,j,k) - uzs(i,j,k) ) / dx
           uzdyc = ( uzf(i,j+1,k) - uzf(i,j,k) ) / dy(j)
           uzdzc = ( uz1(i,j,k+1) - uz1(i,j,k) ) / dz(k)
           Sijc  = c2*( uxdxc**2 + uydyc**2 + uzdzc**2 )                   &
                   + ( uxdyc + uydxc )**2                                  &
                   + ( uxdzc + uzdxc )**2                                  &
                   + ( uydzc + uzdyc )**2
           Wijc  =   ( uxdyc - uydxc )**2                                  &
                   + ( uxdzc - uzdxc )**2                                  &
                   + ( uydzc - uzdyc )**2
           Q(i,j,k) = (Wijc-Sijc)/c4
           nuturc(i,j,k) = ( Cs*dles )**2 * sqrt( Sijc )
          end do

        end if
      end do
      end do


      if( iCSM.eq.1 ) then
! : NRCSM
        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+1
          uxdxc = ( ux1(i+1,j,k) - ux1(i,j,k) ) / dx
          uxdyc = ( uxf(i,j+1,k) - uxf(i,j,k) ) / dy(j)
          uxdzc = ( uxu(i,j,k+1) - uxu(i,j,k) ) / dz(k)
          uydxc = ( uys(i+1,j,k) - uys(i,j,k) ) / dx
          uydyc = ( uy1(i,j+1,k) - uy1(i,j,k) ) / dy(j)
          uydzc = ( uyu(i,j,k+1) - uyu(i,j,k) ) / dz(k)
          uzdxc = ( uzs(i+1,j,k) - uzs(i,j,k) ) / dx
          uzdyc = ( uzf(i,j+1,k) - uzf(i,j,k) ) / dy(j)
          uzdzc = ( uz1(i,j,k+1) - uz1(i,j,k) ) / dz(k)
          Sijc  = c2*( uxdxc**2 + uydyc**2 + uzdzc**2 )                &
                + ( uxdyc + uydxc )**2                                 &
                + ( uxdzc + uzdxc )**2                                 &
                + ( uydzc + uzdyc )**2
          Wijc  =   ( uxdyc - uydxc )**2                               &
                + ( uxdzc - uzdxc )**2                                 &
                + ( uydzc - uzdyc )**2
          Q(i,j,k) = (Wijc-Sijc)/c4
          nuturc(i,j,k) = 1.0D0/20.0D0                                 &
                        * abs((Wijc-Sijc)/(Wijc+Sijc))**1.5            &
                        * delta(i,j,k)**2 * sqrt( Sijc )
          tau12c(i,j,k)=-2*S12c*nuturc(i,j,k)
          tau13c(i,j,k)=-2*S13c*nuturc(i,j,k)
        end do
        end do
        end do
      else if( iCSM.eq.2 ) then
! : CSM
        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+1
          uxdxc = ( ux1(i+1,j,k) - ux1(i,j,k) ) / dx
          uxdyc = ( uxf(i,j+1,k) - uxf(i,j,k) ) / dy(j)
          uxdzc = ( uxu(i,j,k+1) - uxu(i,j,k) ) / dz(k)
          uydxc = ( uys(i+1,j,k) - uys(i,j,k) ) / dx
          uydyc = ( uy1(i,j+1,k) - uy1(i,j,k) ) / dy(j)
          uydzc = ( uyu(i,j,k+1) - uyu(i,j,k) ) / dz(k)
          uzdxc = ( uzs(i+1,j,k) - uzs(i,j,k) ) / dx
          uzdyc = ( uzf(i,j+1,k) - uzf(i,j,k) ) / dy(j)
          uzdzc = ( uz1(i,j,k+1) - uz1(i,j,k) ) / dz(k)
          Sijc  = c2*( uxdxc**2 + uydyc**2 + uzdzc**2 )                &
                + ( uxdyc + uydxc )**2                                 &
                + ( uxdzc + uzdxc )**2                                 &
                + ( uydzc + uzdyc )**2
          S12c  = ( uxdyc + uydxc )/c2
          S13c  = ( uxdzc + uzdxc )/c2
          Wijc  =   ( uxdyc - uydxc )**2                               &
                + ( uxdzc - uzdxc )**2                                 &
                + ( uydzc - uzdyc )**2
          Q(i,j,k) = (Wijc-Sijc)/c4
          nuturc(i,j,k) = 1.0D0/22.0D0                                 &
                        * abs((Wijc-Sijc)/(Wijc+Sijc))**1.5            &
                        * (c1-(Wijc-Sijc)/(Wijc+Sijc))                 &
                        * delta(i,j,k)**2 * sqrt( Sijc )
          tau12c(i,j,k)=-2*S12c*nuturc(i,j,k)
          tau13c(i,j,k)=-2*S13c*nuturc(i,j,k)
        end do
        end do
        end do
      else if( iCSM.eq.3 ) then
! : Inagaki model
! --- get filtered cell-center velocity ----

        call tfilteruxc(tuxc,uxc)
        call tfiltertmp(tuyc,uyc)
        call tfiltertmp(tuzc,uzc)

        do i = is+1, ie+1
        do j = js+1, je+1
        do k = ks+1, ke+1
          sgsk = (uxc(i,j,k)-tuxc(i,j,k))**2 &
               + (uyc(i,j,k)-tuyc(i,j,k))**2 &
               + (uzc(i,j,k)-tuzc(i,j,k))**2
          usgs = sqrt(sgsk)

          uxdxc = ( ux1(i+1,j,k) - ux1(i,j,k) ) / dx
          uxdyc = ( uxf(i,j+1,k) - uxf(i,j,k) ) / dy(j)
          uxdzc = ( uxu(i,j,k+1) - uxu(i,j,k) ) / dz(k)
          uydxc = ( uys(i+1,j,k) - uys(i,j,k) ) / dx
          uydyc = ( uy1(i,j+1,k) - uy1(i,j,k) ) / dy(j)
          uydzc = ( uyu(i,j,k+1) - uyu(i,j,k) ) / dz(k)
          uzdxc = ( uzs(i+1,j,k) - uzs(i,j,k) ) / dx
          uzdyc = ( uzf(i,j+1,k) - uzf(i,j,k) ) / dy(j)
          uzdzc = ( uz1(i,j,k+1) - uz1(i,j,k) ) / dz(k)
          Sijc  = c2*( uxdxc**2 + uydyc**2 + uzdzc**2 )                &
                + ( uxdyc + uydxc )**2                                 &
                + ( uxdzc + uzdxc )**2                                 &
                + ( uydzc + uzdyc )**2
          Wijc  =   ( uxdyc - uydxc )**2                               &
                + ( uxdzc - uzdxc )**2                                 &
                + ( uydzc - uzdyc )**2
          Q(i,j,k) = (Wijc-Sijc)/c4

          nuturc(i,j,k) = 0.05D0*usgs**2                               &
                        /(usgs/delta(i,j,k)+sqrt( Sijc )/10.0D0)
          tau12c(i,j,k)=-2*S12c*nuturc(i,j,k)
          tau13c(i,j,k)=-2*S13c*nuturc(i,j,k)
        end do
        end do
        end do
      end if

      do k = ks+2, ke+1
      do j = js+1, je+1
        do i = is+2, ie+1
          tautemp12(i,j,k) = ( tau12c(i-1,j,k) + tau12c(i,j,k) )/c2
          tautemp13(i,j,k) = ( tau13c(i-1,j,k) + tau13c(i,j,k) )/c2
        end do 
        tautemp12(is+1,j,k) = tau12c(is+1,j,k)
        tautemp13(is+1,j,k) = tau13c(is+1,j,k)
      end do 
      end do 

      do k = ks+1, ke+1
      do i = is+1, ie+1
        do j = js+2, je+1
          tau12(i,j,k) = ( dy(j-1)*tautemp12(i,j,k)                      &
                       + dy(j)*tautemp12(i,j-1,k) )                      &
                     / ( dy(j) + dy(j-1))
        end do 
        tau12(i,js+1,k) = c0
      end do 
      end do 
      do j = js+1, je+1
      do i = is+1, ie+1
        do k = ks+2, ke+1
          tau13(i,j,k) = ( dz(k-1)*tautemp13(i,j,k)                      &
                       + dz(k)*tautemp13(i,j,k-1) )                      &
                     / ( dz(k) + dz(k-1))                               
        end do 
        tau13(i,j,ks+1) = c0
      end do 
      end do 



! -- statistics ------

      if( itime.eq.1 ) then
        icnt = 0
        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+1
          aveyplus(i,j,k) = c0
          aveypplus(i,j,k) = c0
          avezplus(i,j,k) = c0
          avezpplus(i,j,k) = c0
          aveUplus(i,j,k) = c0
          aveVplus(i,j,k) = c0
          aveWplus(i,j,k) = c0
          !aveurms(i,j,k) = c0
          !avevrms(i,j,k) = c0
          !avewrms(i,j,k) = c0
          avesqu(i,j,k) = c0
          avesqv(i,j,k) = c0
          avesqw(i,j,k) = c0
          aveuv(i,j,k) = c0
          aveuw(i,j,k) = c0
          aveUplus2D(i,j) = c0
          avetau12(i,j,k) =c0
          avetau13(i,j,k) =c0
        end do
        end do
        end do

        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+2
          aveuc(i,j,k) = c0
          avevc(i,j,k) = c0
          avewc(i,j,k) = c0
        end do
        end do
        end do
      end if
      if( mod(itime,nintrvl).eq.0 ) then
        icnt = icnt + 1
        aveUmplus = c0
        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+1
          aveyplus(i,j,k) = aveyplus(i,j,k) + yplus(i,j,k)
          avezplus(i,j,k) = avezplus(i,j,k) + zplus(i,j,k)
          aveUplus(i,j,k) = aveUplus(i,j,k) + ux1(i,j,k)/Utaulow(i)
          aveVplus(i,j,k) = aveVplus(i,j,k) + uy1(i,j,k)/Utaulow(i)
          aveWplus(i,j,k) = aveWplus(i,j,k) + uz1(i,j,k)/Utaulow(i)
          !aveurms(i,j,k) = aveurms(i,j,k) + (ux1(i,j,k)/Utaulow(i))**2
          !avevrms(i,j,k) = avevrms(i,j,k) + (uy1(i,j,k)/Utaulow(i))**2
          !avewrms(i,j,k) = avewrms(i,j,k) + (uz1(i,j,k)/Utaulow(i))**2
          avesqu(i,j,k) = avesqu(i,j,k) + (ux1(i,j,k)/Utaulow(i))**2
          avesqv(i,j,k) = avesqv(i,j,k) + (uy1(i,j,k)/Utaulow(i))**2
          avesqw(i,j,k) = avesqw(i,j,k) + (uz1(i,j,k)/Utaulow(i))**2
          aveuv(i,j,k) = aveuv(i,j,k)                                  &
                     + (dy(j-1)*ux1(i,j,k)+dy(j)*ux1(i,j-1,k))         &
                       /(dy(j-1)+dy(j))                                &
                      *(uy1(i,j,k)+uy1(i-1,j,k))*c1f2/Utaulow(i)**2
          aveuw(i,j,k) = aveuw(i,j,k)                                  &
                     + (dz(k-1)*ux1(i,j,k)+dz(k)*ux1(i,j,k-1))         &
                       /(dz(k-1)+dz(k))                                &
                      *(uz1(i,j,k)+uz1(i-1,j,k))*c1f2/Utaulow(i)**2
          aveUmplus = aveUmplus + ux1(i,j,k)/Utaulow(i)*dy(j)*dz(k)
          avetau12(i,j,k) = avetau12(i,j,k)+tau12(i,j,k)/Utaulow(i)**2
          avetau13(i,j,k) = avetau13(i,j,k)+tau13(i,j,k)/Utaulow(i)**2
        end do
        end do
        end do

        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+2
          aveuc(i,j,k) = aveuc(i,j,k) + uxc(i,j,k)
          avevc(i,j,k) = avevc(i,j,k) + uyc(i,j,k)
          avewc(i,j,k) = avewc(i,j,k) + uzc(i,j,k)
        end do
        end do
        end do

        aveUmplus = aveUmplus / dble(ie-is+1) / ly / lz

      end if

      if( mod(itime,nintrvl).eq.0 ) then
        open(21, file="t-aveupupcenter.txt", form="formatted",       &
             position="append")
        write(21,*) itime, aveUmplus,                                  &
               ux1(ixcenter,jycenter,kzcenter)/Utaulow(ixcenter)
        close(21)
      end if


      if( mod(itime,nintrvl).eq.0 ) then
!      if( itime.eq.ntime ) then
!-----------------------------------------------------------------------
!     time average 
!-----------------------------------------------------------------------

        if( itime.eq.ntime ) write(*,*) 'icnt= ',icnt

        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+1
          aveyplus(i,j,k) = aveyplus(i,j,k)/dble(icnt)
          avezplus(i,j,k) = avezplus(i,j,k)/dble(icnt)
          aveUplus(i,j,k) = aveUplus(i,j,k)/dble(icnt)
          aveVplus(i,j,k) = aveVplus(i,j,k)/dble(icnt)
          aveWplus(i,j,k) = aveWplus(i,j,k)/dble(icnt)
          !aveurms(i,j,k) = aveurms(i,j,k)/dble(icnt)
          !avevrms(i,j,k) = avevrms(i,j,k)/dble(icnt)
          !avewrms(i,j,k) = avewrms(i,j,k)/dble(icnt)
          avesqu(i,j,k) = avesqu(i,j,k)/dble(icnt)
          avesqv(i,j,k) = avesqv(i,j,k)/dble(icnt)
          avesqw(i,j,k) = avesqw(i,j,k)/dble(icnt)
          aveuv(i,j,k)   = aveuv(i,j,k)/dble(icnt)
          aveuw(i,j,k)   = aveuw(i,j,k)/dble(icnt)
          avetau12(i,j,k) = avetau12(i,j,k)/dble(icnt)
          avetau13(i,j,k) = avetau13(i,j,k)/dble(icnt)
        end do
        end do
        end do

        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+2
          aveuc(i,j,k) = aveuc(i,j,k)/dble(icnt)
          avevc(i,j,k) = avevc(i,j,k)/dble(icnt)
          avewc(i,j,k) = avewc(i,j,k)/dble(icnt)
        end do
        end do
        end do

        open(105, file="Uxy2D.txt", form="formatted")
          write(105,8100) 'VARIABLES="x [m]","y [m]","z [m]",              &
                          "ave|u| [m/s]","ux [m/s]","uy [m/s]","uz [m/s]"'
          write(105,*) 'ZONE I=',ie+1,',J=',je,',K=',ke

          do i = is+1, ie+1
          do j = js+1, je+1
          do k = ks+1, ke+1
            aveUplus2D(i,j) = aveUplus2D(i,j) + aveUplus(i,j,k)
            if (k .eq. ke+1) then
              aveUplus2D(i,j) = aveUplus2D(i,j)/ke 
               write(105,8000) x(i), y(j), z(k), aveUplus2D(i,j), ux1(i,j,k),&
                               uy1(i,j,k), uz1(i,j,k)
            end if
          end do
          end do
          end do
        close(105)

        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+1
          aveypplus(i,j,k) = (aveyplus(i,j,k)/ret-c1f2*dy(j))*ret
          avezpplus(i,j,k) = (avezplus(i,j,k)/ret-c1f2*dz(k))*ret
          !aveurms(i,j,k) = sqrt(abs(aveurms(i,j,k)-aveUplus(i,j,k)**2))
          !avevrms(i,j,k) = sqrt(abs(avevrms(i,j,k)-aveVplus(i,j,k)**2))
          !avewrms(i,j,k) = sqrt(abs(avewrms(i,j,k)-aveWplus(i,j,k)**2))
          aveurms(i,j,k) = sqrt(abs(avesqu(i,j,k)-aveUplus(i,j,k)**2))
          avevrms(i,j,k) = sqrt(abs(avesqv(i,j,k)-aveVplus(i,j,k)**2))
          avewrms(i,j,k) = sqrt(abs(avesqw(i,j,k)-aveWplus(i,j,k)**2))
        end do
        end do
        end do

        do k = ks+1, ke+1
        do j = js+2, je+1
        do i = is+2, ie+1
          aveuv(i,j,k) = aveuv(i,j,k)                                  &
                       - ( dy(j-1)*aveUplus(i,j,k)                     &
                         + dy(j)*aveUplus(i,j-1,k) )                   &
                         / ( dy(j-1) + dy(j) )                         &
                       * ( aveVplus(i,j,k) + aveVplus(i-1,j,k) )*c1f2
        end do
        end do
        end do
        do k = ks+2, ke+1
        do j = js+1, je+1
        do i = is+2, ie+1
          aveuw(i,j,k) = aveuw(i,j,k)                                  &
                       - ( dz(k-1)*aveUplus(i,j,k)                     &
                         + dz(k)*aveUplus(i,j,k-1) )                   &
                         / ( dz(k-1) + dz(k) )                         &
                       * ( aveWplus(i,j,k) + aveWplus(i-1,j,k) )*c1f2
        end do
        end do
        end do

        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+1
          aveuvtau(i,j,k) = aveuv(i,j,k)+avetau12(i,j,k)
          aveuwtau(i,j,k) = aveuw(i,j,k)+avetau13(i,j,k)
        end do
        end do
        end do
!-----------------------------------------------------------------------
!     xave
!-----------------------------------------------------------------------
        do k = ks+1,ke+1
        do j = js+1,je+1
          xaveUplus(j,k) = c0
          xaveurms(j,k)  = c0
          xavevrms(j,k)  = c0
          xavewrms(j,k)  = c0
          xaveuv(j,k)    = c0
          xaveuw(j,k)    = c0
          xavetau12(j,k) = c0
          xavetau13(j,k) = c0
          xaveuvtau(j,k) = c0
          xaveuwtau(j,k) = c0
        end do
        end do

        do k = ks+1,ke+1
        do j = js+1,je+1
        do i = is+1, ie-2
          xaveUplus(j,k) = xaveUplus(j,k) + aveUplus(i,j,k)
          xaveurms(j,k)  = xaveurms(j,k)  + aveurms(i,j,k)
          xavevrms(j,k)  = xavevrms(j,k)  + avevrms(i,j,k)
          xavewrms(j,k)  = xavewrms(j,k)  + avewrms(i,j,k)
          xaveuv(j,k)    = xaveuv(j,k)    + aveuv(i,j,k)
          xaveuw(j,k)    = xaveuw(j,k)    + aveuw(i,j,k)
          xavetau12(j,k) = xavetau12(j,k) + avetau12(i,j,k)
          xavetau13(j,k) = xavetau13(j,k) + avetau13(i,j,k)
          xaveuvtau(j,k) = xaveuvtau(j,k) + aveuv(i,j,k)
          xaveuwtau(j,k) = xaveuwtau(j,k) + aveuw(i,j,k)
        end do
        end do
        end do

        do k = ks+1,ke+1
        do j = js+1,je+1
          xaveUplus(j,k) = xaveUplus(j,k)/dble(ie-2-is-1+1)
          xaveurms(j,k)  = xaveurms(j,k)/dble(ie-2-is-1+1)
          xavevrms(j,k)  = xavevrms(j,k)/dble(ie-2-is-1+1)
          xavewrms(j,k)  = xavewrms(j,k)/dble(ie-2-is-1+1)
          xaveuv(j,k)    = xaveuv(j,k)/dble(ie-2-is-1+1)
          xaveuw(j,k)    = xaveuw(j,k)/dble(ie-2-is-1+1)
          xavetau12(j,k) = xavetau12(j,k)/dble(ie-2-is-1+1)
          xavetau13(j,k) = xavetau13(j,k)/dble(ie-2-is-1+1)
          xaveuvtau(j,k) = xaveuvtau(j,k)/dble(ie-2-is-1+1)
          xaveuwtau(j,k) = xaveuwtau(j,k)/dble(ie-2-is-1+1)
        end do
        end do

        open(1180,file="xave-yp-upurmsvrms.txt", form="formatted")
        k=kzcenter
        do j = js+1, je+1
          write(1180,9004) aveyplus(is+2,j,k),                          &
                           xaveUplus(j,k),                              &
                           xaveurms(j,k),                           &
                           xavewrms(j,k)
        end do
        close(1180)
        open(1190,file="xave-yp-upvrms-uv.txt", form="formatted")
        do j = js+1, je+1
          write(1190,9004) aveypplus(is+2,j,k),                        &
                           xavevrms(j,k),                              &
                           -xaveuv(j,k),                               &
                           -xavetau12(j,k),                            &
                           -xaveuvtau(j,k)
        end do
        close(1190)
        j=jycenter
        open(1200,file="xave-zp-upurmsvrms.txt", form="formatted")
        do k = ks+1, ke+1
          write(1200,9004) avezplus(is+2,j,k),                          &
                           xaveUplus(j,k),                              &
                           xaveurms(j,k),                               &
                           xavevrms(j,k)
        end do
        close(1200)
        open(1210,file="xave-zp-upvrms-uv.txt", form="formatted")
        do k = ks+1, ke+1
          write(1210,9004) avezpplus(is+2,j,k),                        &
                           xavewrms(j,k),                              &
                           -xaveuw(j,k),                               &
                           -xavetau13(j,k),                            &
                           -xaveuwtau(j,k)
        end do
        close(1210)

        open(1300,file="aveu-v-w.txt", form="formatted")
        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+2
          write(1300,9004) aveuc(i,j,k),avevc(i,j,k)
        end do
        end do
        end do
        close(1300)

        open(16, file="ave-yp-upurmsvrms.txt", form="formatted")
        open(17, file="ave-yp-upvrms-uv.txt", form="formatted")
        open(18, file="ave-zp-upurmsvrms.txt", form="formatted")
        open(19, file="ave-zp-upvrms-uv.txt", form="formatted")
        open(115, file="Uxy.txt", form="formatted")
          k=kzcenter
          do j = js+1, je+1
            write(16,9004) aveyplus(is+2,j,k),                           &
                            aveUplus(is+2,j,k),                          &
                            aveurms(is+2,j,k),                           &
                            avewrms(is+2,j,k),                           &
                            aveyplus(ie,j,k),                            &
                            aveUplus(ie,j,k),                            &
                            !aveurms(ie,j,k),                             &
                            !avewrms(ie,j,k)
                            aveVplus(ie,j,k),                            &
                            aveWplus(ie,j,k)
            write(17,9004) aveypplus(is+2,j,k),                          &
                           avevrms(is+2,j,k),                            &
                           -aveuv(is+2,j,k),                             &
                           -avetau12(is+2,j,k),                          &
                           -aveuvtau(is+2,j,k),                          &
                           aveypplus(ie,j,k),                            &
                           avevrms(ie,j,k),                              &
                           -aveuv(ie,j,k),                               &
                           -avetau12(ie,j,k),                            &
                           -aveuvtau(ie,j,k)
            write(115,9004) aveypplus(is+2,j,k),                         &
                            aveUplus2D(3,j),                             &
                            aveypplus(ie,j,k),                           &
                            aveUplus2D(ie,j)
          end do
          j=jycenter
          do k = ks+1, ke+1
            write(18,9004)  avezplus(is+2,j,k),                          &
                            aveUplus(is+2,j,k),                          &
                            aveurms(is+2,j,k),                           &
                            avevrms(is+2,j,k),                           &
                            avezplus(ie,j,k),                            &
                            aveUplus(ie,j,k),                            &
                            !aveurms(ie,j,k),                             &
                            !avevrms(ie,j,k)                             
                            aveVplus(ie,j,k),                            &
                            aveWplus(ie,j,k)                             
            write(19,9004)  avezpplus(is+2,j,k),                         &
                            avewrms(is+2,j,k),                           &
                            -aveuw(is+2,j,k),                            &
                            -avetau13(is+2,j,k),                         &
                            -aveuwtau(is+2,j,k),                         &
                            avezpplus(ie,j,k),                           &
                            avewrms(ie,j,k),                             &
                            -aveuw(ie,j,k),                              &
                            -avetau13(ie,j,k),                           &
                            -aveuwtau(ie,j,k)
          end do
        close(16)
        close(17)
        close(18)
        close(19)
        close(115)

! return to sum values for next time average
        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+1
          aveyplus(i,j,k) = aveyplus(i,j,k)*dble(icnt)
          avezplus(i,j,k) = avezplus(i,j,k)*dble(icnt)
          aveUplus(i,j,k) = aveUplus(i,j,k)*dble(icnt)
          aveVplus(i,j,k) = aveVplus(i,j,k)*dble(icnt)
          aveWplus(i,j,k) = aveWplus(i,j,k)*dble(icnt)
          !aveurms(i,j,k) = aveurms(i,j,k)*dble(icnt)
          !avevrms(i,j,k) = avevrms(i,j,k)*dble(icnt)
          !avewrms(i,j,k) = avewrms(i,j,k)*dble(icnt)
          avesqu(i,j,k) = avesqu(i,j,k)*dble(icnt)
          avesqv(i,j,k) = avesqv(i,j,k)*dble(icnt)
          avesqw(i,j,k) = avesqw(i,j,k)*dble(icnt)
          aveuv(i,j,k)   = aveuv(i,j,k)*dble(icnt)
          aveuw(i,j,k)   = aveuw(i,j,k)*dble(icnt)
          avetau12(i,j,k) = avetau12(i,j,k)*dble(icnt)
          avetau13(i,j,k) = avetau13(i,j,k)*dble(icnt)
        end do
        end do
        end do

        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+2
          aveuc(i,j,k) = aveuc(i,j,k)*dble(icnt)
          avevc(i,j,k) = avevc(i,j,k)*dble(icnt)
          avewc(i,j,k) = avewc(i,j,k)*dble(icnt)
        end do
        end do
        end do

      end if

 8000 format(' ',1x,1pe14.7,6(2x,e14.7))
 8100 format(' ',a)
 9004 format(' ',1p41e16.7)

      return
      end



      subroutine tfilteruxc(tfu,fu)
! ======================================================================
!
!     purpose    :  get tilde-filtered scalar for uxc (2nd order)
!                   at the cell-center
!
!     CPU        :  pentium
!     date       :  August  11, 1999
!     programmer :  H. Kobayashi
!
! ----------------------------------------------------------------------
      use qt_duct
      use constant, only : nx, ny, nz
      real(8) :: fu(nx+3,ny+2,nz+2)
      real(8) :: tfu(nx+3,ny+2,nz+2)
      real(8) :: gm, dui, duj, duk

!: --- gm is a retio of test filter and grid one, gm = delta~^2/delta^2

      gm = 3.0D0/24.0D0

!: --- boundary condition for fu ---
!:  no fluctuation across the boundary
!   periodic for x
      do j = js+1, je+1
      do k = ks+1, ke+1
        fu(is,j,k)   = fu(ie+1,j,k)
        fu(ie+2,j,k) = fu(is+1,j,k)
        fu(ie+3,j,k) = fu(is+2,j,k)
      end do
      end do
      do i = is+1, ie+2
      do k = ks+1, ke+1
        fu(i,js,k) = fu(i,js+1,k)
        fu(i,je+2,k) = fu(i,je+1,k)
      end do
      end do
      do i = is+1, ie+2
      do j = js+1, je+1
        fu(i,j,ks)   = fu(i,j,ks+1)
        fu(i,j,ke+2) = fu(i,j,ke+1)
      end do
      end do


!!$OMP PARALLEL DO PRIVATE(j,k)
      do i = is+1, ie+2
      do j = js+1, je+1
      do k = ks+1, ke+1
        dui = fu(i-1,j,k)-2.0D0*fu(i,j,k)+fu(i+1,j,k)
        duj = ( (fu(i,j+1,k)-fu(i,j,k))/dyp(j+1) &
               -(fu(i,j,k)-fu(i,j-1,k))/dyp(j) ) &
              *dy(j)
        duk = ( (fu(i,j,k+1)-fu(i,j,k))/dzp(k+1) &
               -(fu(i,j,k)-fu(i,j,k-1))/dzp(k) ) &
              *dz(k)

        tfu(i,j,k) = fu(i,j,k) + gm*(dui+duj+duk)
      end do
      end do
      end do

!: --- boundary condition for tfu ---
!:  no slip on the wall boundary 
!:  and periodic for x

!!$OMP PARALLEL DO PRIVATE(k)
      do j = js+1, je+1
      do k = ks+1, ke+1
        tfu(is,j,k)   = tfu(ie+1,j,k)
        tfu(ie+2,j,k) = tfu(is+1,j,k)
        tfu(ie+3,j,k) = tfu(is+2,j,k)
      end do
      end do
      do i = is+1, ie+2
      do k = ks+1, ke+1
        tfu(i,js,k) = - tfu(i,js+1,k)
        tfu(i,je+2,k) = - tfu(i,je+1,k)
      end do
      end do
      do i = is+1, ie+2
      do j = js+1, je+1
        tfu(i,j,ks)   = - tfu(i,j,ks+1)
        tfu(i,j,ke+2) = - tfu(i,j,ke+1)
      end do
      end do

      return
      end



      subroutine tfiltertmp(tfu,fu)
! ======================================================================
!
!     purpose    :  get tilde-filtered scalar for uyc, uzc, tmp (2nd order)
!                   at the cell-center
!
!     CPU        :  pentium
!     date       :  August  11, 1999
!     programmer :  H. Kobayashi
!
! ----------------------------------------------------------------------
      use qt_duct
      use constant, only : nx, ny, nz
      real(8) :: fu(nx+2,ny+2,nz+2)
      real(8) :: tfu(nx+2,ny+2,nz+2)
      real(8) :: gm, dui, duj, duk

!: --- gm is a retio of test filter and grid one, gm = delta~^2/delta^2

      gm = 3.0D0/24.0D0

!: --- boundary condition for fu ---
!:  no fluctuation across the boundary
!   periodic for x
      do j = js+1, je+1
      do k = ks+1, ke+1
        fu(is,j,k)   = fu(ie+1,j,k)
        fu(ie+2,j,k) = fu(is+1,j,k)
        fu(ie+3,j,k) = fu(is+2,j,k)
      end do
      end do
      do i = is+1, ie+1
      do k = ks+1, ke+1
        fu(i,js,k) = fu(i,js+1,k)
        fu(i,je+2,k) = fu(i,je+1,k)
      end do
      end do
      do i = is+1, ie+1
      do j = js+1, je+1
        fu(i,j,ks)   = fu(i,j,ks+1)
        fu(i,j,ke+2) = fu(i,j,ke+1)
      end do
      end do


!!$OMP PARALLEL DO PRIVATE(j,k)
      do i = is+1, ie+1
      do j = js+1, je+1
      do k = ks+1, ke+1
        dui = fu(i-1,j,k)-2.0D0*fu(i,j,k)+fu(i+1,j,k)
        duj = ( (fu(i,j+1,k)-fu(i,j,k))/dyp(j+1) &
               -(fu(i,j,k)-fu(i,j-1,k))/dyp(j) ) &
              *dy(j)
        duk = ( (fu(i,j,k+1)-fu(i,j,k))/dzp(k+1) &
               -(fu(i,j,k)-fu(i,j,k-1))/dzp(k) ) &
              *dz(k)

        tfu(i,j,k) = fu(i,j,k) + gm*(dui+duj+duk)
      end do
      end do
      end do

!: --- boundary condition for tfu ---
!:  no slip on the wall boundary 
!:  and periodic for x

!!$OMP PARALLEL DO PRIVATE(k)
      do j = js+1, je+1
      do k = ks+1, ke+1
        tfu(is,j,k)   = tfu(ie+1,j,k)
        tfu(ie+2,j,k) = tfu(is+1,j,k)
        tfu(ie+3,j,k) = tfu(is+2,j,k)
      end do
      end do
      do i = is+1, ie+1
      do k = ks+1, ke+1
        tfu(i,js,k) = - tfu(i,js+1,k)
        tfu(i,je+2,k) = - tfu(i,je+1,k)
      end do
      end do
      do i = is+1, ie+1
      do j = js+1, je+1
        tfu(i,j,ks)   = - tfu(i,j,ks+1)
        tfu(i,j,ke+2) = - tfu(i,j,ke+1)
      end do
      end do

      return
      end



      subroutine viscosity
! --------------------------------------------------------------------
!     get dynamic viscosity
!     get ( nu, nup1, nup2, nup3 )
! --------------------------------------------------------------------
      use qt_duct

!=== x-y and x-z solid boundaries ===
    if( iwall.eq.1 ) then

!: non-turbulent
!      do i = 2, nx+1
!      do j = js+1, ny+1
!      do k = 2, nz+1
!       nu(i,j,k) = nu0
!      end do
!      end do
!      end do
!
!: turbulence
! if iSGS=0  then, no SGS viscosity
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
       nu(i,j,k) = nu0 + iSGS*nuturc(i,j,k)
      end do
      end do
      end do
! periodic boundary
      do k = ks+1, ke+1
      do j = js+1, je+1
       nu(is,j,k) = nu(ie+1,j,k)
      end do
      end do

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+2, je+1
      do i = is+1, ie+1
        nup1(i,j,k) = c1f2                                           &
                    * ( dy(j-1) * ( nu(i,j,k)   + nu(i-1,j,k) )      &
                      + dy(j)   * ( nu(i,j-1,k) + nu(i-1,j-1,k) )    &
                      ) / ( dy(j) + dy(j-1) )
      end do
      end do
      end do
! periodic boundary
!!$OMP PARALLEL DO PRIVATE(j)
      do k = ks+1, ke+1
      do j = js+2, je+1
        nup1(is,j,k)   = nup1(ie+1,j,k)
        nup1(ie+2,j,k) = nup1(is+1,j,k)
      end do
      end do
!!$OMP PARALLEL DO PRIVATE(i)
      do k = ks+1, ke+1
      do i = is, ie+2
        nup1(i,js+1,k)    = nu0
        nup1(i,je+2,k) = nu0
      end do
      end do

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+2, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
        nup2(i,j,k) = c1f2                                           &
                    * (                                              &
                        dz(k-1) * ( nu(i,j,k) + nu(i-1,j,k) )        &
                      + dz(k) * ( nu(i,j,k-1) + nu(i-1,j,k-1) )      &
                      ) / ( dz(k) + dz(k-1) )
      end do
      end do
      end do
! periodic boundary
!!$OMP PARALLEL DO PRIVATE(j)
      do k = ks+2, ke+1
      do j = js+1, je+1
        nup2(is,j,k)   = nup2(ie+1,j,k)
        nup2(ie+2,j,k) = nup2(is+1,j,k)
      end do
      end do
!!$OMP PARALLEL DO PRIVATE(j)
      do i = is, ie+2
      do j = js+1, je+1
        nup2(i,j,ks+1) = nu0
        nup2(i,j,ke+2) = nu0
      end do
      end do

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+2, ke+1
      do j = js+2, je+1
      do i = is, ie+1
        nup3(i,j,k) = ( dz(k-1) * ( dy(j-1)*nu(i,j,k)                &
                                  + dy(j)*nu(i,j-1,k) )              &
                                  / ( dy(j) + dy(j-1) )              &
                      + dz(k) * ( dy(j-1)*nu(i,j,k-1)                &
                                + dy(j)*nu(i,j-1,k-1) )              &
                                / ( dy(j) + dy(j-1) )                &
                      ) / ( dz(k) + dz(k-1) )
      end do
      end do
      end do
!!$OMP PARALLEL DO PRIVATE(k)
      do i = is, ie+1
      do k = ks+1, ke+2
        nup3(i,js+1,k)    = nu0
        nup3(i,je+2,k) = nu0
      end do
      end do
!!$OMP PARALLEL DO PRIVATE(j)
      do i = is, ie+1
      do j = js+1, je+2
        nup3(i,j,ks+1) = nu0
        nup3(i,j,ke+2) = nu0
      end do
      end do

!=== periodic boundaries ===
    else

!: non-turbulent
!      do i = 2, nx+1
!      do j = js+1, ny+1
!      do k = 2, nz+1
!       nu(i,j,k) = nu0
!      end do
!      end do
!      end do
!
!: turbulence
! if iSGS=0  then, no SGS viscosity
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
       nu(i,j,k) = nu0 + iSGS*nuturc(i,j,k)
      end do
      end do
      end do
! periodic boundary
      do k = ks+1, ke+1
      do j = js+1, je+1
       nu(is,j,k) = nu(ie+1,j,k)
      end do
      end do
      do k = ks+1, ke+1
      do i = is+1, ie+1
       nu(i,js,k) = nu(i,je+1,k)
      end do
      end do
      do j = js+1, je+1
      do i = is+1, ie+1
       nu(i,j,ks) = nu(i,j,ke+1)
      end do
      end do

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
        nup1(i,j,k) = c1f2                                           &
                    * ( dy(j-1) * ( nu(i,j,k)   + nu(i-1,j,k) )      &
                      + dy(j)   * ( nu(i,j-1,k) + nu(i-1,j-1,k) )    &
                      ) / ( dy(j) + dy(j-1) )
      end do
      end do
      end do
! periodic boundary
!!$OMP PARALLEL DO PRIVATE(j)
      do k = ks+1, ke+1
      do j = js+1, je+1
        nup1(is,j,k)   = nup1(ie+1,j,k)
        nup1(ie+2,j,k) = nup1(is+1,j,k)
      end do
      end do
!!$OMP PARALLEL DO PRIVATE(i)
      do k = ks+1, ke+1
      do i = is+1, ie+1
        nup1(i,js,k)   = nup1(i,je+1,k)
        nup1(i,je+2,k) = nup1(i,js+1,k)
      end do
      end do
!!$OMP PARALLEL DO PRIVATE(i)
      do j = js+1, je+1
      do i = is+1, ie+1
        nup1(i,j,ks)   = nup1(i,j,ke+1)
      end do
      end do

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
        nup2(i,j,k) = c1f2                                           &
                    * (                                              &
                        dz(k-1) * ( nu(i,j,k) + nu(i-1,j,k) )        &
                      + dz(k) * ( nu(i,j,k-1) + nu(i-1,j,k-1) )      &
                      ) / ( dz(k) + dz(k-1) )
      end do
      end do
      end do
! periodic boundary
!!$OMP PARALLEL DO PRIVATE(j)
      do k = ks+1, ke+1
      do j = js+1, je+1
        nup2(is,j,k)   = nup2(ie+1,j,k)
        nup2(ie+2,j,k) = nup2(is+1,j,k)
      end do
      end do
!!$OMP PARALLEL DO PRIVATE(i)
      do j = js+1, je+1
      do i = is+1, ie+1
        nup2(i,j,ks)   = nup2(i,j,ke+1)
        nup2(i,j,ke+2) = nup2(i,j,ks+1)
      end do
      end do
!!$OMP PARALLEL DO PRIVATE(i)
      do k = ks+1, ke+1
      do i = is+1, ie+1
        nup2(i,js,k)   = nup2(i,je+1,k)
      end do
      end do

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
        nup3(i,j,k) = ( dz(k-1) * ( dy(j-1)*nu(i,j,k)                &
                                  + dy(j)*nu(i,j-1,k) )              &
                                  / ( dy(j) + dy(j-1) )              &
                      + dz(k) * ( dy(j-1)*nu(i,j,k-1)                &
                                + dy(j)*nu(i,j-1,k-1) )              &
                                / ( dy(j) + dy(j-1) )                &
                      ) / ( dz(k) + dz(k-1) )
      end do
      end do
      end do
!!$OMP PARALLEL DO PRIVATE(i)
      do k = ks+1, ke+1
      do i = is+1, ie+1
        nup3(i,js,k)   = nup3(i,je+1,k)
        nup3(i,je+2,k) = nup3(i,js+1,k)
      end do
      end do
!!$OMP PARALLEL DO PRIVATE(i)
      do j = js+1, je+1
      do i = is+1, ie+1
        nup3(i,j,ks)   = nup3(i,j,ke+1)
        nup3(i,j,ke+2) = nup3(i,j,ks+1)
      end do
      end do
!!$OMP PARALLEL DO PRIVATE(j)
      do k = ks+1, ke+1
      do j = js+1, je+1
        nup3(is,j,k)   = nup3(ie+1,j,k)
      end do
      end do

!=== end if of boudary cond. ===
    end if

      return
      end



      subroutine setpoisson
! --------------------------------------------------------------------
!     set pressure boundary condition
! --------------------------------------------------------------------
      use qt_duct

      double precision :: SS, eps

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = nzprs1, nzprs2
      do j = nyprs1, nyprs2
      do i = nxprs1, nxprs2
       jxyzprs(i,j,k) = (k-nzprs1)*nxprs*nyprs                     &
                      + (j-nyprs1)*nxprs + i - nxprs1 + 1
       jxprs(jxyzprs(i,j,k)) = i
       jyprs(jxyzprs(i,j,k)) = j
       jzprs(jxyzprs(i,j,k)) = k
      end do
      end do
      end do

      do i = nnprs1, nnprs2
       AA(i,1) = c0
       AA(i,2) = c0
       AA(i,3) = c0
       AA(i,4) = c1
       AA(i,5) = c0
       AA(i,6) = c0
       AA(i,7) = c0
       AA(i,8) = c0
       AA(i,9) = c0
       AA(i,10) = c0
       AA(i,11) = c0
       AA(i,12) = c0
       AA(i,13) = c0
       AD(i)   = c0
       AA4(i)  = c1
      end do

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
        AA(jxyzprs(i,j,k),1) = c1 / dx / dx
        AA(jxyzprs(i,j,k),2) = c1 / dyp(j) / dy(j)
        AA(jxyzprs(i,j,k),3) = c1 / dzp(k) / dz(k)
        AA(jxyzprs(i,j,k),5) = c1 / dzp(k+1) / dz(k)
        AA(jxyzprs(i,j,k),6) = c1 / dyp(j+1) / dy(j)
        AA(jxyzprs(i,j,k),7) = c1 / dx / dx
!ko        AA(jxyzprs(i,j,k),4) = -AA(jxyzprs(i,j,k),1)             &
        AA4(jxyzprs(i,j,k))  = -AA(jxyzprs(i,j,k),1)             &
                               -AA(jxyzprs(i,j,k),2)             &
                               -AA(jxyzprs(i,j,k),3)             &
                               -AA(jxyzprs(i,j,k),5)             &
                               -AA(jxyzprs(i,j,k),6)             &
                               -AA(jxyzprs(i,j,k),7)
      end do
      end do
      end do
      ! renormalization
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
        AA(jxyzprs(i,j,k),1) = AA(jxyzprs(i,j,k),1)/AA4(jxyzprs(i,j,k))
        AA(jxyzprs(i,j,k),2) = AA(jxyzprs(i,j,k),2)/AA4(jxyzprs(i,j,k))
        AA(jxyzprs(i,j,k),3) = AA(jxyzprs(i,j,k),3)/AA4(jxyzprs(i,j,k))
        AA(jxyzprs(i,j,k),5) = AA(jxyzprs(i,j,k),5)/AA4(jxyzprs(i,j,k))
        AA(jxyzprs(i,j,k),6) = AA(jxyzprs(i,j,k),6)/AA4(jxyzprs(i,j,k))
        AA(jxyzprs(i,j,k),7) = AA(jxyzprs(i,j,k),7)/AA4(jxyzprs(i,j,k))
        AA(jxyzprs(i,j,k),4) = c1
      end do
      end do
      end do

!Y      do k = ks, ke+2
!Y      do j = js, je+2
      do k = ks+1, ke+1
      do j = js+1, je+1
! periodic condition at i=is
        AA(jxyzprs(is,j,k),8) = -c1
        AA(jxyzprs(is,j,k),4) = c1
! periodic condition at i=ie+2
        AA(jxyzprs(ie+2,j,k),9) = -c1
        AA(jxyzprs(ie+2,j,k),4) = c1
      end do
      end do
!!$OMP PARALLEL DO PRIVATE(i)
!Y      do k = ks, ke+2
!Y      do i = is, ie+2
      do k = ks+1, ke+1
      do i = is+1, ie+1
!: y - Lower Wall boundary
        AA(jxyzprs(i,js,k),10) = -c1
        AA(jxyzprs(i,js,k),4) = c1
!: y - Upper Wall boundary
!Y        AA(jxyzprs(i,je+2,k),11) =  c1
!Y        AA(jxyzprs(i,je+2,k),2) = -c1
        AA(jxyzprs(i,je+2,k),11) = -c1
        AA(jxyzprs(i,je+2,k),4) = c1
      end do
      end do
!!$OMP PARALLEL DO PRIVATE(i)
!Y      do j = js, je+2
!Y      do i = is, ie+2
      do j = js+1, je+1
      do i = is+1, ie+1
!: z - Lower Wall boundary
        AA(jxyzprs(i,j,ks),4) =  c1
        AA(jxyzprs(i,j,ks),12) = -c1
!: z - Upper Wall boundary
        AA(jxyzprs(i,j,ke+2),4) =  c1
        AA(jxyzprs(i,j,ke+2),13) = -c1
      end do
      end do
!: x-y-z corner boundary
      !do i = is, ie+2
      !  AA(jxyzprs(i,js,ks),4)     = c1
      !  AA(jxyzprs(i,je+2,ks),4)   = c1
      !  AA(jxyzprs(i,js,ke+2),4)   = c1
      !  AA(jxyzprs(i,je+2,ke+2),4) = c1
      !end do

      eps = 1.0D-1

      do i = 1, nxyzprs
       SS = AA(i,4)                                             &
          - AA(i,1)*AA(i-1,7)          *AD(i-1)                 &
          - AA(i,2)*AA(i-nxprs,6)      *AD(i-nxprs)             &
          - AA(i,3)*AA(i-nxprs*nyprs,5)*AD(i-nxprs*nyprs)       &
          - AA(i,9)*AA(i-nxprs+2,8)    *AD(i-nxprs+2) &
          - AA(i,11)*AA(i-nxprs*(nyprs-2),10)    *AD(i-nxprs*(nyprs-2)) &
          - AA(i,13)*AA(i-nxprs*nyprs*(nzprs-2),12)    *AD(i-nxprs*nyprs*(nzprs-2))
       if( abs(SS/AA(i,4)).lt.eps) then
         AD(i) = 1.0D+0 / ( eps * AA(i,4) )
       else
         AD(i) = 1.0D+0 / SS
       end if
      end do

      return
      end



      subroutine poisson
! --------------------------------------------------------------------
!     get assumed pressure Pg2 ( solve poisson equation )
!     get pressure Pg1, velocity Ux1,Uy1,Uz1
! --------------------------------------------------------------------
      use qt_duct

      double precision,dimension(nnprs1:nnprs2)  :: BB
      double precision,dimension(nnprs1:nnprs2)  :: PP

      double precision            :: itr, pref
      integer                     :: ierr, icount
      integer,          parameter :: imax = 500 
!      double precision, parameter :: eps = 1.0D-1
!      double precision, parameter :: eps = 5.0D-2 ! default
      double precision, parameter :: eps = 1.0D-3 ! default

      integer, parameter          :: ja5 = nxprs * nyprs
      integer, parameter          :: ja6 = nxprs
      integer, parameter          :: ja7 = 1
      integer, parameter          :: ja8 = nxprs - 2
      integer, parameter          :: ja10 = nxprs*(nyprs-2)
      integer, parameter          :: ja12 = nxprs*nyprs*(nzprs-2)

      integer                     :: nk

!      double precision,dimension(nnprs1:nnprs2)  :: P1

! --- solve poisson eq for pressure by using FFT ---

      if( ipFFT.eq.1 .or. ipFFT.eq.2 ) then

        do i = nnprs1, nnprs2
         PP(i) = c0
        end do

        call poifft(PP)

! periodic boundary condition for PP
        do k = ks+1, ke+1
        do j = js+1, je+1
          PP(jxyzprs(is,j,k))   = PP(jxyzprs(ie+1,j,k))
          PP(jxyzprs(ie+2,j,k)) = PP(jxyzprs(is+1,j,k))
        end do
        end do
        do k = ks+1, ke+1
        do i = is+1, ie+1
          PP(jxyzprs(i,js,k))   = PP(jxyzprs(i,je+1,k))
          PP(jxyzprs(i,je+2,k)) = PP(jxyzprs(i,js+1,k))
        end do
        end do
        do j = js+1, je+1
        do i = is+1, ie+1
          PP(jxyzprs(i,j,ks))   = PP(jxyzprs(i,j,ke+1))
          PP(jxyzprs(i,j,ke+2)) = PP(jxyzprs(i,j,ks+1))
        end do
        end do

      end if

! --- solve poisson eq for pressure by BiCGSTAB ---

      if( ipFFT.eq.0 .or. ipFFT.eq.2 ) then

        if( itime.eq.1 ) then
          write(*,*) 'Pg2 imax= ',imax, 'eps= ',eps
        end if

        do i = nnprs1, nnprs2
         BB(i) = c0
         PP(i) = c0
        end do

!!$OMP PARALLEL DO PRIVATE(i,j)
        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+1
         BB(jxyzprs(i,j,k)) = ro / dt *(                                &
                           ( ux2(i+1,j,k) - ux2(i,j,k) ) / dx           &
                         + ( uy2(i,j+1,k) - uy2(i,j,k) ) / dy(j)        &
                         + ( uz2(i,j,k+1) - uz2(i,j,k) ) / dz(k)        &
                                       ) / AA4(jxyzprs(i,j,k))
         PP(jxyzprs(i,j,k)) = Pg2(i,j,k)
        end do
        end do
        end do

        call BCGSTAB(AA, AD, BB, PP, nxyzprs, nnprs1, nnprs2,           &
                     ja5, ja6, ja7, ja8, ja10, ja12,                    &
                     eps, itr, imax, icount, ierr)

!            write(STDERR,*) ' [Prs] ', itime, ierr, icount, itr
        if(ierr.eq.0) then
          if( mod(itime,nintrvl).eq.0 ) then
            write(STDERR,*) ' [Prs] ', itime, ierr, icount, itr
          end if
        else
          write(STDERR,*) ' err [Prs] ', itime, ierr, icount, itr
        end if

      end if

!      if( mod(itime,nintrvl).eq.0 ) then
!        do i = is+1, ie+1
!         write(444,*) i, PP(jxyzprs(i,je/2+1,ke/2+1))
!        end do
!      end if

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks, ke+1
      do j = js, je+1
      do i = is, ie+2
       Pg2(i,j,k) = PP(jxyzprs(i,j,k))
      end do
      end do
      end do


!      do k = ks+1, ke+1
!      do j = js+1, je+1
!      do i = is+1, ie+1
!       P1(jxyzprs(i,j,k)) = AA(jxyzprs(i,j,k),4)*PP(jxyzprs(i,j,k))   &
!                 + AA(jxyzprs(i,j,k),1)*PP(jxyzprs(i-1,j,k)) &
!                 + AA(jxyzprs(i,j,k),2)*PP(jxyzprs(i,j-1,k)) &
!                 + AA(jxyzprs(i,j,k),3)*PP(jxyzprs(i,j,k-1)) &
!                 + AA(jxyzprs(i,j,k),5)*PP(jxyzprs(i,j,k+1)) &
!                 + AA(jxyzprs(i,j,k),6)*PP(jxyzprs(i,j+1,k)) &
!                 + AA(jxyzprs(i,j,k),7)*PP(jxyzprs(i+1,j,k))
!      end do
!      end do
!      end do

      !j=je/3
      !k=ke/3
      !do i = is, ie+2
      !  write(223,'(6e15.6)') x(i)+0.5D0*dx, bb(jxyzprs(i,j,j)), pp(jxyzprs(i,j,k)), &
      !   p1(jxyzprs(i,j,k)), pp(jxyzprs(i,j,k))/bb(jxyzprs(i,j,k)), &
      !   p1(jxyzprs(i,j,k))-bb(jxyzprs(i,j,k))
      !end do
      !stop

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks, ke+1
      do j = js, je+1
      do i = is+1, ie+2
       ux1(i,j,k) = ux2(i,j,k) - dt/dx/ro*( Pg2(i,j,k)-Pg2(i-1,j,k) )
      end do
      end do
      end do

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks, ke+1
      do j = js+1, je+1
      do i = is, ie+2
       uy1(i,j,k) = uy2(i,j,k) - dt / ( c1f2*( dy(j) + dy(j-1) ) )     &
                  / ro * ( Pg2(i,j,k) - Pg2(i,j-1,k) )
      end do
      end do
      end do

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js, je+1
      do i = is, ie+2
       uz1(i,j,k) = uz2(i,j,k) - dt / ( c1f2*( dz(k) + dz(k-1) ) )     &
                  / ro * ( Pg2(i,j,k) - Pg2(i,j,k-1) )
      end do
      end do
      end do

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks, ke+1
      do j = js, je+1
      do i = is, ie+2
       Pg1(i,j,k) = Pg1(i,j,k) + Pg2(i,j,k)
      end do
      end do
      end do

! When all boundaries for poisson eq. are Neumann condition,
! the solution Pg2 gives any numerical value.
! So Pg1(is+1,je+1,ks+1) is always forced to be zero
! in order to prevent Pg1 from diverging. 
      pref = Pg1(is+1,je+1,ks+1)
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks, ke+1
      do j = js, je+1
      do i = is, ie+2
        Pg1(i,j,k) = Pg1(i,j,k) - pref
      end do
      end do
      end do

      if( itime.eq.ntime ) then
        write(12,*) 'i, Pg2(i,jycenter,kzcenter),                      &
       Pg1(i,jycenter,kzcenter)'
        do i = is, ie+2
          write(12,*) i, Pg2(i,jycenter,kzcenter),                     &
                         Pg1(i,jycenter,kzcenter)
        end do
        write(13,*) 'VARIABLES="xp(i)","yp(j)","zp(k)","Pg2(i,j,k)"'
        write(13,*) 'ZONE I=',(ie+2)-(is+1)+1,',J=',je,',K=',ke
!        write(20,*) 'VARIABLES="xp(i)","yp(j)","zp(k)","Pg1(i,j,k)"'
!        write(20,*) 'ZONE I=',ie+1,',J=',je,',K=',ke
        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+2
          write(13,9000) x(i)+c1f2*dx, y(j)+c1f2*dy(j),                &
                         z(k)+c1f2*dz(k), Pg2(i,j,k)
        end do
        end do
        end do

      end if
 9000 format(' ',1x,1pe14.7,2x,e14.7,2x,e14.7,2x,e14.7)

      return
      end



      subroutine BCGSTAB(A, D, B, X, NN, N1, N2,                       &
                         JA5, JA6, JA7, JA8, JA10, JA12,               &
                         eps, itr, imax, icount, ierr)
! --------------------------------------------------------------------
      use qt_duct, only : nnprs1, nnprs2
      implicit none

      integer        :: nn, n1, n2
      integer        :: JA1, JA2, JA3, JA5, JA6, JA7, JA8, JA9, JA10, JA11, JA12, JA13

      ! intent in or out
      double precision,dimension(nnprs1:nnprs2, 13) :: A
      double precision,dimension(nnprs1:nnprs2)    :: B, X, D

      double precision,dimension(nnprs1:nnprs2)   :: X1, X2
      double precision,dimension(nnprs1:nnprs2)   :: r1, r2, v1, v2, p1, p2
      double precision,dimension(nnprs1:nnprs2)   :: r0, s, t, y, z
      double precision,dimension(nnprs1:nnprs2)   :: sy, sz
      double precision,dimension(nnprs1:nnprs2)    :: res
      double precision,dimension(nnprs1:nnprs2)    :: resres

      double precision                     :: eps, itr
      integer                              :: imax, ierr, icount

      double precision :: tss, tts

      double precision :: rho1, rho2,                                     &
                          omega1, omega2,                                 &
                          alpha, beta

      double precision :: NRMRHS, NRMres

      integer :: i, ii

      double precision, parameter :: c0 = 0.0D+0 
      double precision, parameter :: c1 = 1.0D+0 
      integer, parameter :: STDERR = 0 


      JA1 = -JA7
      JA2 = -JA6
      JA3 = -JA5
      JA9 = -JA8
      JA11 = -JA10
      JA13 = -JA12

      ierr = 0

      do i = n1, n2
       X1(i) = c0
       X2(i) = c0
       res(i) = c0
       resres(i) = c0

       r1(i) = c0
       r2(i) = c0
       v1(i) = c0
       v2(i) = c0
       p1(i) = c0
       p2(i) = c0

       r0(i) = c0
       s(i) = c0
       t(i) = c0
       y(i) = c0
       z(i) = c0

       sy(i) = c0
       sz(i) = c0

      end do

      tss = c0
      tts = c0

      rho2 = c0
      omega2 = c0
      beta = c0

      do i = 1, nn
       X1(i) = X(i)
      end do

      do i = 1, nn
       X2(i) = X(i)
       r0(i) = B(i) - A(i,1) * X1(i+JA1) - A(i,2) * X1(i+JA2)          &
                    - A(i,3) * X1(i+JA3) - A(i,4) * X1(i)              &
                    - A(i,5) * X1(i+JA5) - A(i,6) * X1(i+JA6)          &
                    - A(i,7) * X1(i+JA7)                               &
                    - A(i,8) * X1(i+JA8) - A(i,9) * X1(i+JA9)  &
                    - A(i,10) *X1(i+JA10) -A(i,11) *X1(i+JA11) &
                    - A(i,12) *X1(i+JA12) -A(i,13) *X1(i+JA13)
      end do

      rho1   = c1
      omega1 = c1
      alpha  = c1

      do i = 1, nn
       r1(i) = r0(i)
       v1(i) = c0
       p1(i) = c0
      end do

      NRMRHS = c0
      do i = 1, nn
       NRMRHS = NRMRHS + B(i)*B(i)
      end do

      if(NRMRHS.le.c0) then
       NRMRHS = c1
      else
       NRMRHS = sqrt(NRMRHS)
      endif
!
! ------- Iteration --------------------------------------------------
!
      do 1000 icount = 1, imax

       rho2 = c0
       do i = 1, nn
        rho2 = rho2 + r0(i) * r1(i)
       end do 

       if(rho1.eq.c0) then
         write(STDERR,*) '   SUBROUTINE BCGSTAB: rho1 = 0'
        ierr = 100
        go to 3000
       endif
       if(omega1.eq.c0) then
         write(STDERR,*) '   SUBROUTINE BCGSTAB: omega1 = 0'
        ierr = 200
        go to 3000
       endif

       beta = ( rho2 * alpha )/( rho1 * omega1 )

       do i = 1, nn
        p2(i) = r1(i) + beta*( p1(i) - omega1 * v1(i) )
       end do 

       do i = 1, nn
        sy(i) = D(i)*( p2(i) - A(i,1) * sy(i+JA1)                      &
                             - A(i,2) * sy(i+JA2)                      &
                             - A(i,3) * sy(i+JA3)                      &
                             - A(i,9) * sy(i+JA9)  &
                             - A(i,11)* sy(i+JA11)  &
                             - A(i,13)* sy(i+JA13) )
       end do

       do i = nn, 1, -1
        y(i) = sy(i) - D(i)*(  A(i,5) * y(i+JA5)                       &
                             + A(i,6) * y(i+JA6)                       &
                             + A(i,7) * y(i+JA7)                       &
                             + A(i,8) * y(i+JA8)  &
                             + A(i,10)* y(i+JA10)  &
                             + A(i,12)* y(i+JA12) )
       end do

       do i = 1, nn
        v2(i) =  A(i,1) * y(i+JA1) + A(i,2) * y(i+JA2)                 &
               + A(i,3) * y(i+JA3) + A(i,4) * y(i)                     &
               + A(i,5) * y(i+JA5) + A(i,6) * y(i+JA6)                 &
               + A(i,7) * y(i+JA7)                                     &
               + A(i,8) * y(i+JA8) + A(i,9) * y(i+JA9) &
               + A(i,10) * y(i+JA10) + A(i,11) * y(i+JA11) &
               + A(i,12) * y(i+JA12) + A(i,13) * y(i+JA13) 
       end do

       alpha = c0
       do i = 1, nn
        alpha = alpha + r0(i) * v2(i)
       end do

       if(alpha.eq.c0) then
         write(STDERR,*) '     SUBROUTINE BCGSTAB: alpha = 0'
        ierr = 300
        go to 3000
       else
        alpha = rho2 / alpha
       endif

       do i = 1, nn
        s(i) = r1(i) - alpha * v2(i)
       end do

       do i = 1, nn
        sz(i) = D(i)*( s(i) - A(i,1) * sz(i+JA1)                       &
                            - A(i,2) * sz(i+JA2)                       &
                            - A(i,3) * sz(i+JA3)                       &
                            - A(i,9) * sz(i+JA9)  &
                            - A(i,11)* sz(i+JA11) &
                            - A(i,13)* sz(i+JA13) )
       end do

       do i = nn, 1, -1
        z(i) = sz(i) - D(i)*(  A(i,5) * z(i+JA5)                       &
                             + A(i,6) * z(i+JA6)                       &
                             + A(i,7) * z(i+JA7)                       &
                             + A(i,8) * z(i+JA8)  &
                             + A(i,10)* z(i+JA10) &
                             + A(i,12)* z(i+JA12) )
       end do

       do i = 1, nn
        t(i) =  A(i,1) * z(i+JA1) + A(i,2) * z(i+JA2)                  &
              + A(i,3) * z(i+JA3) + A(i,4) * z(i)                      &
              + A(i,5) * z(i+JA5) + A(i,6) * z(i+JA6)                  &
              + A(i,7) * z(i+JA7)                                      &
              + A(i,8) * z(i+JA8) + A(i,9) * z(i+JA9) &
              + A(i,10) * z(i+JA10) + A(i,11) * z(i+JA11) &
              + A(i,12) * z(i+JA12) + A(i,13) * z(i+JA13)
       end do

      tss = c0
      tts = c0
      do i = 1, nn
       tss = tss + t(i) * s(i)
       tts = tts + t(i) * t(i)
      end do

      if(tts.eq.c0) then
       write(STDERR,*) '     SUBROUTINE BCGSTAB: tts = 0'
       ierr = 400
       go to 3000 
      else
       omega2 = tss / tts
      endif

      do i = 1, nn
       X2(i) = X1(i) + alpha*y(i) + omega2*z(i)
      end do

       do i = 1, nn
        res(i) = B(i) - A(i,1) * X2(i+JA1) - A(i,2) * X2(i+JA2)        &
                      - A(i,3) * X2(i+JA3) - A(i,4) * X2(i)            &
                      - A(i,5) * X2(i+JA5) - A(i,6) * X2(i+JA6)        &
                      - A(i,7) * X2(i+JA7)                             &
                      - A(i,8) * X2(i+JA8) - A(i,9) * X2(i+JA9) &
                      - A(i,10) * X2(i+JA10) - A(i,11) * X2(i+JA11) &
                      - A(i,12) * X2(i+JA12) - A(i,13) * X2(i+JA13)
       end do

       NRMres = c0
       do i = 1, nn
        NRMres = NRMres + res(i) * res(i)
       end do

       NRMres = sqrt(NRMres)
       itr = NRMres / NRMRHS

!ko1
!ko1       write(111,*) icount, itr
!ko1
       if(itr.lt.eps) then
        ierr = 0
        go to 2000
       endif

       do i = 1, nn
        r2(i) = s(i) - omega2 * t(i)
       end do

       do i = 1, nn
        X1(i) = X2(i)
        p1(i) = p2(i)
        v1(i) = v2(i)
        r1(i) = r2(i)
       end do

       rho1   = rho2
       omega1 = omega2

 1000 continue

      ierr = 1

 2000 continue

      do i = n1, n2
       X(i) = X2(i)
      end do

 3000 continue

    end



      subroutine poifft(PF)
! ======================================================================
!
!     purpose    :  routine for solving poisson eq using FFT method
!
!     CPU        :  pentium
!     date       :  August  11, 1999
!     programmer :  H. Kobayashi
!
! ----------------------------------------------------------------------
      use qt_duct
      integer :: im, ip, jm, jp, km, kp, nk
      double precision :: dkx, dky, dkz, pref
      double precision :: ak, pres, resp, resr, dpdxx, dpdyy, dpdzz
      double precision :: s(ie,je,ke), pp(ie,je,ke)
      double precision,dimension(nnprs1:nnprs2)  :: PF


! --- for FFTW -----------------------------------------------
      complex(8) :: cpp(ie/2+1,je,ke)
      integer :: planfp(8),planbp(8)
      common /blkpln2/ planfp, planbp

! FFTW3を呼び出すのに必要なヘッダーファイルを include する
      include 'fftw3.f'

! --- for OpenMP ---------------------------------------------
      integer omp_get_num_procs
      integer omp_get_thread_num
      integer omp_get_max_threads
      integer ireturn, nthreads
      common /blkomp/ ireturn, nthreads

      if( itime.eq.1 ) then
        print *, "available thread number ", omp_get_num_procs()
!$OMP parallel
        print *, "num ", omp_get_thread_num()
!$OMP end parallel
! omp_getmax_threds is the number defined by setenv
        print *, "maxnum ", omp_get_max_threads()
        nthreads = omp_get_max_threads()

        call dfftw_init_threads(ireturn)
        call dfftw_plan_with_nthreads(nthreads)
      end if

! --- get source term ----

!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
        s(i-1,j-1,k-1) = ro / dt *(                    &
               ( ux2(i+1,j,k) - ux2(i,j,k) ) / dx      &
             + ( uy2(i,j+1,k) - uy2(i,j,k) ) / dy(j)   &
             + ( uz2(i,j,k+1) - uz2(i,j,k) ) / dz(k)   &
                           ) / AA4(jxyzprs(i,j,k))
!        nk = 2
!        s(i-1,j-1,k-1) = -sin((i-2)*nk*2.0D0*pi/dble(ie))      &
!                 * sin((j-2)*nk*2.0D0*pi/dble(je))             &
!                 * sin((k-2)*nk*2.0D0*pi/dble(ke))
!        s(i-1,j-1,k-1) = s(i-1,j-1,k-1)/AA4(jxyzprs(i,j,k))
      end do
      end do
      end do

! FFTW3 を呼び出してフーリエ変換を行う
! 1) plan を作成する
      if( itime.eq.1 ) then
        call dfftw_plan_dft_r2c_3d(planfp, ie, je, ke, s, cpp, FFTW_ESTIMATE)
        call dfftw_plan_dft_c2r_3d(planbp, ie, je, ke, cpp,pp, FFTW_ESTIMATE)
      end if

! 2) FFT を実行する
      call dfftw_execute_dft_r2c(planfp, s, cpp)

!$OMP PARALLEL DO PRIVATE(i,j)
      do k=ks, ke
      do j=js, je
!D      do i=is, ie
      do i=is, ie/2+1
        dkx = 2.0D0*pi*dx/lx
        dky = 2.0D0*pi*dy(j)/ly
        dkz = 2.0D0*pi*dz(k)/lz
        if( mod((i-1),ie).eq.0 .and. mod((j-1),je).eq.0 &
           .and. mod((k-1),ke).eq.0 ) then
          cpp(i,j,k) = (0.0D0,0.0D0)
        else
          ak = -2.0D0 *(1.0D0-cos((i-1)*dkx))/ dx/dx       &
               -2.0D0 *(1.0D0-cos((j-1)*dky))/ dy(j)/dy(j) &
               -2.0D0 *(1.0D0-cos((k-1)*dkz))/ dz(k)/dz(k)
          ak = ak / AA4(jxyzprs(i+1,j+1,k+1))
          cpp(i,j,k) = cpp(i,j,k)/ak
        end if
       end do
       end do
       end do

!     here would be any processing to be done in Fourier space

! 2) FFT 逆変換を実行する
      call dfftw_execute_dft_c2r(planbp, cpp, pp)

!$OMP PARALLEL DO PRIVATE(i,j)
      do k=ks, ke
      do j=js, je
      do i=is, ie
        pp(i,j,k) = pp(i,j,k)/dble(ie)/dble(je)/dble(ke)
      end do
      end do
      end do

!      do i=is, ie
!!D        write(444,*) i, pp(i,je/2,ke/2), -s(i,je/2,ke/2)*(dx**2/12/(nk*sin(pi/dble(ie)))**2)*AA4(jxyzprs(i+1,je/2+1,ke/2+1))
!        write(444,*) i, pp(i,je/2,ke/2), s(i,je/2,ke/2)
!      end do

      do i = nnprs1, nnprs2
       PF(i) = c0
      end do

!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
        PF(jxyzprs(i,j,k)) = pp(i-1,j-1,k-1)
      end do
      end do
      end do

! check the err of poisson eq.

      if( itime.eq.1 .or. mod(itime,nintrvl).eq.0 ) then
        resp = 0.0D0
        resr = 0.0D0
!$OMP PARALLEL DO PRIVATE(i,j), REDUCTION(+:resp,resr)
        do k=ks, ke
        do j=js, je
        do i=is, ie
          ip = mod(i,ie) + 1
          im = mod(i+ie-2,ie)+1
          jp = mod(j,je) + 1
          jm = mod(j+je-2,je)+1
          kp = mod(k,ke) + 1
          km = mod(k+ke-2,ke)+1

          dpdxx = ( pp(ip,j,k) - 2.0*pp(i,j,k) + pp(im,j,k) )/dx/dx
          dpdyy = ( pp(i,jp,k) - 2.0*pp(i,j,k) + pp(i,jm,k) )/dy(j)/dy(j)
          dpdzz = ( pp(i,j,kp) - 2.0*pp(i,j,k) + pp(i,j,km) )/dz(k)/dz(k)

          pres = (dpdxx + dpdyy + dpdzz)/AA4(jxyzprs(i+1,j+1,k+1)) - s(i,j,k)
          resp = resp + pres*pres
          resr = resr + s(i,j,k)**2
        end do
        end do
        end do
        resp = sqrt(resp)/sqrt(resr)
        write(STDERR,*) 'step ',itime, '    FFT ==> ( L2-RES =',resp,' )'
      end if


! 3) plan を破棄する
      if( itime.eq.ntime ) then
        call dfftw_destroy_plan(planfp)
        call dfftw_destroy_plan(planbp)
      end if

      return
      end



      subroutine setpoissonwall
! --------------------------------------------------------------------
!     set pressure boundary condition
! --------------------------------------------------------------------
      use qt_duct

      double precision :: SS, eps

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = nzprs1, nzprs2
      do j = nyprs1, nyprs2
      do i = nxprs1, nxprs2
       jxyzprs(i,j,k) = (k-nzprs1)*nxprs*nyprs                     &
                      + (j-nyprs1)*nxprs + i - nxprs1 + 1
       jxprs(jxyzprs(i,j,k)) = i
       jyprs(jxyzprs(i,j,k)) = j
       jzprs(jxyzprs(i,j,k)) = k
      end do
      end do
      end do

      do i = nnprs1, nnprs2
       AA(i,1) = c0
       AA(i,2) = c0
       AA(i,3) = c0
       AA(i,4) = c1
       AA(i,5) = c0
       AA(i,6) = c0
       AA(i,7) = c0
       AA(i,8) = c0
       AA(i,9) = c0
       AD(i)   = c0
       AA4(i)  = c1
      end do

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
        AA(jxyzprs(i,j,k),1) = c1 / dx / dx
        AA(jxyzprs(i,j,k),2) = c1 / dyp(j) / dy(j)
        AA(jxyzprs(i,j,k),3) = c1 / dzp(k) / dz(k)
        AA(jxyzprs(i,j,k),5) = c1 / dzp(k+1) / dz(k)
        AA(jxyzprs(i,j,k),6) = c1 / dyp(j+1) / dy(j)
        AA(jxyzprs(i,j,k),7) = c1 / dx / dx
!ko        AA(jxyzprs(i,j,k),4) = -AA(jxyzprs(i,j,k),1)             &
        AA4(jxyzprs(i,j,k))  = -AA(jxyzprs(i,j,k),1)             &
                               -AA(jxyzprs(i,j,k),2)             &
                               -AA(jxyzprs(i,j,k),3)             &
                               -AA(jxyzprs(i,j,k),5)             &
                               -AA(jxyzprs(i,j,k),6)             &
                               -AA(jxyzprs(i,j,k),7)
      end do
      end do
      end do
      ! renormalization
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
        AA(jxyzprs(i,j,k),1) = AA(jxyzprs(i,j,k),1)/AA4(jxyzprs(i,j,k))
        AA(jxyzprs(i,j,k),2) = AA(jxyzprs(i,j,k),2)/AA4(jxyzprs(i,j,k))
        AA(jxyzprs(i,j,k),3) = AA(jxyzprs(i,j,k),3)/AA4(jxyzprs(i,j,k))
        AA(jxyzprs(i,j,k),5) = AA(jxyzprs(i,j,k),5)/AA4(jxyzprs(i,j,k))
        AA(jxyzprs(i,j,k),6) = AA(jxyzprs(i,j,k),6)/AA4(jxyzprs(i,j,k))
        AA(jxyzprs(i,j,k),7) = AA(jxyzprs(i,j,k),7)/AA4(jxyzprs(i,j,k))
        AA(jxyzprs(i,j,k),4) = c1
      end do
      end do
      end do

      do k = ks+1, ke+1
      do j = js+1, je+1
! periodic condition at i=is
        AA(jxyzprs(is,j,k),8) = -c1
        AA(jxyzprs(is,j,k),4) = c1
! periodic condition at i=ie+2
        AA(jxyzprs(ie+2,j,k),9) = -c1
        AA(jxyzprs(ie+2,j,k),4) = c1
      end do
      end do
!!$OMP PARALLEL DO PRIVATE(i)
      do k = ks+1, ke+1
      do i = is, ie+2
!: y - Lower Wall boundary
        AA(jxyzprs(i,js,k),6) = -c1
        AA(jxyzprs(i,js,k),4) = c1
!: y - Upper Wall boundary
        AA(jxyzprs(i,je+2,k),4) =  c1
        AA(jxyzprs(i,je+2,k),2) = -c1
      end do
      end do
!!$OMP PARALLEL DO PRIVATE(i)
      do j = js+1, je+1
      do i = is, ie+2
!: z - Lower Wall boundary
        AA(jxyzprs(i,j,ks),4) =  c1
        AA(jxyzprs(i,j,ks),5) = -c1
!: z - Upper Wall boundary
        AA(jxyzprs(i,j,ke+2),4) =  c1
        AA(jxyzprs(i,j,ke+2),3) = -c1
      end do
      end do
!: x-y-z corner boundary
      do i = is, ie+2
        AA(jxyzprs(i,js,ks),4)     = c1
        AA(jxyzprs(i,je+2,ks),4)   = c1
        AA(jxyzprs(i,js,ke+2),4)   = c1
        AA(jxyzprs(i,je+2,ke+2),4) = c1
      end do

      eps = 1.0D-1

      do i = 1, nxyzprs
       SS = AA(i,4)                                             &
          - AA(i,1)*AA(i-1,7)          *AD(i-1)                 &
          - AA(i,2)*AA(i-nxprs,6)      *AD(i-nxprs)             &
          - AA(i,3)*AA(i-nxprs*nyprs,5)*AD(i-nxprs*nyprs)       &
          - AA(i,9)*AA(i-nxprs+2,8)    *AD(i-nxprs+2)
       if( abs(SS/AA(i,4)).lt.eps) then
         AD(i) = 1.0D+0 / ( eps * AA(i,4) )
       else
         AD(i) = 1.0D+0 / SS
       end if
      end do

      return
      end



      subroutine poissonwall
! --------------------------------------------------------------------
!     get assumed pressure Pg2 ( solve poisson equation )
!     get pressure Pg1, velocity Ux1,Uy1,Uz1
! --------------------------------------------------------------------
      use qt_duct

      double precision,dimension(nnprs1:nnprs2)  :: BB
      double precision,dimension(nnprs1:nnprs2)  :: PP

      double precision            :: itr, pref
      integer                     :: ierr, icount
      integer,          parameter :: imax = 500 
      double precision, parameter :: eps = 1.0D-1

      integer, parameter          :: ja5 = nxprs * nyprs
      integer, parameter          :: ja6 = nxprs
      integer, parameter          :: ja7 = 1
      integer, parameter          :: ja8 = nxprs - 2

      if( itime.eq.1 ) then
        write(*,*) 'Pg2 imax= ',imax, 'eps= ',eps
      end if

      do i = nnprs1, nnprs2
       BB(i) = c0
       PP(i) = c0
      end do

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
       BB(jxyzprs(i,j,k)) = ro / dt *(                                &
                         ( ux2(i+1,j,k) - ux2(i,j,k) ) / dx           &
                       + ( uy2(i,j+1,k) - uy2(i,j,k) ) / dy(j)        &
                       + ( uz2(i,j,k+1) - uz2(i,j,k) ) / dz(k)        &
                                     ) / AA4(jxyzprs(i,j,k))

       PP(jxyzprs(i,j,k)) = Pg2(i,j,k)
      end do
      end do
      end do

      call BCGSTABWALL(AA, AD, BB, PP, nxyzprs, nnprs1, nnprs2,       &
                       ja5, ja6, ja7, ja8,                            &
                       eps, itr, imax, icount, ierr)

      if(ierr.eq.0) then
        if( mod(itime,nintrvl).eq.0 ) then
          write(STDERR,*) ' [Prs] ', itime, ierr, icount, itr
        end if
      else
        write(STDERR,*) ' err [Prs] ', itime, ierr, icount, itr
      end if

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
       Pg2(i,j,k) = PP(jxyzprs(i,j,k))
      end do
      end do
      end do

! periodic boundary
      do k = ks+1, ke+1
      do j = js+1, je+1
       Pg2(is,j,k)   = Pg2(ie+1,j,k)
       Pg2(ie+2,j,k) = Pg2(is+1,j,k)
      end do
      end do


!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
       ux1(i,j,k) = ux2(i,j,k) - dt/dx/ro*( Pg2(i,j,k)-Pg2(i-1,j,k) )
      end do
      end do
      end do

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+2, je+1
      do i = is+1, ie+1
       uy1(i,j,k) = uy2(i,j,k) - dt / ( c1f2*( dy(j) + dy(j-1) ) )     &
                  / ro * ( Pg2(i,j,k) - Pg2(i,j-1,k) )
      end do
      end do
      end do

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+2, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
       uz1(i,j,k) = uz2(i,j,k) - dt / ( c1f2*( dz(k) + dz(k-1) ) )     &
                  / ro * ( Pg2(i,j,k) - Pg2(i,j,k-1) )
      end do
      end do
      end do

!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
       Pg1(i,j,k) = Pg1(i,j,k) + Pg2(i,j,k)
      end do
      end do
      end do

! When all boundaries for poisson eq. are Neumann condition,
! the solution Pg2 gives any numerical value.
! So Pg1(is+1,je+1,ks+1) is always forced to be zero
! in order to prevent Pg1 from diverging. 
      pref = Pg1(is+1,je+1,ks+1)
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
        Pg1(i,j,k) = Pg1(i,j,k) - pref
      end do
      end do
      end do

! periodic boundary
      do k = ks+1, ke+1
      do j = js+1, je+1
       Pg1(is,j,k)   = Pg1(ie+1,j,k)
       Pg1(ie+2,j,k) = Pg1(is+1,j,k)
      end do
      end do

      if( itime.eq.ntime ) then
        write(12,*) 'i, Pg2(i,jycenter,kzcenter),                      &
       Pg1(i,jycenter,kzcenter)'
        do i = is, ie+2
          write(12,*) i, Pg2(i,jycenter,kzcenter),                     &
                         Pg1(i,jycenter,kzcenter)
        end do
        write(13,*) 'VARIABLES="xp(i)","yp(j)","zp(k)","Pg2(i,j,k)"'
        write(13,*) 'ZONE I=',(ie+2)-(is+1)+1,',J=',je,',K=',ke
!        write(20,*) 'VARIABLES="xp(i)","yp(j)","zp(k)","Pg1(i,j,k)"'
!        write(20,*) 'ZONE I=',ie+1,',J=',je,',K=',ke
        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+2
          write(13,9000) x(i)+c1f2*dx, y(j)+c1f2*dy(j),                &
                         z(k)+c1f2*dz(k), Pg2(i,j,k)
        end do
        end do
        end do

      end if
 9000 format(' ',1x,1pe14.7,2x,e14.7,2x,e14.7,2x,e14.7)

      return
      end



      subroutine BCGSTABWALL(A, D, B, X, NN, N1, N2,                   &
                             JA5, JA6, JA7, JA8,                       &
                             eps, itr, imax, icount, ierr)
! --------------------------------------------------------------------
      implicit none

      integer        :: nn, n1, n2
      integer        :: JA1, JA2, JA3, JA5, JA6, JA7, JA8, JA9

      double precision,dimension(n1:n2, 9) :: A
      double precision,dimension(n1:n2)    :: B, X, D

      double precision                     :: eps, itr
      integer                              :: imax, ierr, icount

      double precision,dimension(n1:n2)    :: X1, X2

      double precision,dimension(n1:n2)    ::  r1, r2, v1, v2, p1, p2

      double precision,dimension(n1:n2)    ::  r0, s, t, y, z

      double precision,dimension(n1:n2)    :: sy, sz

      double precision :: tss, tts

      double precision :: rho1, rho2,                                     &
                          omega1, omega2,                                 &
                          alpha, beta

      double precision,dimension(n1:n2)    :: res
      double precision,dimension(n1:n2)    :: resres

      double precision :: NRMRHS, NRMres

      integer :: i, ii

      double precision, parameter :: c0 = 0.0D+0 
      double precision, parameter :: c1 = 1.0D+0 
      integer, parameter :: STDERR = 0 

      JA1 = -JA7
      JA2 = -JA6
      JA3 = -JA5
      JA9 = -JA8

      ierr = 0

      do i = n1, n2
       X1(i) = c0
       X2(i) = c0
       res(i) = c0
       resres(i) = c0

       r1(i) = c0
       r2(i) = c0
       v1(i) = c0
       v2(i) = c0
       p1(i) = c0
       p2(i) = c0

       r0(i) = c0
       s(i) = c0
       t(i) = c0
       y(i) = c0
       z(i) = c0

       sy(i) = c0
       sz(i) = c0

      end do

      tss = c0
      tts = c0

      rho2 = c0
      omega2 = c0
      beta = c0

      do i = 1, nn
       X1(i) = X(i)
      end do

      do i = 1, nn
       X2(i) = X(i)
       r0(i) = B(i) - A(i,1) * X1(i+JA1) - A(i,2) * X1(i+JA2)          &
                    - A(i,3) * X1(i+JA3) - A(i,4) * X1(i)              &
                    - A(i,5) * X1(i+JA5) - A(i,6) * X1(i+JA6)          &
                    - A(i,7) * X1(i+JA7)                               &
                    - A(i,8) * X1(i+JA8) - A(i,9) * X1(i+JA9)
      end do

      rho1   = c1
      omega1 = c1
      alpha  = c1

      do i = 1, nn
       r1(i) = r0(i)
       v1(i) = c0
       p1(i) = c0
      end do

      NRMRHS = c0
      do i = 1, nn
       NRMRHS = NRMRHS + B(i)*B(i)
      end do

      if(NRMRHS.le.c0) then
       NRMRHS = c1
      else
       NRMRHS = sqrt(NRMRHS)
      endif
!
! ------- Iteration --------------------------------------------------
!
      do 1000 icount = 1, imax

       rho2 = c0
       do i = 1, nn
        rho2 = rho2 + r0(i) * r1(i)
       end do 

       if(rho1.eq.c0) then
         write(STDERR,*) '   SUBROUTINE BCGSTAB: rho1 = 0'
        ierr = 100
        go to 3000
       endif
       if(omega1.eq.c0) then
         write(STDERR,*) '   SUBROUTINE BCGSTAB: omega1 = 0'
        ierr = 200
        go to 3000
       endif

       beta = ( rho2 * alpha )/( rho1 * omega1 )

       do i = 1, nn
        p2(i) = r1(i) + beta*( p1(i) - omega1 * v1(i) )
       end do 

       do i = 1, nn
        sy(i) = D(i)*( p2(i) - A(i,1) * sy(i+JA1)                      &
                             - A(i,2) * sy(i+JA2)                      &
                             - A(i,3) * sy(i+JA3)                      &
                             - A(i,9) * sy(i+JA9) )
       end do

       do i = nn, 1, -1
        y(i) = sy(i) - D(i)*(  A(i,5) * y(i+JA5)                       &
                             + A(i,6) * y(i+JA6)                       &
                             + A(i,7) * y(i+JA7)                       &
                             + A(i,8) * y(i+JA8) )
       end do

       do i = 1, nn
        v2(i) =  A(i,1) * y(i+JA1) + A(i,2) * y(i+JA2)                 &
               + A(i,3) * y(i+JA3) + A(i,4) * y(i)                     &
               + A(i,5) * y(i+JA5) + A(i,6) * y(i+JA6)                 &
               + A(i,7) * y(i+JA7)                                     &
               + A(i,8) * y(i+JA8) + A(i,9) * y(i+JA9)
       end do

       alpha = c0
       do i = 1, nn
        alpha = alpha + r0(i) * v2(i)
       end do

       if(alpha.eq.c0) then
         write(STDERR,*) '     SUBROUTINE BCGSTAB: alpha = 0'
        ierr = 300
        go to 3000
       else
        alpha = rho2 / alpha
       endif

       do i = 1, nn
        s(i) = r1(i) - alpha * v2(i)
       end do

       do i = 1, nn
        sz(i) = D(i)*( s(i) - A(i,1) * sz(i+JA1)                       &
                            - A(i,2) * sz(i+JA2)                       &
                            - A(i,3) * sz(i+JA3)                       &
                            - A(i,9) * sz(i+JA9) )
       end do

       do i = nn, 1, -1
        z(i) = sz(i) - D(i)*(  A(i,5) * z(i+JA5)                       &
                             + A(i,6) * z(i+JA6)                       &
                             + A(i,7) * z(i+JA7)                       &
                             + A(i,8) * z(i+JA8) )
       end do

       do i = 1, nn
        t(i) =  A(i,1) * z(i+JA1) + A(i,2) * z(i+JA2)                  &
              + A(i,3) * z(i+JA3) + A(i,4) * z(i)                      &
              + A(i,5) * z(i+JA5) + A(i,6) * z(i+JA6)                  &
              + A(i,7) * z(i+JA7)                                      &
              + A(i,8) * z(i+JA8) + A(i,9) * z(i+JA9)
       end do

      tss = c0
      tts = c0
      do i = 1, nn
       tss = tss + t(i) * s(i)
       tts = tts + t(i) * t(i)
      end do

      if(tts.eq.c0) then
       write(STDERR,*) '     SUBROUTINE BCGSTAB: tts = 0'
       ierr = 400
       go to 3000 
      else
       omega2 = tss / tts
      endif

      do i = 1, nn
       X2(i) = X1(i) + alpha*y(i) + omega2*z(i)
      end do

       do i = 1, nn
        res(i) = B(i) - A(i,1) * X2(i+JA1) - A(i,2) * X2(i+JA2)        &
                      - A(i,3) * X2(i+JA3) - A(i,4) * X2(i)            &
                      - A(i,5) * X2(i+JA5) - A(i,6) * X2(i+JA6)        &
                      - A(i,7) * X2(i+JA7)                             &
                      - A(i,8) * X2(i+JA8) - A(i,9) * X2(i+JA9)
       end do

       NRMres = c0
       do i = 1, nn
        NRMres = NRMres + res(i) * res(i)
       end do

       NRMres = sqrt(NRMres)
       itr = NRMres / NRMRHS

!ko1
!ko1       write(111,*) icount, itr
!ko1
       if(itr.lt.eps) then
        ierr = 0
        go to 2000
       endif

       do i = 1, nn
        r2(i) = s(i) - omega2 * t(i)
       end do

       do i = 1, nn
        X1(i) = X2(i)
        p1(i) = p2(i)
        v1(i) = v2(i)
        r1(i) = r2(i)
       end do

       rho1   = rho2
       omega1 = omega2

 1000 continue

      ierr = 1

 2000 continue

      do i = n1, n2
       X(i) = X2(i)
      end do

 3000 continue


      return
      end



    subroutine euler(fns,u_ave_in)
! --------------------------------------------------------------------
!     get assumed X,Y,Z direction velocity
! --------------------------------------------------------------------
      use double
      use qt_duct
      use constant, only : nx, ny, nz
      implicit none

      real(dp), intent(in)  ::  fns(3,nx+1,ny+1,nz+1)
      real(dp), intent(in)  ::  u_ave_in
      double precision :: Fxa, Fxb, Fxc, Fxd, Fxe, Fxf, Fxg, Fxh
      double precision :: Fya, Fyb, Fyc, Fyd, Fye, Fyf, Fyg, Fyh
      double precision :: Fza, Fzb, Fzc, Fzd, Fze, Fzf, Fzg, Fzh
      double precision :: visloss, Floss
      double precision,dimension(nx+1,ny+1,nz+1) :: Fxn
      double precision,dimension(nx+1,ny+1,nz+1) :: Fyn
      double precision,dimension(nx+1,ny+1,nz+1) :: Fzn
      common /AB2/  Fxn, Fyn, Fzn

      double precision :: auxy0, auxy1, auxz0, auxz1
      double precision :: intauxy0, intauxy1, intauxz0, intauxz1
      double precision :: exf, eyf, ezf
      integer   ::  io
      double precision   :: af(ny+1,nz+1)
      double precision   :: af_ave
      real(dp)        ::  abc_forcing(3,nx+1,ny+1,nz+1)
      real(dp),parameter    ::  aaa =  1.d0
      real(dp),parameter    ::  bbb = -1.d0
      real(dp),parameter    ::  ccc =  5.d0
!!      real(dp),parameter    ::  factor_abc = 2.d-2 ! kg /s^2 m^2 for ABC: make transition
!      real(dp),parameter    ::  factor_abc = 2.d-4 ! kg /s^2 m^2 for ABC: decay the amplitude
!      real(dp),parameter    ::  factor_abc = 2.d-3 ! kg /s^2 m^2 for ABC
!      real(dp),parameter    ::  factor_abc = 1.d-1 ! kg /s^2 m^2 for Goto & Yasuda
!      real(dp),parameter    ::  factor_abc = 1.d-2 ! kg /s^2 m^2
      real(dp),parameter    ::  factor_abc = 0.0d0 ! no ABC-force kg /s^2 m^2
      real(dp)      ::  xx, yy, zz  ! for abc flow

      visloss  = c0
      Floss    = c0

      if( itime.eq.1 ) write(*,*) "factor_abc = ", factor_abc

!: get external force to keep the flow rate
      intauxy0 = 0.0D0
      intauxy1 = 0.0D0
      do k = ks+1, ke+1
        auxy0 = 0.0D0
        auxy1 = 0.0D0
        do i = is+1, ie+1
          auxy0 = auxy0 + ux1(i,js+1,k)
          auxy1 = auxy1 + ux1(i,je+1,k)
        end do
        auxy0 = auxy0 / dble(ie-is+1) / (0.5D0*dy(js+1))
        auxy1 = - auxy1 / dble(ie-is+1) / (0.5D0*dy(je+1))
        intauxy0 = intauxy0 + auxy0 * dz(k)
        intauxy1 = intauxy1 + auxy1 * dz(k)
      end do

      intauxz0 = 0.0D0
      intauxz1 = 0.0D0
      do j = js+1, je+1
        auxz0 = 0.0D0
        auxz1 = 0.0D0
        do i = is+1, ie+1
          auxz0 = auxz0 + ux1(i,j,ks+1)
          auxz1 = auxz1 + ux1(i,j,ke+1)
        end do
        auxz0 = auxz0 / dble(ie-is+1) / (0.5D0*dz(ks+1))
        auxz1 = - auxz1 / dble(ie-is+1) / (0.5D0*dz(ke+1))
        intauxz0 = intauxz0 + auxz0 * dy(j)
        intauxz1 = intauxz1 + auxz1 * dy(j)
      end do

      ! get utau0, ret
      utau0 = sqrt(nu0/c4/lz*abs(intauxy0-intauxy1+intauxz0-intauxz1))
      ret = utau0*ly/nu0

      exf = 0.d0
      eyf = 0.d0
      ezf = 0.d0
      do k=ks+1,ke+1
      do j=js+1,je+1
      do i=is+1,ie+1
!        exf = exf + fns(i,j,k)*dx*dy(j)*dz(k)
        exf = exf + fns(1,i,j,k)*dx*dy(j)*dz(k)
        eyf = eyf + fns(2,i,j,k)*dx*dy(j)*dz(k)
        ezf = ezf + fns(3,i,j,k)*dx*dy(j)*dz(k)
      enddo
      enddo
      enddo
      exf = exf/(lx*ly*lz)
      eyf = eyf/(lx*ly*lz)
      ezf = ezf/(lx*ly*lz)

      ! Set ABC forcing
      ABC_forcing = 0.d0
      do k=1,nz+1
      do j=1,ny+1
      do i=1,nx+1
        xx = x(i) - u_ave_in*time0 ! move with the normal flow
        xx = mod(xx,lx)  ! translate into [0:lx]
        xx = xx   + c1f2*dx    - x(is+1) - lx2
        yy = y(j) + c1f2*dy(j) - y(js+1) - ly2
        zz = z(k) + c1f2*dz(k) - z(ks+1) - lz2
!        xx = xx/(lx/4)
!        xx = xx/(lx/2)
!        yy = yy/(ly/2)
!        zz = zz/(lz/2)
        xx = xx/(lx)
        yy = yy/(ly)
        zz = zz/(lz)
        ABC_forcing(1,i,j,k) = bbb*dcos(2*pi*yy) + ccc*dsin(2*pi*zz)
        ABC_forcing(2,i,j,k) = ccc*dcos(2*pi*zz) + aaa*dsin(2*pi*xx)
        ABC_forcing(3,i,j,k) = aaa*dcos(2*pi*xx) + bbb*dsin(2*pi*yy)
! --- from here for adding k=2
        ABC_forcing(1,i,j,k) = ABC_forcing(1,i,j,k) + bbb*dcos(2*pi*yy*2) + ccc*dsin(2*pi*zz*2)
        ABC_forcing(2,i,j,k) = ABC_forcing(2,i,j,k) + ccc*dcos(2*pi*zz*2) + aaa*dsin(2*pi*xx*2)
        ABC_forcing(3,i,j,k) = ABC_forcing(3,i,j,k) + aaa*dcos(2*pi*xx*2) + bbb*dsin(2*pi*yy*2)
! --- to here for adding k=2
!        ABC_forcing(1,i,j,k) =   bbb*dcos( 2*pi*(y(j)+c1f2*dy(j)-y(js+1)-ly2)/ly ) &
!                             & + ccc*dsin( 2*pi*(z(k)+c1f2*dz(k)-z(ks+1)-lz2)/lz )
!        ABC_forcing(2,i,j,k) =   ccc*dcos( 2*pi*(z(k)+c1f2*dz(k)-z(ks+1)-lz2)/lz ) &
!                             & + aaa*dsin( 2*pi*(x(i)+c1f2*dx-x(is+1)-lx2)/lx )
!        ABC_forcing(3,i,j,k) =   aaa*dcos( 2*pi*(x(i)+c1f2*dx-x(is+1)-lx2)/lx )    &
!                             & + bbb*dsin( 2*pi*(y(j)+c1f2*dy(j)-y(js+1)-ly2)/ly )
!! Goto & Yasuda FDR 2014
!        ABC_forcing(1,i,j,k) =   0.5D0*dsin( 2*pi*(x(i)+c1f2*dx-x(is+1)-lx2)/lx ) &
!                             &        *dcos( 2*pi*(y(j)+c1f2*dy(j)-y(js+1)-ly2)/ly )
!        ABC_forcing(2,i,j,k) =  -0.5D0*dcos( 2*pi*(x(i)+c1f2*dx-x(is+1)-lx2)/lx ) &
!                             &        *dsin( 2*pi*(y(j)+c1f2*dy(j)-y(js+1)-ly2)/ly )
!        ABC_forcing(3,i,j,k) =  0.0D0
      enddo
      enddo
      enddo
      ABC_forcing = ABC_forcing*factor_ABC

!      open(201,file="ABC.txt",status="replace")
!      do k=1,nz
!      do j=1,ny
!          write(201,*) j, k, ABC_forcing(1,40,j,k)
!        enddo
!        write(201,*) ""
!      enddo
!      close(201)
!      stop


!=== x-y and x-z solid boundaries ===
    if( iwall.eq.1 ) then

      !: itime=1 1st order Euler, else 2nd Adams-Bashforth
!      if( itime.eq.1 ) then
      if( ikzoku.eq.0 .and. itime.eq.1 ) then

!!$OMP PARALLEL DO PRIVATE(j,k), REDUCTION(+:visloss,Floss)
       do i = is+1, ie+1
       do j = js+1, je+1
       do k = ks+1, ke+1
         Fxa = (  uxc(i-1,j,k)*uxc(i-1,j,k)                           &
                - uxc(i,j,k)  *uxc(i,j,k)   ) / dx
         Fxb = (  uxp1(i,j,k)  *uyp1(i,j,k)                           &
                - uxp1(i,j+1,k)*uyp1(i,j+1,k) ) / dy(j)
         Fxc = (  uxp2(i,j,k)  *uzp2(i,j,k)                           &
                - uxp2(i,j,k+1)*uzp2(i,j,k+1) ) / dz(k)
         Fxd = ( Pg1(i-1,j,k) - Pg1(i,j,k) ) / dx / ro
         Fxe = c2 * ( nu(i,j,k)                                       &
                     * ( ux1(i+1,j,k) - ux1(i,j,k) ) / dx             &
                    - nu(i-1,j,k)                                     &
                     * ( ux1(i,j,k) - ux1(i-1,j,k) ) / dx             &
                    ) / dx
         Fxf = ( nup1(i,j+1,k)                                        &
                * ( ( uy1(i,j+1,k) - uy1(i-1,j+1,k) ) /dx             &
                  + ( ux1(i,j+1,k) - ux1(i,j,k)     ) / dyp(j+1) )    &
               - nup1(i,j,k)                                          &
                * ( ( uy1(i,j,k) - uy1(i-1,j,k) ) /dx                 &
                  + ( ux1(i,j,k) - ux1(i,j-1,k) ) / dyp(j) )          &
               ) / dy(j)
         Fxg = ( nup2(i,j,k+1)                                        &
                * ( ( uz1(i,j,k+1) - uz1(i-1,j,k+1) ) /dx             &
                  + ( ux1(i,j,k+1) - ux1(i,j,k)     ) / dzp(k+1) )    &
               - nup2(i,j,k)                                          &
                * ( ( uz1(i,j,k) - uz1(i-1,j,k) ) /dx                 &
                  + ( ux1(i,j,k) - ux1(i,j,k-1) ) / dzp(k) )          &
               ) / dz(k)
! for constant Re_tau
!         Fxh = c4*utau0**2/ly * iforce
! for constant Re_tau and external force
!         Fxh = c4*utau0**2/ly * iforce &
!!             - af0*ux1(i,j,k)
!             - af0*ux1(i,j,k)**3
! for constant flow rate
!         Fxh = nu0/ly/lz*(intauxy0-intauxy1+intauxz0-intauxz1) * iforce
! for constant flow rate and external force
         Fxh = nu0/ly/lz*(intauxy0-intauxy1+intauxz0-intauxz1) * iforce &
!             - af(j,k)*( ux1(i,j,k)-vs(j,k) ) + exf
!             - fns(j,k)/ro + exf
!             - fns(j,k) + exf
!             - af(j,k)*( ux1(i,j,k)+rho_ns*u_ave ) + exf
!             - af(j,k)*ux1(i,j,k) + exf
!             - af(j,k)*ux1(i,j,k)**3 + exf
             + fns(1,i,j,k) - exf
         Fxn(i,j,k) = Fxa + Fxb + Fxc + Fxe + Fxf + Fxg + Fxh
         ux2(i,j,k) = ux1(i,j,k) + dt * ( Fxd + Fxn(i,j,k) )
         visloss  = visloss                                           &
                  + ro*ux1(i,j,k)*( Fxe + Fxf + Fxg )*dx*dy(j)*dz(k)
         Floss    = Floss                                             &
                  + ux1(i,j,k)*ro*Fxh*dx*dy(j)*dz(k)
       end do
       end do
       end do

!!$OMP PARALLEL DO PRIVATE(j,k)
       do i = is+1, ie+1
       do j = js+2, je+1
       do k = ks+1, ke+1
         Fya = (  uyp1(i,j,k)  *uxp1(i,j,k)                           &
                - uyp1(i+1,j,k)*uxp1(i+1,j,k) ) / dx
         Fyb = (  uyc(i,j-1,k)*uyc(i,j-1,k)                           &
                - uyc(i,j,k)  *uyc(i,j,k)   ) / dyp(j)
         Fyc = (  uyp2(i,j,k)  *uzp1(i,j,k)                           &
                - uyp2(i,j,k+1)*uzp1(i,j,k+1) ) / dz(k)
         Fyd = ( Pg1(i,j-1,k) - Pg1(i,j,k) ) / dyp(j) / ro
         Fye = ( nup1(i+1,j,k)                                        &
                * ( ( ux1(i+1,j,k) - ux1(i+1,j-1,k) ) / dyp(j)        &
                  + ( uy1(i+1,j,k) - uy1(i,j,k) ) / dx )              &
               - nup1(i,j,k)                                          &
                * ( ( ux1(i,j,k) - ux1(i,j-1,k) ) / dyp(j)            &
                  + ( uy1(i,j,k) - uy1(i-1,j,k) ) / dx )              &
               ) / dx
         Fyf = c2 * ( nu(i,j,k)                                       &
                     * ( uy1(i,j+1,k) - uy1(i,j,k) ) / dy(j)          &
                    - nu(i,j-1,k)                                     &
                     * ( uy1(i,j,k) - uy1(i,j-1,k) ) / dy(j-1)        &
                     ) / dyp(j)
         Fyg = ( nup3(i,j,k+1)                                        &
                * ( ( uz1(i,j,k+1) - uz1(i,j-1,k+1) ) / dyp(j)        &
                  + ( uy1(i,j,k+1) - uy1(i,j,k)     ) / dzp(k+1) )    &
               - nup3(i,j,k)                                          &
                * ( ( uz1(i,j,k) - uz1(i,j-1,k) ) / dyp(j)            &
                  + ( uy1(i,j,k) - uy1(i,j,k-1) ) / dzp(k) )          &
               ) / dz(k)
         Fyh = fns(2,i,j,k) - eyf
         Fyn(i,j,k) = Fya + Fyb + Fyc + Fye + Fyf + Fyg + Fyh
         uy2(i,j,k) = uy1(i,j,k) + dt * ( Fyd + Fyn(i,j,k) )
       end do
       end do
       end do

!!$OMP PARALLEL DO PRIVATE(j,k)
       do i = is+1, ie+1
       do j = js+1, je+1
       do k = ks+2, ke+1
         Fza = (  uzp2(i,j,k)  *uxp2(i,j,k)                           &
                - uzp2(i+1,j,k)*uxp2(i+1,j,k) ) / dx
         Fzb = (  uzp1(i,j,k)  *uyp2(i,j,k)                           &
                - uzp1(i,j+1,k)*uyp2(i,j+1,k) ) / dy(j)
         Fzc = (  uzc(i,j,k-1)*uzc(i,j,k-1)                           &
                - uzc(i,j,k)*uzc(i,j,k)     ) / dzp(k)
         Fzd = ( Pg1(i,j,k-1) - Pg1(i,j,k) ) / dzp(k) / ro
         Fze = ( nup2(i+1,j,k)                                        &
                * ( ( ux1(i+1,j,k) - ux1(i+1,j,k-1) ) / dzp(k)        &
                  + ( uz1(i+1,j,k) - uz1(i,j,k)     ) / dx )          &
               - nup2(i,j,k)                                          &
                * ( ( ux1(i,j,k) - ux1(i,j,k-1) ) / dzp(k)            &
                  + ( uz1(i,j,k) - uz1(i-1,j,k) ) / dx )              &
               ) / dx
         Fzf = ( nup3(i,j+1,k)                                        &
                * ( ( uy1(i,j+1,k) - uy1(i,j+1,k-1) ) / dzp(k)        &
                  + ( uz1(i,j+1,k) - uz1(i,j,k)     ) / dyp(j+1) )    &
               - nup3(i,j,k)                                          &
                * ( ( uy1(i,j,k) - uy1(i,j,k-1) ) / dzp(k)            &
                  + ( uz1(i,j,k) - uz1(i,j-1,k) ) / dyp(j) )          &
               ) / dy(j)
         Fzg = c2 * ( nu(i,j,k)                                       &
                     * ( uz1(i,j,k+1) - uz1(i,j,k) ) / dz(k)          &
                    - nu(i,j,k-1)                                     &
                     * ( uz1(i,j,k) - uz1(i,j,k-1) ) / dz(k-1)        &
                    ) / dzp(k)
         Fzh = fns(3,i,j,k) - ezf
         Fzn(i,j,k) = Fza + Fzb + Fzc + Fze + Fzf + Fzg + Fzh
         uz2(i,j,k) = uz1(i,j,k) + dt * ( Fzd + Fzn(i,j,k) )
       end do
       end do
       end do

      else

!!$OMP PARALLEL DO PRIVATE(j,k), REDUCTION(+:visloss,Floss)
       do i = is+1, ie+1
       do j = js+1, je+1
       do k = ks+1, ke+1
         Fxa = (  uxc(i-1,j,k)*uxc(i-1,j,k)                           &
                - uxc(i,j,k)  *uxc(i,j,k)   ) / dx
         Fxb = (  uxp1(i,j,k)  *uyp1(i,j,k)                           &
                - uxp1(i,j+1,k)*uyp1(i,j+1,k) ) / dy(j)
         Fxc = (  uxp2(i,j,k)  *uzp2(i,j,k)                            &
                - uxp2(i,j,k+1)*uzp2(i,j,k+1) ) / dz(k)
         Fxd = ( Pg1(i-1,j,k) - Pg1(i,j,k) ) / dx / ro
         Fxe = c2 * ( nu(i,j,k)                                       &
                     * ( ux1(i+1,j,k) - ux1(i,j,k) ) / dx             &
                    - nu(i-1,j,k)                                     &
                     * ( ux1(i,j,k) - ux1(i-1,j,k) ) / dx             &
                    ) / dx
         Fxf = ( nup1(i,j+1,k)                                        &
                * ( ( uy1(i,j+1,k) - uy1(i-1,j+1,k) ) /dx             &
                  + ( ux1(i,j+1,k) - ux1(i,j,k)     ) / dyp(j+1) )    &
               - nup1(i,j,k)                                          &
                * ( ( uy1(i,j,k) - uy1(i-1,j,k) ) /dx                 &
                  + ( ux1(i,j,k) - ux1(i,j-1,k) ) / dyp(j) )          &
               ) / dy(j)
         Fxg = ( nup2(i,j,k+1)                                        &
                * ( ( uz1(i,j,k+1) - uz1(i-1,j,k+1) ) /dx             &
                  + ( ux1(i,j,k+1) - ux1(i,j,k)     ) / dzp(k+1) )    &
               - nup2(i,j,k)                                          &
                * ( ( uz1(i,j,k) - uz1(i-1,j,k) ) /dx                 &
                  + ( ux1(i,j,k) - ux1(i,j,k-1) ) / dzp(k) )          &
               ) / dz(k)
! for constant Re_tau
!         Fxh = c4*utau0**2/ly * iforce
! for constant Re_tau and external force
!         Fxh = c4*utau0**2/ly * iforce &
!!             - af0*ux1(i,j,k)
!             - af0*ux1(i,j,k)**3
! for constant flow rate
!         Fxh = nu0/ly/lz*(intauxy0-intauxy1+intauxz0-intauxz1) * iforce
! for constant flow rate and external force
         Fxh = nu0/ly/lz*(intauxy0-intauxy1+intauxz0-intauxz1) * iforce &
!             - af(j,k)*( ux1(i,j,k)-vs(j,k) ) + exf
!             - fns(j,k)/ro + exf
!             - fns(j,k) + exf
!             - af(j,k)*( ux1(i,j,k)+rho_ns*u_ave ) + exf
!             - af(j,k)*ux1(i,j,k)**3 + exf
             + fns(1,i,j,k) - exf
         ux2(i,j,k) = ux1(i,j,k) + dt * ( Fxd                         &
            + c3/c2 * ( Fxa + Fxb + Fxc + Fxe + Fxf + Fxg + Fxh )     &
            - c1f2 * Fxn(i,j,k) )
         Fxn(i,j,k) = Fxa + Fxb + Fxc + Fxe + Fxf + Fxg + Fxh
         visloss  = visloss                                           &
                  + ro*ux1(i,j,k)*( Fxe + Fxf + Fxg )*dx*dy(j)*dz(k)
         Floss    = Floss                                             &
                  + ux1(i,j,k)*ro*Fxh*dx*dy(j)*dz(k)
       end do
       end do
       end do

       if( itime.eq.ntime ) then
         write(3,*) visloss, Floss
       end if

!!$OMP PARALLEL DO PRIVATE(j,k)
       do i = is+1, ie+1
       do j = js+2, je+1
       do k = ks+1, ke+1
         Fya = (  uyp1(i,j,k)  *uxp1(i,j,k)                           &
                - uyp1(i+1,j,k)*uxp1(i+1,j,k) ) / dx
         Fyb = (  uyc(i,j-1,k)*uyc(i,j-1,k)                           &
                - uyc(i,j,k)  *uyc(i,j,k)   ) / dyp(j)
         Fyc = (  uyp2(i,j,k)  *uzp1(i,j,k)                           &
                - uyp2(i,j,k+1)*uzp1(i,j,k+1) ) / dz(k)
         Fyd = ( Pg1(i,j-1,k) - Pg1(i,j,k) ) / dyp(j) / ro
         Fye = ( nup1(i+1,j,k)                                        &
                * ( ( ux1(i+1,j,k) - ux1(i+1,j-1,k) ) / dyp(j)        &
                  + ( uy1(i+1,j,k) - uy1(i,j,k) ) / dx )              &
               - nup1(i,j,k)                                          &
                * ( ( ux1(i,j,k) - ux1(i,j-1,k) ) / dyp(j)            &
                  + ( uy1(i,j,k) - uy1(i-1,j,k) ) / dx )              &
               ) / dx
         Fyf = c2 * ( nu(i,j,k)                                       &
                     * ( uy1(i,j+1,k) - uy1(i,j,k) ) / dy(j)          &
                    - nu(i,j-1,k)                                     &
                     * ( uy1(i,j,k) - uy1(i,j-1,k) ) / dy(j-1)        &
                    ) / dyp(j)
         Fyg = ( nup3(i,j,k+1)                                        &
                * ( ( uz1(i,j,k+1) - uz1(i,j-1,k+1) ) / dyp(j)        &
                  + ( uy1(i,j,k+1) - uy1(i,j,k)     ) / dzp(k+1) )    &
               - nup3(i,j,k)                                          &
                * ( ( uz1(i,j,k) - uz1(i,j-1,k) ) / dyp(j)            &
                  + ( uy1(i,j,k) - uy1(i,j,k-1) ) / dzp(k) )          &
               ) / dz(k)
         Fyh = fns(2,i,j,k) - eyf
         uy2(i,j,k) = uy1(i,j,k) + dt * ( Fyd                         &
            + c3/c2 * ( Fya + Fyb + Fyc + Fye + Fyf + Fyg + Fyh )     &
            - c1f2 * Fyn(i,j,k) )
         Fyn(i,j,k) = Fya + Fyb + Fyc + Fye + Fyf + Fyg + Fyh
       end do
       end do
       end do

!!$OMP PARALLEL DO PRIVATE(j,k)
       do i = is+1, ie+1
       do j = js+1, je+1
       do k = ks+2, ke+1
         Fza = (  uzp2(i,j,k)  *uxp2(i,j,k)                           &
                - uzp2(i+1,j,k)*uxp2(i+1,j,k) ) / dx
         Fzb = (  uzp1(i,j,k)  *uyp2(i,j,k)                           &
                - uzp1(i,j+1,k)*uyp2(i,j+1,k) ) / dy(j)
         Fzc = (  uzc(i,j,k-1)*uzc(i,j,k-1)                           &
                - uzc(i,j,k)*uzc(i,j,k)     ) / dzp(k)
         Fzd = ( Pg1(i,j,k-1) - Pg1(i,j,k) ) / dzp(k) / ro
         Fze = ( nup2(i+1,j,k)                                        &
                * ( ( ux1(i+1,j,k) - ux1(i+1,j,k-1) ) / dzp(k)        &
                  + ( uz1(i+1,j,k) - uz1(i,j,k)     ) / dx )          &
               - nup2(i,j,k)                                          &
                * ( ( ux1(i,j,k) - ux1(i,j,k-1) ) / dzp(k)            &
                  + ( uz1(i,j,k) - uz1(i-1,j,k) ) / dx )              &
               ) / dx
         Fzf = ( nup3(i,j+1,k)                                        &
                * ( ( uy1(i,j+1,k) - uy1(i,j+1,k-1) ) / dzp(k)        &
                  + ( uz1(i,j+1,k) - uz1(i,j,k)     ) / dyp(j+1) )    &
               - nup3(i,j,k)                                          &
                * ( ( uy1(i,j,k) - uy1(i,j,k-1) ) / dzp(k)            &
                  + ( uz1(i,j,k) - uz1(i,j-1,k) ) / dyp(j) )          &
               ) / dy(j)
         Fzg = c2 * ( nu(i,j,k)                                       &
                     * ( uz1(i,j,k+1) - uz1(i,j,k) ) / dz(k)          &
                    - nu(i,j,k-1)                                     &
                     * ( uz1(i,j,k) - uz1(i,j,k-1) ) / dz(k-1)        &
                    ) / dzp(k)
         Fzh = fns(3,i,j,k) - ezf
         uz2(i,j,k) = uz1(i,j,k) + dt * ( Fzd                         &
            + c3/c2 * ( Fza + Fzb + Fzc + Fze + Fzf + Fzg + Fzh )     &
            - c1f2 * Fzn(i,j,k) )
         Fzn(i,j,k) = Fza + Fzb + Fzc + Fze + Fzf + Fzg + Fzh
       end do
       end do
       end do

      end if

!=== periodic boundaries ===
    else

      !: itime=1 1st order Euler, else 2nd Adams-Bashforth
!      if( itime.eq.1 ) then
      if( ikzoku.eq.0 .and. itime.eq.1 ) then

      !!$OMP PARALLEL DO PRIVATE(j,k), REDUCTION(+:visloss,Floss)
       do k = ks+1, ke+1
       do j = js+1, je+1
       do i = is+1, ie+1
         Fxa = (  uxc(i-1,j,k)*uxc(i-1,j,k)                           &
                - uxc(i,j,k)  *uxc(i,j,k)   ) / dx
         Fxb = (  uxp1(i,j,k)  *uyp1(i,j,k)                           &
                - uxp1(i,j+1,k)*uyp1(i,j+1,k) ) / dy(j)
         Fxc = (  uxp2(i,j,k)  *uzp2(i,j,k)                           &
                - uxp2(i,j,k+1)*uzp2(i,j,k+1) ) / dz(k)
         Fxd = ( Pg1(i-1,j,k) - Pg1(i,j,k) ) / dx / ro
         Fxe = c2 * ( nu(i,j,k)                                       &
                     * ( ux1(i+1,j,k) - ux1(i,j,k) ) / dx             &
                    - nu(i-1,j,k)                                     &
                     * ( ux1(i,j,k) - ux1(i-1,j,k) ) / dx             &
                    ) / dx
         Fxf = ( nup1(i,j+1,k)                                        &
                * ( ( uy1(i,j+1,k) - uy1(i-1,j+1,k) ) /dx             &
                  + ( ux1(i,j+1,k) - ux1(i,j,k)     ) / dyp(j+1) )    &
               - nup1(i,j,k)                                          &
                * ( ( uy1(i,j,k) - uy1(i-1,j,k) ) /dx                 &
                  + ( ux1(i,j,k) - ux1(i,j-1,k) ) / dyp(j) )          &
               ) / dy(j)
         Fxg = ( nup2(i,j,k+1)                                        &
                * ( ( uz1(i,j,k+1) - uz1(i-1,j,k+1) ) /dx             &
                  + ( ux1(i,j,k+1) - ux1(i,j,k)     ) / dzp(k+1) )    &
               - nup2(i,j,k)                                          &
                * ( ( uz1(i,j,k) - uz1(i-1,j,k) ) /dx                 &
                  + ( ux1(i,j,k) - ux1(i,j,k-1) ) / dzp(k) )          &
               ) / dz(k)
! for constant Re_tau
!         Fxh = c4*utau0**2/ly * iforce
! for constant Re_tau and external force
!         Fxh = c4*utau0**2/ly * iforce &
!!             - af0*ux1(i,j,k)
!             - af0*ux1(i,j,k)**3
! for constant flow rate
!         Fxh = nu0/ly/lz*(intauxy0-intauxy1+intauxz0-intauxz1) * iforce
! for constant flow rate and external force
         Fxh = nu0/ly/lz*(intauxy0-intauxy1+intauxz0-intauxz1) * iforce
!         Fxh = Fxh - fns(1,i,j,k) + exf
         ! mutual friciton
         Fxh = Fxh + fns(1,i,j,k) - exf
         ! ABC forcing
         Fxh = Fxh + ABC_forcing(1,i,j,k)
         Fxn(i,j,k) = Fxa + Fxb + Fxc + Fxe + Fxf + Fxg + Fxh
         ux2(i,j,k) = ux1(i,j,k) + dt * ( Fxd + Fxn(i,j,k) )
         visloss  = visloss                                           &
                  + ro*ux1(i,j,k)*( Fxe + Fxf + Fxg )*dx*dy(j)*dz(k)
         Floss    = Floss                                             &
                  + ux1(i,j,k)*ro*Fxh*dx*dy(j)*dz(k)
       end do
       end do
       end do

!!$OMP PARALLEL DO PRIVATE(j,k)
       do k = ks+1, ke+1
       do j = js+1, je+1
       do i = is+1, ie+1
         Fya = (  uyp1(i,j,k)  *uxp1(i,j,k)                           &
                - uyp1(i+1,j,k)*uxp1(i+1,j,k) ) / dx
         Fyb = (  uyc(i,j-1,k)*uyc(i,j-1,k)                           &
                - uyc(i,j,k)  *uyc(i,j,k)   ) / dyp(j)
         Fyc = (  uyp2(i,j,k)  *uzp1(i,j,k)                           &
                - uyp2(i,j,k+1)*uzp1(i,j,k+1) ) / dz(k)
         Fyd = ( Pg1(i,j-1,k) - Pg1(i,j,k) ) / dyp(j) / ro
         Fye = ( nup1(i+1,j,k)                                        &
                * ( ( ux1(i+1,j,k) - ux1(i+1,j-1,k) ) / dyp(j)        &
                  + ( uy1(i+1,j,k) - uy1(i,j,k) ) / dx )              &
               - nup1(i,j,k)                                          &
                * ( ( ux1(i,j,k) - ux1(i,j-1,k) ) / dyp(j)            &
                  + ( uy1(i,j,k) - uy1(i-1,j,k) ) / dx )              &
               ) / dx
         Fyf = c2 * ( nu(i,j,k)                                       &
                     * ( uy1(i,j+1,k) - uy1(i,j,k) ) / dy(j)          &
                    - nu(i,j-1,k)                                     &
                     * ( uy1(i,j,k) - uy1(i,j-1,k) ) / dy(j-1)        &
                     ) / dyp(j)
         Fyg = ( nup3(i,j,k+1)                                        &
                * ( ( uz1(i,j,k+1) - uz1(i,j-1,k+1) ) / dyp(j)        &
                  + ( uy1(i,j,k+1) - uy1(i,j,k)     ) / dzp(k+1) )    &
               - nup3(i,j,k)                                          &
                * ( ( uz1(i,j,k) - uz1(i,j-1,k) ) / dyp(j)            &
                  + ( uy1(i,j,k) - uy1(i,j,k-1) ) / dzp(k) )          &
               ) / dz(k)
!         Fyh = c0
!         Fyh = - fns(2,i,j,k) + eyf
         Fyh = fns(2,i,j,k) - eyf
         ! ABC forcing
         Fyh = Fyh + ABC_forcing(2,i,j,k)
         Fyn(i,j,k) = Fya + Fyb + Fyc + Fye + Fyf + Fyg + Fyh
         uy2(i,j,k) = uy1(i,j,k) + dt * ( Fyd + Fyn(i,j,k) )
       end do
       end do
       end do

!!$OMP PARALLEL DO PRIVATE(j,k)
       do k = ks+1, ke+1
       do j = js+1, je+1
       do i = is+1, ie+1
         Fza = (  uzp2(i,j,k)  *uxp2(i,j,k)                           &
                - uzp2(i+1,j,k)*uxp2(i+1,j,k) ) / dx
         Fzb = (  uzp1(i,j,k)  *uyp2(i,j,k)                           &
                - uzp1(i,j+1,k)*uyp2(i,j+1,k) ) / dy(j)
         Fzc = (  uzc(i,j,k-1)*uzc(i,j,k-1)                           &
                - uzc(i,j,k)*uzc(i,j,k)     ) / dzp(k)
         Fzd = ( Pg1(i,j,k-1) - Pg1(i,j,k) ) / dzp(k) / ro
         Fze = ( nup2(i+1,j,k)                                        &
                * ( ( ux1(i+1,j,k) - ux1(i+1,j,k-1) ) / dzp(k)        &
                  + ( uz1(i+1,j,k) - uz1(i,j,k)     ) / dx )          &
               - nup2(i,j,k)                                          &
                * ( ( ux1(i,j,k) - ux1(i,j,k-1) ) / dzp(k)            &
                  + ( uz1(i,j,k) - uz1(i-1,j,k) ) / dx )              &
               ) / dx
         Fzf = ( nup3(i,j+1,k)                                        &
                * ( ( uy1(i,j+1,k) - uy1(i,j+1,k-1) ) / dzp(k)        &
                  + ( uz1(i,j+1,k) - uz1(i,j,k)     ) / dyp(j+1) )    &
               - nup3(i,j,k)                                          &
                * ( ( uy1(i,j,k) - uy1(i,j,k-1) ) / dzp(k)            &
                  + ( uz1(i,j,k) - uz1(i,j-1,k) ) / dyp(j) )          &
               ) / dy(j)
         Fzg = c2 * ( nu(i,j,k)                                       &
                     * ( uz1(i,j,k+1) - uz1(i,j,k) ) / dz(k)          &
                    - nu(i,j,k-1)                                     &
                     * ( uz1(i,j,k) - uz1(i,j,k-1) ) / dz(k-1)        &
                    ) / dzp(k)
!         Fzh = c0
!         Fzh = - fns(3,i,j,k) + ezf
         Fzh = fns(3,i,j,k) - ezf
         ! ABC forcing
         Fzh = Fzh + ABC_forcing(3,i,j,k)
         Fzn(i,j,k) = Fza + Fzb + Fzc + Fze + Fzf + Fzg + Fzh
         uz2(i,j,k) = uz1(i,j,k) + dt * ( Fzd + Fzn(i,j,k) )
       end do
       end do
       end do

      else

!!$OMP PARALLEL DO PRIVATE(j,k), REDUCTION(+:visloss,Floss)
       do k = ks+1, ke+1
       do j = js+1, je+1
       do i = is+1, ie+1
         Fxa = (  uxc(i-1,j,k)*uxc(i-1,j,k)                           &
                - uxc(i,j,k)  *uxc(i,j,k)   ) / dx
         Fxb = (  uxp1(i,j,k)  *uyp1(i,j,k)                           &
                - uxp1(i,j+1,k)*uyp1(i,j+1,k) ) / dy(j)
         Fxc = (  uxp2(i,j,k)  *uzp2(i,j,k)                           &
                - uxp2(i,j,k+1)*uzp2(i,j,k+1) ) / dz(k)
         Fxd = ( Pg1(i-1,j,k) - Pg1(i,j,k) ) / dx / ro
         Fxe = c2 * ( nu(i,j,k)                                       &
                     * ( ux1(i+1,j,k) - ux1(i,j,k) ) / dx             &
                    - nu(i-1,j,k)                                     &
                     * ( ux1(i,j,k) - ux1(i-1,j,k) ) / dx             &
                    ) / dx
         Fxf = ( nup1(i,j+1,k)                                        &
                * ( ( uy1(i,j+1,k) - uy1(i-1,j+1,k) ) /dx             &
                  + ( ux1(i,j+1,k) - ux1(i,j,k)     ) / dyp(j+1) )    &
               - nup1(i,j,k)                                          &
                * ( ( uy1(i,j,k) - uy1(i-1,j,k) ) /dx                 &
                  + ( ux1(i,j,k) - ux1(i,j-1,k) ) / dyp(j) )          &
               ) / dy(j)
         Fxg = ( nup2(i,j,k+1)                                        &
                * ( ( uz1(i,j,k+1) - uz1(i-1,j,k+1) ) /dx             &
                  + ( ux1(i,j,k+1) - ux1(i,j,k)     ) / dzp(k+1) )    &
               - nup2(i,j,k)                                          &
                * ( ( uz1(i,j,k) - uz1(i-1,j,k) ) /dx                 &
                  + ( ux1(i,j,k) - ux1(i,j,k-1) ) / dzp(k) )          &
               ) / dz(k)
! for constant Re_tau
!         Fxh = c4*utau0**2/ly * iforce
! for constant Re_tau and external force
!         Fxh = c4*utau0**2/ly * iforce &
!!             - af0*ux1(i,j,k)
!             - af0*ux1(i,j,k)**3
! for constant flow rate
!         Fxh = nu0/ly/lz*(intauxy0-intauxy1+intauxz0-intauxz1) * iforce
! for constant flow rate and external force
         Fxh = nu0/ly/lz*(intauxy0-intauxy1+intauxz0-intauxz1) * iforce
!         Fxh = Fxh - fns(i,j,k) + exf
         Fxh = Fxh + fns(1,i,j,k) - exf
         ! ABC forcing
         Fxh = Fxh + ABC_forcing(1,i,j,k)
         ux2(i,j,k) = ux1(i,j,k) + dt * ( Fxd                         &
            + c3/c2 * ( Fxa + Fxb + Fxc + Fxe + Fxf + Fxg + Fxh )     &
            - c1f2 * Fxn(i,j,k) )
         Fxn(i,j,k) = Fxa + Fxb + Fxc + Fxe + Fxf + Fxg + Fxh
         visloss  = visloss                                           &
                  + ro*ux1(i,j,k)*( Fxe + Fxf + Fxg )*dx*dy(j)*dz(k)
         Floss    = Floss                                             &
                  + ux1(i,j,k)*ro*Fxh*dx*dy(j)*dz(k)
       end do
       end do
       end do

       if( itime.eq.ntime ) then
         write(3,*) visloss, Floss
       end if

!!$OMP PARALLEL DO PRIVATE(j,k)
       do k = ks+1, ke+1
       do j = js+1, je+1
       do i = is+1, ie+1
         Fya = (  uyp1(i,j,k)  *uxp1(i,j,k)                           &
                - uyp1(i+1,j,k)*uxp1(i+1,j,k) ) / dx
         Fyb = (  uyc(i,j-1,k)*uyc(i,j-1,k)                           &
                - uyc(i,j,k)  *uyc(i,j,k)   ) / dyp(j)
         Fyc = (  uyp2(i,j,k)  *uzp1(i,j,k)                           &
                - uyp2(i,j,k+1)*uzp1(i,j,k+1) ) / dz(k)
         Fyd = ( Pg1(i,j-1,k) - Pg1(i,j,k) ) / dyp(j) / ro
         Fye = ( nup1(i+1,j,k)                                        &
                * ( ( ux1(i+1,j,k) - ux1(i+1,j-1,k) ) / dyp(j)        &
                  + ( uy1(i+1,j,k) - uy1(i,j,k) ) / dx )              &
               - nup1(i,j,k)                                          &
                * ( ( ux1(i,j,k) - ux1(i,j-1,k) ) / dyp(j)            &
                  + ( uy1(i,j,k) - uy1(i-1,j,k) ) / dx )              &
               ) / dx
         Fyf = c2 * ( nu(i,j,k)                                       &
                     * ( uy1(i,j+1,k) - uy1(i,j,k) ) / dy(j)          &
                    - nu(i,j-1,k)                                     &
                     * ( uy1(i,j,k) - uy1(i,j-1,k) ) / dy(j-1)        &
                    ) / dyp(j)
         Fyg = ( nup3(i,j,k+1)                                        &
                * ( ( uz1(i,j,k+1) - uz1(i,j-1,k+1) ) / dyp(j)        &
                  + ( uy1(i,j,k+1) - uy1(i,j,k)     ) / dzp(k+1) )    &
               - nup3(i,j,k)                                          &
                * ( ( uz1(i,j,k) - uz1(i,j-1,k) ) / dyp(j)            &
                  + ( uy1(i,j,k) - uy1(i,j,k-1) ) / dzp(k) )          &
               ) / dz(k)
!         Fyh = c0
         Fyh = fns(2,i,j,k) - eyf
         ! ABC forcing
         Fyh = Fyh + ABC_forcing(2,i,j,k)
         uy2(i,j,k) = uy1(i,j,k) + dt * ( Fyd                         &
            + c3/c2 * ( Fya + Fyb + Fyc + Fye + Fyf + Fyg + Fyh )     &
            - c1f2 * Fyn(i,j,k) )
         Fyn(i,j,k) = Fya + Fyb + Fyc + Fye + Fyf + Fyg + Fyh
       end do
       end do
       end do

!!$OMP PARALLEL DO PRIVATE(j,k)
       do k = ks+1, ke+1
       do j = js+1, je+1
       do i = is+1, ie+1
         Fza = (  uzp2(i,j,k)  *uxp2(i,j,k)                           &
                - uzp2(i+1,j,k)*uxp2(i+1,j,k) ) / dx
         Fzb = (  uzp1(i,j,k)  *uyp2(i,j,k)                           &
                - uzp1(i,j+1,k)*uyp2(i,j+1,k) ) / dy(j)
         Fzc = (  uzc(i,j,k-1)*uzc(i,j,k-1)                           &
                - uzc(i,j,k)*uzc(i,j,k)     ) / dzp(k)
         Fzd = ( Pg1(i,j,k-1) - Pg1(i,j,k) ) / dzp(k) / ro
         Fze = ( nup2(i+1,j,k)                                        &
                * ( ( ux1(i+1,j,k) - ux1(i+1,j,k-1) ) / dzp(k)        &
                  + ( uz1(i+1,j,k) - uz1(i,j,k)     ) / dx )          &
               - nup2(i,j,k)                                          &
                * ( ( ux1(i,j,k) - ux1(i,j,k-1) ) / dzp(k)            &
                  + ( uz1(i,j,k) - uz1(i-1,j,k) ) / dx )              &
               ) / dx
         Fzf = ( nup3(i,j+1,k)                                        &
                * ( ( uy1(i,j+1,k) - uy1(i,j+1,k-1) ) / dzp(k)        &
                  + ( uz1(i,j+1,k) - uz1(i,j,k)     ) / dyp(j+1) )    &
               - nup3(i,j,k)                                          &
                * ( ( uy1(i,j,k) - uy1(i,j,k-1) ) / dzp(k)            &
                  + ( uz1(i,j,k) - uz1(i,j-1,k) ) / dyp(j) )          &
               ) / dy(j)
         Fzg = c2 * ( nu(i,j,k)                                       &
                     * ( uz1(i,j,k+1) - uz1(i,j,k) ) / dz(k)          &
                    - nu(i,j,k-1)                                     &
                     * ( uz1(i,j,k) - uz1(i,j,k-1) ) / dz(k-1)        &
                    ) / dzp(k)
!         Fzh = c0
         Fzh = fns(3,i,j,k) - ezf
         ! ABC forcing
         Fzh = Fzh + ABC_forcing(3,i,j,k)
         uz2(i,j,k) = uz1(i,j,k) + dt * ( Fzd                         &
            + c3/c2 * ( Fza + Fzb + Fzc + Fze + Fzf + Fzg + Fzh )     &
            - c1f2 * Fzn(i,j,k) )
         Fzn(i,j,k) = Fza + Fzb + Fzc + Fze + Fzf + Fzg + Fzh
       end do
       end do
       end do

      end if

!=== end if of boudary cond. ===
    end if

      return
      end



      subroutine output
! --------------------------------------------------------------------
!     output valuables
! --------------------------------------------------------------------
      use qt_duct

      double precision  :: uxyz, jxyz, Axyz, Fxyz, Bixyz, Uxy1(k), Uxy

      write(10,8100) 'VARIABLES="x [m]","y [m]","z [m]","|u| [m/s]",   &
      "ux [m/s]","uy [m/s]","uz [m/s]"'
      write(10,*) 'ZONE I=',(ie+2)-(is+1)+1,',J=',je,',K=',ke
      write(20,8100) 'VARIABLES="xp [m]","yp [m]",                     &
      "zp [m]","Pg [N/m<sup>2</sup>]"'
      write(20,*) 'ZONE I=',(ie+2)-(is+1)+1,',J=',je,',K=',ke
!      write(100,8100) 'VARIABLES="x [m]","y [m]",                      &
!      "z [m]","|F| [N/m<sup>2</sup>]","Fx [N/m<sup>2</sup>]",          &
!      "Fy [N/m<sup>2</sup>]","Fz [N/m<sup>2</sup>]"'
!      write(100,*) 'ZONE I=',(ie+2)-(is+1)+1,',J=',je,',K=',ke
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+2
       uxyz = sqrt( ux1(i,j,k)*ux1(i,j,k) + uy1(i,j,k)*uy1(i,j,k)      &
                  + uz1(i,j,k)*uz1(i,j,k) )
       Fxyz = 0.0D0
       write(10,8000) x(i), y(j), z(k), uxyz, ux1(i,j,k),              &
                      uy1(i,j,k), uz1(i,j,k)
       write(20,9000) x(i)+c1f2*dx, y(j)+c1f2*dy(j),                   &
                      z(k)+c1f2*dz(k), Pg1(i,j,k)
!       write(100,8000) x(i), y(j), z(k), Fxyz, Fx, Fy, Fz
      end do
      end do
      end do

      write(90,8100) 'VARIABLES="xp [m]","yp [m]",                     &
      "zp [m]","nu [m<sup>2</sup>/s]"'
      write(90,*) 'ZONE I=',(ie+1)-(is+1)+1,',J=',je,',K=',ke
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+1
       write(90,9000) x(i)+c1f2*dx, y(j)+c1f2*dy(j),                   &
                      z(k)+c1f2*dz(k), nuturc(i,j,k)
      end do
      end do
      end do

 8000 format(' ',1x,1pe14.7,6(2x,e14.7))
 8100 format(' ',a)
 9000 format(' ',1x,1pe14.7,3(2x,e14.7))

      return
      end



      subroutine outtecplot(ct)
! =====================================================================
!
!     purpose   :  output for tecplot files of PLOT3D format
!
!     CPU        :  pentium
!     date       :  August  11, 1999
!     programmer :  H. Kobayashi
!
! ---------------------------------------------------------------------
      use qt_duct
      use constant, only : nx, ny, nz
      character*3 ct
      integer            ::  n, ni, nj, nk
      integer, parameter :: nval=10
      double precision,dimension(nx+3,ny+2,nz+2,nval) :: Qval


      double precision,dimension(nx+2,2:ny+1,nz+1) :: Q
      common /Q / Q

      double precision,dimension(2:nx+3,2:ny+1,2:nz+1) :: aveuc, avevc, avewc

      if (itec.eq.2) then
        open(1300,file="taveu-v-w.txt", form="formatted")
        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+2
          read(1300,9004) aveuc(i,j,k),avevc(i,j,k)
        end do
        end do
        end do
        close(1300)
      end if
      ni = (ie+2)-(is+1)+1
      nj = (je+1)-(js+1)+1
      nk = (ke+1)-(ks+1)+1
!
!!$OMP PARALLEL DO PRIVATE(i,j)
      do k=ks+1, ke+1
      do j=js+1, je+1
      do i=is+1, ie+2
        Qval(i,j,k,1) = uxc(i,j,k)
        Qval(i,j,k,2) = uyc(i,j,k)
        Qval(i,j,k,3) = uzc(i,j,k)
        Qval(i,j,k,4) = uxc(i,j,k)**2
        Qval(i,j,k,5) = uyc(i,j,k)**2
        Qval(i,j,k,6) = uzc(i,j,k)**2
        if (itec.eq.1) then
        Qval(i,j,k,7) = - uxc(i,j,k)*uyc(i,j,k)
        else if(itec.eq.2) then
        Qval(i,j,k,7) = - (uxc(i,j,k)-aveuc(i,j,k))*(uyc(i,j,k)-avevc(i,j,k))
        end if
        Qval(i,j,k,8) = Pg1(i,j,k)
        Qval(i,j,k,9) = Pg2(i,j,k)
        Qval(i,j,k,10) = Q(i,j,k)
      end do
      end do
      end do

!
!   Write name file and grid file for Tecplot of PLOT3D format
!
      if( itime.eq.0 .or. itime.eq.1 ) then
        open(85, file="tec-data.nam", form="formatted")
        open(86, file='grid-tec.dat', form="unformatted")
        write(85,*) 'U ;Velocity'
        write(85,*) 'V'
        write(85,*) 'W'
        write(85,*) 'U^2'
        write(85,*) 'V^2'
        write(85,*) 'W^2'
        write(85,*) '-UV'
        write(85,*) 'Pg1'
        write(85,*) 'Pg2'
        write(85,*) 'Q'
        close(85)

        write(86) ni, nj, nk
        write(86) (((x(i)+c1f2*dx, i=is+1,ie+2), j=js+1,je+1)    &
                   , k=ks+1,ke+1),                               &
                  (((y(j)+c1f2*dy(j), i=is+1,ie+2), j=js+1,je+1) &
                   , k=ks+1,ke+1),                               &
                  (((z(k)+c1f2*dz(k), i=is+1,ie+2), j=js+1,je+1) &
                   , k=ks+1,ke+1)
        write(86) ' '
        close(86)
      end if

! Write Q(second invariant) and Fcs=Q/E for Tecplot of PLOT3D format

      open(87, file='tec'//ct//'.dat', form="unformatted")
      write(87) ni, nj, nk, nval
      write(87) ((((Qval(i,j,k,n)                                      &
                ,i=is+1,ie+2),j=js+1,je+1),k=ks+1,ke+1),n=1,nval)
      write(87) ' '
      close(87)
 9004 format(' ',1p41e16.7)

      return
      end



      subroutine getdiverr
! --------------------------------------------------------------------
!     get diverr chec div u, div j
! --------------------------------------------------------------------
      use qt_duct
      use constant, only : nx, ny, nz

      double precision :: diverr
      double precision,dimension(nx+2,ny+1,nz+1)   :: divu

      diverr = c0
!!$OMP PARALLEL DO PRIVATE(i,j),&
!!$OMP REDUCTION(+:diverr)
      do k = ks+1, ke+1
      do j = js+1, je+1
      do i = is+1, ie+2
        divu(i,j,k) = ( ux1(i+1,j,k) - ux1(i,j,k) ) / dx               &
                    + ( uy1(i,j+1,k) - uy1(i,j,k) ) / dy(j)            &
                    + ( uz1(i,j,k+1) - uz1(i,j,k) ) / dz(k)      
        diverr = diverr + divu(i,j,k)
      end do
      end do
      end do
      diverr = diverr /dble(je-js+1)/dble(ie-is+2)/dble(ke-ks+1)

      open(14, file="t-divu.txt", form="formatted",                  &
             position="append")
      write(14,*) itime, diverr
      close(14)

      if( itime.eq.ntime ) then
        write(15,*) 'VARIABLES="xp(i)","yp(j)","zp(k)","divu(i,j,k)"'
        write(15,*) 'ZONE I=',ie-is+2,',J=',je-js+1,',K=',ke-ks+1

        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+2
          write(15,9000) x(i)+c1f2*dx, y(j)+c1f2*dy(j),                &
                         z(k)+c1f2*dz(k), divu(i,j,k)
        end do
        end do
        end do
      end if

 9000 format(' ',1x,1pe14.7,2x,e14.7,2x,e14.7,2x,e14.7)

      return
      end



      subroutine checkcfl
! =====================================================================
!
!     purpose   :  Check CFL condition
!
!     CPU        :  pentium
!     date       :  August  11, 1999
!     programmer :  H. Kobayashi
!
! ---------------------------------------------------------------------
      use qt_duct
      use constant, only : nx, ny, nz
      double precision cflmax, cflmaxu, cflmaxv, cflmaxw,              &
                       cflmaxuvis, cflmaxvvis, cflmaxwvis
      double precision,dimension(nx+2,ny+1,nz+1) ::  cfl

      cflmax = 0.0D0
      cflmaxu = 0.0D0
      cflmaxv = 0.0D0
      cflmaxw = 0.0D0
      cflmaxuvis = 0.0D0
      cflmaxvvis = 0.0D0
      cflmaxwvis = 0.0D0
!!$OMP PARALLEL DO PRIVATE(i,j),&
!!$OMP REDUCTION(MAX:cflmaxu, cflmaxv, cflmaxw),&
!!$OMP REDUCTION(MAX:cflmaxuvis, cflmaxvvis, cflmaxwvis)
      do k=ks+1, ke+1
      do j=js+1, je+1
      do i=is+1, ie+1
        cflmaxu = max(cflmaxu, abs(ux1(i,j,k))/dx*dt)
        cflmaxv = max(cflmaxv, abs(uy1(i,j,k))/dyp(j)*dt)
        cflmaxw = max(cflmaxw, abs(uz1(i,j,k))/dzp(k)*dt)
        cflmaxuvis = max(cflmaxuvis,abs(nu0+nu(i,j,k))/dx**2*dt)
        cflmaxvvis = max(cflmaxvvis,abs(nu0+nu(i,j,k))/dy(j)**2*dt)
        cflmaxwvis = max(cflmaxwvis,abs(nu0+nu(i,j,k))/dz(k)**2*dt)    
        cfl(i,j,k) = abs(ux1(i,j,k))/dx*dt                             &
                 + abs(uy1(i,j,k))/dyp(j)*dt                           &
                 + abs(uz1(i,j,k))/dzp(k)*dt                           &
                 + abs(nu0+nu(i,j,k))/dx**2*dt                         &
                 + abs(nu0+nu(i,j,k))/dy(j)**2*dt                      &
                 + abs(nu0+nu(i,j,k))/dz(k)**2*dt
      end do
      end do
      end do
      cflmax = cflmaxu + cflmaxv + cflmaxw                             &
             + cflmaxuvis + cflmaxvvis + cflmaxwvis

      open(34, file="t-cflmax.txt", form="formatted",                &
             position="append")
      write(34,1000) itime, cflmax
      close(34)
 1000 format(' ',i8,1p7e15.6)


      if( itime.eq.ntime ) then
        write(35,*) 'VARIABLES="xp(i)","yp(j)","zp(k)","cfl(i,j,k)"'
        write(35,*) 'ZONE I=',ie-is+1,',J=',je-js+1,',K=',ke-ks+1

        do k = ks+1, ke+1
        do j = js+1, je+1
        do i = is+1, ie+1
          write(35,9000) x(i)+c1f2*dx, y(j)+c1f2*dy(j),                &
                         z(k)+c1f2*dz(k), cfl(i,j,k)
        end do
        end do
        end do
      end if
 9000 format(' ',1x,1pe14.7,2x,e14.7,2x,e14.7,2x,e14.7)
!      print *,  cflmaxu, cflmaxv, cflmaxw,cflmaxuvis,cflmaxvvis
!     &         ,cflmaxwvis,cflmax
!      print *,cfl(i,j,k)

      if( cflmax .gt. 0.5D0 ) then
        write(*,*) 'CFL > 0.5 !'
        stop
      end if

    end

endmodule les_qt
