subroutine initialize

use constant
use variable

if(value%He==3) then
  coresize = 1.d-8          ![m]
  nu       = 1.d-4          ![m^2/s]
  kappa    = 6.6151821d-8  ![m^2/s]
  kappa4pi = 5.2641946d-9  ![m^2/s]
else
  coresize = 1.3d-10        ![m]
  kappa    = 1.003078798d-7 ![m^2/s]
  kappa4pi = 7.982247452d-9 ![m^2/s]
endif

call density
call friction

call coordinate

end subroutine initialize

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!subroutine friction calculates the friction coefficients
!alpha and alpha' using the fits given by
!Bevan et al: JLTP 109 (1997) pages 432-459

subroutine friction

!unit of pressure : bar
!temperature      : T/Tc

use constant,alp=>alpha,alpp=>alphap
use variable,only : value
implicit none

real(dp),parameter :: pi2 = pi*2
integer ,parameter :: Ne  = 10
real(dp) :: temp,p = 29.34
!real(dp) :: V,deltasc,ft,tm,x,sq,dCapCn,sheat,meff,gap,g3d,F1s
real(dp) :: V,deltasc,ft,tm,xx,sq,sheat,meff,gap,g3d,F1s
real(dp) :: dCbpCn,rhobare,rhoB,omega0tau
real(dp) :: aaa,bbb,alpha,alphap,gapeff
real(dp) :: table0(0:14),table1(0:14),table2(0:14),y0(3),y1(3),y_2(3)
integer  :: ie,i

temp = value%temp

if(temp<0.01_dp) then
  alpha  = 0.0_dp
  alphap = 0.0_dp
else
  if(value%He==3) then !mutual friction for He3
    !for bcs-theory use dCbpCn=1.426, deltasc=1.764
    if(p>28.0_dp) then !pressure of 29.34 bar
      p       = 29.34_dp
      deltasc = 1.902_dp
      bbb     = 0.65_dp
      !for low temp. vortices 0.0235 and for high temp vortices 0.034
      if(temp>0.59_dp) then
        aaa = 0.034_dp
      else
        aaa = 0.0235_dp
      endif
    elseif(p>18.0_dp) then !pressure of 20.0 bar
      p       = 20.0_dp
      deltasc = 1.902_dp
      bbb     = 0.62_dp
      !for low temp. vortices 0.0365 and for high temp vortices 0.044
      if(temp>0.59_dp) then
        aaa = 0.044_dp
      else
        aaa = 0.0365_dp
      endif
    elseif(p>8.0_dp) then !pressure of 10.0 bar
      p       = 10.0_dp
      deltasc = 1.785_dp
      bbb     = 0.62_dp
      aaa     = 0.0532_dp !only for low temp. vortices
    else !pressure of 1.56 bar
      p       = 1.56_dp
      deltasc = 1.779_dp
      bbb     = 0.65_dp
      aaa     = 0.0538_dp !only for low temp. vortices
    endif
    !!$    !these are the values when pressure independent bbb is chosen
    !!$    bbb = 0.632
    !!$    if(p>28.0) then !pressure of 29.34 bar
    !!$       p = 29.34
    !!$       deltasc = 1.902
    !!$       aaa = 0.0267 !for low temp. vortices 0.0267 and for high temp vortices 0.0382
    !!$    elseif(p>18) then !pressure of 20.0 bar
    !!$       p = 20.0
    !!$       deltasc = 1.902
    !!$       aaa = 0.0336 !for low temp. vortices 0.0336 and for high temp vortices 0.041
    !!$    elseif(p>8) then !pressure of 10.0 bar
    !!$       p = 10.0
    !!$       deltasc = 1.785
    !!$       aaa = 0.491 !only for low temp. vortices
    !!$    else !pressure of 1.56 bar
    !!$       p = 1.56
    !!$       deltasc = 1.779
    !!$       aaa = 0.0607 !only for low temp. vortices
    !!$    endif
  
    !Data from Greywall PRB 1986
    !Molar volume (originally from Wheatley's measurements)
    V = 1d-6*(36.837231+p*(-1.1803474d0  &
                      &+p*( 8.3421417d-2 &
                      &+p*(-3.8859562d-3 &
                      &+p*( 9.4759780d-5 &
                      &-p*  9.1253577d-7)))))
    dCbpCn = 0.0000419_dp/V+0.322_dp !dc_b/c_n (Greywall PRB 1986, Fig. 19)
  
    !See Hook et al: Physica B 210, 251 (1995) for details
    ft  = 1.0_dp+0.272_dp*(1.0_dp-temp)**1.5_dp
    gap = deltasc*tanh(&
            &(pi/deltasc)*ft&
            &*sqrt(2.0_dp*dCbpCn*((1.0_dp-temp)/temp)/3.0_dp)&
         &)
  
    tm  = temp*Ne
    xx   = gap/pi2
    sq  = sqrt(tm**2+xx**2)
    g3d = 1.0/(sq*(tm+sq))-tm*temp**2/(8.0_dp*sq**5)
    do ie=1,Ne
      sq  = sqrt((temp*(ie-0.5_dp))**2+xx**2)
      g3d = g3d+temp/sq**3
    enddo
    g3d = g3d/pi2**2
  
    !These three lines are only for comparison if you want to test bcs values 
    !itscc = 0
    !call bcsgap(temp,gap)
    !call yosida(temp,gap,g3d,g5d,g7d,glambd,dcpcn,itscc)
    !end test
    rhobare = g3d*gap**2
  
    !Greywall data (THESE are from Erkki)
    sheat = 2.7840464+p*( 6.9575243d-2 &
                    &+p*(-1.4738303d-3 &
                    &+p*( 4.6153498d-5 &
                    &-p*  5.3785385d-7)))
    meff = (hbar**2/(m3*kB))*sheat/(pi*V/(3*NA))**(2.0_dp/3.0_dp)
    F1s  = 3.0*(meff-1.0_dp)
  
    !call fermpar(p,F1s,F0a,F1a,xi0,Tc,dCapCn)
    rhoB = rhobare/(1.0_dp+(1.0_dp-rhobare)*F1s/3.0_dp)
  
    gapeff    = bbb*gap
    omega0tau = aaa*exp(gapeff/temp)*(gapeff/temp)**2
    alpp      = 1.0_dp-rhoB/tanh(0.5_dp*gapeff/temp)
    alp       = rhoB/(omega0tau*tanh(0.5_dp*gapeff/temp))
  
  else !mutual friction for He4 (values refered to PRB 31, 5782 (1985).)
    !temperature
    table0 = (/0.000_dp, 0.460_dp, 0.506_dp, 0.552_dp, 0.599_dp,&
               0.645_dp, 0.691_dp, 0.737_dp, 0.783_dp, 0.829_dp,&
               0.875_dp, 0.921_dp, 0.944_dp, 0.967_dp, 0.990_dp/)
    !alpha
    table1 = (/0.000_dp, 0.006_dp, 0.012_dp, 0.023_dp, 0.036_dp,&
               0.052_dp, 0.073_dp, 0.098_dp, 0.127_dp, 0.161_dp,&
               0.210_dp, 0.290_dp, 0.360_dp, 0.500_dp, 1.090_dp/)
    !alphap
    table2 = (/0.000_dp, 0.003_dp, 0.006_dp, 0.011_dp, 0.014_dp,&
               0.017_dp, 0.018_dp, 0.016_dp, 0.012_dp, 0.008_dp,&
               0.009_dp, 0.011_dp, 0.003_dp,-0.030_dp,-0.270_dp/)
    !each index means 
    ! 0 : 0.00[K], 1 : 1.00[K], 2 : 1.10[K], 3 : 1.20[K], 4 : 1.30[K]
    ! 5 : 1.40[K], 6 : 1.50[K], 7 : 1.60[K], 8 : 1.70[K], 9 : 1.80[K]
    !10 : 1.90[K],11 : 2.00[K],12 : 2.05[K],13 : 2.10[K],14 : 2.15[K]
    do i=0,14
      if(temp>=table0(i).and.temp<table0(i+1)) exit
    enddo
    if(i==0) i =  1
    if(i>13) i = 13

    !interpolation 
    y0 = table0(i-1:i+1)
    y1 = table1(i-1:i+1)
    y_2 = table2(i-1:i+1)
    alp  = (temp-y0(2))*(temp-y0(3))/(y0(1)-y0(2))/(y0(1)-y0(3))*y1(1)&
          +(temp-y0(1))*(temp-y0(3))/(y0(2)-y0(1))/(y0(2)-y0(3))*y1(2)&
          +(temp-y0(1))*(temp-y0(2))/(y0(3)-y0(1))/(y0(3)-y0(2))*y1(3)
    alpp = (temp-y0(2))*(temp-y0(3))/(y0(1)-y0(2))/(y0(1)-y0(3))*y_2(1)&
          +(temp-y0(1))*(temp-y0(3))/(y0(2)-y0(1))/(y0(2)-y0(3))*y_2(2)&
          +(temp-y0(1))*(temp-y0(2))/(y0(3)-y0(1))/(y0(3)-y0(2))*y_2(3)
  endif
endif

end subroutine friction

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! This subroutine calculates density of each component
! for He4
subroutine density

!unit of temperature : T/Tc

use constant
use variable
implicit none

integer  :: i
real(dp) :: t,t1,t2,a(8,2)

!temperature
a(1:8,1) = (/0.230_dp,0.276_dp,0.322_dp,0.368_dp,&
             0.414_dp,0.460_dp,0.506_dp,0.552_dp/)
!rho_n
a(1:8,2) = (/0.774d-5,0.274d-4,0.162d-3,0.926d-3,&
             0.309d-2,0.749d-2,0.143d-1,0.362d-1/)

t = value%temp
rho_n0 = zero
rho_s0 = zero
rho_ns = zero
rho_sn = zero

if(value%He==4) then
  if(t<0.230_dp) then !T<0.5[K]
    rho_n0 = 0.002749_dp*t**4

  elseif(t<0.552_dp) then !0.5[K]<T<1.2[K]
    !interpolation
    do i=1,7
      if(t>=a(i,1).and.t<a(i+1,1)) exit
    enddo
    if(i>7) i = 7
    t1 = a(i  ,1)
    t2 = a(i+1,1)
    rho_n0 = (t-t2)/(t1-t2)*a(i  ,2) &
            +(t-t1)/(t2-t1)*a(i+1,2)

  else !T>1.2[K]
    rho_n0 = 0.900851_dp*(T**5.66123_dp)
  endif

  rho_s0 = one-rho_n0
  if(T>0.460_dp) then!if T<1[K]
    rho_ns = rho_n0/rho_s0
    rho_sn = rho_s0/rho_n0
  endif
endif

end subroutine density

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine coordinate
  use constant
  use variable
use qt_duct, only : iwall
  real(dp),parameter  :: alg=0.95d0
  real(dp)  :: atg
  real(dp)  :: eta

  dx = value%Box2(1)/Nx
  do ix=-1,Nx
!    x(ix)  = dx*(ix+0.5) - value%Box1(1)
    x(ix)  = dx*(ix+0.5)
    x2(ix) = dx*ix
  enddo
  x2(Nx+1) = dx*Nx
  
!=== x-y and x-z solid boundaries ===
  if( iwall.eq.1 ) then

  atg=log((1.0D0+alg)/(1.0D0-alg))/2.0D0
  do iy=1,Ny
    eta=atg*(-1.0D0+2.0D0*dble(iy)/dble(Ny))
    y2(iy)=(tanh(eta)/alg+1.0D0)/2.0D0 * value%Box2(2)
  enddo
  do iz=1,Nz
    eta=atg*(-1.0D0+2.0D0*dble(iz)/dble(Nz))
    z2(iz)=(tanh(eta)/alg+1.0D0)/2.0D0 * value%Box2(3)
  enddo

  end if

  y2(0)  = zero
  z2(0)  = zero

!=== periodic boundaries ===
  if( iwall.ne.1 ) then

  do iy=1,ny
    y2(iy) = iy*(value%box2(2)/ny) + y2(0)
  enddo
  do iz=1,nz
    z2(iz) = iz*(value%box2(3)/nz) + z2(0)
  enddo

  end if

  y2(Ny) = value%Box2(2)
  z2(Nz) = value%Box2(3)
  y2(-1) = -y2(1)
  z2(-1) = -z2(1)
  y2(Ny+1) = y2(Ny) + ( y2(Ny)-y2(Ny-1) )
  z2(Nz+1) = z2(Nz) + ( z2(Nz)-z2(Nz-1) )

  do iy=-1,Ny
    y(iy)   = half*( y2(iy)+y2(iy+1) )
    dy2(iy) = y2(iy+1) - y2(iy)
  enddo
  do iz=-1,Nz
    z(iz)   = half*( z2(iz)+z2(iz+1) )
    dz2(iz) = z2(iz+1) - z2(iz)
  enddo

  do iy=-1,Ny-1
    dy(iy)  = y(iy+1) - y(iy)
  enddo
  do iz=-1,Nz-1
    dz(iz)  = z(iz+1) - z(iz)
  enddo

endsubroutine coordinate

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
