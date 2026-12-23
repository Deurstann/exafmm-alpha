module constant

implicit none
integer ,parameter :: dp = kind(1.d0) !default

!constant
!integer ,parameter :: npmax = 1000000
!integer ,parameter :: npmax = 10000000
integer ,parameter :: npmax = 100000000
real(dp),parameter :: e4 = 1.28402541668774_dp !e^(1/4)
real(dp),parameter :: pi = 3.1415926535897932_dp
real(dp),parameter :: m3 = 5.0082336d-27  ![kg]
real(dp),parameter :: m4 = 6.6464758d-27  ![kg]
real(dp),parameter :: hbar =  1.05457266d-34 ![Js]
real(dp),parameter :: kB   =  1.380658d-23   ![J/K]
real(dp),parameter :: NA   =  6.0221367d23   ![1/mol]
real(dp),parameter :: zero   =  0.0_dp, one   =  1.0_dp
real(dp),parameter :: two    =  2.0_dp, three =  3.0_dp
real(dp),parameter :: four   =  4.0_dp, five  =  5.0_dp
real(dp),parameter :: six    =  6.0_dp, ten   = 10.0_dp
real(dp),parameter :: thirty = 30.0_dp, sixty = 60.0_dp
real(dp),parameter :: half =    0.5_dp, tny   = 1.d-8

integer,parameter :: yz_plane = -1, zx_plane = -2, xy_plane = -3
integer,parameter :: Box = 1
integer,parameter :: Sld = 1, Prd = 2
integer,parameter :: No  = 0, Yes = 1


real(dp) :: kappa,kappa4pi
real(dp) :: coresize
real(dp) :: nu = one
real(dp) :: alpha,alphap
real(dp) :: rho_n0,rho_s0
real(dp) :: rho_ns,rho_sn
real(dp) :: pro_ave
!rho_ns = rho_n0/rho_s0
!rho_sn = rho_s0/rho_n0

!integer,parameter    ::  Nx=80
!integer,parameter    ::  Nx=32
!integer,parameter    ::  Ny=32
!integer,parameter    ::  Nz=32
!integer,parameter    ::  Nx=40
!integer,parameter    ::  Ny=40
!integer,parameter    ::  Nz=40
integer,parameter    ::  Nx=64
integer,parameter    ::  Ny=64
integer,parameter    ::  Nz=64
integer,parameter    ::  Nx2=int(Nx/2)
integer,parameter    ::  Ny2=int(Ny/2)
integer,parameter    ::  Nz2=int(Nz/2)

integer     ::  ix, iy, iz

real(dp)    ::  dx
real(dp)    ::  dy(-1:Ny)
real(dp)    ::  dz(-1:Nz)
real(dp)    ::  dy2(-1:Ny)
real(dp)    ::  dz2(-1:Nz)

real(dp)    ::  x(-1:Nx)
real(dp)    ::  y(-1:Ny)
real(dp)    ::  z(-1:Nz)
real(dp)    ::  x2(-1:Nx+1)
real(dp)    ::  y2(-1:Ny+1)
real(dp)    ::  z2(-1:Nz+1)

end module constant

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

module variable

use constant
implicit none
!parameter
type vtype
  character(30) :: dir1,dir2
  integer  :: filetype1,filetype2
  integer  :: continue,output,repeat
  integer  :: l_unit,t_unit
  integer  :: He
  integer  :: fig
  integer  :: bnd(3)
  integer  :: flowpattern
  integer  :: nstart_les
  integer  :: nskip_les
  real(dp) :: dt
  real(dp) :: temp
  real(dp) :: hmin,hmax
  real(dp) :: Box1(3),Box2(3)
  real(dp) :: vn(3),va(3)
  real(dp) :: dist
  real(dp) :: Rring
  real(dp) :: t_int
  real(dp) :: CURVmin
  real(dp) :: rho
  real(dp) :: myu
end type vtype

type(vtype) :: value
integer     :: np
integer     :: cn(2,npmax)
real(dp)    :: ss(3,npmax)
real(dp)    :: vd(npmax)
real(dp)    :: time = zero

real(dp)    ::  meshed_vn(3,-1:nx+1,-1:ny,-1:nz)

end module variable
