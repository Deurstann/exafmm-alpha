module profiles
use constant
use variable
implicit none
private
public  profile_average
public  Poiseuille
public  flattened_Poiseuille
public  Poiseuille_plate
!**********************************************************************
contains
!**********************************************************************
subroutine profile_average
  real(dp)    ::  dy, dz
  real(dp)    ::  rr(3)
  real(dp)    ::  sum_u
  integer     ::  iy, iz
  integer     ::  iy_max, iz_max
  iy_max      = 100
  iz_max      = 100
  dy          = value%Box1(2) / iy_max
  dz          = value%Box1(3) / iz_max
  sum_u       = zero
  rr          = zero
  do iy=-iy_max,iy_max
  do iz=-iz_max,iz_max
    rr(1)     = zero
    rr(2)     = dy * iy 
    rr(3)     = dz * iz
    if(value%flowpattern==2) then
      sum_u   = sum_u + Poiseuille(rr,one)
    elseif(value%flowpattern==3) then
      sum_u   = sum_u + flattened_Poiseuille(rr,one)
    endif
  enddo
  enddo
  pro_ave   = sum_u / ( (2*iy_max+1)*(2*iz_max+1) )
endsubroutine profile_average

!**********************************************************************
function Poiseuille(rr,ave) result(u)
  real(dp),intent(in)   ::  rr(3)
  real(dp),intent(in)   ::  ave !the average of Poiseuille(rr,1)
  real(dp)      ::  u
  real(dp)      ::  mz, mb, my
  integer       ::  sig
  integer       ::  n, nmax
  nmax = 100
  u     = zero
  do n=1,nmax,2
    sig   = (-1)**( (n-1)/2 )
    mb    = arg(value%Box1(3),n)
    mz    = arg(rr(3),n)
    my    = arg(rr(2),n)
    u     = u + sig*( one - cosh(mz)/cosh(mb) )*cos(my)/(n**3)
  enddo
  u   = u / ave
endfunction Poiseuille

function arg(rr,n) result(res)
  real(dp),intent(in)      ::  rr
  integer,intent(in)       ::  n
  real(dp)        ::  res
  res   = n * pi * rr / value%Box2(2)
end function arg

!**********************************************************************
function flattened_Poiseuille(rr,ave) result(u)
  real(dp),intent(in)   ::  rr(3)
  real(dp),intent(in)   ::  ave
  real(dp),parameter    ::  rzero(3)=0
  real(dp)    ::  u
  real(dp)    ::  u_c
  real(dp)    ::  ratio_c
  ratio_c   = 0.7
  u_c       = Poiseuille(rzero,one) * ratio_c
  u   = max(u_c,Poiseuille(rr,one))
  u   = u/ave
endfunction flattened_Poiseuille

!**********************************************************************
function Poiseuille_plate(rr) result(u) !profile along y-direction
  real(dp),intent(in)   ::  rr(3)
  real(dp)      ::  u
  u   = 1.5_dp*( one - (rr(2)/value%Box1(2))**two )
endfunction Poiseuille_plate

!**********************************************************************
endmodule profiles
