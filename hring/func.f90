module functions

use constant
use variable,only : value,cn
implicit none

private
public :: BiotSavart,line_element,add,cross,BiotSavart2,line_element2,funclmx,funclmy,funclmz,xx2ww2

contains
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

function BiotSavart(np,ss,si) result(BS)

real(dp),intent(in) :: ss(3,npmax),si(3)
integer ,intent(in) :: np
integer  :: i,j
real(dp) :: BS(3),sj(3),sjp(3)
logical  :: bnd(3)

BS( 1:3) = zero
bnd(1:3) = value%bnd(1:3)==Prd

do i=1,np
  if(cn(2,i)>0) then
    sj( 1:3) = ss(1:3,     i )
    sjp(1:3) = ss(1:3,cn(2,i))

    !translate a point lying over a periodic boundary
    do j=1,3
      if(bnd(j)) then
        if(abs(sjp(j)-sj(j))>value%Box1(j)) then
          sjp(j) = sjp(j)-sign(value%Box2(j),sjp(j)-sj(j))
        endif
      endif
    enddo

! original BS analytical integral from  line element
    BS(1:3) = BS(1:3)+line_element(sj(1:3),sjp(1:3),si(1:3))
! new BS numerical integral from  line element using Legendre polynominal
!    BS(1:3) = BS(1:3)+line_element2(sj(1:3),sjp(1:3),si(1:3))
  endif
enddo

BS(1:3) = kappa4pi*BS(1:3)

end function BiotSavart

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

function line_element(sj,sjp,si) result(le)

real(dp),intent(in) :: sj(3),sjp(3),si(3)
real(dp) :: le(3)
real(dp) :: rrj(3),rrjp(3),rj,rjp,rjrjp,jdotjp

le   = zero
rrj  = sj -si
rrjp = sjp-si
rj   = sqrt(sum(rrj **2))
rjp  = sqrt(sum(rrjp**2))
! avoid point where sj=si or sjp=si
!!if(rj>coresize.and.rjp>coresize) then
  rjrjp   = rj*rjp
  jdotjp  = sum(rrj*rrjp)
!  le(1:3) = (rj+rjp)/(rjrjp*(rjrjp+jdotjp))*cross(rrj,rrjp)
  le(1:3) = (rj+rjp)/(rjrjp*(rjrjp+jdotjp)+1.0D-30)*cross(rrj,rrjp)
!!endif

end function line_element

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

function add(si,sp,nni,nnp) result(ss)

real(dp),intent(in) :: si(3),sp(3),nni(3),nnp(3)
real(dp)            :: R2,ds2,ds2_4,nn(3),ss(3)

nn    = half*(nni+nnp)
R2    = one/max(sum(nn**2),value%CURVmin**2)
ds2   = sum((sp-si)**2)
ds2_4 = ds2/four
!ss    = half*(si+sp)-R2*(one-sqrt(one-ds2_4/R2))*nn
ss    = half*(si+sp)-ds2_4/(one+sqrt(one-ds2_4/R2))*nn
end function add

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

function cross(xx,yy) result(zz)

real(dp),intent(in) :: xx(3),yy(3)
real(dp)            :: zz(3)

zz(1) = xx(2)*yy(3)-xx(3)*yy(2)
zz(2) = xx(3)*yy(1)-xx(1)*yy(3)
zz(3) = xx(1)*yy(2)-xx(2)*yy(1)

end function cross

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

function BiotSavart2(np,ss,si,npl) result(BS2)

real(dp),intent(in) :: ss(3,npmax),si(3)
integer ,intent(in) :: np,npl
integer  :: i,j
real(dp) :: BS2(3),sj(3),sjp(3)
logical  :: bnd(3)

BS2( 1:3) = zero
bnd(1:3) = value%bnd(1:3)==Prd

do i=1,np
  if(cn(2,i)>0) then
    sj( 1:3) = ss(1:3,     i )
    sjp(1:3) = ss(1:3,cn(2,i))

    !translate a point lying over a periodic boundary
    do j=1,3
      if(bnd(j)) then
        if(abs(sjp(j)-sj(j))>value%Box1(j)) then
          sjp(j) = sjp(j)-sign(value%Box2(j),sjp(j)-sj(j))
        endif
      endif
    enddo

! original BS analytical integral from  line element
!    BS(1:3) = BS(1:3)+line_element(sj(1:3),sjp(1:3),si(1:3))
! new BS numerical integral from  line element using Legendre polynominal
    BS2(1:3) = BS2(1:3)+line_element2(sj(1:3),sjp(1:3),si(1:3),npl)
  endif
enddo

BS2(1:3) = kappa4pi*BS2(1:3)

end function BiotSavart2

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! get the induced velocity from line element using legendre polynominal

function line_element2(sj,sjp,si,npl) result(le2)

real(dp),intent(in) :: sj(3),sjp(3),si(3)
integer,intent(in) :: npl
real(dp) :: le2(3)

integer :: n,i,k
integer,parameter :: nmaxpl=200
real(dp),dimension(nmaxpl) :: xx2,ww2
real(dp),dimension(0:nmaxpl) :: p
real(dp),dimension(nmaxpl) :: xx1,yy1,zz1,dsx,dsy,dsz,xrk,yrk,zrk,rk
real(dp) :: I3x,I3y,I3z,a,xa,ya,za
real(dp) :: spl(3)

le2   = zero

! Gauss Legendre formula

  n=npl
  xx2=0.d0;ww2=0.d0

  call zeroten(n,nmaxpl,xx2)

  do i=1,n
    a=0.d0
    call legendre(n,xx2(i),p,nmaxpl)
      do k=0,n-1
        a=a+dble(2*k+1)*(p(k))**2
      end do
    ww2(i)=2.d0/a
  end do

  xa=0.5D0*(sjp(1)-sj(1))
  ya=0.5D0*(sjp(2)-sj(2))
  za=0.5D0*(sjp(3)-sj(3))
  I3x=0.d0
  I3y=0.d0
  I3z=0.d0
  do i=1,n
    xx1(i)=xa*(xx2(i)+1.0D0)+sj(1)
    yy1(i)=ya*(xx2(i)+1.0D0)+sj(2)
    zz1(i)=za*(xx2(i)+1.0D0)+sj(3)
    dsx(i)=xa
    dsy(i)=ya
    dsz(i)=za
    spl(1)=si(1)-xx1(i)
    spl(2)=si(2)-yy1(i)
    spl(3)=si(3)-zz1(i)
    xrk(i)=spl(1)
    yrk(i)=spl(2)
    zrk(i)=spl(3)
    rk(i)=sqrt(sum(spl**2))
    I3x=I3x+ww2(i)*funclmx(dsx(i),dsy(i),dsz(i),xrk(i),yrk(i),zrk(i),rk(i))
    I3y=I3y+ww2(i)*funclmy(dsx(i),dsy(i),dsz(i),xrk(i),yrk(i),zrk(i),rk(i))
    I3z=I3z+ww2(i)*funclmz(dsx(i),dsy(i),dsz(i),xrk(i),yrk(i),zrk(i),rk(i))
  end do

! avoid point where sj=si or sjp=si
!!if(rj>coresize.and.rjp>coresize) then
  le2(1)=I3x
  le2(2)=I3y
  le2(3)=I3z
!!endif

end function line_element2

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! get xx2, ww2 for Gauss Legendre formula

subroutine xx2ww2(xx2,ww2,n)

integer :: n,i,k
integer,parameter :: nmaxpl=200
real(8),dimension(nmaxpl) :: xx2,ww2
real(8),dimension(0:nmaxpl) :: p
real(8) :: a

! Gauss Legendre formula

  xx2=0.d0;ww2=0.d0

  call zeroten(n,nmaxpl,xx2)

  do i=1,n
    a=0.d0
    call legendre(n,xx2(i),p,nmaxpl)
      do k=0,n-1
        a=a+dble(2*k+1)*(p(k))**2
      end do
    ww2(i)=2.d0/a
  end do

end subroutine xx2ww2

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! distance from source j to target i for geting the exact solution
! of Biot-Saverlt integral

function funclmx(dsx,dsy,dsz,xrk,yrk,zrk,rk)

real(8),intent(in) :: dsx,dsy,dsz,xrk,yrk,zrk,rk
real(8) :: funclmx
!funclmx=(dsy*zrk-dsz*yrk)/rk**3
funclmx=(dsy*zrk-dsz*yrk)/(rk+1e-30)**3

return

end function funclmx

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! distance from source j to target i for geting the exact solution
! of Biot-Saverlt integral

function funclmy(dsx,dsy,dsz,xrk,yrk,zrk,rk)

real(8),intent(in) :: dsx,dsy,dsz,xrk,yrk,zrk,rk
real(8) :: funclmy
!funclmy=(dsz*xrk-dsx*zrk)/rk**3
funclmy=(dsz*xrk-dsx*zrk)/(rk+1e-30)**3

return

end function funclmy

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! distance from source j to target i for geting the exact solution
! of Biot-Saverlt integral

function funclmz(dsx,dsy,dsz,xrk,yrk,zrk,rk)

real(8),intent(in) :: dsx,dsy,dsz,xrk,yrk,zrk,rk
real(8) :: funclmz
!funclmz=(dsx*yrk-dsy*xrk)/rk**3
funclmz=(dsx*yrk-dsy*xrk)/(rk+1e-30)**3

return

end function funclmz

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!   get Legendre polynominal
!       P_j(x) (j=0,1,2,...,N)
!
subroutine legendre(n,x,p,nmax)

implicit real(8)(a-h,o-z)
implicit integer(i-n)
integer,intent(in) :: n,nmax
real(8),intent(in) :: x
real(8),intent(out),dimension(0:nmax) :: p

p=0.d0
p(0)=1.d0
p(1)=x
do j=1,n-1
  p(j+1)=(dble(2*j+1)*x*p(j)-dble(j)*p(j-1))/dble(j+1)
end do

return

end subroutine legendre

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! get the location xx of Legendre polynominal = 0

subroutine zeroten(n,nmax,xx)

implicit real(8)(a-h,o-z)
implicit integer(i-n)
integer,intent(in) :: n,nmax
real(8),intent(out),dimension(nmax) :: xx
real(8),dimension(0:nmax) :: p

!pi=4.d0*datan(1.d0)
xx=0.d0

delta=1.d-10
eps=1.d-10
m=n/2

do i=1,m

a=dsin(pi*dble(n-2*i)/dble(2*n))
b=dsin(pi*dble(n-2*i+2)/dble(2*n))

call legendre(n,a,p,nmax)
fa=p(n)
call legendre(n,b,p,nmax)
fb=p(n)

if(fa*fb>0) then
  write(*,*) 'error a,b,  i==',i
  stop 'error in (SUBR) zeroten'
endif

fc=1.d0

do while(dabs(fc)>delta.and.dabs(a-b)>eps)
    diff=dabs(a-b)
    c=(a+b)/2.d0
    call legendre(n,c,p,nmax)
    fc=p(n)

    if(fc*fa>0.d0)then
      a=c ; fa=fc
    else
      b=c ; fb=fc
    end if
end do

xx(n-i+1)=c
xx(i)=-c

end do

return

end subroutine zeroten

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

end module functions
