module fmm_nodes

! Velocity of the vortex nodes from the FMM library built with "make lib_serial".
! The library receives the nodes and their links. It builds the Gauss points,
! the wall mirrors (y and z) and the periodic copies (x) itself.

use constant
use variable,only : value,np,cn
use functions,only : xx2ww2
use mpimod,only : myrank
implicit none
private
public :: node_velocity

interface
  subroutine set_box_values_cpp(b1,b2,trans,npl,njm,xx2,ww2) bind(C,name="set_box_values_cpp")
    use iso_c_binding
    real(c_double),intent(in) :: b1(3),b2(3)
    real(c_double),intent(in) :: trans
    integer(c_int),intent(in) :: npl,njm
    real(c_double),intent(in) :: xx2(*),ww2(*)
  end subroutine set_box_values_cpp
end interface

contains

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! Biot-Savart velocity ui [m/s] at the nodes ss1 [m], without the local induction term.
! Only rank 0 calls the library. ui is zero on the other ranks.
subroutine node_velocity(ss1,ui)

real(dp),intent(in)  :: ss1(3,npmax)
real(dp),intent(out) :: ui(3,np)
real(dp),allocatable :: links(:,:)
logical,save :: ready = .false.

ui = zero
if(myrank/=0 .or. np==0) return

if(.not.ready) then
  call set_geometry
  ready = .true.
endif
call check_nodes(ss1)

allocate(links(3,np))
links(1:2,1:np) = cn(1:2,1:np)
links(3  ,1:np) = zero
call fmm_biot_savart(np,ss1,links,ui)
deallocate(links)

! The library works on lengths multiplied by length_scale().
ui = ui*kappa*length_scale()

end subroutine node_velocity

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! Factor that turns the periodic length into 2 pi.
real(dp) function length_scale()

length_scale = two*pi/value%Box2(1)

end function length_scale

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! Gives the library the box and the quadrature rule. Stops if it cannot build the mirrors.
subroutine set_geometry

integer,parameter :: nmaxpl = 200 ! array size used in xx2ww2
integer,parameter :: npl = 8      ! Gauss points per segment
integer,parameter :: njm = 9      ! copies of the duct: itself and 8 mirrors
real(8) :: xx2(nmaxpl),ww2(nmaxpl)

if(any(value%bnd(1:3)/=(/Prd,Sld,Sld/))) then
  stop 'stop here. fmm_nodes needs a periodic x and solid walls in y and z'
endif

call xx2ww2(xx2,ww2,npl)
call set_box_values_cpp(value%Box1,value%Box2,length_scale(),npl,njm,xx2,ww2)

end subroutine set_geometry

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! Stops if a node is outside the cube of the FMM tree. Reports a node outside the walls.
subroutine check_nodes(ss1)

real(dp),intent(in) :: ss1(3,npmax)
integer :: i

do i=1,np
  if(any(abs(ss1(2:3,i))>value%Box1(2:3)) .or. abs(ss1(1,i))>value%Box1(1)) then
    write(*,'(a,i9,1p,3e15.6)') 'node outside the duct: i,ss1(1:3) ',i,ss1(1:3,i)
    if(any(abs(ss1(1:3,i))>value%Box1(1))) stop 'stop here fmm_nodes'
  endif
enddo

end subroutine check_nodes

end module fmm_nodes
