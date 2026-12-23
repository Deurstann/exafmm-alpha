! Tests fmm_biot_savart in a duct periodic in x, with solid walls in y and z.
! The library receives vortex nodes and their links, and builds the Gauss points and wall mirrors.
! The reference sum below builds its own. The program returns a non-zero code if an error is too large.
program main
  implicit none

  interface
    subroutine set_box_values_cpp(b1, b2, trans_fmm, npl, njm, xx2, ww2) bind(C, name="set_box_values_cpp")
      use iso_c_binding
      real(c_double), intent(in) :: b1(3), b2(3)
      real(c_double), intent(in) :: trans_fmm
      integer(c_int), intent(in) :: npl, njm
      real(c_double), intent(in) :: xx2(npl), ww2(npl)
    end subroutine set_box_values_cpp
  end interface

  real(8), parameter :: pi = 3.14159265358979312d0
  integer, parameter :: npl = 8            ! Gauss points per segment
  integer, parameter :: njm = 9            ! copies of the duct: itself and 8 mirrors
  integer, parameter :: nring = 25         ! nodes of the half ring
  integer, parameter :: nloop = 24         ! number of closed loops
  integer, parameter :: nnode = 80         ! nodes per closed loop
  real(8) :: Box1(3), Box2(3), trans       ! half width, width, physical to FMM length factor
  real(8) :: xx2(npl), ww2(npl)
  real(8) :: ring(3,nring), loops(3,nloop*nnode)
  integer :: ringlink(2,nring), looplink(2,nloop*nnode)
  integer :: images, image_dim(3)
  logical :: ok

  xx2 = (/ -0.96028985647228249d0, -0.79666647739676466d0, &
           -0.52553240990292349d0, -0.18343464251973923d0, &
            0.18343464251973923d0,  0.52553240990292349d0, &
            0.79666647739676466d0,  0.96028985647228249d0 /)
  ww2 = (/  0.10122853635344867d0,  0.22238103446972909d0, &
            0.31370664588399411d0,  0.36268378337504503d0, &
            0.36268378337504503d0,  0.31370664588399411d0, &
            0.22238103446972909d0,  0.10122853635344867d0 /)
  Box1 = (/ 0.0015d0, 0.0005d0, 0.0005d0 /)
  Box2 = 2 * Box1
  trans = pi / Box1(1)
  call set_box_values_cpp(Box1, Box2, trans, npl, njm, xx2, ww2)

  images = 1
  image_dim = (/ 1, 0, 0 /)
  call fmm_init(images, image_dim)

  ok = .true.
  call make_half_ring(ring, ringlink)
  call check("half ring on a wall", nring, ring, ringlink, 1d-6)
  call make_loops(loops, looplink)
  call check("closed loops", nloop*nnode, loops, looplink, 3d-3)

  call fmm_finalize()
  if (.not. ok) stop 1

contains

  ! Half ring of radius 0.3 mm with both ends on the wall y = -Box1(2).
  subroutine make_half_ring(ss, cn)
    real(8), intent(out) :: ss(3,nring)
    integer, intent(out) :: cn(2,nring)
    real(8) :: t
    integer :: i
    do i = 1, nring
      t = pi * (i - 1) / (nring - 1)
      ss(:,i) = (/ 0d0, -Box1(2) + 3d-4 * sin(t), 3d-4 * cos(t) /)
      cn(:,i) = (/ i - 1, i + 1 /)
    end do
    ! A link of -2 marks an end on a wall normal to y.
    ss(2,1) = -Box1(2)
    ss(2,nring) = -Box1(2)
    cn(1,1) = -2
    cn(2,nring) = -2
  end subroutine make_half_ring

  ! Closed loops of radius 0.1 mm spread over the duct. Some of them cross the periodic ends in x.
  subroutine make_loops(ss, cn)
    real(8), intent(out) :: ss(3,nloop*nnode)
    integer, intent(out) :: cn(2,nloop*nnode)
    real(8), parameter :: radius = 1d-4
    real(8) :: c(3), e1(3), e2(3), t, ct, phi
    integer :: l, i, k
    do l = 1, nloop
      c(1) = (2 * (l - 0.5d0) / nloop - 1) * Box1(1)
      c(2) = (2 * modulo(l * 0.6180339887d0, 1d0) - 1) * (Box1(2) - 1.1d0 * radius)
      c(3) = (2 * modulo(l * 0.4142135624d0, 1d0) - 1) * (Box1(3) - 1.1d0 * radius)
      ct = 2 * modulo(l * 0.7320508076d0, 1d0) - 1
      phi = 2 * pi * modulo(l * 0.2360679775d0, 1d0)
      e1 = (/ -sin(phi), cos(phi), 0d0 /)
      e2 = (/ -ct * cos(phi), -ct * sin(phi), sqrt(1 - ct**2) /)
      do i = 1, nnode
        k = (l - 1) * nnode + i
        t = 2 * pi * (i - 1) / nnode
        ss(:,k) = c + radius * (cos(t) * e1 + sin(t) * e2)
        ss(1,k) = wrap(ss(1,k))
        cn(1,k) = (l - 1) * nnode + modulo(i - 2, nnode) + 1
        cn(2,k) = (l - 1) * nnode + modulo(i, nnode) + 1
      end do
    end do
  end subroutine make_loops

  ! Compares the FMM and the library's direct sum with the reference sum.
  subroutine check(name, n, ss, cn, tol)
    character(*), intent(in) :: name
    integer, intent(in) :: n
    real(8), intent(in) :: ss(3,n), tol
    integer, intent(in) :: cn(2,n)
    real(8) :: x(3,n), g(3,n), u(3,n), ud(3,n), uref(3,n), efmm, edir
    integer :: m
    m = n
    x = ss
    g(1:2,:) = cn
    g(3,:) = 1
    u = 0
    ud = 0
    call fmm_biot_savart(m, x, g, u)
    call direct_biot_savart(m, x, g, ud)
    call reference(n, ss, cn, uref)
    efmm = sqrt(sum((u - uref)**2) / sum(uref**2))
    edir = sqrt(sum((ud - uref)**2) / sum(uref**2))
    print '(a,a,es12.5,a,es12.5)', name, ": FMM error", efmm, ", direct error", edir
    ! Written so that a NaN fails.
    if (.not. (efmm < tol .and. edir < 1d-6)) then
      print '(a,a)', name, ": FAILED"
      ok = .false.
    end if
  end subroutine check

  ! Biot-Savart sum over 3 periods in x and one layer of mirrors in y and z, in FMM length units.
  subroutine reference(n, ss, cn, u)
    integer, intent(in) :: n, cn(2,n)
    real(8), intent(in) :: ss(3,n)
    real(8), intent(out) :: u(3,n)
    real(8), parameter :: eps2 = 1d-10
    real(8), allocatable :: xj(:,:), gj(:,:)
    real(8) :: dl(3), p(3), d(3), ui(3), sy, sz, r2, w
    integer :: i, j, k, ix, iy, iz, nj
    allocate( xj(3,27*npl*n), gj(3,27*npl*n) )
    nj = 0
    do j = 1, n
      if (cn(2,j) < 0) cycle
      dl = ss(:,cn(2,j)) - ss(:,j)
      dl(1) = wrap(dl(1))
      do k = 1, npl
        p = ss(:,j) + 0.5d0 * (xx2(k) + 1) * dl
        p(1) = wrap(p(1))
        do iz = -1, 1
          do iy = -1, 1
            sy = 1 - 2 * abs(iy)
            sz = 1 - 2 * abs(iz)
            do ix = -1, 1
              nj = nj + 1
              xj(:,nj) = trans * ((/ p(1), sy * p(2), sz * p(3) /) + (/ ix, iy, iz /) * Box2)
              ! A mirror keeps the vorticity component normal to the wall and flips the other two.
              gj(:,nj) = trans * 0.5d0 * ww2(k) * (/ sy * sz * dl(1), sz * dl(2), sy * dl(3) /)
            end do
          end do
        end do
      end do
    end do
    !$omp parallel do private(ui,j,d,r2,w)
    do i = 1, n
      ui = 0
      do j = 1, nj
        d = trans * ss(:,i) - xj(:,j)
        r2 = d(1)**2 + d(2)**2 + d(3)**2 + eps2
        w = 1 / (4 * pi * r2 * sqrt(r2))
        ui(1) = ui(1) + w * (gj(2,j) * d(3) - gj(3,j) * d(2))
        ui(2) = ui(2) + w * (gj(3,j) * d(1) - gj(1,j) * d(3))
        ui(3) = ui(3) + w * (gj(1,j) * d(2) - gj(2,j) * d(1))
      end do
      u(:,i) = ui
    end do
    deallocate( xj, gj )
  end subroutine reference

  ! Brings an x coordinate or difference back into the periodic box.
  real(8) function wrap(x)
    real(8), intent(in) :: x
    wrap = x - Box2(1) * nint(x / Box2(1))
  end function wrap

end program main
