!| Unit tests for `mod_so3_cs`.
!
!  See `mod_so3_cs` for the definition of the constraint set \( \mathcal{C} \) and the bound \( u(K) \).
!  The regions are made by `s_bisect` of `mod_so3_axis`, so that each of them contains a given quaternion
!  \( \mathbf{q} \). Neither the stack nor the molecules are used.
!
!  1. `so3_cs_bilinear` gives \( \mathbf{a}^\top K \mathbf{b} \).
!  2. \( u(K) \ge \mathbf{q}^\top K \mathbf{q} \) for random matrices, including those of rank 1 whose
!     maximum is at \( \mathbf{q} \). The middle of the outer surface, \( \theta = \theta_2 \), is also
!     checked with the matrices for which the value is positive only around there.
!  3. The center is a unit quaternion in the region, and \( \mathbf{q} \) is not farther than the radius.
!  4. The radius and the error of the bound decrease in proportion to the width of the region.
!  5. \( u(I) = 1 \) for the identity matrix.
!  6. The region that is too large is reported by `is_valid`.
!  7. Quaternions on the boundaries, i.e. the identity, half turns and those with zeros.
!  8. `so3_cs_argmax` gives the same value, and its coefficients are a subgradient.
!
program test_so3_cs
  use mod_params, only: IK, RK, RZERO, RONE
  use mod_so3_axis, only: s_init, s_bisect, ang_to_S, rad_midpoint
  use mod_so3_cs, only: so3_cs, so3_cs_init, so3_cs_upper, so3_cs_argmax, so3_cs_bilinear
  use mod_unittest
  implicit none
  integer, parameter :: LK = SELECTED_INT_KIND(18)
  !! Kind of the integers of the random number generator.
  real(RK), parameter :: TOL = 64.0_RK * EPSILON(RONE)
  !! Tolerance for the rounding errors.
  integer(IK), parameter :: MAX_DEPTH = 10_IK
  !! Maximum number of the divisions. A division consists of four bisections.
#ifdef USE_REAL32
  integer, parameter :: place = 5
  !! Number of the decimal places to be compared.
#else
  integer, parameter :: place = 12
  !! Number of the decimal places to be compared.
#endif

  type(unittest) :: u
  !! Test manager.
  integer(LK) :: seed = 20270101_LK
  !! State of the random number generator.

  call u%init('so3_cs_bilinear')
  call test_bilinear()

  call u%init('so3_cs: random quaternions')
  call test_random()

  call u%init('so3_cs: quaternions on the boundaries')
  call test_boundary()

  call u%init('so3_cs_argmax')
  call test_argmax()

  call u%init('so3_cs: too large region')
  call test_too_large()

  call u%finish_and_terminate()

contains

  !---------------------------------------------------------------------
  ! Helpers
  !---------------------------------------------------------------------

  !| Random number uniformly distributed between -1 and 1, by the Park-Miller generator.
  function rnd() result(res)
    real(RK) :: res
    !! Random number.
    seed = MODULO(seed * 48271_LK, 2147483647_LK)
    res = REAL(2.0D0 * REAL(seed, KIND(0.0D0)) / 2147483647.0D0 - 1.0D0, RK)
  end function rnd

  !| Random unit quaternion, uniformly distributed, whose scalar part is not negative.
  function rnd_quat() result(res)
    real(RK) :: res(4)
    !! Unit quaternion.
    integer(IK) :: i
    do
      do i = 1, 4; res(i) = rnd(); end do
      if (SUM(res**2) <= RONE .and. SUM(res**2) > 0.01_RK) exit
    end do
    res = res / SQRT(SUM(res**2))
    if (res(1) < RZERO) res = -res
  end function rnd_quat

  !| Value of \( \mathbf{q}^\top K \mathbf{q} \).
  function quad(q, K) result(res)
    real(RK), intent(in) :: q(4)
    !! Quaternion.
    real(RK), intent(in) :: K(10)
    !! Packed symmetric matrix.
    real(RK) :: res
    !! Value.
    res = DOT_PRODUCT(q, MATMUL(unpack_sym(K), q))
  end function quad

  !| Full matrix of a packed symmetric matrix.
  function unpack_sym(K) result(res)
    real(RK), intent(in) :: K(10)
    !! Packed symmetric matrix.
    real(RK) :: res(4, 4)
    !! Full matrix.
    integer(IK) :: i, j, l
    l = 0
    do i = 1, 4
      do j = i, 4
        l = l + 1
        res(i, j) = K(l); res(j, i) = K(l)
      end do
    end do
  end function unpack_sym

  !| Bisect the whole set `4 * depth` times, taking the side of `q` every time.
  subroutine make_region(q, depth, ang, rad, oct)
    real(RK), intent(in) :: q(4)
    !! Unit quaternion whose scalar part is not negative.
    integer(IK), intent(in) :: depth
    !! Number of the cycles of the bisections.
    real(RK), intent(out) :: ang(4, 3)
    !! Intervals of the ratios.
    real(RK), intent(out) :: rad(4)
    !! Interval of the rotation angle.
    integer(IK), intent(out) :: oct(3)
    !! Signs.
    real(RK) :: ang_new(4, 3), rad_new(4), axis(4), m(2)
    integer(IK) :: step
    logical :: is_left
    oct = MERGE(-1_IK, 1_IK, q(2:4) < RZERO)
    call s_init(ang, rad)
    do step = 0, 4 * depth - 1
      call s_bisect(ang, rad, oct, step, .true., ang_new, rad_new, axis)
      if (MODULO(step, 4_IK) < 3) then
        is_left = DOT_PRODUCT(axis, q) >= RZERO
      else
        m = rad_midpoint(rad)
        is_left = SQRT(SUM(q(2:4)**2)) <= m(1)
      end if
      call s_bisect(ang, rad, oct, step, is_left, ang_new, rad_new, axis)
      ang = ang_new; rad = rad_new
    end do
  end subroutine make_region

  !| True if a quaternion is in a region.
  function contains_quat(ang, rad, oct, q) result(res)
    real(RK), intent(in) :: ang(4, 3)
    !! Intervals of the ratios.
    real(RK), intent(in) :: rad(4)
    !! Interval of the rotation angle.
    integer(IK), intent(in) :: oct(3)
    !! Signs.
    real(RK), intent(in) :: q(4)
    !! Unit quaternion whose scalar part is not negative.
    logical :: res
    !! True if all the constraints are satisfied within the rounding errors.
    real(RK) :: h(4, 6), s
    call ang_to_S(ang, oct, h(:, 1), h(:, 2), h(:, 3), h(:, 4), h(:, 5), h(:, 6))
    s = SQRT(SUM(q(2:4)**2))
    res = ALL(MATMUL(q, h) >= -TOL) .and. ALL(oct * q(2:4) >= -TOL) .and. &
          s >= rad(1) - TOL .and. s <= rad(3) + TOL
  end function contains_quat

  !---------------------------------------------------------------------
  ! Tests
  !---------------------------------------------------------------------

  !| The coefficients against the product of the full matrix.
  subroutine test_bilinear()
    real(RK) :: a(4), b(4), K(10)
    integer(IK) :: i, j
    do i = 1, 10
      do j = 1, 4; a(j) = rnd(); b(j) = rnd(); end do
      do j = 1, 10; K(j) = rnd(); end do
      call u%assert_almost_equal(DOT_PRODUCT(a, MATMUL(unpack_sym(K), b)), &
                                 DOT_PRODUCT(so3_cs_bilinear(a, b), K), 'a^T K b', place=place)
    end do
  end subroutine test_bilinear

  !| Check a region that contains `q`, and return its radius and the largest error of the bound.
  subroutine check_region(q, depth, ok, is_valid, radius, gap)
    real(RK), intent(in) :: q(4)
    !! Unit quaternion whose scalar part is not negative.
    integer(IK), intent(in) :: depth
    !! Number of the divisions.
    logical, intent(inout) :: ok(5)
    !! Results. They are set to false if the check fails.
    logical, intent(out) :: is_valid
    !! True if the bound is available.
    real(RK), intent(out) :: radius
    !! Size of the cone.
    real(RK), intent(out) :: gap
    !! Largest \( ( u(K) - \mathbf{q}^\top K \mathbf{q} ) / \lVert K \rVert \).
    type(so3_cs) :: cs
    real(RK) :: ang(4, 3), rad(4), K(10), p(4), c(4), h(4), x, v, nrm
    integer(IK) :: oct(3), i, j
    real(RK), parameter :: EYE(10) = [RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RONE, RZERO, RONE]
    call make_region(q, depth, ang, rad, oct)
    call so3_cs_init(ang, rad, oct, cs)
    ok(1) = ok(1) .and. contains_quat(ang, rad, oct, q)
    ok(2) = ok(2) .and. ABS(SUM(cs%center**2) - RONE) <= TOL .and. contains_quat(ang, rad, oct, cs%center)
    is_valid = cs%is_valid
    radius = RZERO; gap = RZERO
    if (.not. is_valid) return
    radius = cs%radius
    ok(3) = ok(3) .and. SQRT(SUM((q - cs%center)**2)) <= radius + TOL
    ok(4) = ok(4) .and. ABS(so3_cs_upper(cs, EYE) - RONE) <= TOL
    p(1) = rad(4)
    p(2:4) = rad(3) * cs%center(2:4) / SQRT(SUM(cs%center(2:4)**2))
    ! (h.q)(c.q) is positive only on the outer side of the plane h, which cuts off p from the region.
    ! The plane is close to p for large i.
    c = cs%center
    do i = 0, 12
      h(1) = -rad(3) * (RONE - 0.5_RK**i)
      h(2:4) = rad(4) * p(2:4) / rad(3)
      K = 0.5_RK * [2 * h(1) * c(1), h(1) * c(2) + h(2) * c(1), h(1) * c(3) + h(3) * c(1), &
                    h(1) * c(4) + h(4) * c(1), 2 * h(2) * c(2), h(2) * c(3) + h(3) * c(2), &
                    h(2) * c(4) + h(4) * c(2), 2 * h(3) * c(3), h(3) * c(4) + h(4) * c(3), 2 * h(4) * c(4)]
      ok(5) = ok(5) .and. so3_cs_upper(cs, K) >= quad(p, K) - TOL
    end do
    do i = 1, 5
      if (i == 1) then   ! the maximum is 1 at q
        K = [q(1)**2, q(1) * q(2), q(1) * q(3), q(1) * q(4), q(2)**2, q(2) * q(3), q(2) * q(4), &
             q(3)**2, q(3) * q(4), q(4)**2]
      else
        do j = 1, 10; K(j) = rnd(); end do
      end if
      nrm = SQRT(SUM(unpack_sym(K)**2))
      v = quad(q, K)
      x = so3_cs_upper(cs, K)
      ok(5) = ok(5) .and. x >= v - TOL * nrm
      gap = MAX(gap, (x - v) / nrm)
    end do
  end subroutine check_region

  !| Regions around random quaternions.
  subroutine test_random()
    integer(IK), parameter :: N = 300_IK
    real(RK) :: q(4), r, g, r_max, g_max, w
    integer(IK) :: depth, i, n_valid
    logical :: ok(5), is_valid
    character(2) :: c
    do depth = 1, MAX_DEPTH
      write (c, '(I2)') depth
      ok = .true.; r_max = RZERO; g_max = RZERO; n_valid = 0
      do i = 1, N
        q = rnd_quat()
        call check_region(q, depth, ok, is_valid, r, g)
        if (.not. is_valid) cycle
        n_valid = n_valid + 1
        r_max = MAX(r_max, r); g_max = MAX(g_max, g)
      end do
      call u%assert_true(ok(1), 'depth '//c//', region contains q')
      call u%assert_true(ok(2), 'depth '//c//', center is in the region')
      call u%assert_true(ok(3), 'depth '//c//', radius')
      call u%assert_true(ok(4), 'depth '//c//', u(I) = 1')
      call u%assert_true(ok(5), 'depth '//c//', u(K) >= q^T K q')
      if (depth < 3) cycle
      w = 0.5_RK**depth   ! width of the intervals relative to the whole range
      call u%assert_equal(N, n_valid, 'depth '//c//', bound is available')
      call u%assert_true(r_max <= 2.0_RK * w, 'depth '//c//', radius is proportional to the width')
      call u%assert_true(g_max <= 4.0_RK * w, 'depth '//c//', error is proportional to the width')
      print '(a,i3,2f10.4)', '# depth, radius / width, error / width', depth, r_max / w, g_max / w
    end do
  end subroutine test_random

  !| Regions that touch the boundaries of the whole set.
  subroutine test_boundary()
    real(RK) :: q(4), r, g
    integer(IK) :: depth, i
    logical :: ok(5), is_valid
    ok = .true.
    do depth = 1, MAX_DEPTH
      do i = 0, 15
        if (i == 0) cycle   ! all the elements are zero
        q = MERGE([RONE, -RONE, RONE, -RONE], [RZERO, RZERO, RZERO, RZERO], &
                  [BTEST(i, 0), BTEST(i, 1), BTEST(i, 2), BTEST(i, 3)])
        q = q / SQRT(SUM(q**2))
        call check_region(q, depth, ok, is_valid, r, g)
        if (depth >= 3) call u%assert_true(is_valid, 'bound is available')
      end do
    end do
    call u%assert_true(ok(1), 'region contains q')
    call u%assert_true(ok(2), 'center is in the region')
    call u%assert_true(ok(3), 'radius')
    call u%assert_true(ok(4), 'u(I) = 1')
    call u%assert_true(ok(5), 'u(K) >= q^T K q')
  end subroutine test_boundary

  !| `so3_cs_argmax` against `so3_cs_upper`.
  subroutine test_argmax()
    type(so3_cs) :: cs
    real(RK) :: ang(4, 3), rad(4), K(10), K2(10), m(10), x
    integer(IK) :: oct(3), i, j, depth
    logical :: ok(3)
    ok = .true.
    do depth = 3, MAX_DEPTH
      do i = 1, 20
        call make_region(rnd_quat(), depth, ang, rad, oct)
        call so3_cs_init(ang, rad, oct, cs)
        do j = 1, 10; K(j) = rnd(); K2(j) = rnd(); end do
        call so3_cs_argmax(cs, K, x, m)
        ok(1) = ok(1) .and. ABS(x - so3_cs_upper(cs, K)) <= TOL
        ok(2) = ok(2) .and. ABS(x - DOT_PRODUCT(m, K)) <= TOL
        ok(3) = ok(3) .and. DOT_PRODUCT(m, K2) <= so3_cs_upper(cs, K2) + TOL
      end do
    end do
    call u%assert_true(ok(1), 'same value')
    call u%assert_true(ok(2), 'coefficients give the value')
    call u%assert_true(ok(3), 'subgradient')
  end subroutine test_argmax

  !| The bound is not available for an octant with all the rotation angles, where some generators are
  !  orthogonal to each other.
  subroutine test_too_large()
    type(so3_cs) :: cs
    real(RK) :: ang(4, 3), rad(4)
    call s_init(ang, rad)
    call so3_cs_init(ang, rad, [1_IK, 1_IK, 1_IK], cs)
    call u%assert_false(cs%is_valid, 'not available')
    call u%assert_almost_equal(RONE, SUM(cs%center**2), 'center', place=place)
  end subroutine test_too_large

end program test_so3_cs
