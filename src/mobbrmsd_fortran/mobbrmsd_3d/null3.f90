!| Unit vector in \(\mathbb{R}^4\) orthogonal to \(c_i\), \(c_j\) and \(c_k\).
!
!  With the orthonormal basis \((v,w)\) of the complement of \(c_i\) and \(c_j\), made in the same way as
!  `null2`, it is
!  \[ \frac{-(w^\top c_k)v+(v^\top c_k)w}{\sqrt{(v^\top c_k)^2+(w^\top c_k)^2}}, \]
!  which is orthogonal to the 3 vectors within the rounding error, also if they are nearly dependent.
  pure subroutine null3(ci, cj, ck, q, ok)
    use mod_params, only: RK, IK, ZERO => RZERO, ONE => RONE
    implicit none
    real(RK), intent(in)  :: ci(4)
    !! The first vector. The norm is arbitrary.
    real(RK), intent(in)  :: cj(4)
    !! The second vector. The norm is arbitrary.
    real(RK), intent(in)  :: ck(4)
    !! The third vector. The norm is arbitrary.
    real(RK), intent(out) :: q(4)
    !! The unit vector, or 0 if `ok` is false.
    logical, intent(out)  :: ok
    !! False if the 3 vectors are exactly dependent in the working precision.
    real(RK)    :: u(4), v(4), w(4), E(4, 3), x(3), y(3), z(3), a, b, s
    integer(IK) :: i
    q = ZERO
    ! Orthonormal basis E of the complement of ci, the products of the quaternions ui, uj and uk
    s = ci(1)**2 + ci(2)**2 + ci(3)**2 + ci(4)**2
    ok = s > ZERO
    if (.not. ok) return
    u = ci * (ONE / SQRT(s))
    E(:, 1) = [-u(2), u(1), u(4), -u(3)]
    E(:, 2) = [-u(3), -u(4), u(1), u(2)]
    E(:, 3) = [-u(4), u(3), -u(2), u(1)]
    ! x = E^T cj, normalized. The largest element is taken out for avoiding the underflow.
    do i = 1, 3
      x(i) = E(1, i) * cj(1) + E(2, i) * cj(2) + E(3, i) * cj(3) + E(4, i) * cj(4)
    end do
    s = MAX(ABS(x(1)), ABS(x(2)), ABS(x(3)))
    ok = s > TINY(ONE)
    if (.not. ok) return
    x = x / s
    x = x * (ONE / SQRT(x(1)**2 + x(2)**2 + x(3)**2))
    ! Orthonormal basis y, z of the complement of x
    if (ABS(x(1)) > ABS(x(2))) then
      y = [-x(3), ZERO, x(1)] * (ONE / SQRT(x(1)**2 + x(3)**2))
    else
      y = [ZERO, x(3), -x(2)] * (ONE / SQRT(x(2)**2 + x(3)**2))
    end if
    z = [x(2) * y(3) - x(3) * y(2), x(3) * y(1) - x(1) * y(3), x(1) * y(2) - x(2) * y(1)]
    ! Vector in the plane of v and w, orthogonal to ck
    v = E(:, 1) * y(1) + E(:, 2) * y(2) + E(:, 3) * y(3)
    w = E(:, 1) * z(1) + E(:, 2) * z(2) + E(:, 3) * z(3)
    a = v(1) * ck(1) + v(2) * ck(2) + v(3) * ck(3) + v(4) * ck(4)
    b = w(1) * ck(1) + w(2) * ck(2) + w(3) * ck(3) + w(4) * ck(4)
    s = MAX(ABS(a), ABS(b))
    ok = s > TINY(ONE)
    if (.not. ok) return
    a = a / s
    b = b / s
    s = ONE / SQRT(a * a + b * b)
    q = (a * s) * w - (b * s) * v
  end subroutine null3
