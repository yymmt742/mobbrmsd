!| Null vector of a near-singular real symmetric 4x4 matrix by Gaussian elimination.
!
!  The matrix is given by its lower triangle in pivot-first order:
!  \(A = \begin{pmatrix} a00 & a10 & a20 & a30 \\ a10 & a11 & a21 & a31 \\
!         a20 & a21 & a22 & a32 \\ a30 & a31 & a32 & a33 \end{pmatrix}\)
!  where |a00| must be the largest diagonal entry (caller handles pivoting).
!  Output (q0,q1,q2,q3) is the unit null vector in the SAME permuted order.
!
!  If a00 vanishes, the elimination is impossible, and the unit vector orthogonal to the other 3 rows is taken
!  in the same way as `null3`. If they are dependent, it is (1,0,0,0), because the row of a00 also vanishes
!  for a semidefinite matrix.
  pure subroutine find_null_vector(a00, a10, a11, a20, a21, a22, a30, a31, a32, a33, q0, q1, q2, q3, w)
    use mod_params, only: RK, IK, R4, ZERO => RZERO, ONE => RONE
    implicit none
    real(RK), intent(inout) :: a00
    real(RK), intent(inout) :: a10, a11
    real(RK), intent(inout) :: a20, a21, a22
    real(RK), intent(inout) :: a30, a31, a32, a33
    real(RK), intent(inout) :: q0, q1, q2, q3, w(*)
    integer(IK), parameter  :: l1 = 1, l2 = 2, l3 = 3
    real(RK), parameter     :: THRESHOLD = MERGE(1.0E-6_RK, 1.0E-12_RK, RK == R4)
    real(RK), parameter     :: DEGENERACY = MERGE(1.0E-3_RK, 1.0E-6_RK, RK == R4)
    real(RK)                :: u(4), v(4), t(4), E(4, 3), x(3), y(3), z(3), a, b, s
    integer(IK)             :: i
    if (ABS(a00) < THRESHOLD) then
      q0 = ONE;  q1 = ZERO;  q2 = ZERO;  q3 = ZERO
      ! Orthonormal basis E of the complement of the second row, the products of the quaternions ui, uj and uk
      s = a10**2 + a11**2 + a21**2 + a31**2
      if (s <= ZERO) return
      u = [a10, a11, a21, a31] * (ONE / SQRT(s))
      E(:, 1) = [-u(2), u(1), u(4), -u(3)]
      E(:, 2) = [-u(3), -u(4), u(1), u(2)]
      E(:, 3) = [-u(4), u(3), -u(2), u(1)]
      ! x = E^T (the third row), normalized. The largest element is taken out for avoiding the underflow.
      do i = 1, 3
        x(i) = E(1, i) * a20 + E(2, i) * a21 + E(3, i) * a22 + E(4, i) * a32
      end do
      s = MAX(ABS(x(1)), ABS(x(2)), ABS(x(3)))
      if (s <= TINY(ONE)) return
      x = x / s
      x = x * (ONE / SQRT(x(1)**2 + x(2)**2 + x(3)**2))
      ! Orthonormal basis y, z of the complement of x
      if (ABS(x(1)) > ABS(x(2))) then
        y = [-x(3), ZERO, x(1)] * (ONE / SQRT(x(1)**2 + x(3)**2))
      else
        y = [ZERO, x(3), -x(2)] * (ONE / SQRT(x(2)**2 + x(3)**2))
      end if
      z = [x(2) * y(3) - x(3) * y(2), x(3) * y(1) - x(1) * y(3), x(1) * y(2) - x(2) * y(1)]
      ! Vector in the plane of v and t, orthogonal to the last row
      v = E(:, 1) * y(1) + E(:, 2) * y(2) + E(:, 3) * y(3)
      t = E(:, 1) * z(1) + E(:, 2) * z(2) + E(:, 3) * z(3)
      a = v(1) * a30 + v(2) * a31 + v(3) * a32 + v(4) * a33
      b = t(1) * a30 + t(2) * a31 + t(3) * a32 + t(4) * a33
      s = MAX(ABS(a), ABS(b))
      if (s <= TINY(ONE)) return
      a = a / s
      b = b / s
      s = ONE / SQRT(a * a + b * b)
      a = a * s
      b = b * s
      q0 = a * t(1) - b * v(1)
      q1 = a * t(2) - b * v(2)
      q2 = a * t(3) - b * v(3)
      q3 = a * t(4) - b * v(4)
      return
    end if
    a00 = ONE / a00
    w(l1) = -a10 * a00
    w(l2) = -a20 * a00
    w(l3) = -a30 * a00
    a11 = a11 + a10 * w(l1)
    a21 = a21 + a20 * w(l1);  a22 = a22 + a20 * w(l2)
    a31 = a31 + a30 * w(l1);  a32 = a32 + a30 * w(l2);  a33 = a33 + a30 * w(l3)
    q1 = a22 * a33 - a32 * a32
    q2 = a31 * a32 - a21 * a33
    q3 = a21 * a32 - a31 * a22
    a00 = ABS(q1) + ABS(q2) + ABS(q3)
    if (a00 < DEGENERACY) then
      q1 = ZERO
      q2 = a11 * a33 - a31 * a31
      q3 = a21 * a31 - a11 * a32
      a00 = ABS(q2) + ABS(q3)
      if (a00 < DEGENERACY) then
        a00 = ABS(a11 * a22 - a21 * a21)
        if (a00 < DEGENERACY) then
          if (ABS(a11) > DEGENERACY) then
            q0 = w(l1) * a21 - w(l2) * a11
            q1 = a21;  q2 = -a11;  q3 = ZERO
            a00 = ONE / SQRT(q0 * q0 + q1 * q1 + q2 * q2)
            q0 = q0 * a00;  q1 = q1 * a00;  q2 = q2 * a00
          elseif (ABS(a22) > DEGENERACY) then
            q0 = w(l2) * a32 - w(l3) * a22
            q2 = a32;  q3 = -a22
            a00 = ONE / SQRT(q0 * q0 + q2 * q2 + q3 * q3)
            q0 = q0 * a00;  q2 = q2 * a00;  q3 = q3 * a00
          elseif (ABS(a33) > DEGENERACY) then
            q0 = w(l1) * a33 - w(l3) * a31
            q1 = a33;  q2 = ZERO;  q3 = -a31
            a00 = ONE / SQRT(q0 * q0 + q1 * q1 + q3 * q3)
            q0 = q0 * a00;  q1 = q1 * a00;  q3 = q3 * a00
          else
            q0 = ONE;  q2 = ZERO;  q3 = ZERO
          end if
        else
          q2 = ZERO
          q3 = ONE / SQRT(ONE + w(l3) * w(l3))
          q0 = w(l3) * q3
        end if
      else
        q0 = w(l2) * q2 + w(l3) * q3
        a00 = ONE / SQRT(q0 * q0 + q2 * q2 + q3 * q3)
        q0 = q0 * a00;  q2 = q2 * a00;  q3 = q3 * a00
      end if
    else
      q0 = w(l1) * q1 + w(l2) * q2 + w(l3) * q3
      a00 = ONE / SQRT(q0 * q0 + q1 * q1 + q2 * q2 + q3 * q3)
      q0 = q0 * a00;  q1 = q1 * a00;  q2 = q2 * a00;  q3 = q3 * a00
    end if
  end subroutine find_null_vector
