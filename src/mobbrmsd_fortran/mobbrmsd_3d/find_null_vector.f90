!| Null vector of a near-singular real symmetric 4x4 matrix by Gaussian elimination.
!
!  The matrix is given by its lower triangle in pivot-first order:
!  \(A = \begin{pmatrix} a00 & a10 & a20 & a30 \\ a10 & a11 & a21 & a31 \\
!         a20 & a21 & a22 & a32 \\ a30 & a31 & a32 & a33 \end{pmatrix}\)
!  where |a00| must be the largest diagonal entry (caller handles pivoting).
!  Output (q0,q1,q2,q3) is the unit null vector in the SAME permuted order.
!  Requires THRESHOLD and DEGENERACY to be in scope.
  pure subroutine find_null_vector(a00, a10, a11, a20, a21, a22, a30, a31, a32, a33, q0, q1, q2, q3, w)
    real(RK), intent(inout) :: a00
    real(RK), intent(inout) :: a10, a11
    real(RK), intent(inout) :: a20, a21, a22
    real(RK), intent(inout) :: a30, a31, a32, a33
    real(RK), intent(inout) :: q0, q1, q2, q3, w(*)
    integer(IK), parameter  :: d3 = 1
    integer(IK), parameter  :: l1 = 1, l2 = 2, l3 = 3
    if (ABS(a00) < THRESHOLD) then
      a00 = ZERO
      call det3(a11, a21, a31, a21, a22, a32, a31, a32, a33, w(d3)); q0 = w(d3); a00 = a00 + w(d3) * w(d3)
      call det3(a10, a21, a31, a30, a32, a33, a20, a22, a32, w(d3)); q1 = w(d3); a00 = a00 + w(d3) * w(d3)
      call det3(a10, a11, a31, a20, a21, a32, a30, a31, a33, w(d3)); q2 = w(d3); a00 = a00 + w(d3) * w(d3)
      call det3(a10, a11, a21, a30, a31, a32, a20, a21, a22, w(d3)); q3 = w(d3); a00 = a00 + w(d3) * w(d3)
      if (a00 <= ZERO) then   ! all the cofactors vanish, e.g. the zero matrix
        q0 = ONE;  q1 = ZERO;  q2 = ZERO;  q3 = ZERO
        return
      end if
      a00 = ONE / SQRT(a00)
      q0 = q0 * a00;  q1 = q1 * a00;  q2 = q2 * a00;  q3 = q3 * a00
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
