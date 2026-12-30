!| Orthonormal basis of the vectors in \(\mathbb{R}^4\) orthogonal to \(c_i\) and \(c_j\).
!
!  Let \(E\) be the basis of the complement of \(c_i\) by `complement4`. The vectors \(Ey\) and \(Ez\) are
!  returned, where \(y\) and \(z\) are the basis of the complement of \(E^\top c_j\) in \(\mathbb{R}^3\).
!  No difference of nearly equal vectors is taken, so both are orthogonal to \(c_i\) and \(c_j\) within the
!  rounding error, also if \(c_i\) and \(c_j\) are nearly parallel. In this case, the direction itself is
!  sensitive to the input.
!
!  Requires `ZERO`, `ONE`, `complement3` and `complement4` to be in scope.
  pure subroutine null2(ci, cj, ns, ok)
    real(RK), intent(in)  :: ci(4)
    !! The first vector. The norm is arbitrary.
    real(RK), intent(in)  :: cj(4)
    !! The second vector. The norm is arbitrary.
    real(RK), intent(out) :: ns(4, 2)
    !! Orthonormal basis, or 0 if `ok` is false.
    logical, intent(out)  :: ok
    !! False if a vector is 0, or if the two are exactly parallel in the working precision.
    real(RK) :: E(4, 3), x(3), y(3), z(3), s
    ns = ZERO
    s = ci(1)**2 + ci(2)**2 + ci(3)**2 + ci(4)**2
    ok = s > ZERO
    if (.not. ok) return
    call complement4(ci * (ONE / SQRT(s)), E)
    call project3(E, cj, x, ok)
    if (.not. ok) return
    call complement3(x, y, z)
    ns(:, 1) = E(:, 1) * y(1) + E(:, 2) * y(2) + E(:, 3) * y(3)
    ns(:, 2) = E(:, 1) * z(1) + E(:, 2) * z(2) + E(:, 3) * z(3)
  end subroutine null2

!| Unit vector in \(\mathbb{R}^4\) orthogonal to \(c_i\), \(c_j\) and \(c_k\).
!
!  With the basis \((u,v)\) by `null2` for \(c_i\) and \(c_j\), it is
!  \[ \frac{-(v^\top c_k)u+(u^\top c_k)v}{\sqrt{(u^\top c_k)^2+(v^\top c_k)^2}}, \]
!  which is orthogonal to the 3 vectors within the rounding error, also if they are nearly dependent.
!
!  Requires `ZERO`, `ONE` and `null2` to be in scope.
  pure subroutine null3(ci, cj, ck, q, ok)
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
    real(RK) :: ns(4, 2), a, b, s
    q = ZERO
    call null2(ci, cj, ns, ok)
    if (.not. ok) return
    a = ns(1, 1) * ck(1) + ns(2, 1) * ck(2) + ns(3, 1) * ck(3) + ns(4, 1) * ck(4)
    b = ns(1, 2) * ck(1) + ns(2, 2) * ck(2) + ns(3, 2) * ck(3) + ns(4, 2) * ck(4)
    s = MAX(ABS(a), ABS(b))
    ok = s > TINY(ONE)
    if (.not. ok) return
    a = a / s
    b = b / s
    s = ONE / SQRT(a * a + b * b)
    q = (a * s) * ns(:, 2) - (b * s) * ns(:, 1)
  end subroutine null3

!| Normalized components of a vector for the basis \(E\).
  pure subroutine project3(E, c, y, ok)
    real(RK), intent(in)    :: E(4, 3)
    !! Orthonormal basis.
    real(RK), intent(in)    :: c(4)
    !! The vector.
    real(RK), intent(inout) :: y(3)
    !! \(E^\top c/|E^\top c|\).
    logical, intent(inout)  :: ok
    !! False if \(E^\top c=0\).
    real(RK)    :: s
    integer(IK) :: i
    do i = 1, 3
      y(i) = E(1, i) * c(1) + E(2, i) * c(2) + E(3, i) * c(3) + E(4, i) * c(4)
    end do
    s = MAX(ABS(y(1)), ABS(y(2)), ABS(y(3)))
    ok = s > TINY(ONE)
    if (.not. ok) return
    y = y / s   ! for avoiding the underflow of the squares
    y = y * (ONE / SQRT(y(1)**2 + y(2)**2 + y(3)**2))
  end subroutine project3

