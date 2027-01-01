!| Orthonormal basis of the vectors in \(\mathbb{R}^4\) orthogonal to \(c_i\) and \(c_j\).
!
!  Let \(E\) be the orthonormal basis of the complement of \(c_i\), given by the products of the quaternions
!  \(ui\), \(uj\) and \(uk\) with \(u=c_i/|c_i|\). The vectors \(Ey\) and \(Ez\) are returned, where \(y\) and
!  \(z\) are the basis of the complement of \(E^\top c_j\) in \(\mathbb{R}^3\).
!  No difference of nearly equal vectors is taken, so both are orthogonal to \(c_i\) and \(c_j\) within the
!  rounding error, also if \(c_i\) and \(c_j\) are nearly parallel. In this case, the direction itself is
!  sensitive to the input.
  pure subroutine null2(ci, cj, ns, ok)
    use mod_params, only: RK, IK, ZERO => RZERO, ONE => RONE
    implicit none
    real(RK), intent(in)  :: ci(4)
    !! The first vector. The norm is arbitrary.
    real(RK), intent(in)  :: cj(4)
    !! The second vector. The norm is arbitrary.
    real(RK), intent(out) :: ns(4, 2)
    !! Orthonormal basis, or 0 if `ok` is false.
    logical, intent(out)  :: ok
    !! False if a vector is 0, or if the two are exactly parallel in the working precision.
    real(RK)    :: u(4), E(4, 3), x(3), y(3), z(3), s
    integer(IK) :: i
    ns = ZERO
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
    ns(:, 1) = E(:, 1) * y(1) + E(:, 2) * y(2) + E(:, 3) * y(3)
    ns(:, 2) = E(:, 1) * z(1) + E(:, 2) * z(2) + E(:, 3) * z(3)
  end subroutine null2
