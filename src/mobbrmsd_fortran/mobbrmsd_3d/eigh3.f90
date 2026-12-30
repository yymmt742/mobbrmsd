!| Eigenvalues in ascending order and orthonormal eigenvectors of a symmetric 3x3 matrix \(T\).
!
!  Let \(D=(T-\mu I)/\gamma\), where \(\mu=\mathrm{tr}T/3\) and \(\gamma^2=\mathrm{tr}(T-\mu I)^2/6\).
!  Its characteristic polynomial is \(e^3-3e-\det D\), and the root of the largest absolute value,
!  \[ e=\pm 2\cos\left(\frac{1}{3}\arccos\frac{|\det D|}{2}\right),\quad \sqrt{3}\le|e|\le 2, \]
!  with the sign of \(\det D\) is always isolated. Its eigenvector is a column of \(D^2+eD+(e^2-3)I\),
!  and the other two are obtained from the 2x2 problem in the complement. The eigenvectors are therefore
!  orthonormal, and the accuracy relative to \(\max|T_{ij}|\) is that of the rounding error, also if
!  eigenvalues are equal or nearly equal. No threshold for the degeneracy is used.
!
!  Requires `ZERO`, `HALF`, `ONE`, `TWO`, `THREE`, `SIX`, `ONETHIRD` and `cos_acos` to be in scope.
  pure subroutine eigh3(T, lam, U)
    real(RK), intent(in)    :: T(3, 3)
    !! Symmetric matrix. Only the upper triangle is referred to.
    real(RK), intent(inout) :: lam(3)
    !! Eigenvalues in ascending order.
    real(RK), intent(inout) :: U(3, 3)
    !! Orthonormal eigenvectors.
    real(RK)    :: mu, gamma, r, x, a, b, c, d, e, f, m1, m2, m3
    real(RK)    :: n(3), y(3), z(3), Dy(3), Dz(3), cs, sn, w1, w2
    integer(IK) :: i, j
    mu = (T(1, 1) + T(2, 2) + T(3, 3)) * ONETHIRD
    a = T(1, 1) - mu; b = T(1, 2); c = T(1, 3)
    d = T(2, 2) - mu; e = T(2, 3)
    f = T(3, 3) - mu
    ! The rounding error of mu is not negligible if the 3 eigenvalues are almost equal.
    x = (a + d + f) * ONETHIRD
    a = a - x; d = d - x; f = f - x
    mu = mu + x
    gamma = MAX(ABS(a), ABS(b), ABS(c), ABS(d), ABS(e), ABS(f))
    if (gamma <= TINY(ONE)) then   ! multiple of the identity
      lam = mu
      U = ZERO
      U(1, 1) = ONE; U(2, 2) = ONE; U(3, 3) = ONE
      return
    end if
    ! D = (T - mu) / gamma. The division by the largest element is for avoiding the underflow of the squares.
    x = ONE / gamma
    a = a * x; b = b * x; c = c * x; d = d * x; e = e * x; f = f * x
    x = SQRT((a * a + d * d + f * f + TWO * (b * b + c * c + e * e)) / SIX)
    gamma = gamma * x
    x = ONE / x
    a = a * x; b = b * x; c = c * x; d = d * x; e = e * x; f = f * x

    ! Isolated eigenvalue x of D and its eigenvector n
    r = HALF * (a * (d * f - e * e) - b * (b * f - c * e) + c * (b * e - c * d))
    x = MIN(ONE, ABS(r))
    call cos_acos(x, cs, w1, w2)
    x = SIGN(TWO * cs, r)
    m1 = a * a + b * b + c * c + x * a + x * x - THREE
    m2 = b * b + d * d + e * e + x * d + x * x - THREE
    m3 = c * c + e * e + f * f + x * f + x * x - THREE
    if (m1 >= m2 .and. m1 >= m3) then
      n = [m1, a * b + b * d + c * e + x * b, a * c + b * e + c * f + x * c]
    elseif (m2 >= m3) then
      n = [a * b + b * d + c * e + x * b, m2, b * c + d * e + e * f + x * e]
    else
      n = [a * c + b * e + c * f + x * c, b * c + d * e + e * f + x * e, m3]
    end if
    n = n * (ONE / SQRT(n(1)**2 + n(2)**2 + n(3)**2))

    ! Orthonormal basis y, z of the complement
    call complement3(n, y, z)
    Dy = [a * y(1) + b * y(2) + c * y(3), b * y(1) + d * y(2) + e * y(3), c * y(1) + e * y(2) + f * y(3)]
    Dz = [a * z(1) + b * z(2) + c * z(3), b * z(1) + d * z(2) + e * z(3), c * z(1) + e * z(2) + f * z(3)]
    if (x > ZERO) then
      i = 0
      j = 3
    else
      i = 1
      j = 1
    end if
    call eigh2(y(1) * Dy(1) + y(2) * Dy(2) + y(3) * Dy(3), &
               y(1) * Dz(1) + y(2) * Dz(2) + y(3) * Dz(3), &
               z(1) * Dz(1) + z(2) * Dz(2) + z(3) * Dz(3), lam(i + 1), lam(i + 2), cs, sn)
    U(:, i + 1) = cs * y - sn * z
    U(:, i + 2) = sn * y + cs * z
    U(:, j) = n
    lam(j) = -lam(i + 1) - lam(i + 2)   ! tr(D) = 0
    lam = mu + gamma * lam
  end subroutine eigh3

!| Orthonormal basis \(y,z\) of the vectors in \(\mathbb{R}^3\) orthogonal to a unit vector \(n\).
  pure subroutine complement3(n, y, z)
    real(RK), intent(in)    :: n(3)
    !! Unit vector.
    real(RK), intent(inout) :: y(3)
    !! The first vector of the basis.
    real(RK), intent(inout) :: z(3)
    !! The second vector of the basis, \(n\times y\).
    if (ABS(n(1)) > ABS(n(2))) then
      y = [-n(3), ZERO, n(1)] * (ONE / SQRT(n(1)**2 + n(3)**2))
    else
      y = [ZERO, n(3), -n(2)] * (ONE / SQRT(n(2)**2 + n(3)**2))
    end if
    z = [n(2) * y(3) - n(3) * y(2), n(3) * y(1) - n(1) * y(3), n(1) * y(2) - n(2) * y(1)]
  end subroutine complement3

!| Eigenpairs of \(\begin{pmatrix}a&b\\b&d\end{pmatrix}\) by a Jacobi rotation.
!
!  The eigenvectors are \((c,-s)^\top\) for `l1` and \((s,c)^\top\) for `l2`.
  pure subroutine eigh2(a, b, d, l1, l2, c, s)
    real(RK), intent(in)    :: a
    !! (1, 1) element.
    real(RK), intent(in)    :: b
    !! (1, 2) element.
    real(RK), intent(in)    :: d
    !! (2, 2) element.
    real(RK), intent(inout) :: l1
    !! The smaller eigenvalue.
    real(RK), intent(inout) :: l2
    !! The larger eigenvalue.
    real(RK), intent(inout) :: c
    !! Cosine of the angle of the rotation.
    real(RK), intent(inout) :: s
    !! Sine of the angle of the rotation.
    real(RK) :: h, t, z
    h = HALF * (d - a)
    z = ABS(h) + SQRT(h * h + b * b)
    if (z > ZERO) then
      t = b / z   ! |t| <= 1
    else
      t = ZERO
    end if
    z = ONE / SQRT(ONE + t * t)
    if (h >= ZERO) then
      l1 = a - t * b
      l2 = d + t * b
      c = z
      s = t * z
    else
      l1 = d - t * b
      l2 = a + t * b
      c = t * z
      s = z
    end if
  end subroutine eigh2

