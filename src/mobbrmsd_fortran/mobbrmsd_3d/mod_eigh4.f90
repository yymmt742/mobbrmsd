!| Eigensolver for a real symmetric 4x4 matrix.
!
!  `eigh4` gives the eigenvalues and the orthonormal eigenvectors by Ferrari's method, with the accuracy of
!  the rounding error also for degenerate matrices. See `eigh4` for the algorithm.
module mod_eigh4
  use mod_params, only: IK, RK, ZERO => RZERO, HALF => RHALF, ONE => RONE, TWO => RTWO, FOUR => RFOUR
  implicit none
  private

  public :: eigh4_worksize
  public :: eigh4

  real(RK), parameter :: ONETHIRD = 1.0_RK / 3.0_RK

contains

!| Inquire function for memory size of eigh4.
  pure elemental function eigh4_worksize() result(res)
    integer(IK) :: res
    !! The minimum memory size required by eigh4.
    res = 32
  end function eigh4_worksize

!| Eigenvalues and eigenvectors of a real symmetric 4x4 matrix \(K\) by Ferrari's method.
!
!  The eigenvalues are in ascending order, \(\lambda_1\le\lambda_2\le\lambda_3\le\lambda_4\), and the
!  eigenvectors `V(:, i)` are orthonormal. Both are accurate to the rounding error relative to
!  \(\max|K_{ij}|\), also if eigenvalues are equal or nearly equal. No threshold for the degeneracy is used.
!
!  **Largest gap.** Let \(A=K-(\mathrm{tr}K/4)I\). Any symmetric \(A\) with \(\mathrm{tr}A=0\) is the matrix
!  of `build_K` for some 3x3 matrix \(C\). With the singular values
!  \(\sigma_1\ge\sigma_2\ge|\sigma_3|\) of \(C\), where \(\sigma_3\) has the sign of \(\det C\),
!  the eigenvalues of \(A\) are
!  \[ -\sigma_1-\sigma_2+\sigma_3,\quad -\sigma_1+\sigma_2-\sigma_3,\quad
!      \sigma_1-\sigma_2-\sigma_3,\quad \sigma_1+\sigma_2+\sigma_3, \]
!  and the gaps between the neighbors are
!  \[ 2(\sigma_2-\sigma_3),\quad 2(\sigma_1-\sigma_2),\quad 2(\sigma_2+\sigma_3). \]
!  The largest gap is not less than \(\sigma_1\), while \(|\lambda_i|\le 3\sigma_1\). The spectrum is
!  therefore always divided into two well separated parts at the largest gap. The invariant subspace of
!  each part is well conditioned, and the degeneracy remains only inside a part, where any orthonormal
!  basis is valid.
!
!  **Eigenvalues.** The characteristic polynomial \(\lambda^4+p\lambda^2+q\lambda+r\) is factorized as
!  \[ (\lambda^2+\beta\lambda+m+c)(\lambda^2-\beta\lambda+m-c),\quad
!     m=\frac{\beta^2+p}{2},\quad c=-\frac{q}{2\beta}, \]
!  where \(\beta^2\) is a root of the resolvent cubic. Its roots are \(4\sigma_i^2\), and the largest one is
!  taken. Then \(\beta=2\sigma_1\) never vanishes for \(A\ne 0\), and the division by \(\beta\) is safe.
!
!  **Eigenvectors.**
!
!  - If the middle gap is the largest, the factors above belong to \(\{\lambda_1,\lambda_2\}\) and
!    \(\{\lambda_3,\lambda_4\}\). A factor evaluated at \(A\) vanishes on its own eigenvectors,
!    so its range is the subspace of the other pair. See `eigh4_pair`.
!  - Otherwise \(x=\lambda_1\) or \(x=\lambda_4\) is isolated. Its eigenvector \(u\) is a column of
!    \(A^3+xA^2+(x^2+p)A+(x^3+px+q)I\). The products of the quaternion \(u\) and \(i,j,k\) are an orthonormal
!    basis of the complement, in which the rest is a 3x3 problem. See `eigh4_triple`
!    and `eigh3`.
!
!  \(A\) is scaled by a power of 2 at first, so the accuracy does not depend on the scale of \(K\).
  pure subroutine eigh4(K, lam, V, W)
    real(RK), intent(in)    :: K(10)
    !! Upper triangle of the matrix in the row-major order,
    !! \(K_{11},K_{12},K_{13},K_{14},K_{22},K_{23},K_{24},K_{33},K_{34},K_{44}\).
    real(RK), intent(out)   :: lam(4)
    !! Eigenvalues in ascending order.
    real(RK), intent(out)   :: V(4, 4)
    !! Orthonormal eigenvectors, `V(:, i)` for `lam(i)`.
    real(RK), intent(inout) :: W(*)
    !! Working memory of `eigh4_worksize()` elements. W(1:16) is the scaled \(A\) and W(17:32)
    !! is its square.
    real(RK)    :: s, tr, x, p, q, r, rho, y, beta, m, c, d1, d2, w1, w2
    real(RK)    :: a11, a12, a13, a14, a22, a23, a24, a33, a34, a44
    real(RK)    :: b11, b12, b13, b14, b22, b23, b24, b33, b34, b44
    integer(IK) :: i

    ! Shift to tr(A) = 0. The rounding error of the shift is removed by the second one, because it is not
    ! negligible if K is almost a multiple of the identity.
    tr = (K(1) + K(5) + K(8) + K(10)) * HALF * HALF
    a11 = K(1) - tr; a22 = K(5) - tr; a33 = K(8) - tr; a44 = K(10) - tr
    x = (a11 + a22 + a33 + a44) * HALF * HALF
    a11 = a11 - x; a22 = a22 - x; a33 = a33 - x; a44 = a44 - x
    s = MAX(ABS(a11), ABS(a22), ABS(a33), ABS(a44), &
            ABS(K(2)), ABS(K(3)), ABS(K(4)), ABS(K(6)), ABS(K(7)), ABS(K(9)))
    if (s <= TINY(ONE)) then   ! multiple of the identity
      lam = tr
      V = ZERO
      do i = 1, 4
        V(i, i) = ONE
      end do
      return
    end if

    ! Scale by a power of 2, which is exact.
    x = SCALE(ONE, -EXPONENT(s))
    s = SCALE(ONE, EXPONENT(s))
    a11 = a11 * x; a12 = K(2) * x; a13 = K(3) * x; a14 = K(4) * x
    a22 = a22 * x; a23 = K(6) * x; a24 = K(7) * x
    a33 = a33 * x; a34 = K(9) * x; a44 = a44 * x

    ! B = A^2
    b11 = a11 * a11 + a12 * a12 + a13 * a13 + a14 * a14
    b12 = a11 * a12 + a12 * a22 + a13 * a23 + a14 * a24
    b13 = a11 * a13 + a12 * a23 + a13 * a33 + a14 * a34
    b14 = a11 * a14 + a12 * a24 + a13 * a34 + a14 * a44
    b22 = a12 * a12 + a22 * a22 + a23 * a23 + a24 * a24
    b23 = a12 * a13 + a22 * a23 + a23 * a33 + a24 * a34
    b24 = a12 * a14 + a22 * a24 + a23 * a34 + a24 * a44
    b33 = a13 * a13 + a23 * a23 + a33 * a33 + a34 * a34
    b34 = a13 * a14 + a23 * a24 + a33 * a34 + a34 * a44
    b44 = a14 * a14 + a24 * a24 + a34 * a34 + a44 * a44

    ! Characteristic polynomial from tr(A^2), tr(A^3) and tr(A^4)
    p = -HALF * (b11 + b22 + b33 + b44)
    q = -ONETHIRD * (a11 * b11 + a22 * b22 + a33 * b33 + a44 * b44 &
                     + TWO * (a12 * b12 + a13 * b13 + a14 * b14 + a23 * b23 + a24 * b24 + a34 * b34))
    r = b11 * b11 + b22 * b22 + b33 * b33 + b44 * b44 &
        + TWO * (b12 * b12 + b13 * b13 + b14 * b14 + b23 * b23 + b24 * b24 + b34 * b34)
    r = HALF * (p * p - HALF * r)

    ! Largest root of the resolvent cubic, y = beta^2, by the trigonometric method.
    ! All the roots are real, so the argument x is in [-1, 1] except for the rounding error.
    rho = SQRT(MAX(ZERO, (p * p / 12.0_RK + r) * ONETHIRD))
    w1 = HALF * (p**3 / 108.0_RK + q * q / 8.0_RK - p * r * ONETHIRD)
    w2 = rho**3
    if (ABS(w1) < w2) then
      x = w1 / w2
    else
      x = SIGN(ONE, w1)
    end if
    call cos_acos(x, y, w1, w2)
    y = FOUR * rho * y - TWO * ONETHIRD * p

    ! Roots of the two quadratic factors
    beta = SQRT(y)
    m = HALF * (y + p)
    c = -HALF * q / beta
    d1 = SQRT(MAX(ZERO, y - FOUR * (m + c)))
    d2 = SQRT(MAX(ZERO, y - FOUR * (m - c)))
    lam(1) = HALF * (-beta - d1)
    lam(2) = HALF * (-beta + d1)
    lam(3) = HALF * (beta - d2)
    lam(4) = HALF * (beta + d2)

    W(1:4) = [a11, a12, a13, a14]
    W(5:8) = [a12, a22, a23, a24]
    W(9:12) = [a13, a23, a33, a34]
    W(13:16) = [a14, a24, a34, a44]
    W(17:20) = [b11, b12, b13, b14]
    W(21:24) = [b12, b22, b23, b24]
    W(25:28) = [b13, b23, b33, b34]
    W(29:32) = [b14, b24, b34, b44]

    ! Eigenvectors. The eigenvalues are replaced by the Rayleigh quotients, which are more accurate.
    if (lam(3) - lam(2) >= MAX(lam(4) - lam(3), lam(2) - lam(1))) then
      call eigh4_pair(W(1), W(17), -beta, m - c, lam(1), V(1, 1))
      call eigh4_pair(W(1), W(17), beta, m + c, lam(3), V(1, 3))
    else
      if (lam(4) - lam(3) >= lam(2) - lam(1)) then
        x = lam(4)
      else
        x = lam(1)
      end if
      call eigh4_triple(W(1), W(17), x, p, q, lam, V)
    end if
    lam = lam * s + tr
  end subroutine eigh4

!| Two eigenpairs of \(A\) in the range of \(M=A^2+gA+hI\), whose rank is 2.
!
!  \(M\) is positive semidefinite, because it is a quadratic factor of the characteristic polynomial
!  that vanishes at the other two eigenvalues. An orthonormal basis of the range is made from two columns by
!  the Cholesky decomposition with pivoting, and \(A\) is diagonalized in it.
  pure subroutine eigh4_pair(A, B, g, h, lam, V)
    real(RK), intent(in)    :: A(4, 4)
    !! Symmetric matrix \(A\).
    real(RK), intent(in)    :: B(4, 4)
    !! \(A^2\).
    real(RK), intent(in)    :: g
    !! Coefficient of \(A\).
    real(RK), intent(in)    :: h
    !! Coefficient of \(I\).
    real(RK), intent(inout) :: lam(2)
    !! Eigenvalues in ascending order.
    real(RK), intent(inout) :: V(4, 2)
    !! Orthonormal eigenvectors.
    real(RK)    :: d(4), u(4), z(4), Au(4), Az(4), x, p, q, s, h2, r, t, cs, sn
    integer(IK) :: i, j, l
    do i = 1, 4
      d(i) = B(i, i) + g * A(i, i) + h
    end do
    j = 1
    do i = 2, 4
      if (d(i) > d(j)) j = i
    end do
    u = B(:, j) + g * A(:, j)
    u(j) = u(j) + h
    ! Diagonal of the Schur complement. The pivot itself is excluded.
    d = d - u * u / d(j)
    d(j) = -ONE
    l = 1
    do i = 2, 4
      if (d(i) > d(l)) l = i
    end do
    x = ONE / SQRT(u(1)**2 + u(2)**2 + u(3)**2 + u(4)**2)
    u = u * x
    z = B(:, l) + g * A(:, l)
    z(l) = z(l) + h
    do i = 1, 2   ! twice, for the orthogonality
      x = u(1) * z(1) + u(2) * z(2) + u(3) * z(3) + u(4) * z(4)
      z = z - x * u
    end do
    x = ONE / SQRT(z(1)**2 + z(2)**2 + z(3)**2 + z(4)**2)
    z = z * x
    do i = 1, 4
      Au(i) = A(1, i) * u(1) + A(2, i) * u(2) + A(3, i) * u(3) + A(4, i) * u(4)
      Az(i) = A(1, i) * z(1) + A(2, i) * z(2) + A(3, i) * z(3) + A(4, i) * z(4)
    end do
    ! 2x2 problem for (p, q; q, s) by a Jacobi rotation
    p = u(1) * Au(1) + u(2) * Au(2) + u(3) * Au(3) + u(4) * Au(4)
    q = u(1) * Az(1) + u(2) * Az(2) + u(3) * Az(3) + u(4) * Az(4)
    s = z(1) * Az(1) + z(2) * Az(2) + z(3) * Az(3) + z(4) * Az(4)
    h2 = HALF * (s - p)
    r = ABS(h2) + SQRT(h2 * h2 + q * q)
    if (r > ZERO) then
      t = q / r   ! |t| <= 1
    else
      t = ZERO
    end if
    r = ONE / SQRT(ONE + t * t)
    if (h2 >= ZERO) then
      lam(1) = p - t * q
      lam(2) = s + t * q
      cs = r
      sn = t * r
    else
      lam(1) = s - t * q
      lam(2) = p + t * q
      cs = t * r
      sn = r
    end if
    V(:, 1) = cs * u - sn * z
    V(:, 2) = sn * u + cs * z
  end subroutine eigh4_pair

!| All the eigenpairs of \(A\), if the smallest or the largest eigenvalue \(x\) is isolated.
!
!  \(\mathrm{tr}A=0\) is assumed. By the Cayley-Hamilton theorem, \(M=A^3+xA^2+(x^2+p)A+(x^3+px+q)I\) is
!  \(uu^\top\) times \(\prod_{\lambda_i\ne x}(x-\lambda_i)\), where \(u\) is the eigenvector for \(x\).
!  \(u\) is the normalized column with the largest diagonal element.
  pure subroutine eigh4_triple(A, B, x, p, q, lam, V)
    real(RK), intent(in)    :: A(4, 4)
    !! Symmetric matrix \(A\).
    real(RK), intent(in)    :: B(4, 4)
    !! \(A^2\).
    real(RK), intent(in)    :: x
    !! The isolated eigenvalue. The largest one if positive, and the smallest one if negative.
    real(RK), intent(in)    :: p
    !! Coefficient of \(\lambda^2\) of the characteristic polynomial.
    real(RK), intent(in)    :: q
    !! Coefficient of \(\lambda\) of the characteristic polynomial.
    real(RK), intent(inout) :: lam(4)
    !! Eigenvalues in ascending order.
    real(RK), intent(inout) :: V(4, 4)
    !! Orthonormal eigenvectors.
    real(RK)    :: g, h, d(4), u(4), E(4, 3), AE(4, 3), T(3, 3), U3(3, 3)
    integer(IK) :: i, j
    g = x * x + p
    h = x * g + q
    do i = 1, 4
      d(i) = ABS(A(1, i) * B(1, i) + A(2, i) * B(2, i) + A(3, i) * B(3, i) + A(4, i) * B(4, i) &
     &           + x * B(i, i) + g * A(i, i) + h)
    end do
    j = 1
    do i = 2, 4
      if (d(i) > d(j)) j = i
    end do
    do i = 1, 4
      u(i) = A(1, i) * B(1, j) + A(2, i) * B(2, j) + A(3, i) * B(3, j) + A(4, i) * B(4, j) &
     &       + x * B(i, j) + g * A(i, j)
    end do
    u(j) = u(j) + h
    u = u * (ONE / SQRT(u(1)**2 + u(2)**2 + u(3)**2 + u(4)**2))

    ! Orthonormal basis of the complement, the products of the quaternions ui, uj and uk
    E(:, 1) = [-u(2), u(1), u(4), -u(3)]
    E(:, 2) = [-u(3), -u(4), u(1), u(2)]
    E(:, 3) = [-u(4), u(3), -u(2), u(1)]

    ! T = E^T A E, only the upper triangle
    do j = 1, 3
      do i = 1, 4
        AE(i, j) = A(1, i) * E(1, j) + A(2, i) * E(2, j) + A(3, i) * E(3, j) + A(4, i) * E(4, j)
      end do
      do i = 1, j
        T(i, j) = E(1, i) * AE(1, j) + E(2, i) * AE(2, j) + E(3, i) * AE(3, j) + E(4, i) * AE(4, j)
      end do
    end do

    if (x > ZERO) then
      i = 0
      j = 4
    else
      i = 1
      j = 1
    end if
    call eigh3(T, lam(i + 1), U3)
    lam(j) = -(T(1, 1) + T(2, 2) + T(3, 3))
    V(:, j) = u
    do j = 1, 3
      V(:, i + j) = E(:, 1) * U3(1, j) + E(:, 2) * U3(2, j) + E(:, 3) * U3(3, j)
    end do
  end subroutine eigh4_triple

#include "eigh3.f90"
#include "cos_acos.f90"

end module mod_eigh4
