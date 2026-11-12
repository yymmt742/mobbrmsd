!| SO3 constrained rotation upper bound module.
!
!  Provides the K-matrix construction, eigensolvers (4×4 Ferrari, 3×3 Cardano),
!  and constrained maximisation routines for the SO3 branch-and-bound.
!  (Coutsias et al. doi:10.1002/jcc.25802)
module mod_constrained_rotation
  use mod_params, only: IK, RK
  implicit none
  private

  public :: build_K
  public :: eigh4
  public :: eigh3
  public :: subregion_upper
  public :: constrained_upper
  public :: constrained_upper_flat
  public :: constrained_upper_rad
  public :: constrained_upper_rad_full
  public :: find_lam_uncons
  public :: find_lam_lower
  public :: feasible

  real(RK), parameter :: ZERO = 0.0_RK
  real(RK), parameter :: HALF = 0.5_RK
  real(RK), parameter :: ONE = 1.0_RK
  real(RK), parameter :: TWO = 2.0_RK
  real(RK), parameter :: THREE = 3.0_RK
  real(RK), parameter :: FOUR = 4.0_RK
  real(RK), parameter :: SIX = 6.0_RK
  real(RK), parameter :: EIGHT = 8.0_RK
  real(RK), parameter :: ONETHIRD = 1.0_RK / 3.0_RK
  real(RK), parameter :: SQR3H = SQRT(THREE) * HALF  ! sqrt(3)/2, for Cardano addition formula
#ifdef USE_REAL32
  real(RK), parameter :: JACOBI_EPS = 1.0E-7_RK
  real(RK), parameter :: THRESHOLD = 1.0E-6_RK
#else
  real(RK), parameter :: JACOBI_EPS = 1.0E-15_RK
  real(RK), parameter :: THRESHOLD = 1.0E-12_RK
#endif
  integer(IK), parameter :: MAX_SWEEP = 50_IK
  integer(IK), parameter :: MAXITER = 10_IK

contains

!| Build the 4×4 Horn/Coutsias correlation matrix K from cross-covariance C(3,3).
!
!  For any rotation R (represented by unit quaternion q), tr[RC] = q^T K q.
!  K is real symmetric; its maximum eigenvalue equals max_{R∈SO(3)} tr[RC].
  pure subroutine build_K(C, K)
    real(RK), intent(in)  :: C(3, 3)
    real(RK), intent(out) :: K(4, 4)
    K(1, 1) = C(1, 1) + C(2, 2) + C(3, 3)
    K(2, 1) = C(2, 3) - C(3, 2)
    K(3, 1) = C(3, 1) - C(1, 3)
    K(4, 1) = C(1, 2) - C(2, 1)
    K(1, 2) = K(2, 1); K(1, 3) = K(3, 1); K(1, 4) = K(4, 1)
    K(2, 2) = C(1, 1) - C(2, 2) - C(3, 3)
    K(3, 2) = C(1, 2) + C(2, 1)
    K(4, 2) = C(3, 1) + C(1, 3)
    K(2, 3) = K(3, 2); K(2, 4) = K(4, 2)
    K(3, 3) = -C(1, 1) + C(2, 2) - C(3, 3)
    K(4, 3) = C(2, 3) + C(3, 2)
    K(3, 4) = K(4, 3)
    K(4, 4) = -C(1, 1) - C(2, 2) + C(3, 3)
  end subroutine build_K

!| Symmetric eigensystem of a real 4×4 traceless matrix via Ferrari's method.
!
!  Returns eigenvalues lam(1)≤…≤lam(4) and eigenvectors V(:,k).
!  The K matrix (from build_K) always has tr(K)=0, so the characteristic
!  polynomial is depressed: λ^4 + e2·λ^2 − e3·λ + e4 = 0.
!  Ferrari reduces this to a resolvent cubic; eigenvalues emerge from two
!  quadratics.  Eigenvectors are recovered via the adjugate of (K−λI).
!  Falls back to cyclic Jacobi when Ferrari encounters a degenerate case.
  pure subroutine eigh4(A, lam, V)
    real(RK), intent(in)  :: A(4, 4)
    real(RK), intent(out) :: lam(4), V(4, 4)
    real(RK) :: a11, a12, a13, a14, a22, a23, a24, a33, a34, a44
    real(RK) :: e2, e3, e4, p, q, r
    real(RK) :: P_c, Q_c, rho, phi, t_val, m_val, beta, c_val
    real(RK) :: d1, d2, f, shift
    real(RK) :: b11, b12, b13, b14, b22, b23, b24, b33, b34, b44
    real(RK) :: col(4), nrm
    integer(IK) :: k

    a11 = A(1, 1); a22 = A(2, 2); a33 = A(3, 3); a44 = A(4, 4)
    a12 = HALF * (A(1, 2) + A(2, 1)); a13 = HALF * (A(1, 3) + A(3, 1))
    a14 = HALF * (A(1, 4) + A(4, 1)); a23 = HALF * (A(2, 3) + A(3, 2))
    a24 = HALF * (A(2, 4) + A(4, 2)); a34 = HALF * (A(3, 4) + A(4, 3))

    ! Shift diagonal to traceless form: char poly is then λ^4 + e2λ^2 - e3λ + e4 = 0.
    ! Eigenvalues of original A = eigenvalues of A - shift*I, then add shift back.
    shift = (a11 + a22 + a33 + a44) * 0.25_RK
    a11 = a11 - shift; a22 = a22 - shift; a33 = a33 - shift; a44 = a44 - shift

    ! Characteristic polynomial coefficients (now tr=0, no cubic term)
    e2 = a11 * a22 - a12**2 + a11 * a33 - a13**2 + a11 * a44 - a14**2 &
         + a22 * a33 - a23**2 + a22 * a44 - a24**2 + a33 * a44 - a34**2
    e3 = a11 * (a22 * a33 - a23**2) - a12 * (a12 * a33 - a13 * a23) + a13 * (a12 * a23 - a22 * a13) &
         + a11 * (a22 * a44 - a24**2) - a12 * (a12 * a44 - a14 * a24) + a14 * (a12 * a24 - a22 * a14) &
         + a11 * (a33 * a44 - a34**2) - a13 * (a13 * a44 - a14 * a34) + a14 * (a13 * a34 - a33 * a14) &
         + a22 * (a33 * a44 - a34**2) - a23 * (a23 * a44 - a24 * a34) + a24 * (a23 * a34 - a33 * a24)
    e4 = a11 * (a22 * (a33 * a44 - a34**2) - a23 * (a23 * a44 - a24 * a34) + a24 * (a23 * a34 - a24 * a33)) &
         - a12 * (a12 * (a33 * a44 - a34**2) - a23 * (a13 * a44 - a14 * a34) + a24 * (a13 * a34 - a14 * a33)) &
         + a13 * (a12 * (a23 * a44 - a24 * a34) - a22 * (a13 * a44 - a14 * a34) + a24 * (a13 * a24 - a14 * a23)) &
         - a14 * (a12 * (a23 * a34 - a24 * a33) - a22 * (a13 * a34 - a14 * a33) + a23 * (a13 * a24 - a14 * a23))

    ! Ferrari: char poly is lam^4 + p*lam^2 + q*lam + r = 0  (p=e2, q=-e3, r=e4)
    p = e2; q = -e3; r = e4

    ! Resolvent cubic depressed form: t^3 + P_c*t + Q_c = 0  (m = t + p/6)
    P_c = -(p**2 / 12.0_RK + r)
    Q_c = p * r / THREE - p**3 / 108.0_RK - q**2 / EIGHT

    ! Solve resolvent cubic t^3 + P_c*t + Q_c = 0 for one real root.
    ! Ferrari's resolvent always has three real roots; use cos_acos with clamped arg.
    rho = SQRT(MAX(ZERO, -P_c * ONETHIRD))
    if (rho < JACOBI_EPS) then
      if (ABS(Q_c) < JACOBI_EPS) then
        t_val = ZERO
      else
        t_val = -SIGN(ABS(Q_c)**ONETHIRD, Q_c)
      end if
    else
      f = MAX(-ONE, MIN(ONE, -Q_c / (TWO * rho**3)))
      call cos_acos(f, t_val, phi, c_val)
      t_val = TWO * rho * t_val
    end if
    m_val = t_val + p / SIX

    ! Ferrari factors: (lam^2 + beta*lam + (m+c))(lam^2 - beta*lam + (m-c))
    f = TWO * m_val - p
    if (f < -JACOBI_EPS) then
      call eigh4_jacobi(A, lam, V); return
    end if
    beta = SQRT(MAX(ZERO, f))
    if (beta > JACOBI_EPS) then
      c_val = -q / (TWO * beta)
    else
      if (ABS(q) > JACOBI_EPS) then
        call eigh4_jacobi(A, lam, V); return
      end if
      c_val = ZERO
    end if

    d1 = SQRT(MAX(ZERO, beta**2 - FOUR * (m_val + c_val)))
    d2 = SQRT(MAX(ZERO, beta**2 - FOUR * (m_val - c_val)))
    lam(1) = HALF * (-beta - d1)
    lam(2) = HALF * (-beta + d1)
    lam(3) = HALF * (beta - d2)
    lam(4) = HALF * (beta + d2)
    call sort_lam4(lam)

    ! Eigenvectors via adjugate of B = A - lam(k)*I
    do k = 1, 4
      b11 = a11 - lam(k); b22 = a22 - lam(k); b33 = a33 - lam(k); b44 = a44 - lam(k)
      b12 = a12; b13 = a13; b14 = a14; b23 = a23; b24 = a24; b34 = a34

      ! Column 1 of adj(B)
      col(1) = b22 * (b33 * b44 - b34**2) - b23 * (b23 * b44 - b24 * b34) + b24 * (b23 * b34 - b24 * b33)
      col(2) = -(b12 * (b33 * b44 - b34**2) - b23 * (b13 * b44 - b14 * b34) + b24 * (b13 * b34 - b14 * b33))
      col(3) = b12 * (b23 * b44 - b24 * b34) - b22 * (b13 * b44 - b14 * b34) + b24 * (b13 * b24 - b14 * b23)
      col(4) = -(b12 * (b23 * b34 - b24 * b33) - b22 * (b13 * b34 - b14 * b33) + b23 * (b13 * b24 - b14 * b23))
      call dot_product_4(col, col, nrm)
      if (nrm > JACOBI_EPS) then
        nrm = ONE / SQRT(nrm)
        V(1, k) = col(1) * nrm; V(2, k) = col(2) * nrm; V(3, k) = col(3) * nrm; V(4, k) = col(4) * nrm
        cycle
      end if

      ! Column 2 of adj(B)
      col(1) = -(b12 * (b33 * b44 - b34**2) - b13 * (b23 * b44 - b24 * b34) + b14 * (b23 * b34 - b24 * b33))
      col(2) = b11 * (b33 * b44 - b34**2) - b13 * (b13 * b44 - b14 * b34) + b14 * (b13 * b34 - b14 * b33)
      col(3) = -(b11 * (b23 * b44 - b24 * b34) - b12 * (b13 * b44 - b14 * b34) + b14 * (b13 * b24 - b14 * b23))
      col(4) = b11 * (b23 * b34 - b24 * b33) - b12 * (b13 * b34 - b14 * b33) + b13 * (b13 * b24 - b14 * b23)
      call dot_product_4(col, col, nrm)
      if (nrm > JACOBI_EPS) then
        nrm = ONE / SQRT(nrm)
        V(1, k) = col(1) * nrm; V(2, k) = col(2) * nrm; V(3, k) = col(3) * nrm; V(4, k) = col(4) * nrm
        cycle
      end if

      ! Degenerate (2+ fold repeated eigenvalue): fall back entirely to Jacobi
      call eigh4_jacobi(A, lam, V); return
    end do
    lam = lam + shift  ! restore eigenvalues of original (non-shifted) A
  end subroutine eigh4

!| Cyclic Jacobi fallback for eigh4 (used when Ferrari encounters degeneracy).
  pure subroutine eigh4_jacobi(A, lam, V)
    real(RK), intent(in)  :: A(4, 4)
    real(RK), intent(out) :: lam(4), V(4, 4)
    real(RK) :: B(4, 4), g, h, t, tau, c, s
    integer(IK) :: i, p, q, sweep
    do p = 1, 4
      do q = 1, 4
        B(p, q) = HALF * (A(p, q) + A(q, p))
      end do
    end do
    V = ZERO
    do i = 1, 4
      V(i, i) = ONE
    end do
    do sweep = 1, MAX_SWEEP
      g = ZERO
      do p = 1, 3
        do q = p + 1, 4
          g = g + B(p, q)**2
        end do
      end do
      if (g < JACOBI_EPS) exit
      do p = 1, 3
        do q = p + 1, 4
          if (ABS(B(p, q)) < JACOBI_EPS * 0.01_RK) cycle
          tau = (B(q, q) - B(p, p)) / (TWO * B(p, q))
          if (tau >= ZERO) then
            t = ONE / (tau + SQRT(ONE + tau**2))
          else
            t = -ONE / (-tau + SQRT(ONE + tau**2))
          end if
          c = ONE / SQRT(ONE + t**2)
          s = t * c
          tau = s / (ONE + c)
          g = B(p, q)
          B(p, p) = B(p, p) - t * g
          B(q, q) = B(q, q) + t * g
          B(p, q) = ZERO
          B(q, p) = ZERO
          do i = 1, 4
            if (i == p .or. i == q) cycle
            g = B(i, p)
            h = B(i, q)
            B(i, p) = g - s * (h + g * tau)
            B(p, i) = B(i, p)
            B(i, q) = h + s * (g - h * tau)
            B(q, i) = B(i, q)
          end do
          do i = 1, 4
            g = V(i, p)
            h = V(i, q)
            V(i, p) = g - s * (h + g * tau)
            V(i, q) = h + s * (g - h * tau)
          end do
        end do
      end do
    end do
    do i = 1, 4
      lam(i) = B(i, i)
    end do
    call sort_eig4(lam, V)
  end subroutine eigh4_jacobi

  pure subroutine sort_eig4(lam, V)
    real(RK), intent(inout) :: lam(4), V(4, 4)
    real(RK) :: tmp_lam, tmp_col(4)
    integer(IK) :: i, j
    do i = 2, 4
      tmp_lam = lam(i)
      tmp_col = V(:, i)
      j = i - 1
      do while (j >= 1)
        if (lam(j) <= tmp_lam) exit
        lam(j + 1) = lam(j)
        V(:, j + 1) = V(:, j)
        j = j - 1
      end do
      lam(j + 1) = tmp_lam
      V(:, j + 1) = tmp_col
    end do
  end subroutine sort_eig4

  pure subroutine sort_lam4(lam)
    real(RK), intent(inout) :: lam(4)
    real(RK) :: tmp
    integer(IK) :: i, j
    do i = 2, 4
      tmp = lam(i); j = i - 1
      do while (j >= 1)
        if (lam(j) <= tmp) exit
        lam(j + 1) = lam(j); j = j - 1
      end do
      lam(j + 1) = tmp
    end do
  end subroutine sort_lam4

!| Symmetric eigensystem of a real 3×3 matrix via Cardano's trigonometric formula.
!
!  Returns eigenvalues lam(1)≤lam(2)≤lam(3) and eigenvectors V(:,k).
!  Eigenvectors are recovered via the adjugate of (A−λI); columns are tried in
!  order until a nonzero one is found.
  pure subroutine eigh3(A, lam, V, W)
    real(RK), intent(in)    :: A(3, 3)
    real(RK), intent(out)   :: lam(3), V(3, 3)
    real(RK), intent(inout) :: W(*)
    ! W layout (24 elements):
    !   W(1..6)  = a11,a12,a13,a22,a23,a33  (symmetrized input)
    !   W(7..14) = I1,I2,I3,p3,q3,rho,phi,f (Cardano intermediates)
    !   W(15..20)= b11,b12,b13,b22,b23,b33  (shifted diagonal, reused per k)
    !   W(21..24)= c1,c2,c3,nrm             (adjugate column and norm, reused)
    integer(IK) :: k

    W(1) = A(1, 1); W(4) = A(2, 2); W(6) = A(3, 3)
    W(2) = HALF * (A(1, 2) + A(2, 1))
    W(3) = HALF * (A(1, 3) + A(3, 1))
    W(5) = HALF * (A(2, 3) + A(3, 2))

    W(7) = W(1) + W(4) + W(6)
    W(8) = W(1) * W(4) - W(2)**2 + W(1) * W(6) - W(3)**2 + W(4) * W(6) - W(5)**2
    W(9) = W(1) * (W(4) * W(6) - W(5)**2) - W(2) * (W(2) * W(6) - W(3) * W(5)) &
           + W(3) * (W(2) * W(5) - W(4) * W(3))
    W(10) = W(8) - W(7)**2 * ONETHIRD
    W(11) = TWO * W(7)**3 / 27.0_RK - W(7) * W(8) * ONETHIRD + W(9)

    W(12) = MAX(ZERO, -W(10) * ONETHIRD)
    W(12) = SQRT(W(12))
    if (W(12) < JACOBI_EPS) then
      W(14) = W(7) * ONETHIRD
      lam(1) = W(14); lam(2) = W(14); lam(3) = W(14)
      V = ZERO; V(1, 1) = ONE; V(2, 2) = ONE; V(3, 3) = ONE
      return
    end if

    W(14) = W(11) / (TWO * W(12)**3)
    W(14) = MAX(-ONE, MIN(ONE, W(14)))
    ! cos_acos: W(13) = cos(acos(W(14))/3); W(8),W(9) are scratch
    call cos_acos(W(14), W(13), W(8), W(9))
    W(14) = TWO * W(12)                        ! 2*rho

    ! Cardano roots via addition formula; no trig calls
    ! sin(phi/3) = sqrt(1 - cos^2(phi/3))  [phi/3 in [0,pi/3] so sin >= 0]
    W(9) = W(14) * W(13)                       ! 2*rho*cos(phi/3)
    W(10) = W(14) * SQRT(ONE - W(13)**2) * SQR3H  ! 2*rho*sin(phi/3)*sqrt(3)/2
    W(8) = W(7) * ONETHIRD                     ! shift = I_1/3
    lam(3) = W(9) + W(8)
    lam(2) = -HALF * W(9) + W(10) + W(8)
    lam(1) = -HALF * W(9) - W(10) + W(8)

    do k = 1, 3
      W(15) = W(1) - lam(k); W(18) = W(4) - lam(k); W(20) = W(6) - lam(k)
      W(16) = W(2); W(17) = W(3); W(19) = W(5)

      W(21) = W(18) * W(20) - W(19)**2
      W(22) = W(17) * W(19) - W(16) * W(20)
      W(23) = W(16) * W(19) - W(17) * W(18)
      W(24) = W(21)**2 + W(22)**2 + W(23)**2
      if (W(24) > JACOBI_EPS) then
        W(24) = ONE / SQRT(W(24))
        V(1, k) = W(21) * W(24); V(2, k) = W(22) * W(24); V(3, k) = W(23) * W(24); cycle
      end if

      W(21) = W(17) * W(19) - W(16) * W(20)
      W(22) = W(15) * W(20) - W(17)**2
      W(23) = W(16) * W(17) - W(15) * W(19)
      W(24) = W(21)**2 + W(22)**2 + W(23)**2
      if (W(24) > JACOBI_EPS) then
        W(24) = ONE / SQRT(W(24))
        V(1, k) = W(21) * W(24); V(2, k) = W(22) * W(24); V(3, k) = W(23) * W(24); cycle
      end if

      W(21) = W(16) * W(19) - W(17) * W(18)
      W(22) = W(16) * W(17) - W(15) * W(19)
      W(23) = W(15) * W(18) - W(16)**2
      W(24) = W(21)**2 + W(22)**2 + W(23)**2
      if (W(24) > JACOBI_EPS) then
        W(24) = ONE / SQRT(W(24))
        V(1, k) = W(21) * W(24); V(2, k) = W(22) * W(24); V(3, k) = W(23) * W(24); cycle
      end if

      V(:, k) = ZERO; V(k, k) = ONE
    end do
  end subroutine eigh3

  pure subroutine sort_eig3(lam, V)
    real(RK), intent(inout) :: lam(3), V(3, 3)
    real(RK) :: tmp_lam, tmp_col(3)
    integer(IK) :: i, j
    do i = 2, 3
      tmp_lam = lam(i)
      tmp_col = V(:, i)
      j = i - 1
      do while (j >= 1)
        if (lam(j) <= tmp_lam) exit
        lam(j + 1) = lam(j)
        V(:, j + 1) = V(:, j)
        j = j - 1
      end do
      lam(j + 1) = tmp_lam
      V(:, j + 1) = tmp_col
    end do
  end subroutine sort_eig3

!| Check that quaternion q satisfies all half-space constraints c_k^T q ≥ −tol.
!
!  Returns ok=.true. if q is feasible (lies in or near the intersection of all
!  half-spaces defined by the constraint normals), .false. otherwise.
  pure subroutine feasible(q, constraints, n_cs, tol, ok)
    real(RK), intent(in)    :: q(4), constraints(4, *), tol
    integer(IK), intent(in) :: n_cs
    logical, intent(out)    :: ok
    real(RK)                :: inner
    integer(IK)             :: k
    ok = .true.
    do k = 1, n_cs
      call dot_product_4(constraints(1, k), q, inner)
      if (inner < -tol) then
        ok = .false.; return
      end if
    end do
  end subroutine feasible

!| Upper bound on max_{q∈A} q^T K q subject to half-space constraints.
!
!  Checks (i) the unconstrained maximiser V(:,4), (ii) the restricted eigenproblem
!  on each constraint face, (iii) sinusoidal maxima along each pair of constraint
!  face normals (edges), and (iv) intersection points of three faces (vertices).
!  Returns the tightest upper bound found over all candidates.
  pure subroutine constrained_upper_flat(K, lam, V, constraints, n_cs, tol, ub, q_out)
    real(RK), intent(in)     :: K(4, 4), lam(4), V(4, 4)
    real(RK), intent(in)     :: constraints(4, *), tol
    integer(IK), intent(in)  :: n_cs
    real(RK), intent(out)    :: ub
    real(RK), intent(out), optional :: q_out(4)
    ! W layout (70 elements):
    !   W(1:12)  = U(4,3) col-major: U(:,k) = W(4k-3:4k)
    !   W(13:21) = B(3,3) col-major: B(i,j) = W(12+3*(j-1)+i)
    !   W(22:24) = evals(3)
    !   W(25:33) = evecs(3,3) col-major: evecs(i,j) = W(24+3*(j-1)+i)
    !   W(34:37) = q(4)
    !   W(38)    = face_max
    !   W(39:70) = callee scratch (max 32 elements)
    real(RK) :: W(70), tol2
    integer(IK) :: i, j, jj, kk, ii
    logical :: ok

    ub = -HUGE(ub)
    if (present(q_out)) q_out = V(:, 4)
    if (n_cs == 0_IK) then
      ub = lam(4)
      return
    end if
    call try_q(V(:, 4), K, constraints, n_cs, tol, ub, W(39), q_out)
    if (ub >= lam(4) - tol) return

    tol2 = tol * tol
    W(38) = -HUGE(ub)
    do j = 1, n_cs
      call constraint_null_basis(constraints(:, j), tol2, W(1), ok)
      if (.not. ok) cycle
      ! Compute KU(4,3) into W(39:50): KU(ii,jj) = K(ii,:) . U(:,jj)
      do jj = 1, 3
        do ii = 1, 4
          W(38 + 4 * (jj - 1) + ii) = K(ii, 1) * W(4 * jj - 3) + K(ii, 2) * W(4 * jj - 2) &
                                      + K(ii, 3) * W(4 * jj - 1) + K(ii, 4) * W(4 * jj)
        end do
      end do
      ! Compute B(3,3) = U^T KU into W(13:21): B(ii,jj) = U(:,ii) . KU(:,jj)
      do jj = 1, 3
        do ii = 1, 3
          W(12 + 3 * (jj - 1) + ii) = W(4 * (ii - 1) + 1) * W(38 + 4 * (jj - 1) + 1) &
                                      + W(4 * (ii - 1) + 2) * W(38 + 4 * (jj - 1) + 2) &
                                      + W(4 * (ii - 1) + 3) * W(38 + 4 * (jj - 1) + 3) &
                                      + W(4 * (ii - 1) + 4) * W(38 + 4 * (jj - 1) + 4)
        end do
      end do
      call eigh3(W(13), W(22), W(25), W(39))
      ! evals(3) = W(24); face_max = max(face_max, evals(3))
      if (W(24) > W(38)) W(38) = W(24)
      ! q = U * evecs(:,i) stored in W(34:37)
      do i = 1, 3
        do ii = 1, 4
          W(33 + ii) = W(ii) * W(24 + 3 * (i - 1) + 1) + W(4 + ii) * W(24 + 3 * (i - 1) + 2) &
                       + W(8 + ii) * W(24 + 3 * (i - 1) + 3)
        end do
        call try_q(W(34), K, constraints, n_cs, tol, ub, W(39), q_out)
        if (ub >= lam(4) - tol) return
      end do
    end do
    ! edge_max <= face_max and vertex_max <= face_max by geometry
    if (W(38) > -HUGE(ub) * HALF .and. ub >= W(38) - tol) return

    if (n_cs >= 2) then
      do j = 1, n_cs - 1
        do kk = j + 1, n_cs
          call edge_candidate(K, constraints(:, j), constraints(:, kk), tol2, W(34), W(39))
          call dot_product_4(W(34), W(34), W(39))
          if (W(39) > HALF) then
            call try_q(W(34), K, constraints, n_cs, tol, ub, W(39), q_out)
            if (ub >= lam(4) - tol) return
          end if
        end do
      end do
    end if

    if (n_cs >= 3) then
      do j = 1, n_cs - 2
        do jj = j + 1, n_cs - 1
          do kk = jj + 1, n_cs
            call vertex_candidate(constraints(:, j), constraints(:, jj), &
                &                  constraints(:, kk), tol2, W(34), W(39))
            call dot_product_4(W(34), W(34), W(39))
            if (W(39) > HALF) then
              call try_q(W(34), K, constraints, n_cs, tol, ub, W(39), q_out)
              if (ub >= lam(4) - tol) return
            end if
          end do
        end do
      end do
    end if
  end subroutine constrained_upper_flat

!| Structured-API upper bound: accepts three half-plane pairs [u1,u2],[v1,v2],[w1,w2]
!  and a radial interval [r1,r2]. A zero vector (norm < tol) means "inactive".
!  Equivalent to constrained_upper_rad_full with cs formed from the non-zero vectors.
  pure subroutine constrained_upper(K, lam, V, u1, u2, v1, v2, w1, w2, r1, r2, tol, ub, q_out)
    real(RK), intent(in)           :: K(4, 4), lam(4), V(4, 4)
    real(RK), intent(in)           :: u1(4), u2(4), v1(4), v2(4), w1(4), w2(4)
    real(RK), intent(in)           :: r1, r2, tol
    real(RK), intent(out)          :: ub
    real(RK), intent(out), optional :: q_out(4)
    real(RK) :: cs(4, 6), tol2, nrm
    integer(IK) :: ncs

    tol2 = tol * tol
    ncs = 0_IK
    nrm = u1(1)**2 + u1(2)**2 + u1(3)**2 + u1(4)**2
    if (nrm > tol2) then; ncs = ncs + 1_IK; cs(:, ncs) = u1; end if
    nrm = u2(1)**2 + u2(2)**2 + u2(3)**2 + u2(4)**2
    if (nrm > tol2) then; ncs = ncs + 1_IK; cs(:, ncs) = u2; end if
    nrm = v1(1)**2 + v1(2)**2 + v1(3)**2 + v1(4)**2
    if (nrm > tol2) then; ncs = ncs + 1_IK; cs(:, ncs) = v1; end if
    nrm = v2(1)**2 + v2(2)**2 + v2(3)**2 + v2(4)**2
    if (nrm > tol2) then; ncs = ncs + 1_IK; cs(:, ncs) = v2; end if
    nrm = w1(1)**2 + w1(2)**2 + w1(3)**2 + w1(4)**2
    if (nrm > tol2) then; ncs = ncs + 1_IK; cs(:, ncs) = w1; end if
    nrm = w2(1)**2 + w2(2)**2 + w2(3)**2 + w2(4)**2
    if (nrm > tol2) then; ncs = ncs + 1_IK; cs(:, ncs) = w2; end if

    call constrained_upper_rad_full(K, lam, V, cs, ncs, tol, r1, r2, ub, q_out)
  end subroutine constrained_upper

  pure subroutine constraint_null_basis(c, tol2, U, ok)
    real(RK), intent(in)  :: c(4), tol2
    real(RK), intent(out) :: U(4, 3)
    logical, intent(out)  :: ok
    real(RK) :: v(4), nrm, v2, sgn
    integer(IK) :: j
    call dot_product_4(c, c, nrm)
    U = ZERO
    ok = nrm > tol2
    if (.not. ok) return
    v = c / SQRT(nrm)
    sgn = ONE
    if (v(1) < ZERO) sgn = -ONE
    v(1) = v(1) + sgn
    call dot_product_4(v, v, v2)
    do j = 1, 3
      U(j + 1, j) = ONE
      U(:, j) = U(:, j) - (TWO * v(j + 1) / v2) * v
    end do
  end subroutine constraint_null_basis

  pure subroutine try_q(q_in, K, constraints, n_cs, tol, ub, W, q_out)
    real(RK), intent(in)     :: q_in(4), K(4, 4), constraints(4, *), tol
    integer(IK), intent(in)  :: n_cs
    real(RK), intent(inout)  :: ub, W(*)
    real(RK), intent(inout), optional :: q_out(4)
    ! W layout (5 elements): W(1:4)=q(4), W(5)=val
    logical     :: ok
    integer(IK) :: sign_
    do sign_ = 1, -1, -2
      W(1) = sign_ * q_in(1); W(2) = sign_ * q_in(2)
      W(3) = sign_ * q_in(3); W(4) = sign_ * q_in(4)
      call feasible(W(1), constraints, n_cs, tol, ok)
      if (ok) then
        W(5) = K(1, 1) * W(1)**2 + K(2, 2) * W(2)**2 + K(3, 3) * W(3)**2 + K(4, 4) * W(4)**2 &
               + 2 * (K(1, 2) * W(1) * W(2) + K(1, 3) * W(1) * W(3) + K(1, 4) * W(1) * W(4) &
                      + K(2, 3) * W(2) * W(3) + K(2, 4) * W(2) * W(4) + K(3, 4) * W(3) * W(4))
        if (W(5) > ub) then
          ub = W(5)
          if (present(q_out)) q_out(1:4) = W(1:4)
        end if
        return
      end if
    end do
  end subroutine try_q

  pure subroutine edge_candidate(K, ci, cj, tol2, q, W)
    real(RK), intent(in)    :: K(4, 4), ci(4), cj(4), tol2
    real(RK), intent(out)   :: q(4)
    real(RK), intent(inout) :: W(*)
    ! W layout (32 elements):
    !   W(1:4)   = null vector 1 (u), W(5:8) = null vector 2 (v)  [ns(4,2) by seq assoc]
    !   W(9)     = B_coef, W(10) = C_coef, W(11) = t_star
    !   W(9:29) = null2 workspace (21 elements)
    q = ZERO
    call null2(ci, cj, W(1), tol2, W(9)) ! null2 writes ns(4,2): ns(:,1)=W(1:4), ns(:,2)=W(5:8)
    call dot_product_4(W(1), W(1), W(9))
    if (W(9) < HALF) return
    ! B_coef = HALF * (u^T K u - v^T K v)
    W(9) = HALF * ( &
           K(1, 1) * W(1)**2 + K(2, 2) * W(2)**2 + K(3, 3) * W(3)**2 + K(4, 4) * W(4)**2 &
           + 2 * (K(1, 2) * W(1) * W(2) + K(1, 3) * W(1) * W(3) + K(1, 4) * W(1) * W(4) &
                  + K(2, 3) * W(2) * W(3) + K(2, 4) * W(2) * W(4) + K(3, 4) * W(3) * W(4)) &
           - K(1, 1) * W(5)**2 - K(2, 2) * W(6)**2 - K(3, 3) * W(7)**2 - K(4, 4) * W(8)**2 &
           - 2 * (K(1, 2) * W(5) * W(6) + K(1, 3) * W(5) * W(7) + K(1, 4) * W(5) * W(8) &
                  + K(2, 3) * W(6) * W(7) + K(2, 4) * W(6) * W(8) + K(3, 4) * W(7) * W(8)))
    ! C_coef = u^T K v (symmetric bilinear form)
    W(10) = K(1, 1) * W(1) * W(5) + K(2, 2) * W(2) * W(6) + K(3, 3) * W(3) * W(7) + K(4, 4) * W(4) * W(8) &
            + K(1, 2) * (W(1) * W(6) + W(2) * W(5)) + K(1, 3) * (W(1) * W(7) + W(3) * W(5)) &
            + K(1, 4) * (W(1) * W(8) + W(4) * W(5)) + K(2, 3) * (W(2) * W(7) + W(3) * W(6)) &
            + K(2, 4) * (W(2) * W(8) + W(4) * W(6)) + K(3, 4) * (W(3) * W(8) + W(4) * W(7))
    W(11) = HALF * ATAN2(W(10), W(9))
    W(9) = COS(W(11)); W(10) = SIN(W(11))   ! cache; W(9,10) no longer hold B,C coefficients
    q(1) = W(9) * W(1) + W(10) * W(5)
    q(2) = W(9) * W(2) + W(10) * W(6)
    q(3) = W(9) * W(3) + W(10) * W(7)
    q(4) = W(9) * W(4) + W(10) * W(8)
  end subroutine edge_candidate

  pure subroutine vertex_candidate(ci, cj, ck, tol2, q, W)
    real(RK), intent(in)    :: ci(4), cj(4), ck(4), tol2
    real(RK), intent(out)   :: q(4)
    real(RK), intent(inout) :: W(*)
    ! W layout (22 elements):
    !   W(1:4)  = null vector (ns(:,1) by seq assoc)
    !   W(5)    = nrm
    !   W(6:22) = null3 workspace (17 elements)
    q = ZERO
    call null3(ci, cj, ck, W(1), tol2, W(6))
    call dot_product_4(W(1), W(1), W(5))
    ! W(5) = W(1)**2 + W(2)**2 + W(3)**2 + W(4)**2
    if (W(5) > tol2) then
      W(5) = ONE / SQRT(W(5))
      q(1) = W(1) * W(5); q(2) = W(2) * W(5); q(3) = W(3) * W(5); q(4) = W(4) * W(5)
    end if
  end subroutine vertex_candidate

  pure subroutine null2(ci, cj, ns, tol2, W)
    real(RK), intent(in)    :: ci(4), cj(4), tol2
    real(RK), intent(out)   :: ns(4, 2)
    ! ns(:,1) and ns(:,2) are the two null vectors (contiguous columns)
    real(RK), intent(inout) :: W(*)
    ! W layout (21 elements):
    !   W(1:16)  = onb(4,4) col-major: onb(:,k) = W(4k-3:4k)
    !   W(17:20) = work(4)
    !   W(21)    = nrm (scalar, reused)
    integer(IK) :: i, k, n_onb, n_null

    ns = ZERO; n_onb = 0; n_null = 0

    call dot_product_4(ci, ci, W(21))
    if (W(21) < tol2) return

    n_onb = 1

    W(21) = ONE / SQRT(W(21))
    call assign_4(ci, W(1))    ! W(1:4) = ci
    call vscale_4(W(21), W(1)) ! W(1:4) = ci / |ci|

    call assign_4(cj, W(17)) ! W(17:20) = cj
    do k = 1, n_onb
      call dot_product_4(W(17), W(4 * k - 3), W(21))
      W(17) = W(17) - W(21) * W(4 * k - 3); W(18) = W(18) - W(21) * W(4 * k - 2)
      W(19) = W(19) - W(21) * W(4 * k - 1); W(20) = W(20) - W(21) * W(4 * k)
    end do

    call dot_product_4(W(17), W(17), W(21))
    if (W(21) < tol2) return

    n_onb = 2

    W(21) = ONE / SQRT(W(21))
    W(5) = W(17) * W(21); W(6) = W(18) * W(21); W(7) = W(19) * W(21); W(8) = W(20) * W(21)
    do i = 1, 4
      if (n_null == 2) exit
      W(17) = ZERO; W(18) = ZERO; W(19) = ZERO; W(20) = ZERO; W(16 + i) = ONE

      do k = 1, n_onb
        call dot_product_4(W(17), W(4 * k - 3), W(21))
        W(17) = W(17) - W(21) * W(4 * k - 3); W(18) = W(18) - W(21) * W(4 * k - 2)
        W(19) = W(19) - W(21) * W(4 * k - 1); W(20) = W(20) - W(21) * W(4 * k)
      end do

      call dot_product_4(W(17), W(17), W(21))
      if (W(21) < tol2) cycle
      W(21) = ONE / SQRT(W(21))
      call vscale_4(W(21), W(17))

      n_onb = n_onb + 1
      call assign_4(W(17), W(4 * n_onb - 3))
      n_null = n_null + 1
      call assign_4(W(17), ns(1, n_null))
    end do
    if (n_null < 2) ns = ZERO
  end subroutine null2

  pure subroutine null3(ci, cj, ck, ns, tol2, W)
    real(RK), intent(in)    :: ci(4), cj(4), ck(4), tol2
    real(RK), intent(out)   :: ns(4, 1)
    ! ns(:,1) is the null vector (contiguous column)
    real(RK), intent(inout) :: W(*)
    ! W layout (17 elements):
    !   W(1:12)  = Q rows stored row-contiguous: W(4k-3:4k) = row k, k=1,2,3
    !   W(13:16) = work(4)
    !   W(17)    = nrm (scalar, reused)
    integer(IK) :: i, k
    ns = ZERO
    W(1) = ci(1); W(2) = ci(2); W(3) = ci(3); W(4) = ci(4)
    W(5) = cj(1); W(6) = cj(2); W(7) = cj(3); W(8) = cj(4)
    W(9) = ck(1); W(10) = ck(2); W(11) = ck(3); W(12) = ck(4)
    do k = 1, 3
      do i = 1, k - 1
        W(17) = W(4 * k - 3) * W(4 * i - 3) + W(4 * k - 2) * W(4 * i - 2) + W(4 * k - 1) * W(4 * i - 1) + W(4 * k) * W(4 * i)
        W(4 * k - 3) = W(4 * k - 3) - W(17) * W(4 * i - 3); W(4 * k - 2) = W(4 * k - 2) - W(17) * W(4 * i - 2)
        W(4 * k - 1) = W(4 * k - 1) - W(17) * W(4 * i - 1); W(4 * k) = W(4 * k) - W(17) * W(4 * i)
      end do
      W(17) = W(4 * k - 3)**2 + W(4 * k - 2)**2 + W(4 * k - 1)**2 + W(4 * k)**2
      if (W(17) < tol2) return
      W(17) = SQRT(W(17))
      W(4 * k - 3) = W(4 * k - 3) / W(17); W(4 * k - 2) = W(4 * k - 2) / W(17)
      W(4 * k - 1) = W(4 * k - 1) / W(17); W(4 * k) = W(4 * k) / W(17)
    end do
    do i = 1, 4
      W(13) = ZERO; W(14) = ZERO; W(15) = ZERO; W(16) = ZERO; W(12 + i) = ONE
      do k = 1, 3
        W(17) = W(13) * W(4 * k - 3) + W(14) * W(4 * k - 2) + W(15) * W(4 * k - 1) + W(16) * W(4 * k)
        W(13) = W(13) - W(17) * W(4 * k - 3); W(14) = W(14) - W(17) * W(4 * k - 2)
        W(15) = W(15) - W(17) * W(4 * k - 1); W(16) = W(16) - W(17) * W(4 * k)
      end do
      W(17) = W(13)**2 + W(14)**2 + W(15)**2 + W(16)**2
      if (W(17) > tol2) then
        W(17) = ONE / SQRT(W(17))
        call vscale_4(W(17), ns(1, 1))
        ns(1, 1) = W(13) * W(17); ns(2, 1) = W(14) * W(17)
        ns(3, 1) = W(15) * W(17); ns(4, 1) = W(16) * W(17)
        return
      end if
    end do
  end subroutine null3

!| Compute max_{R ∈ A} tr[RC] for a convex SO(3) subregion A.
!
!  A is described by n_cs half-space constraints: A = {q∈S³ : A(:,k)^T q ≥ 0, k=1..n_cs}.
!  With n_cs=0 the full SO(3) group is searched and ret = λ_max(K).
!  Internally calls build_K, eigh4, and constrained_upper.
  pure subroutine subregion_upper(C, A, n_cs, tol, ret)
    real(RK), intent(in)    :: C(3, 3), A(4, *), tol
    integer(IK), intent(in) :: n_cs
    real(RK), intent(out)   :: ret
    real(RK) :: K(4, 4), lam(4), V(4, 4)
    call build_K(C, K)
    call eigh4(K, lam, V)
    call constrained_upper_flat(K, lam, V, A, n_cs, tol, ret)
  end subroutine subregion_upper

!| Compute B = A
  pure subroutine assign_4(A, B)
    real(RK), intent(in)    :: A(4)
    real(RK), intent(inout) :: B(4)
    B(1) = A(1)
    B(2) = A(2)
    B(3) = A(3)
    B(4) = A(4)
  end subroutine assign_4

!| Compute A = c * A
  pure subroutine vscale_4(c, A)
    real(RK), intent(in)    :: c
    real(RK), intent(inout) :: A(4)
    A(1) = A(1) * c
    A(2) = A(2) * c
    A(3) = A(3) * c
    A(4) = A(4) * c
  end subroutine vscale_4

!| Compute ret = DOT_PRODUCT(A, B)
  pure subroutine dot_product_4(A, B, ret)
    real(RK), intent(in)    :: A(4), B(4)
    real(RK), intent(inout) :: ret
    ret = A(1) * B(1) + A(2) * B(2) + A(3) * B(3) + A(4) * B(4)
  end subroutine dot_product_4

#include "cos_acos.f90"

!| Radial-constraint-aware constrained upper bound via S-procedure.
!
!  Computes min_{λ≥0} CU(K + λ(P − r*·I), CS) where P = diag(0,1,1,1)
!  and r* = r_star is the vector-part norm |x|² of the global CS argmax q*.
!
!  By the S-procedure:
!    CU(K, CS ∩ V_r) ≤ min_{λ≥0} CU(K + λ(P − r*·I), CS)
!  where V_r = {q : |x|² ≥ r*} = {q : q^T(P − r*I)q ≥ 0}.
!
!  Algorithm:
!  1. Evaluate CU(K, CS) → ub0, q0.  Derivative at λ=0: d = |x0|² − r*.
!  2. If d ≥ 0: return ub0 (no radial improvement).
!  3. Else find λ_approx via unconstrained bisection (eigh4 only),
!     then evaluate one exact CU(K + λ_approx·Δ_r, CS).
!  4. Return min(ub0, ub_lam).
!
!  Result satisfies: CU_rad ≤ CU(K, CS), hence F_r ≥ F_cur (sound).
  pure subroutine constrained_upper_rad(K, lam, V, constraints, n_cs, tol, r_star, ub, q_out)
    real(RK), intent(in)  :: K(4, 4), lam(4), V(4, 4)
    real(RK), intent(in)  :: constraints(4, *), tol, r_star
    integer(IK), intent(in) :: n_cs
    real(RK), intent(out) :: ub
    real(RK), intent(out), optional :: q_out(4)
    real(RK) :: q0(4), ub0, r0, lam_opt, Keff(4, 4), leff(4), Veff(4, 4), ub_lam, q_lam(4)

    ! Step 1: standard CU (valid upper bound for all q in CS, including V_r)
    call constrained_upper_flat(K, lam, V, constraints, n_cs, tol, ub0, q0)

    ! Step 2: check if CS argmax already lies in V_r = {|x|^2 <= r_star}.
    !  If yes, the radial constraint is not binding: ub0 is tight, return early.
    !  If no (r0 > r_star), the argmax is outside V_r; apply radial S-procedure.
    r0 = q0(2)**2 + q0(3)**2 + q0(4)**2
    if (r0 <= r_star + tol) then
      ub = ub0
      if (present(q_out)) q_out = q0
      return
    end if

    ! Step 3: find lambda* s.t. top eigenvec of K - lambda*P has |x|^2 = r_star.
    !  S-procedure: for any lambda >= 0,
    !    max_{CS cap V_r} q^T K q  <=  CU(K - lambda*(P - r_star*I), CS)
    !  because for q in V_r:  q^T(K - lambda*(P-r_star*I))q = q^T K q + lambda*(r_star-|x|^2) >= q^T K q.
    call find_lam_uncons(K, r_star, lam_opt)

    if (lam_opt <= ZERO) then
      ub = ub0
      if (present(q_out)) q_out = q0
      return
    end if

    ! Build K_eff = K - lam_opt*(P - r_star*I) = K + lam_opt*(r_star*I - P)
    ! diagonal: (+r_star, r_star-1, r_star-1, r_star-1) * lam_opt
    Keff = K
    Keff(1, 1) = Keff(1, 1) + lam_opt * r_star
    Keff(2, 2) = Keff(2, 2) + lam_opt * (r_star - ONE)
    Keff(3, 3) = Keff(3, 3) + lam_opt * (r_star - ONE)
    Keff(4, 4) = Keff(4, 4) + lam_opt * (r_star - ONE)

    call eigh4(Keff, leff, Veff)
    call constrained_upper_flat(Keff, leff, Veff, constraints, n_cs, tol, ub_lam, q_lam)

    ! Step 4: take minimum of two valid upper bounds
    if (ub_lam < ub0) then
      ub = ub_lam
      if (present(q_out)) q_out = q_lam
    else
      ub = ub0
      if (present(q_out)) q_out = q0
    end if
  end subroutine constrained_upper_rad

!| Find lambda* s.t. top eigenvector of K - lambda*P has |x*(lambda)|^2 = r_star.
!  As lambda increases, K - lambda*P penalises the x-components (entries 2,3,4),
!  so |x|^2 of the top eigenvec DECREASES monotonically from r0 (at lambda=0).
!  Bracket: double lam_hi until |x|^2 <= r_star, then bisect.
  pure subroutine find_lam_uncons(K, r_star, lam_opt)
    real(RK), intent(in)  :: K(4, 4), r_star
    real(RK), intent(out) :: lam_opt
    real(RK)    :: Ktmp(4, 4), ltmp(4), Vtmp(4, 4), r_top
    real(RK)    :: lam_lo, lam_hi, lam_mid
    integer(IK) :: iter

    ! Evaluate at lambda=0: if |x|^2 <= r_star already, no penalty needed.
    call eigh4(K, ltmp, Vtmp)
    r_top = Vtmp(2, 4)**2 + Vtmp(3, 4)**2 + Vtmp(4, 4)**2
    if (r_top <= r_star) then
      lam_opt = ZERO
      return
    end if

    ! Find upper bracket: double lam_hi until |x|^2 of top eigenvec of K-lam_hi*P <= r_star.
    lam_hi = ONE
    do iter = 1, 32
      Ktmp = K
      Ktmp(2, 2) = Ktmp(2, 2) - lam_hi
      Ktmp(3, 3) = Ktmp(3, 3) - lam_hi
      Ktmp(4, 4) = Ktmp(4, 4) - lam_hi
      call eigh4(Ktmp, ltmp, Vtmp)
      r_top = Vtmp(2, 4)**2 + Vtmp(3, 4)**2 + Vtmp(4, 4)**2
      if (r_top <= r_star) exit
      lam_hi = lam_hi * TWO
    end do

    ! Binary search: 20 iterations gives ~1e-6 relative precision, sufficient.
    lam_lo = ZERO
    do iter = 1, 20
      lam_mid = HALF * (lam_lo + lam_hi)
      Ktmp = K
      Ktmp(2, 2) = Ktmp(2, 2) - lam_mid
      Ktmp(3, 3) = Ktmp(3, 3) - lam_mid
      Ktmp(4, 4) = Ktmp(4, 4) - lam_mid
      call eigh4(Ktmp, ltmp, Vtmp)
      r_top = Vtmp(2, 4)**2 + Vtmp(3, 4)**2 + Vtmp(4, 4)**2
      if (ABS(r_top - r_star) < 1.0E-6_RK) exit
      if (r_top > r_star) then
        lam_lo = lam_mid
      else
        lam_hi = lam_mid
      end if
    end do
    lam_opt = lam_mid
  end subroutine find_lam_uncons

!| Find mu* >= 0 s.t. top eigenvec of K + mu*P has |x|^2 = r1 (P = diag(0,1,1,1)).
!  As mu increases, vector components are upweighted => |x|^2 increases from r0.
!  If r0 >= r1 at mu=0, return 0 (lower bound not active).
  pure subroutine find_lam_lower(K, r1, lam_opt)
    real(RK), intent(in)  :: K(4, 4), r1
    real(RK), intent(out) :: lam_opt
    real(RK) :: Ktmp(4, 4), ltmp(4), Vtmp(4, 4), r_top
    real(RK) :: lam_lo, lam_hi, lam_mid
    integer(IK) :: iter

    call eigh4(K, ltmp, Vtmp)
    r_top = Vtmp(2, 4)**2 + Vtmp(3, 4)**2 + Vtmp(4, 4)**2
    if (r_top >= r1) then
      lam_opt = ZERO
      return
    end if

    lam_hi = ONE
    do iter = 1, 32
      Ktmp = K
      Ktmp(2, 2) = Ktmp(2, 2) + lam_hi
      Ktmp(3, 3) = Ktmp(3, 3) + lam_hi
      Ktmp(4, 4) = Ktmp(4, 4) + lam_hi
      call eigh4(Ktmp, ltmp, Vtmp)
      r_top = Vtmp(2, 4)**2 + Vtmp(3, 4)**2 + Vtmp(4, 4)**2
      if (r_top >= r1) exit
      lam_hi = lam_hi * TWO
    end do

    lam_lo = ZERO
    do iter = 1, 20
      lam_mid = HALF * (lam_lo + lam_hi)
      Ktmp = K
      Ktmp(2, 2) = Ktmp(2, 2) + lam_mid
      Ktmp(3, 3) = Ktmp(3, 3) + lam_mid
      Ktmp(4, 4) = Ktmp(4, 4) + lam_mid
      call eigh4(Ktmp, ltmp, Vtmp)
      r_top = Vtmp(2, 4)**2 + Vtmp(3, 4)**2 + Vtmp(4, 4)**2
      if (ABS(r_top - r1) < 1.0E-6_RK) exit
      if (r_top < r1) then
        lam_lo = lam_mid
      else
        lam_hi = lam_mid
      end if
    end do
    lam_opt = lam_mid
  end subroutine find_lam_lower

!| Radial-interval constrained upper bound via S-procedure for both [r1, r2] bounds.
!
!  Computes min over S-procedure parameters of CU(K_eff, CS) where K_eff accounts
!  for both the upper bound |x|^2 <= r2 and the lower bound |x|^2 >= r1.
!
!  Three valid upper bounds are computed and the minimum is returned:
!   ub0:   CU(K, CS)                            (halfplane only)
!   ub_up: CU(K - lam_up*(P-r2*I), CS)          (upper radial S-procedure)
!   ub_lo: CU(K + lam_lo*(P-r1*I), CS)          (lower radial S-procedure)
!
!  When r1=0 and r2=1 this reduces to constrained_upper (no radial improvement).
  pure subroutine constrained_upper_rad_full(K, lam, V, constraints, n_cs, tol, r1, r2, ub, q_out)
    real(RK), intent(in)  :: K(4, 4), lam(4), V(4, 4)
    real(RK), intent(in)  :: constraints(4, *), tol, r1, r2
    integer(IK), intent(in) :: n_cs
    real(RK), intent(out) :: ub
    real(RK), intent(out), optional :: q_out(4)
    real(RK) :: q0(4), ub0, r0, Keff(4, 4), leff(4), Veff(4, 4), ub_tmp, lam_r

    call constrained_upper_flat(K, lam, V, constraints, n_cs, tol, ub0, q0)
    r0 = q0(2)**2 + q0(3)**2 + q0(4)**2
    ub = ub0
    if (present(q_out)) q_out = q0

    ! Upper-bound S-procedure: CU(K - lam*(P-r2*I), CS) for |x|^2 <= r2.
    ! Skip when r2 = 1 (no upper constraint) or the halfplane optimum already satisfies it.
    if (r2 < ONE - tol .and. r0 > r2 + tol) then
      call find_lam_uncons(K, r2, lam_r)
      if (lam_r > ZERO) then
        Keff = K
        Keff(1, 1) = Keff(1, 1) + lam_r * r2
        Keff(2, 2) = Keff(2, 2) + lam_r * (r2 - ONE)
        Keff(3, 3) = Keff(3, 3) + lam_r * (r2 - ONE)
        Keff(4, 4) = Keff(4, 4) + lam_r * (r2 - ONE)
        call eigh4(Keff, leff, Veff)
        call constrained_upper_flat(Keff, leff, Veff, constraints, n_cs, tol, ub_tmp)
        if (ub_tmp < ub) then
          ub = ub_tmp
          if (present(q_out)) q_out = q0
        end if
      end if
    end if

    ! Lower-bound S-procedure: CU(K + lam*(P-r1*I), CS) for |x|^2 >= r1.
    ! Skip when r1 = 0 (no lower constraint) or the halfplane optimum already satisfies it.
    if (r1 > tol .and. r0 < r1 - tol) then
      call find_lam_lower(K, r1, lam_r)
      if (lam_r > ZERO) then
        Keff = K
        Keff(1, 1) = Keff(1, 1) - lam_r * r1
        Keff(2, 2) = Keff(2, 2) + lam_r * (ONE - r1)
        Keff(3, 3) = Keff(3, 3) + lam_r * (ONE - r1)
        Keff(4, 4) = Keff(4, 4) + lam_r * (ONE - r1)
        call eigh4(Keff, leff, Veff)
        call constrained_upper_flat(Keff, leff, Veff, constraints, n_cs, tol, ub_tmp)
        if (ub_tmp < ub) then
          ub = ub_tmp
          if (present(q_out)) q_out = q0
        end if
      end if
    end if
  end subroutine constrained_upper_rad_full

end module mod_constrained_rotation
