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
  public :: eigh4_worksize
  public :: eigh4
  public :: K10_mv
  public :: qtKq
  public :: constrained_upper_worksize
  public :: constrained_upper
  public :: constrained_upper_nc_worksize
  public :: constrained_upper_nc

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

!| Build the Horn/Coutsias K matrix from cross-covariance C(3,3), packed upper-triangular.
!
!  For any rotation R (represented by unit quaternion q), tr[RC] = q^T K q.
!  K is real symmetric; its maximum eigenvalue equals max_{R∈SO(3)} tr[RC].
!  Packed storage (row-major upper triangle):
!    K(1)=K11, K(2)=K12, K(3)=K13, K(4)=K14,
!    K(5)=K22, K(6)=K23, K(7)=K24, K(8)=K33, K(9)=K34, K(10)=K44.
  pure subroutine build_K(C, K)
    real(RK), intent(in)  :: C(3, 3)
    !! Cross-covariance matrix \(C = \sum_i x_i y_i^\top\).
    real(RK), intent(out) :: K(10)
    !! Packed upper-triangular K(10): K(1)=K11, K(2)=K12, K(3)=K13, K(4)=K14,
    !!   K(5)=K22, K(6)=K23, K(7)=K24, K(8)=K33, K(9)=K34, K(10)=K44.
    K(5) = C(2, 2) + C(3, 3)
    K(10) = C(2, 2) - C(3, 3)
    K(1) = C(1, 1) + K(5)
    K(2) = C(2, 3) - C(3, 2)
    K(3) = C(3, 1) - C(1, 3)
    K(4) = C(1, 2) - C(2, 1)
    K(5) = C(1, 1) - K(5)
    K(6) = C(1, 2) + C(2, 1)
    K(7) = C(3, 1) + C(1, 3)
    K(8) = -C(1, 1) + K(10)
    K(9) = C(2, 3) + C(3, 2)
    K(10) = -C(1, 1) - K(10)
  end subroutine build_K

!| Inquire function for memory size of eigh4.
  pure elemental function eigh4_worksize() result(res)
    integer(IK) :: res
    !! The minimum memory size required by eigh4.
    res = 40
  end function eigh4_worksize

!| Symmetric eigensystem of a real 4×4 traceless matrix via Ferrari's method.
!
!  Returns eigenvalues lam(1)≤…≤lam(4) and eigenvectors V(:,k).
!  The K matrix (from build_K) always has tr(K)=0, so the characteristic
!  polynomial is depressed: λ^4 + e2·λ^2 − e3·λ + e4 = 0.
!  Ferrari reduces this to a resolvent cubic; eigenvalues emerge from two
!  quadratics.  Eigenvectors are recovered via the adjugate of (K−λI).
!  Falls back to cyclic Jacobi when Ferrari encounters a degenerate case.
!  W layout (40 elements):
!    W(1)      = shift (trace/4)
!    W(2..11)  = a11,a12,a13,a14,a22,a23,a24,a33,a34,a44 (symmetrized, shifted)
!    W(12..14) = p,q,r  (char poly lam^4+p*lam^2+q*lam+r=0; p=e2, q=-e3, r=e4)
!    W(15..17) = P_c,Q_c,rho  (resolvent cubic t^3+P_c*t+Q_c=0; rho=sqrt(-P_c/3))
!    W(18..23) = phi,t_val,m_val,beta,c_val,f  (Ferrari factors; phi/c_val scratch)
!    W(24..25) = d1,d2  (discriminants of two quadratics)
!    W(26..35) = b11..b44  (B = A - lam(k)*I, upper triangle, reused per k)
!    W(36..40) = col(4),nrm  (adjugate column and squared norm, reused per k)
  pure subroutine eigh4(K, lam, V, W)
    real(RK), intent(in)    :: K(10)
    real(RK), intent(out)   :: lam(4), V(4, 4)
    real(RK), intent(inout) :: W(*)
    !! Working memory; at least 40 elements required (see W layout in doc comment).
    integer(IK)             :: jk

    W(2) = K(1); W(6) = K(5); W(9) = K(8); W(11) = K(10)
    W(3) = K(2); W(4) = K(3); W(5) = K(4); W(7) = K(6); W(8) = K(7); W(10) = K(9)

    ! Shift diagonal to traceless form; eigenvalues of original = eigenvalues + shift.
    W(1) = (W(2) + W(6) + W(9) + W(11)) * 0.25_RK
    W(2) = W(2) - W(1); W(6) = W(6) - W(1); W(9) = W(9) - W(1); W(11) = W(11) - W(1)

    ! Char poly coefficients (tr=0): lam^4 + p*lam^2 + q*lam + r = 0  (p=e2, q=-e3, r=e4)
    W(12) = W(2) * W(6) - W(3)**2 + W(2) * W(9) - W(4)**2 + W(2) * W(11) - W(5)**2 &
   &      + W(6) * W(9) - W(7)**2 + W(6) * W(11) - W(8)**2 + W(9) * W(11) - W(10)**2
    W(13) = W(2) * (W(6) * W(9) - W(7)**2) - W(3) * (W(3) * W(9) - W(4) * W(7)) + W(4) * (W(3) * W(7) - W(6) * W(4)) &
   &      + W(2) * (W(6) * W(11) - W(8)**2) - W(3) * (W(3) * W(11) - W(5) * W(8)) + W(5) * (W(3) * W(8) - W(6) * W(5)) &
   &      + W(2) * (W(9) * W(11) - W(10)**2) - W(4) * (W(4) * W(11) - W(5) * W(10)) + W(5) * (W(4) * W(10) - W(9) * W(5)) &
   &      + W(6) * (W(9) * W(11) - W(10)**2) - W(7) * (W(7) * W(11) - W(8) * W(10)) + W(8) * (W(7) * W(10) - W(9) * W(8))
    W(13) = -W(13)   ! q = -e3
    W(14) = W(2) * (W(6) * (W(9) * W(11) - W(10)**2) &
   &      - W(7) * (W(7) * W(11) - W(8) * W(10)) + W(8) * (W(7) * W(10) - W(8) * W(9))) &
   &      - W(3) * (W(3) * (W(9) * W(11) - W(10)**2) &
   &      - W(7) * (W(4) * W(11) - W(5) * W(10)) + W(8) * (W(4) * W(10) - W(5) * W(9))) &
   &      + W(4) * (W(3) * (W(7) * W(11) - W(8) * W(10)) &
   &      - W(6) * (W(4) * W(11) - W(5) * W(10)) &
   &      + W(8) * (W(4) * W(8) - W(5) * W(7))) &
   &      - W(5) * (W(3) * (W(7) * W(10) - W(8) * W(9)) - W(6) * (W(4) * W(10) - W(5) * W(9)) + W(7) * (W(4) * W(8) - W(5) * W(7)))

    ! Resolvent cubic: t^3 + P_c*t + Q_c = 0  (m = t + p/6, where p=W(12))
    W(15) = -(W(12)**2 / 12.0_RK + W(14))
    W(16) = W(12) * W(14) / THREE - W(12)**3 / 108.0_RK - W(13)**2 / EIGHT

    ! Solve for one real root using the trigonometric (cos/acos) formula.
    W(17) = SQRT(MAX(ZERO, -W(15) * ONETHIRD))   ! rho
    if (W(17) < JACOBI_EPS) then
      if (ABS(W(16)) < JACOBI_EPS) then
        W(19) = ZERO
      else
        W(19) = -SIGN(ABS(W(16))**ONETHIRD, W(16))
      end if
    else
      W(23) = MAX(-ONE, MIN(ONE, -W(16) / (TWO * W(17)**3)))
      call cos_acos(W(23), W(19), W(18), W(22))   ! W(18)=phi scratch, W(22)=c scratch
      W(19) = TWO * W(17) * W(19)   ! t_val = 2*rho*cos(acos(f)/3)
    end if
    W(20) = W(19) + W(12) / SIX   ! m_val

    ! Ferrari factors: (lam^2+beta*lam+(m+c))(lam^2-beta*lam+(m-c))
    W(23) = TWO * W(20) - W(12)   ! f = 2*m - p
    if (W(23) < -JACOBI_EPS) then
      call eigh4_jacobi(K, lam, V); return
    end if
    W(21) = SQRT(MAX(ZERO, W(23)))   ! beta
    if (W(21) > JACOBI_EPS) then
      W(22) = -W(13) / (TWO * W(21))   ! c_val = -q/(2*beta)
    else
      if (ABS(W(13)) > JACOBI_EPS) then
        call eigh4_jacobi(K, lam, V); return
      end if
      W(22) = ZERO
    end if

    W(24) = SQRT(MAX(ZERO, W(21)**2 - FOUR * (W(20) + W(22))))   ! d1
    W(25) = SQRT(MAX(ZERO, W(21)**2 - FOUR * (W(20) - W(22))))   ! d2
    lam(1) = HALF * (-W(21) - W(24))
    lam(2) = HALF * (-W(21) + W(24))
    lam(3) = HALF * (W(21) - W(25))
    lam(4) = HALF * (W(21) + W(25))
    call sort_lam4(lam)

    ! Eigenvectors via adjugate of B = A_shifted - lam(k)*I
    do jk = 1, 4
      W(26) = W(2) - lam(jk); W(30) = W(6) - lam(jk); W(33) = W(9) - lam(jk); W(35) = W(11) - lam(jk)
      W(27) = W(3); W(28) = W(4); W(29) = W(5); W(31) = W(7); W(32) = W(8); W(34) = W(10)

      ! Column 1 of adj(B)
      W(36) = W(30) * (W(33) * W(35) - W(34)**2) - W(31) * (W(31) * W(35) &
     &      - W(32) * W(34)) + W(32) * (W(31) * W(34) - W(32) * W(33))
      W(37) = -(W(27) * (W(33) * W(35) - W(34)**2) - W(31) * (W(28) * W(35) &
     &      - W(29) * W(34)) + W(32) * (W(28) * W(34) - W(29) * W(33)))
      W(38) = W(27) * (W(31) * W(35) - W(32) * W(34)) - W(30) * (W(28) * W(35) &
     &      - W(29) * W(34)) + W(32) * (W(28) * W(32) - W(29) * W(31))
      W(39) = -(W(27) * (W(31) * W(34) - W(32) * W(33)) - W(30) * (W(28) * W(34) - W(29) * W(33)) &
     &      + W(31) * (W(28) * W(32) - W(29) * W(31)))
      W(40) = W(36)**2 + W(37)**2 + W(38)**2 + W(39)**2
      if (W(40) > JACOBI_EPS) then
        W(40) = ONE / SQRT(W(40))
        V(1, jk) = W(36) * W(40); V(2, jk) = W(37) * W(40); V(3, jk) = W(38) * W(40); V(4, jk) = W(39) * W(40)
        cycle
      end if

      ! Column 2 of adj(B)
      W(36) = -(W(27) * (W(33) * W(35) - W(34)**2) &
     &      - W(28) * (W(31) * W(35) - W(32) * W(34)) &
     &      + W(29) * (W(31) * W(34) - W(32) * W(33)))
      W(37) = W(26) * (W(33) * W(35) - W(34)**2) &
     &      - W(28) * (W(28) * W(35) - W(29) * W(34)) &
     &      + W(29) * (W(28) * W(34) - W(29) * W(33))
      W(38) = -(W(26) * (W(31) * W(35) - W(32) * W(34)) &
     &      - W(27) * (W(28) * W(35) - W(29) * W(34)) &
     &      + W(29) * (W(28) * W(32) - W(29) * W(31)))
      W(39) = W(26) * (W(31) * W(34) - W(32) * W(33)) &
     &      - W(27) * (W(28) * W(34) - W(29) * W(33)) &
     &      + W(28) * (W(28) * W(32) - W(29) * W(31))
      W(40) = W(36)**2 + W(37)**2 + W(38)**2 + W(39)**2
      if (W(40) > JACOBI_EPS) then
        W(40) = ONE / SQRT(W(40))
        V(1, jk) = W(36) * W(40); V(2, jk) = W(37) * W(40); V(3, jk) = W(38) * W(40); V(4, jk) = W(39) * W(40)
        cycle
      end if

      ! Degenerate (2+ fold repeated eigenvalue): fall back entirely to Jacobi
      call eigh4_jacobi(K, lam, V); return
    end do
    lam = lam + W(1)   ! restore eigenvalues of original (non-shifted) A
  end subroutine eigh4

!| Cyclic Jacobi fallback (used when Ferrari encounters degeneracy).
  pure subroutine eigh4_jacobi(K, lam, V)
    real(RK), intent(in)  :: K(10)
    real(RK), intent(out) :: lam(4), V(4, 4)
    real(RK) :: B(4, 4), g, h, t, tau, c, s
    integer(IK) :: i, p, q, sweep
    B(1, 1) = K(1); B(1, 2) = K(2); B(1, 3) = K(3); B(1, 4) = K(4)
    B(2, 1) = K(2); B(2, 2) = K(5); B(2, 3) = K(6); B(2, 4) = K(7)
    B(3, 1) = K(3); B(3, 2) = K(6); B(3, 3) = K(8); B(3, 4) = K(9)
    B(4, 1) = K(4); B(4, 2) = K(7); B(4, 3) = K(9); B(4, 4) = K(10)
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
    !! Input 3×3 real symmetric matrix.
    real(RK), intent(out)   :: lam(3), V(3, 3)
    !! Eigenvalues in ascending order and corresponding eigenvectors (column-major).
    real(RK), intent(inout) :: W(*)
    !! Working memory; at least 24 elements required (see W layout below).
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

!| Inquire function for memory size of constrained_upper.
  pure elemental function constrained_upper_worksize() result(res)
    integer(IK) :: res
    !! The minimum memory size required by constrained_upper.
    res = 95
  end function constrained_upper_worksize

!| Upper bound on max_{q∈A} q^T K q subject to half-space and radial constraints.
!
!  A is defined by six halfplane normals (each vi·q ≥ 0; zero vector = inactive)
!  and radial bounds r1 ≤ |q| ≤ r2.  With r1=0, r2=1 all unit quaternions satisfy
!  the radial constraint.  Only the first six halfplane normals are stored; callers
!  with more than six constraints should pass the six most informative ones.
!
!  Checks (i) the unconstrained maximiser V(:,4), (ii) the restricted eigenproblem
!  on each constraint face, (iii) sinusoidal maxima along each pair of constraint
!  face normals (edges), and (iv) intersection points of three faces (vertices).
!  Returns the tightest upper bound found over all candidates.
!  W layout (95 elements):
!    W(1:12)  = U(4,3) col-major: U(:,k) = W(4k-3:4k)
!    W(13:21) = B(3,3) col-major: B(i,j) = W(12+3*(j-1)+i)
!    W(22:24) = evals(3)
!    W(25:33) = evecs(3,3) col-major: evecs(i,j) = W(24+3*(j-1)+i)
!    W(34:37) = q(4)
!    W(38)    = face_max
!    W(39)    = tol2  (= tol*tol, precomputed once)
!    W(40:71) = callee scratch (max 32 elements)
!    W(72:95) = cs_loc(4,6) col-major: cs_loc(:,k) = W(71+4*(k-1)+1:71+4*k)
  pure subroutine constrained_upper(K, lam, V, a1, a2, b1, b2, c1, c2, r1, r2, tol, ub, W, q_out)
    real(RK), intent(in) :: K(10), lam(4), V(4, 4)
    !! K matrix (packed upper-triangular K(10)), its eigenvalues and eigenvectors.
    real(RK), intent(in) :: a1(4), a2(4), b1(4), b2(4), c1(4), c2(4)
    !! Halfplane normals defining A: each vi·q ≥ 0.  Zero vector = inactive.
    real(RK), intent(in) :: r1, r2
    !! Radial bounds: r1 ≤ |q| ≤ r2.  Placeholder: r1=0, r2=1.
    real(RK), intent(in) :: tol
    !! Numerical tolerance.
    real(RK), intent(out) :: ub
    !! Upper bound on max_{q∈A} q^T K q.
    real(RK), intent(inout) :: W(*)
    !! Working memory; at least 95 elements required (see W layout in doc comment).
    real(RK), intent(out), optional :: q_out(4)
    !! Optional: on exit, the feasible quaternion achieving ub.
    integer(IK), parameter :: CS_OFF = 71_IK  ! cs_loc(4,6) stored at W(CS_OFF+1:CS_OFF+24)
    integer(IK) :: i, j, jj, kk, ii, n_cs
    logical :: ok

    ! Pack active halfplane constraints into W(CS_OFF+1:CS_OFF+24); skip zero-norm vectors.
    n_cs = 0_IK; W(CS_OFF + 1:CS_OFF + 24) = ZERO
    if (ANY(a1 /= ZERO)) then; n_cs = n_cs + 1_IK; W(CS_OFF + 4 * n_cs - 3:CS_OFF + 4 * n_cs) = a1; end if
    if (ANY(a2 /= ZERO)) then; n_cs = n_cs + 1_IK; W(CS_OFF + 4 * n_cs - 3:CS_OFF + 4 * n_cs) = a2; end if
    if (ANY(b1 /= ZERO)) then; n_cs = n_cs + 1_IK; W(CS_OFF + 4 * n_cs - 3:CS_OFF + 4 * n_cs) = b1; end if
    if (ANY(b2 /= ZERO)) then; n_cs = n_cs + 1_IK; W(CS_OFF + 4 * n_cs - 3:CS_OFF + 4 * n_cs) = b2; end if
    if (ANY(c1 /= ZERO)) then; n_cs = n_cs + 1_IK; W(CS_OFF + 4 * n_cs - 3:CS_OFF + 4 * n_cs) = c1; end if
    if (ANY(c2 /= ZERO)) then; n_cs = n_cs + 1_IK; W(CS_OFF + 4 * n_cs - 3:CS_OFF + 4 * n_cs) = c2; end if

    ub = -HUGE(ub)
    if (PRESENT(q_out)) q_out = V(:, 4)
    if (n_cs == 0_IK) then
      ub = lam(4); return
    end if
    ! Unconstrained maximizers: check all 4 eigenvectors (KKT interior critical points).
    ! The global unconstrained max is V(:,4), but if V(:,4) is infeasible, V(:,3..1)
    ! can be the constrained maximum as interior KKT points.
    if (r1 <= ONE .and. ONE <= r2) then
      call try_q(V(:, 4), K, W(CS_OFF + 1), n_cs, tol, ub, W(40), q_out)
      if (ub >= lam(4) - tol) return
      call try_q(V(:, 3), K, W(CS_OFF + 1), n_cs, tol, ub, W(40), q_out)
      call try_q(V(:, 2), K, W(CS_OFF + 1), n_cs, tol, ub, W(40), q_out)
      call try_q(V(:, 1), K, W(CS_OFF + 1), n_cs, tol, ub, W(40), q_out)
    end if

    W(39) = tol * tol
    W(38) = -HUGE(ub)
    do j = 1, n_cs
      call constraint_null_basis(W(CS_OFF + 4 * (j - 1) + 1), W(39), W(1), ok)
      if (.not. ok) cycle
      ! Compute KU(4,3) into W(40:51): KU(ii,jj) = K(ii,:) . U(:,jj), K symmetric packed
      do jj = 1, 3
        W(39 + 4 * (jj - 1) + 1) = K(1) * W(4 * jj - 3) + K(2) * W(4 * jj - 2) + K(3) * W(4 * jj - 1) + K(4) * W(4 * jj)
        W(39 + 4 * (jj - 1) + 2) = K(2) * W(4 * jj - 3) + K(5) * W(4 * jj - 2) + K(6) * W(4 * jj - 1) + K(7) * W(4 * jj)
        W(39 + 4 * (jj - 1) + 3) = K(3) * W(4 * jj - 3) + K(6) * W(4 * jj - 2) + K(8) * W(4 * jj - 1) + K(9) * W(4 * jj)
        W(39 + 4 * (jj - 1) + 4) = K(4) * W(4 * jj - 3) + K(7) * W(4 * jj - 2) + K(9) * W(4 * jj - 1) + K(10) * W(4 * jj)
      end do
      ! Compute B(3,3) = U^T KU into W(13:21): B(ii,jj) = U(:,ii) . KU(:,jj)
      do jj = 1, 3
        do ii = 1, 3
          W(12 + 3 * (jj - 1) + ii) = W(4 * (ii - 1) + 1) * W(39 + 4 * (jj - 1) + 1) &
                                      + W(4 * (ii - 1) + 2) * W(39 + 4 * (jj - 1) + 2) &
                                      + W(4 * (ii - 1) + 3) * W(39 + 4 * (jj - 1) + 3) &
                                      + W(4 * (ii - 1) + 4) * W(39 + 4 * (jj - 1) + 4)
        end do
      end do
      call eigh3(W(13), W(22), W(25), W(40))
      if (W(24) > W(38)) W(38) = W(24)
      ! q = U * evecs(:,i) → W(34:37); face candidates have |q|=1.
      do i = 1, 3
        do ii = 1, 4
          W(33 + ii) = W(ii) * W(24 + 3 * (i - 1) + 1) + W(4 + ii) * W(24 + 3 * (i - 1) + 2) &
                       + W(8 + ii) * W(24 + 3 * (i - 1) + 3)
        end do
        if (r1 <= ONE .and. ONE <= r2) then
          call try_q(W(34), K, W(CS_OFF + 1), n_cs, tol, ub, W(40), q_out)
          if (ub >= lam(4) - tol) return
        end if
      end do
    end do
    if (W(38) > -HUGE(ub) * HALF .and. ub >= W(38) - tol) return

    if (n_cs >= 2) then
      do j = 1, n_cs - 1
        do kk = j + 1, n_cs
          call edge_candidate(K, W(CS_OFF + 4 * (j - 1) + 1), W(CS_OFF + 4 * (kk - 1) + 1), W(39), W(34), W(40))
          call dot_product_4(W(34), W(34), W(40))  ! W(40) = |q|^2
          if (W(40) > HALF .and. W(40) >= r1 * r1 .and. W(40) <= r2 * r2 + tol) then
            call try_q(W(34), K, W(CS_OFF + 1), n_cs, tol, ub, W(40), q_out)
            if (ub >= lam(4) - tol) return
          end if
        end do
      end do
    end if

    if (n_cs >= 3) then
      do j = 1, n_cs - 2
        do jj = j + 1, n_cs - 1
          do kk = jj + 1, n_cs
            call vertex_candidate(W(CS_OFF + 4 * (j - 1) + 1), W(CS_OFF + 4 * (jj - 1) + 1), &
                &                  W(CS_OFF + 4 * (kk - 1) + 1), W(39), W(34), W(40))
            call dot_product_4(W(34), W(34), W(40))  ! W(40) = |q|^2
            if (W(40) > HALF .and. W(40) >= r1 * r1 .and. W(40) <= r2 * r2 + tol) then
              call try_q(W(34), K, W(CS_OFF + 1), n_cs, tol, ub, W(40), q_out)
              if (ub >= lam(4) - tol) return
            end if
          end do
        end do
      end do
    end if
  end subroutine constrained_upper

!| Inquire function for memory size of constrained_upper.
  pure elemental function constrained_upper_nc_worksize() result(res)
    integer(IK) :: res
    !! The minimum memory size required by constrained_upper.
    res = 71
  end function constrained_upper_nc_worksize

!| Generalized constrained upper bound: accepts normals(4,n_cs_in) directly (up to 20).
!  Same algorithm as constrained_upper_flat but without the 6-constraint limit.
!  Used by so3_cuf_bb to accumulate constraints across DFS levels.
  pure subroutine constrained_upper_nc(K, lam, V, normals, n_cs_in, r1, r2, tol, ub, W, q_out)
    real(RK), intent(in)    :: K(10), lam(4), V(4, 4)
    real(RK), intent(in)    :: normals(4, *)
    integer(IK), intent(in) :: n_cs_in
    real(RK), intent(in)    :: r1, r2, tol
    real(RK), intent(out)   :: ub
    real(RK), intent(inout) :: W(*)
    real(RK), intent(out), optional :: q_out(4)
    ! N_CS_MAX must be >= MAX_NCS_CUF (mod_so3_bb.f90).
    ! C(N,3) vertex checks: N=20 → 1140, N=100 → 161700. Deep nodes are rare with
    ! unconditional undo (degenerate) so the average n_cs stays small in practice.
    integer(IK), parameter :: N_CS_MAX = 100
    real(RK) :: cs_loc(4, N_CS_MAX)
    integer(IK) :: i, j, jj, kk, ii, n_cs
    logical :: ok

    n_cs = MIN(n_cs_in, N_CS_MAX)
    cs_loc(:, 1:n_cs) = normals(:, 1:n_cs)

    ub = -HUGE(ub)
    if (PRESENT(q_out)) q_out = V(:, 4)
    if (n_cs == 0_IK) then
      ub = lam(4); return
    end if
    if (r1 <= ONE .and. ONE <= r2) then
      call try_q(V(:, 4), K, cs_loc, n_cs, tol, ub, W(40), q_out)
      if (ub >= lam(4) - tol) return
      call try_q(V(:, 3), K, cs_loc, n_cs, tol, ub, W(40), q_out)
      call try_q(V(:, 2), K, cs_loc, n_cs, tol, ub, W(40), q_out)
      call try_q(V(:, 1), K, cs_loc, n_cs, tol, ub, W(40), q_out)
    end if

    W(39) = tol * tol
    W(38) = -HUGE(ub)
    do j = 1, n_cs
      call constraint_null_basis(cs_loc(:, j), W(39), W(1), ok)
      if (.not. ok) cycle
      do jj = 1, 3
        W(39 + 4 * (jj - 1) + 1) = K(1) * W(4 * jj - 3) + K(2) * W(4 * jj - 2) + K(3) * W(4 * jj - 1) + K(4) * W(4 * jj)
        W(39 + 4 * (jj - 1) + 2) = K(2) * W(4 * jj - 3) + K(5) * W(4 * jj - 2) + K(6) * W(4 * jj - 1) + K(7) * W(4 * jj)
        W(39 + 4 * (jj - 1) + 3) = K(3) * W(4 * jj - 3) + K(6) * W(4 * jj - 2) + K(8) * W(4 * jj - 1) + K(9) * W(4 * jj)
        W(39 + 4 * (jj - 1) + 4) = K(4) * W(4 * jj - 3) + K(7) * W(4 * jj - 2) + K(9) * W(4 * jj - 1) + K(10) * W(4 * jj)
      end do
      do jj = 1, 3
        do ii = 1, 3
          W(12 + 3 * (jj - 1) + ii) = W(4 * (ii - 1) + 1) * W(39 + 4 * (jj - 1) + 1) &
                                      + W(4 * (ii - 1) + 2) * W(39 + 4 * (jj - 1) + 2) &
                                      + W(4 * (ii - 1) + 3) * W(39 + 4 * (jj - 1) + 3) &
                                      + W(4 * (ii - 1) + 4) * W(39 + 4 * (jj - 1) + 4)
        end do
      end do
      call eigh3(W(13), W(22), W(25), W(40))
      if (W(24) > W(38)) W(38) = W(24)
      do i = 1, 3
        do ii = 1, 4
          W(33 + ii) = W(ii) * W(24 + 3 * (i - 1) + 1) + W(4 + ii) * W(24 + 3 * (i - 1) + 2) &
                       + W(8 + ii) * W(24 + 3 * (i - 1) + 3)
        end do
        if (r1 <= ONE .and. ONE <= r2) then
          call try_q(W(34), K, cs_loc, n_cs, tol, ub, W(40), q_out)
          if (ub >= lam(4) - tol) return
        end if
      end do
    end do
    if (W(38) > -HUGE(ub) * HALF .and. ub >= W(38) - tol) return

    if (n_cs >= 2) then
      do j = 1, n_cs - 1
        do kk = j + 1, n_cs
          call edge_candidate(K, cs_loc(:, j), cs_loc(:, kk), W(39), W(34), W(40))
          call dot_product_4(W(34), W(34), W(40))
          if (W(40) > HALF .and. W(40) >= r1 * r1 .and. W(40) <= r2 * r2 + tol) then
            call try_q(W(34), K, cs_loc, n_cs, tol, ub, W(40), q_out)
            if (ub >= lam(4) - tol) return
          end if
        end do
      end do
    end if

    if (n_cs >= 3) then
      do j = 1, n_cs - 2
        do jj = j + 1, n_cs - 1
          do kk = jj + 1, n_cs
            call vertex_candidate(cs_loc(:, j), cs_loc(:, jj), &
                &                  cs_loc(:, kk), W(39), W(34), W(40))
            call dot_product_4(W(34), W(34), W(40))
            if (W(40) > HALF .and. W(40) >= r1 * r1 .and. W(40) <= r2 * r2 + tol) then
              call try_q(W(34), K, cs_loc, n_cs, tol, ub, W(40), q_out)
              if (ub >= lam(4) - tol) return
            end if
          end do
        end do
      end do
    end if
  end subroutine constrained_upper_nc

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
    real(RK), intent(in)     :: q_in(4), K(10), constraints(4, *), tol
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
        W(5) = K(1) * W(1)**2 + K(5) * W(2)**2 + K(8) * W(3)**2 + K(10) * W(4)**2 &
               + 2 * (K(2) * W(1) * W(2) + K(3) * W(1) * W(3) + K(4) * W(1) * W(4) &
                      + K(6) * W(2) * W(3) + K(7) * W(2) * W(4) + K(9) * W(3) * W(4))
        if (W(5) > ub) then
          ub = W(5)
          if (PRESENT(q_out)) q_out(1:4) = W(1:4)
        end if
        return
      end if
    end do
  end subroutine try_q

  pure subroutine edge_candidate(K, ci, cj, tol2, q, W)
    real(RK), intent(in)    :: K(10), ci(4), cj(4), tol2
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
           K(1) * W(1)**2 + K(5) * W(2)**2 + K(8) * W(3)**2 + K(10) * W(4)**2 &
           + 2 * (K(2) * W(1) * W(2) + K(3) * W(1) * W(3) + K(4) * W(1) * W(4) &
                  + K(6) * W(2) * W(3) + K(7) * W(2) * W(4) + K(9) * W(3) * W(4)) &
           - K(1) * W(5)**2 - K(5) * W(6)**2 - K(8) * W(7)**2 - K(10) * W(8)**2 &
           - 2 * (K(2) * W(5) * W(6) + K(3) * W(5) * W(7) + K(4) * W(5) * W(8) &
                  + K(6) * W(6) * W(7) + K(7) * W(6) * W(8) + K(9) * W(7) * W(8)))
    ! C_coef = u^T K v (symmetric bilinear form)
    W(10) = K(1) * W(1) * W(5) + K(5) * W(2) * W(6) + K(8) * W(3) * W(7) + K(10) * W(4) * W(8) &
            + K(2) * (W(1) * W(6) + W(2) * W(5)) + K(3) * (W(1) * W(7) + W(3) * W(5)) &
            + K(4) * (W(1) * W(8) + W(4) * W(5)) + K(6) * (W(2) * W(7) + W(3) * W(6)) &
            + K(7) * (W(2) * W(8) + W(4) * W(6)) + K(9) * (W(3) * W(8) + W(4) * W(7))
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

!| Packed quadratic form q^T K q for K(10) upper-triangular packed storage.
  pure function qtKq(K, q) result(val)
    real(RK), intent(in) :: K(10), q(4)
    real(RK) :: val
    val = K(1) * q(1)**2 + K(5) * q(2)**2 + K(8) * q(3)**2 + K(10) * q(4)**2 &
   &    + 2 * (K(2) * q(1) * q(2) + K(3) * q(1) * q(3) + K(4) * q(1) * q(4) &
   &    + K(6) * q(2) * q(3) + K(7) * q(2) * q(4) + K(9) * q(3) * q(4))
  end function qtKq

!| Matrix-vector product K(10) @ q for packed symmetric 4×4 K.
  pure function K10_mv(K, q) result(Kq)
    real(RK), intent(in) :: K(10), q(4)
    real(RK) :: Kq(4)
    Kq(1) = K(1) * q(1) + K(2) * q(2) + K(3) * q(3) + K(4) * q(4)
    Kq(2) = K(2) * q(1) + K(5) * q(2) + K(6) * q(3) + K(7) * q(4)
    Kq(3) = K(3) * q(1) + K(6) * q(2) + K(8) * q(3) + K(9) * q(4)
    Kq(4) = K(4) * q(1) + K(7) * q(2) + K(9) * q(3) + K(10) * q(4)
  end function K10_mv

#include "cos_acos.f90"

end module mod_constrained_rotation
