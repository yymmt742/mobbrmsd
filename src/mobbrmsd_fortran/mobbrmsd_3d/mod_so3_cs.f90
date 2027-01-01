!| Constraint set of the branch-and-bound over SO(3), and the upper bound of quadratic forms on it.
!
!  The constraint set (CS) is the region \( \mathcal{C} \) of the unit quaternions given by `ang`, `rad`
!  and `oct` of `mod_so3_axis`. With \( (a, b, c) = (o_1 q_2, o_2 q_3, o_3 q_4) \),
!
!  \[ \mathcal{C} = \left\{ \mathbf{q} \in S^3 \; \middle| \; a, b, c \ge 0, \;
!     \frac{a}{b} \in [l_1, h_1], \; \frac{a}{c} \in [l_2, h_2], \;
!     \frac{b}{c} \in [l_3, h_3], \; \theta \in [\theta_1, \theta_2] \right\} \]
!
!  where \( \theta \) is the rotation angle. This module gives an upper bound \( u(K) \) of a quadratic form,
!
!  \[ u(K) \ge \max_{\mathbf{q} \in \mathcal{C}} \mathbf{q}^\top K \mathbf{q} \]
!
!  for any symmetric 4-by-4 matrix \( K \). It knows nothing about the molecules or the search.
!
!### Method
!
!  1. `so3_cs_init` covers \( \mathcal{C} \) with a convex cone
!     \( \{ \sum_k \mu_k \mathbf{g}_k \mid \mu_k \ge 0 \} \).
!  2. `so3_cs_upper` gives the bound on the cone,
!
!  \[ u(K) = \max_{k \le l} \frac{\mathbf{g}_k^\top K \mathbf{g}_l}{\mathbf{g}_k \cdot \mathbf{g}_l} \]
!
!  The first step does not depend on \( K \), so the bounds of many matrices are obtained with a few
!  multiplications. The error \( u(K) - \mathbf{q}^\top K \mathbf{q} \) for \( \mathbf{q} \in \mathcal{C} \)
!  decreases in proportion to the size of the region, `radius`.
!
!### Packed matrix
!
!  \( K \) is given by its upper triangle as in `build_K` of `mod_constrained_rotation`,
!  \( (K_{11}, K_{12}, K_{13}, K_{14}, K_{22}, K_{23}, K_{24}, K_{33}, K_{34}, K_{44}) \).
!
!### Usage
!
!```fortran
!type(so3_cs) :: cs
!call so3_cs_init(ang, rad, oct, cs)
!if (cs%is_valid) u = so3_cs_upper(cs, K)
!```
!
!  If `is_valid` is false, the region is too large for the bound.
!  Use the largest eigenvalue of \( K \) instead.
!  `center` is always available.
!
!  `so3_cs_argmax` also returns where the maximum is, which is a subgradient of the convex function \( u \).
!
module mod_so3_cs
  use mod_params, only: IK, RK, RZERO, RONE
  use mod_so3_axis, only: ang_to_S, rad_midpoint
  implicit none
  private
  public :: so3_cs
  public :: so3_cs_init
  public :: so3_cs_upper
  public :: so3_cs_argmax
  public :: so3_cs_bilinear

  integer(IK), parameter :: N_RAY = 15_IK
  !! Maximum number of the extreme rays, the number of the pairs of the 6 planes. It is 6 or less in practice.
  integer(IK), parameter :: N_GEN = 2_IK * N_RAY
  !! Maximum number of the generators of the cone.
  integer(IK), parameter :: N_PAIR = N_GEN * (N_GEN + 1_IK) / 2_IK
  !! Maximum number of the pairs of the generators.

  !| Convex cone that covers the constraint set. See `so3_cs_init`.
  type so3_cs
    logical :: is_valid = .false.
    !! False if the region is too large for `so3_cs_upper`.
    integer(IK) :: n = 0
    !! Number of the pairs of the generators.
    real(RK) :: center(4) = RZERO
    !! Unit quaternion in the region.
    real(RK) :: radius = RONE
    !! Maximum distance between `center` and the generators. It is not set if `is_valid` is false.
    real(RK) :: P(N_PAIR, 10)
    !! Coefficients of \( \mathbf{g}_k^\top K \mathbf{g}_l / (\mathbf{g}_k \cdot \mathbf{g}_l) \).
  end type so3_cs

contains

  !| Make the convex cone that covers the region, and prepare the bound of quadratic forms.
  !
  !  The directions \( (a, b, c) \) of the region form a convex cone, whose extreme rays \( \mathbf{e}_k \) are
  !  the intersections of two of the six planes. The generators of the cone of \( \mathbf{q} \) are
  !
  !  \[ \mathbf{g} = (\cos\alpha, \; \sin\alpha \, \mathbf{e}_k), \qquad
  !     \alpha = \alpha_1, \, \alpha_2', \qquad \tan\alpha_2' = \frac{\tan\alpha_2}{\rho} \]
  !
  !  where \( \alpha = \theta / 2 \) is a half of the rotation angle, and
  !  \( \rho = \min_k \mathbf{c} \cdot \mathbf{e}_k \) with the center \( \mathbf{c} \).
  !  Since \( 1 \le \sum_k \mu_k \le 1 / \rho \) for a unit vector \( \sum_k \mu_k \mathbf{e}_k \) with
  !  \( \mu_k \ge 0 \), the cone contains the whole region.
  pure subroutine so3_cs_init(ang, rad, oct, cs)
    real(RK), intent(in) :: ang(4, 3)
    !! Intervals of the ratios of the pairs. See `mod_so3_axis`.
    real(RK), intent(in) :: rad(4)
    !! Interval of the rotation angle. See `mod_so3_axis`.
    integer(IK), intent(in) :: oct(3)
    !! Signs \( \pm 1 \) of \( q_2, q_3, q_4 \).
    type(so3_cs), intent(out) :: cs
    !! Cone.
    real(RK), parameter :: TOL = 16.0_RK * EPSILON(RONE)
    real(RK), parameter :: MIN_DOT = 1.0E-3_RK
    integer(IK), parameter :: POSITIVE(3) = 1_IK
    real(RK) :: h4(4, 6), h(3, 6), e(3, N_RAY), g(4, N_GEN), v(3), c(3), t(2), r, rho
    integer(IK) :: i, j, k, n_e, m

    ! Planes of the three pairs for (a, b, c), i.e. without the signs
    call ang_to_S(ang, POSITIVE, h4(:, 1), h4(:, 2), h4(:, 3), h4(:, 4), h4(:, 5), h4(:, 6))
    h = h4(2:4, :)

    ! Extreme rays. The tolerance is for not missing a ray; an excess one does not break the bound.
    n_e = 0_IK
    do i = 1, 5
      do j = i + 1, 6
        v = [h(2, i) * h(3, j) - h(3, i) * h(2, j), &
             h(3, i) * h(1, j) - h(1, i) * h(3, j), &
             h(1, i) * h(2, j) - h(2, i) * h(1, j)]
        r = SQRT(SUM(v**2))
        if (r < TOL) cycle
        v = v / r
        if (SUM(v) < RZERO) v = -v
        if (ANY(MATMUL(v, h) < -TOL)) cycle
        do k = 1, n_e
          if (SUM((e(:, k) - v)**2) < TOL**2) exit
        end do
        if (k <= n_e) cycle
        n_e = n_e + 1_IK
        e(:, n_e) = v
      end do
    end do

    cs%n = 0_IK
    cs%is_valid = n_e > 0
    c = RONE
    if (n_e > 0) c = SUM(e(:, 1:n_e), dim=2)
    c = c / SQRT(SUM(c**2))
    t = rad_midpoint(rad)
    cs%center = [t(2), t(1) * oct * c]
    if (.not. cs%is_valid) return

    ! Generators on the outer and inner surfaces
    rho = RONE
    do k = 1, n_e; rho = MIN(rho, DOT_PRODUCT(c, e(:, k))); end do
    t = [rad(3), rad(4) * rho]
    t = t / SQRT(SUM(t**2))
    m = 0_IK
    do k = 1, n_e
      m = m + 1_IK; g(:, m) = [t(2), t(1) * oct * e(:, k)]
    end do
    t = rad(1:2)
    if (t(1) <= RZERO) n_e = 1_IK   ! the inner surface is a point, the identity
    do k = 1, n_e
      m = m + 1_IK; g(:, m) = [t(2), t(1) * oct * e(:, k)]
    end do

    cs%radius = RZERO
    do i = 1, m
      cs%radius = MAX(cs%radius, SQRT(SUM((g(:, i) - cs%center)**2)))
    end do

    ! Coefficients of the bound
    do j = 1, m
      do i = 1, j
        r = DOT_PRODUCT(g(:, i), g(:, j))
        if (r < MIN_DOT) then
          cs%is_valid = .false.; return
        end if
        cs%n = cs%n + 1_IK
        cs%P(cs%n, :) = so3_cs_bilinear(g(:, i), g(:, j)) / r
      end do
    end do
  end subroutine so3_cs_init

  !| Upper bound of a quadratic form on the constraint set.
  !
  !  For \( \mathbf{q} = \sum_k \mu_k \mathbf{g}_k \) with \( \mu_k \ge 0 \),
  !
  !  \[ \frac{\mathbf{q}^\top K \mathbf{q}}{\mathbf{q}^\top \mathbf{q}}
  !     = \frac{\sum_{kl} \mu_k \mu_l \, \mathbf{g}_k^\top K \mathbf{g}_l}
  !            {\sum_{kl} \mu_k \mu_l \, \mathbf{g}_k \cdot \mathbf{g}_l}
  !     \le \max_{k \le l} \frac{\mathbf{g}_k^\top K \mathbf{g}_l}{\mathbf{g}_k \cdot \mathbf{g}_l} \]
  !
  !  if all of \( \mathbf{g}_k \cdot \mathbf{g}_l \) are positive.
  pure function so3_cs_upper(cs, K) result(res)
    type(so3_cs), intent(in) :: cs
    !! Cone. `is_valid` must be true.
    real(RK), intent(in) :: K(10)
    !! Packed symmetric matrix.
    real(RK) :: res
    !! Upper bound.
    real(RK) :: v(cs%n)
    integer(IK) :: i
    v = cs%P(1:cs%n, 1) * K(1)
    do i = 2, 10
      v = v + cs%P(1:cs%n, i) * K(i)
    end do
    res = MAXVAL(v)
  end function so3_cs_upper

  !| Value of `so3_cs_upper`, and the coefficients that give it.
  !
  !  \( u(K) = \mathbf{m} \cdot K \) with the coefficients \( \mathbf{m} \) of the maximum pair of \( k, l \).
  !  \( u \) is the maximum of linear functions, so it is convex, and \( \mathbf{m} \) is its subgradient,
  !  i.e. \( u(K') \ge \mathbf{m} \cdot K' \) for any \( K' \).
  !  For a small region, \( \mathbf{m} \) is close to `so3_cs_bilinear(q, q)`
  !  of the quaternion \( \mathbf{q} \) that maximizes \( \mathbf{q}^\top K \mathbf{q} \).
  pure subroutine so3_cs_argmax(cs, K, ub, m)
    type(so3_cs), intent(in) :: cs
    !! Cone. `is_valid` must be true.
    real(RK), intent(in) :: K(10)
    !! Packed symmetric matrix.
    real(RK), intent(out) :: ub
    !! Upper bound, \( u(K) \).
    real(RK), intent(out) :: m(10)
    !! Coefficients, \( \mathbf{m} \).
    real(RK) :: v(cs%n)
    integer(IK) :: i
    v = cs%P(1:cs%n, 1) * K(1)
    do i = 2, 10
      v = v + cs%P(1:cs%n, i) * K(i)
    end do
    i = MAXLOC(v, dim=1)
    ub = v(i)
    m = cs%P(i, :)
  end subroutine so3_cs_argmax

  !| Coefficients \( \mathbf{m} \) that give \( \mathbf{a}^\top K \mathbf{b} = \mathbf{m} \cdot K \)
  !  for the packed matrix of `build_K`.
  pure function so3_cs_bilinear(a, b) result(res)
    real(RK), intent(in) :: a(4)
    !! Left vector.
    real(RK), intent(in) :: b(4)
    !! Right vector.
    real(RK) :: res(10)
    !! Coefficients.
    res = [a(1) * b(1), a(1) * b(2) + a(2) * b(1), a(1) * b(3) + a(3) * b(1), a(1) * b(4) + a(4) * b(1), &
   &       a(2) * b(2), a(2) * b(3) + a(3) * b(2), a(2) * b(4) + a(4) * b(2), &
   &       a(3) * b(3), a(3) * b(4) + a(4) * b(3), a(4) * b(4)]
  end function so3_cs_bilinear

end module mod_so3_cs
