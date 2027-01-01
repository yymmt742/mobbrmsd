!| Halfplanes and radial intervals that constrain the rotations, and helpers for quadratic forms on them.
!
!  A rotation is represented by a unit quaternion
!  \( \mathbf{q} = (q_1, q_2, q_3, q_4) \)
!  with the scalar part \( q_1 \).
!  This module provides two kinds of constraints and their bisection:
!
!  - Halfplane splits, which bisect the direction
!    of the vector part \( (q_2, q_3, q_4) \)
!    by the sign of \( \mathbf{n} \cdot \mathbf{q} \)
!    for a 4-dimensional normal \( \mathbf{n} \).
!    The normals always have a zero scalar component.
!  - Radial splits, which bisect the rotation angle \( \theta \).
!    It is related to the norm of the vector part by
!    \( r = q_2^2 + q_3^2 + q_4^2 = \sin^2(\theta / 2) \).
!
!  Both of them bisect an angle in \( [0, \pi/2] \),
!  and the width is halved by every split.
!  An angle \( \alpha \) is stored as the unit vector
!  \( (\sin\alpha, \cos\alpha) \),
!  and the middle of two angles is the normalized sum of the vectors.
!  See `bisect_angle`.
!
!  This module has no state. The region of a node, which is made of these constraints,
!  belongs to `mod_so3_dfs`.
!
!### Octant and component pairs
!
!  The signs of \( q_2, q_3, q_4 \), i.e. the octant of the vector part,
!  are given as `oct(3)`, \( o_1, o_2, o_3 = \pm 1 \).
!  Within an octant, \( o_1 q_2,\, o_2 q_3,\, o_3 q_4 \ge 0 \),
!  and the direction is specified by the ratios of these components.
!  For each pair, the two components are denoted by \( a \) and \( b \):
!
!  | `pair` | Components        | \( a \)       | \( b \)       |
!  | :----- | :---------------- | :------------ | :------------ |
!  | 0      | \( (q_2, q_3) \)  | \( o_1 q_2 \) | \( o_2 q_3 \) |
!  | 1      | \( (q_2, q_4) \)  | \( o_1 q_2 \) | \( o_3 q_4 \) |
!  | 2      | \( (q_3, q_4) \)  | \( o_2 q_3 \) | \( o_3 q_4 \) |
!
!### Halfplane bisection
!
!  See `ang_init`, `ang_axis`, `ang_update` and `ang_pair_halfplanes`.
!
!  For each pair, an interval of the angle \( \alpha = \arctan(a / b) \) is kept as
!  `ang(1:4, pair + 1) = (lo_m, lo_n, hi_m, hi_n)`, where
!  \( (m, n) = (\sin\alpha, \cos\alpha) \) for each bound.
!  The initial interval is \( [0, \pi/2] \), i.e. \( a / b \in [0, \infty] \).
!  It is split at the middle angle \( (m, n) \) with the normal
!  \( \mathbf{n} \cdot \mathbf{q} = n a - m b \):
!
!  - `pair = 0` : \( \mathbf{n} = (0,\; n o_1,\; -m o_2,\; 0) \)
!  - `pair = 1` : \( \mathbf{n} = (0,\; n o_1,\; 0,\; -m o_3) \)
!  - `pair = 2` : \( \mathbf{n} = (0,\; 0,\; n o_2,\; -m o_3) \)
!
!  The LEFT child (\( \mathbf{n} \cdot \mathbf{q} \ge 0 \))
!  replaces the lower bound by the middle,
!  and the RIGHT child (\( \mathbf{n} \cdot \mathbf{q} \le 0 \))
!  replaces the upper bound.
!  The width is \( 2^{-k} \pi / 2 \) after \( k \) splits
!  for any sequence of LEFT and RIGHT.
!  The normals are unit vectors.
!
!  Because \( n a - m b \ge 0 \) is equivalent to \( a / b \ge m / n \),
!  the state represents bounds on the ratio \( a / b \).
!  `ang_pair_halfplanes` decodes it into the two halfplanes that bound the ratio.
!  After a split, the halfplane of the new bound coincides with the one given by the axis:
!  \( \mathbf{n} \) for the LEFT child and \( -\mathbf{n} \) for the RIGHT child.
!
!  The three ratios are not independent, because \( a / c = (a / b) (b / c) \).
!  Some combinations of the intervals have no interior,
!  and `ang_has_interior` detects them.
!
!### Radial bisection
!
!  See `rad_init`, `rad_decode`, `rad_midpoint` and `rad_update`.
!
!  The interval of the half rotation angle \( \theta / 2 \in [0, \pi/2] \) is kept as
!  `rad(1:4) = (lo_s, lo_c, hi_s, hi_c)`, where
!  \( (s, c) = (\sin(\theta/2), \cos(\theta/2)) \) for each bound,
!  and is split at the middle angle.
!  For example, the first split is at \( \theta = 90^\circ \), i.e. \( r = 1/2 \).
!
!  This is a split of the norm of the vector part,
!  \( \lVert \mathbf{v} \rVert = \sin(\theta/2) \) with \( \mathbf{v} = (q_2, q_3, q_4) \),
!  at the point that bisects \( \theta \).
!
!  The purpose is to reduce the diameter of the region, i.e. its longest extent,
!  because the tightness of the upper bound of the branch-and-bound
!  depends on the diameter rather than on the volume.
!  The halfplane splits of a cycle roughly halve the region in the two directions of the rotation axis.
!  By halving \( \theta \) as well, the region shrinks in all the directions without being elongated.
!
!  The two children do not have the same volume in SO(3).
!  The volume is proportional to \( \theta - \sin\theta \),
!  and the child with the smaller angles has 18% of it in the first split.
!
!@note
!    Do not replace this by the split into equal volumes. The volume is proportional to \( \theta^3 \)
!    around \( \theta = 0 \), so the width of \( [0, \theta] \) would be reduced only by a factor of
!    \( 2^{-1/3} \approx 0.79 \) per split, and the regions would be elongated in the radial direction.
!    The average numbers of the nodes of `so3_cuf_bb` for random structures of \( M \) molecules were
!
!    | Quantity to be bisected              | \( M = 5 \) | \( M = 10 \)  |
!    | :----------------------------------- | ----------: | ------------: |
!    | \( \theta \) (this module)           |         147 |           564 |
!    | \( \lVert \mathbf{v} \rVert^2 \)     |         162 |           643 |
!    | \( \lVert \mathbf{v} \rVert \)       |         182 |           793 |
!    | Volume                               |         331 | 1571 or more  |
!@endnote
!
!### Upper bound of a quadratic form
!
!  Let \( \mathbf{g}_1, \dots, \mathbf{g}_n \) be unit quaternions, the generators of a convex cone
!  \( \{ \sum_k \mu_k \mathbf{g}_k \mid \mu_k \ge 0 \} \).
!  If all of \( \mathbf{g}_k \cdot \mathbf{g}_l \) are positive, a quadratic form is bounded
!  for any unit quaternion in the cone as
!
!  \[ \mathbf{q}^\top K \mathbf{q} \le
!     u(K) = \max_{k \le l} \frac{\mathbf{g}_k^\top K \mathbf{g}_l}{\mathbf{g}_k \cdot \mathbf{g}_l} \]
!
!  The generators are given by three arrays, which do not depend on \( K \):
!
!  - `n` : the number of the generators, up to `SO3_CS_MAX_GEN`.
!  - `g(SO3_CS_MAX_GEN, 4)` : the generators in the first `n` rows.
!  - `d(SO3_CS_MAX_GEN, SO3_CS_MAX_GEN)` : \( 1 / (\mathbf{g}_k \cdot \mathbf{g}_l) \).
!
!  `mod_so3_dfs` makes them once for a region, and they are used for many matrices.
!
!### Packed matrix
!
!  \( K \) is given by its upper triangle as in `build_K` of `mod_constrained_rotation`,
!  \( (K_{11}, K_{12}, K_{13}, K_{14}, K_{22}, K_{23}, K_{24}, K_{33}, K_{34}, K_{44}) \).
!
module mod_so3_cs
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  implicit none
  private

  public :: bisect_angle
  public :: ang_init
  public :: ang_axis
  public :: ang_update
  public :: ang_has_interior
  public :: ang_pair_halfplanes
  public :: ang_to_S
  public :: ang_rays
  public :: rad_init
  public :: rad_decode
  public :: rad_midpoint
  public :: rad_update
  public :: s_init
  public :: s_bisect
  public :: s_to_S
  public :: so3_cs_bilinear
  public :: so3_cs_upper
  public :: so3_cs_argmax
  public :: SO3_CS_MAX_RAY
  public :: SO3_CS_MAX_GEN

  integer(IK), parameter :: SO3_CS_MAX_RAY = 8_IK
  !! Maximum number of the extreme rays of `ang_rays`. It is 6 without rounding errors, because there are
  !! six halfplanes.
  integer(IK), parameter :: SO3_CS_MAX_GEN = 2_IK * SO3_CS_MAX_RAY
  !! Maximum number of the generators of a cone, the rays on the inner and outer surfaces.

contains

  !---------------------------------------------------------------------
  ! Halfplane bisection
  !---------------------------------------------------------------------

  !| Bisect the angle between two unit vectors \( (\sin\alpha, \cos\alpha) \).
  !
  !  \[ \mathbf{m} = \frac{\mathbf{u} + \mathbf{v}}{\lVert \mathbf{u} + \mathbf{v} \rVert} \]
  !
  pure function bisect_angle(u, v) result(res)
    real(RK), intent(in) :: u(2)
    !! First unit vector.
    real(RK), intent(in) :: v(2)
    !! Second unit vector. It must not be opposite to `u`.
    real(RK) :: res(2)
    !! Unit vector of the middle angle.
    res = u + v
    res = res / SQRT(SUM(res**2))
  end function bisect_angle

  !| Initialize the state to \( [0, \pi/2] \), i.e. \( a / b \in [0, \infty] \), for all the pairs.
  !
  pure subroutine ang_init(ang)
    real(RK), intent(out) :: ang(4, 3)
    !! State of the pairs, `(lo_m, lo_n, hi_m, hi_n)` for each pair.
    integer(IK) :: i
    do i = 1, 3
      ang(:, i) = [RZERO, RONE, RONE, RZERO]
    end do
  end subroutine ang_init

  !| Return the splitting axis at the middle \( (m, n) \) of the current interval of a pair.
  !
  !  The axis satisfies \( \mathbf{n} \cdot \mathbf{q} = n a - m b \); see the module description for
  !  \( a \) and \( b \). For the initial state, \( m = n = 1 / \sqrt{2} \).
  !
  pure subroutine ang_axis(ang, pair, oct, axis)
    real(RK), intent(in)     :: ang(4, 3)
    !! State of the pairs, `(lo_m, lo_n, hi_m, hi_n)` for each pair.
    integer(IK), intent(in)  :: pair
    !! Index of the pair, 0, 1 or 2.
    integer(IK), intent(in)  :: oct(3)
    !! Signs \( \pm 1 \) of \( q_2, q_3, q_4 \).
    real(RK), intent(out)    :: axis(4)
    !! Normal of the halfplane, a unit vector.
    real(RK) :: mid(2)
    axis = RZERO
    mid = bisect_angle(ang(1:2, pair + 1_IK), ang(3:4, pair + 1_IK))
    select case (pair)
    case (0_IK)  ! (q2, q3)
      axis(2) = mid(2) * oct(1)
      axis(3) = -mid(1) * oct(2)
    case (1_IK)  ! (q2, q4)
      axis(2) = mid(2) * oct(1)
      axis(4) = -mid(1) * oct(3)
    case (2_IK)  ! (q3, q4)
      axis(3) = mid(2) * oct(2)
      axis(4) = -mid(1) * oct(3)
    end select
  end subroutine ang_axis

  !| Update the state of the pairs for a child node.
  !
  !  The middle of the interval of `pair` replaces the lower bound for the LEFT child, for which
  !  the axis of `ang_axis` is added to the constraints, and the upper bound for the RIGHT child,
  !  for which the reversed axis is added. The other two pairs are unchanged.
  !
  pure subroutine ang_update(ang, pair, is_left, ang_new)
    real(RK), intent(in)     :: ang(4, 3)
    !! State of the pairs, `(lo_m, lo_n, hi_m, hi_n)` for each pair.
    integer(IK), intent(in)  :: pair
    !! Index of the pair, 0, 1 or 2.
    logical, intent(in)      :: is_left
    !! `.true.` for the LEFT child, `.false.` for the RIGHT child.
    real(RK), intent(out)    :: ang_new(4, 3)
    !! State of the child.
    real(RK) :: mid(2)
    ang_new = ang
    mid = bisect_angle(ang(1:2, pair + 1_IK), ang(3:4, pair + 1_IK))
    if (is_left) then
      ang_new(1:2, pair + 1_IK) = mid
    else
      ang_new(3:4, pair + 1_IK) = mid
    end if
  end subroutine ang_update

  !| True if the region given by the intervals of the three pairs has an interior.
  !
  !  Let \( [l_0, h_0] \), \( [l_1, h_1] \) and \( [l_2, h_2] \) be the intervals of \( a / b \), \( a / c \) and
  !  \( b / c \) for the octant components \( (a, b, c) \). The region has an interior if and only if
  !
  !  \[ l_0 l_2 < h_1, \qquad l_1 < h_0 h_2 \]
  !
  !  The points on the boundary of a region without interior belong to the adjacent regions.
  !
  pure function ang_has_interior(ang) result(res)
    real(RK), intent(in) :: ang(4, 3)
    !! State of the pairs, `(lo_m, lo_n, hi_m, hi_n)` for each pair.
    logical :: res
    !! `.false.` if the region can be discarded.
    res = ang(1, 1) * ang(1, 3) * ang(4, 2) < ang(3, 2) * ang(2, 1) * ang(2, 3) .and. &
          ang(1, 2) * ang(4, 1) * ang(4, 3) < ang(3, 1) * ang(3, 3) * ang(2, 2)
  end function ang_has_interior

  !| Return the two halfplanes that bound the ratio \( a / b \) of a pair.
  !
  !  For \( a, b \ge 0 \), the normals satisfy
  !
  !  \[ \mathbf{h}_1 \cdot \mathbf{q} = n_\mathrm{lo} a - m_\mathrm{lo} b \ge 0
  !     \iff \frac{a}{b} \ge \frac{m_\mathrm{lo}}{n_\mathrm{lo}} \]
  !  \[ \mathbf{h}_2 \cdot \mathbf{q} = m_\mathrm{hi} b - n_\mathrm{hi} a \ge 0
  !     \iff \frac{a}{b} \le \frac{m_\mathrm{hi}}{n_\mathrm{hi}} \]
  !
  !  For the initial state, these are reduced to \( a \ge 0 \) and \( b \ge 0 \).
  !
  pure subroutine ang_pair_halfplanes(ang, pair, oct, h1, h2)
    real(RK), intent(in)     :: ang(4, 3)
    !! State of the pairs, `(lo_m, lo_n, hi_m, hi_n)` for each pair.
    integer(IK), intent(in)  :: pair
    !! Index of the pair, 0, 1 or 2.
    integer(IK), intent(in)  :: oct(3)
    !! Signs \( \pm 1 \) of \( q_2, q_3, q_4 \).
    real(RK), intent(out)    :: h1(4)
    !! Normal \( \mathbf{h}_1 \) for the lower bound, a unit vector.
    real(RK), intent(out)    :: h2(4)
    !! Normal \( \mathbf{h}_2 \) for the upper bound, a unit vector.
    real(RK) :: lo_m, lo_n, hi_m, hi_n
    h1 = RZERO; h2 = RZERO
    lo_m = ang(1, pair + 1_IK); lo_n = ang(2, pair + 1_IK)
    hi_m = ang(3, pair + 1_IK); hi_n = ang(4, pair + 1_IK)
    select case (pair)
    case (0_IK)  ! a = oct(1) * q2, b = oct(2) * q3
      h1(2) = lo_n * oct(1); h1(3) = -lo_m * oct(2)
      h2(2) = -hi_n * oct(1); h2(3) = hi_m * oct(2)
    case (1_IK)  ! a = oct(1) * q2, b = oct(3) * q4
      h1(2) = lo_n * oct(1); h1(4) = -lo_m * oct(3)
      h2(2) = -hi_n * oct(1); h2(4) = hi_m * oct(3)
    case (2_IK)  ! a = oct(2) * q3, b = oct(3) * q4
      h1(3) = lo_n * oct(2); h1(4) = -lo_m * oct(3)
      h2(3) = -hi_n * oct(2); h2(4) = hi_m * oct(3)
    end select
  end subroutine ang_pair_halfplanes

  !| Return the halfplanes of all the pairs, i.e. the directional part of the constraint set
  !  \( S = [\mathbf{u}_1, \mathbf{u}_2, \mathbf{v}_1, \mathbf{v}_2, \mathbf{w}_1, \mathbf{w}_2, r_1, r_2] \).
  !
  !  The normals are given by `ang_pair_halfplanes`. The radial part \( r_1, r_2 \) is given by
  !  `rad_decode`.
  !
  pure subroutine ang_to_S(ang, oct, u1, u2, v1, v2, w1, w2)
    real(RK), intent(in)     :: ang(4, 3)
    !! State of the pairs, `(lo_m, lo_n, hi_m, hi_n)` for each pair.
    integer(IK), intent(in)  :: oct(3)
    !! Signs \( \pm 1 \) of \( q_2, q_3, q_4 \).
    real(RK), intent(out)    :: u1(4)
    !! Normal for the lower bound of the pair 0.
    real(RK), intent(out)    :: u2(4)
    !! Normal for the upper bound of the pair 0.
    real(RK), intent(out)    :: v1(4)
    !! Normal for the lower bound of the pair 1.
    real(RK), intent(out)    :: v2(4)
    !! Normal for the upper bound of the pair 1.
    real(RK), intent(out)    :: w1(4)
    !! Normal for the lower bound of the pair 2.
    real(RK), intent(out)    :: w2(4)
    !! Normal for the upper bound of the pair 2.
    call ang_pair_halfplanes(ang, 0_IK, oct, u1, u2)
    call ang_pair_halfplanes(ang, 1_IK, oct, v1, v2)
    call ang_pair_halfplanes(ang, 2_IK, oct, w1, w2)
  end subroutine ang_to_S

  !| Return the extreme rays of the cone of the directions \( (a, b, c) = (o_1 q_2, o_2 q_3, o_3 q_4) \).
  !
  !  The halfplanes of the three pairs make a convex cone in three dimensions. Its extreme rays are the
  !  intersections of two of the six planes that satisfy the other constraints.
  !
  pure subroutine ang_rays(ang, n, e)
    real(RK), intent(in)     :: ang(4, 3)
    !! State of the pairs, `(lo_m, lo_n, hi_m, hi_n)` for each pair.
    integer(IK), intent(out) :: n
    !! Number of the rays. It is zero if there are none, or more than `SO3_CS_MAX_RAY` by the rounding errors.
    real(RK), intent(out)    :: e(3, SO3_CS_MAX_RAY)
    !! Rays, unit vectors without the signs `oct`, in the first `n` columns.
    real(RK), parameter :: TOL = 16.0_RK * EPSILON(RONE)
    integer(IK), parameter :: POSITIVE(3) = 1_IK
    real(RK) :: h4(4, 6), h(3, 6), v(3), r
    integer(IK) :: i, j, k
    call ang_to_S(ang, POSITIVE, h4(:, 1), h4(:, 2), h4(:, 3), h4(:, 4), h4(:, 5), h4(:, 6))
    h = h4(2:4, :)
    n = 0_IK
    e = RZERO
    ! The tolerance is for not missing a ray; an excess one does not break the bound.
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
        do k = 1, n
          if (SUM((e(:, k) - v)**2) < TOL**2) exit
        end do
        if (k <= n) cycle
        if (n == SO3_CS_MAX_RAY) then
          n = 0_IK; return
        end if
        n = n + 1_IK
        e(:, n) = v
      end do
    end do
  end subroutine ang_rays

  !---------------------------------------------------------------------
  ! Radial bisection
  !---------------------------------------------------------------------

  !| Initialize the radial state to the whole interval \( \theta \in [0, \pi] \).
  !
  pure subroutine rad_init(rad)
    real(RK), intent(out) :: rad(4)
    !! Radial state, `(lo_s, lo_c, hi_s, hi_c)`.
    rad = [RZERO, RONE, RONE, RZERO]
  end subroutine rad_init

  !| Decode the radial state into the interval \( [r_1, r_2] \) of \( r = \sin^2(\theta/2) \).
  !
  pure subroutine rad_decode(rad, r1, r2)
    real(RK), intent(in)    :: rad(4)
    !! Radial state, `(lo_s, lo_c, hi_s, hi_c)`.
    real(RK), intent(out)   :: r1
    !! Lower bound.
    real(RK), intent(out)   :: r2
    !! Upper bound.
    r1 = rad(1)**2
    r2 = rad(3)**2
  end subroutine rad_decode

  !| Return the middle of the radial interval, \( (\sin(\theta/2), \cos(\theta/2)) \).
  !
  !  The middle is that of \( \theta \), which reduces the diameter of the region. See the module description.
  !
  pure function rad_midpoint(rad) result(res)
    real(RK), intent(in) :: rad(4)
    !! Radial state, `(lo_s, lo_c, hi_s, hi_c)`.
    real(RK) :: res(2)
    !! Unit vector of the middle angle.
    res = bisect_angle(rad(1:2), rad(3:4))
  end function rad_midpoint

  !| Update the radial state for a child node.
  !
  !  The LEFT child has the smaller rotation angles and the RIGHT child has the larger ones.
  !
  pure subroutine rad_update(rad, is_left, rad_new)
    real(RK), intent(in)     :: rad(4)
    !! Radial state, `(lo_s, lo_c, hi_s, hi_c)`.
    logical, intent(in)      :: is_left
    !! `.true.` for the LEFT child, `.false.` for the RIGHT child.
    real(RK), intent(out)    :: rad_new(4)
    !! Radial state of the child.
    rad_new = rad
    if (is_left) then
      rad_new(3:4) = rad_midpoint(rad)
    else
      rad_new(1:2) = rad_midpoint(rad)
    end if
  end subroutine rad_update

  !---------------------------------------------------------------------
  ! Unified bisection of the directional and radial intervals
  !---------------------------------------------------------------------

  !| Initialize both the states of the pairs and the radial interval.
  !
  pure subroutine s_init(ang, rad)
    real(RK), intent(out) :: ang(4, 3)
    !! State of the pairs; see `ang_init`.
    real(RK), intent(out) :: rad(4)
    !! Radial state; see `rad_init`.
    call ang_init(ang)
    call rad_init(rad)
  end subroutine s_init

  !| Bisect one of the intervals in the cycle of the pairs 0, 1, 2 and the radial interval.
  !
  !  | `MOD(step, 4)` | Interval                       | `axis`            |
  !  | :------------- | :----------------------------- | :---------------- |
  !  | 0              | pair 0, \( (q_2, q_3) \)       | given by `ang_axis` |
  !  | 1              | pair 1, \( (q_2, q_4) \)       | given by `ang_axis` |
  !  | 2              | pair 2, \( (q_3, q_4) \)       | given by `ang_axis` |
  !  | 3              | radial, \( [r_1, r_2] \)       | zero vector       |
  !
  !  The state of the selected interval is updated for the child, and the others are copied.
  !  For the pairs, the halfplane of the new bound decoded from `ang_new` is `axis` for the LEFT
  !  child and `-axis` for the RIGHT child.
  !
  pure subroutine s_bisect(ang, rad, oct, step, is_left, ang_new, rad_new, axis)
    real(RK), intent(in)     :: ang(4, 3)
    !! State of the pairs, `(lo_m, lo_n, hi_m, hi_n)` for each pair.
    real(RK), intent(in)     :: rad(4)
    !! Radial state, `(lo_s, lo_c, hi_s, hi_c)`.
    integer(IK), intent(in)  :: oct(3)
    !! Signs \( \pm 1 \) of \( q_2, q_3, q_4 \).
    integer(IK), intent(in)  :: step
    !! 0-based count of the splits.
    logical, intent(in)      :: is_left
    !! `.true.` for the LEFT child, `.false.` for the RIGHT child.
    real(RK), intent(out)    :: ang_new(4, 3)
    !! State of the pairs of the child.
    real(RK), intent(out)    :: rad_new(4)
    !! Radial state of the child.
    real(RK), intent(out)    :: axis(4)
    !! Normal of the halfplane, a unit vector. It does not depend on `is_left`;
    !! the sign must be reversed for the RIGHT child.
    integer(IK) :: phase
    phase = MOD(step, 4_IK)
    if (phase < 3_IK) then
      call ang_axis(ang, phase, oct, axis)
      call ang_update(ang, phase, is_left, ang_new)
      rad_new = rad
    else
      axis = RZERO
      ang_new = ang
      call rad_update(rad, is_left, rad_new)
    end if
  end subroutine s_bisect

  !| Decode the states into the full constraint set
  !  \( S = [\mathbf{u}_1, \mathbf{u}_2, \mathbf{v}_1, \mathbf{v}_2, \mathbf{w}_1, \mathbf{w}_2, r_1, r_2] \).
  !
  pure subroutine s_to_S(ang, rad, oct, u1, u2, v1, v2, w1, w2, r1, r2)
    real(RK), intent(in)     :: ang(4, 3)
    !! State of the pairs, `(lo_m, lo_n, hi_m, hi_n)` for each pair.
    real(RK), intent(in)     :: rad(4)
    !! Radial state, `(lo_s, lo_c, hi_s, hi_c)`.
    integer(IK), intent(in)  :: oct(3)
    !! Signs \( \pm 1 \) of \( q_2, q_3, q_4 \).
    real(RK), intent(out)    :: u1(4)
    !! Normal for the lower bound of the pair 0.
    real(RK), intent(out)    :: u2(4)
    !! Normal for the upper bound of the pair 0.
    real(RK), intent(out)    :: v1(4)
    !! Normal for the lower bound of the pair 1.
    real(RK), intent(out)    :: v2(4)
    !! Normal for the upper bound of the pair 1.
    real(RK), intent(out)    :: w1(4)
    !! Normal for the lower bound of the pair 2.
    real(RK), intent(out)    :: w2(4)
    !! Normal for the upper bound of the pair 2.
    real(RK), intent(out)    :: r1
    !! Lower bound of \( r = \sin^2(\theta/2) \).
    real(RK), intent(out)    :: r2
    !! Upper bound of \( r = \sin^2(\theta/2) \).
    call ang_to_S(ang, oct, u1, u2, v1, v2, w1, w2)
    call rad_decode(rad, r1, r2)
  end subroutine s_to_S

  !---------------------------------------------------------------------
  ! Helpers for quadratic forms
  !---------------------------------------------------------------------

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

  !| Upper bound of a quadratic form on a cone, \( u(K) \) of the module description.
  !
  !  For \( \mathbf{q} = \sum_k \mu_k \mathbf{g}_k \) with \( \mu_k \ge 0 \),
  !
  !  \[ \frac{\mathbf{q}^\top K \mathbf{q}}{\mathbf{q}^\top \mathbf{q}}
  !     = \frac{\sum_{kl} \mu_k \mu_l \, \mathbf{g}_k^\top K \mathbf{g}_l}
  !            {\sum_{kl} \mu_k \mu_l \, \mathbf{g}_k \cdot \mathbf{g}_l}
  !     \le \max_{k \le l} \frac{\mathbf{g}_k^\top K \mathbf{g}_l}{\mathbf{g}_k \cdot \mathbf{g}_l} \]
  !
  !  if all of \( \mathbf{g}_k \cdot \mathbf{g}_l \) are positive.
  pure function so3_cs_upper(n, g, d, K) result(res)
    integer(IK), intent(in) :: n
    !! Number of the generators.
    real(RK), intent(in) :: g(SO3_CS_MAX_GEN, 4)
    !! Generators.
    real(RK), intent(in) :: d(SO3_CS_MAX_GEN, SO3_CS_MAX_GEN)
    !! Reciprocals of the inner products of the generators, which must be positive.
    real(RK), intent(in) :: K(10)
    !! Packed symmetric matrix.
    real(RK) :: res
    !! Upper bound.
    real(RK) :: Kg(SO3_CS_MAX_GEN, 4), v(SO3_CS_MAX_GEN)
    integer(IK) :: i, j
    do i = 1, n
      Kg(i, 1) = K(1) * g(i, 1) + K(2) * g(i, 2) + K(3) * g(i, 3) + K(4) * g(i, 4)
      Kg(i, 2) = K(2) * g(i, 1) + K(5) * g(i, 2) + K(6) * g(i, 3) + K(7) * g(i, 4)
      Kg(i, 3) = K(3) * g(i, 1) + K(6) * g(i, 2) + K(8) * g(i, 3) + K(9) * g(i, 4)
      Kg(i, 4) = K(4) * g(i, 1) + K(7) * g(i, 2) + K(9) * g(i, 3) + K(10) * g(i, 4)
    end do
    res = -RHUGE
    do j = 1, n
      do i = 1, n
        v(i) = (Kg(i, 1) * g(j, 1) + Kg(i, 2) * g(j, 2) + Kg(i, 3) * g(j, 3) + Kg(i, 4) * g(j, 4)) * d(i, j)
      end do
      do i = 1, n
        if (v(i) > res) res = v(i)
      end do
    end do
  end function so3_cs_upper

  !| Value of `so3_cs_upper`, and the coefficients that give it.
  !
  !  \( u(K) = \mathbf{m} \cdot K \) with the coefficients \( \mathbf{m} \) of the maximum pair of \( k, l \).
  !  \( u \) is the maximum of linear functions, so it is convex, and \( \mathbf{m} \) is its subgradient,
  !  i.e. \( u(K') \ge \mathbf{m} \cdot K' \) for any \( K' \).
  !  For a small region, \( \mathbf{m} \) is close to `so3_cs_bilinear(q, q)`
  !  of the quaternion \( \mathbf{q} \) that maximizes \( \mathbf{q}^\top K \mathbf{q} \).
  pure subroutine so3_cs_argmax(n, g, d, K, ub, m)
    integer(IK), intent(in) :: n
    !! Number of the generators.
    real(RK), intent(in) :: g(SO3_CS_MAX_GEN, 4)
    !! Generators.
    real(RK), intent(in) :: d(SO3_CS_MAX_GEN, SO3_CS_MAX_GEN)
    !! Reciprocals of the inner products of the generators, which must be positive.
    real(RK), intent(in) :: K(10)
    !! Packed symmetric matrix.
    real(RK), intent(out) :: ub
    !! Upper bound, \( u(K) \).
    real(RK), intent(out) :: m(10)
    !! Coefficients, \( \mathbf{m} \).
    real(RK) :: Kg(SO3_CS_MAX_GEN, 4), v(SO3_CS_MAX_GEN), a(4), b(4)
    integer(IK) :: i, j, i_max, j_max
    do i = 1, n
      Kg(i, 1) = K(1) * g(i, 1) + K(2) * g(i, 2) + K(3) * g(i, 3) + K(4) * g(i, 4)
      Kg(i, 2) = K(2) * g(i, 1) + K(5) * g(i, 2) + K(6) * g(i, 3) + K(7) * g(i, 4)
      Kg(i, 3) = K(3) * g(i, 1) + K(6) * g(i, 2) + K(8) * g(i, 3) + K(9) * g(i, 4)
      Kg(i, 4) = K(4) * g(i, 1) + K(7) * g(i, 2) + K(9) * g(i, 3) + K(10) * g(i, 4)
    end do
    ub = -RHUGE; i_max = 1; j_max = 1
    do j = 1, n
      do i = 1, n
        v(i) = (Kg(i, 1) * g(j, 1) + Kg(i, 2) * g(j, 2) + Kg(i, 3) * g(j, 3) + Kg(i, 4) * g(j, 4)) * d(i, j)
      end do
      do i = 1, n
        if (v(i) > ub) then
          ub = v(i); i_max = i; j_max = j
        end if
      end do
    end do
    a = g(i_max, :)
    b = g(j_max, :)
    m = so3_cs_bilinear(a, b) * d(i_max, j_max)
  end subroutine so3_cs_argmax

end module mod_so3_cs
