!| Splitting axes and interval bisection for the partitioning of SO(3) in the quaternion DFS.
!
!  A rotation is represented by a unit quaternion
!  \( \mathbf{q} = (q_1, q_2, q_3, q_4) \)
!  with the scalar part \( q_1 \).
!  This module subdivides the set of rotations by two kinds of splits:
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
!### Octant and component pairs
!
!  The first three splits (depth 0, 1, 2) fix the signs of \( q_2, q_3, q_4 \),
!  i.e. the octant of the vector part,
!  which is stored in `oct(3)` as \( o_1, o_2, o_3 = \pm 1 \).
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
!### Split schedules
!
!  The module provides two independent schedules of the splits.
!
!  1. `split_type` and `ang_split_pair` give a four-phase cycle for depth \( d \ge 3 \),
!     where the phase is \( (d - 3) \bmod 4 \):
!
!     | Phase | Split | Description                                                        |
!     | :---- | :---- | :----------------------------------------------------------------- |
!     | 0     | V1    | Adaptive halfplane at the boundary of \( \sigma \), given by the caller |
!     | 1     | V2    | Halfplane split of the pair \( c \bmod 3 \)                        |
!     | 2     | V3    | Halfplane split of the pair \( (c + 1) \bmod 3 \)                  |
!     | 3     | R     | Radial split                                                       |
!
!     Here, \( c = \lfloor (d - 3) / 4 \rfloor \) is the number of completed cycles.
!     The depths 3 to 79 contain 19 V2 and 19 V3 splits,
!     which bisect the pairs 0, 1 and 2 13, 13 and 12 times, respectively.
!     V1 and R leave the state of the pairs unchanged.
!     The resulting width of about \( 4 \times 10^{-4} \) rad
!     is far below sigma_gap / G_perp ~ 0.004 rad,
!     the threshold for LAP_delta to fire.
!
!  2. `s_bisect` cycles through the pairs 0, 1, 2 and the radial interval without V1.
!     A cycle divides a region into 16. This is used by `so3_cuf_bb` in `mod_so3_bb`.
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
!### Enumeration of coprime pairs (legacy)
!
!  `axis_decode`, `axis_encode` and `so3_axis`
!  give a fixed sequence of the axes without a state.
!  They are kept for unit tests and documentation.
!  The normals of `so3_axis` have integer components and are not normalized.
!
module mod_so3_axis
  use mod_params, only: IK, RK, RZERO, RONE
  implicit none
  private

  public :: gcd_ii
  public :: axis_decode
  public :: axis_encode
  public :: so3_axis
  public :: bisect_angle
  public :: ang_init
  public :: ang_axis
  public :: ang_update
  public :: ang_has_interior
  public :: split_type
  public :: ang_split_pair
  public :: ang_pair_halfplanes
  public :: ang_to_S
  public :: rad_init
  public :: rad_decode
  public :: rad_midpoint
  public :: rad_update
  public :: s_init
  public :: s_bisect
  public :: s_to_S

contains

  !| Greatest common divisor of \( |a| \) and \( |b| \) by the Euclidean algorithm.
  !
  !  Returns 0 if both of the arguments are 0.
  !
  pure function gcd_ii(a, b) result(g)
    integer(IK), intent(in) :: a
    !! First integer.
    integer(IK), intent(in) :: b
    !! Second integer.
    integer(IK) :: g
    !! Greatest common divisor.
    integer(IK) :: aa, bb, tmp
    aa = ABS(a); bb = ABS(b)
    do while (bb /= 0_IK)
      tmp = MOD(aa, bb); aa = bb; bb = tmp
    end do
    g = aa
  end function gcd_ii

  !| Return the `k`-th pair of coprime positive integers \( (m, n) \).
  !
  !  The pairs are enumerated in ascending order of \( S = m + n \), and in ascending order of
  !  \( m \) for the same \( S \): \( (1,1), (1,2), (2,1), (1,3), (3,1), \dots \)
  !  Every pair appears exactly once. The cost increases with `k` because the enumeration is
  !  repeated from the beginning in each call.
  !
  pure subroutine axis_decode(k, m, n)
    integer(IK), intent(in)  :: k
    !! 0-based index of the pair. Must be non-negative.
    integer(IK), intent(out) :: m
    !! First element, \( m \ge 1 \).
    integer(IK), intent(out) :: n
    !! Second element, \( n \ge 1 \).
    integer(IK) :: S, count, mm
    count = 0_IK
    S = 2_IK
    do
      do mm = 1_IK, S - 1_IK
        ! gcd(m, n) = gcd(m, m + n)
        if (gcd_ii(mm, S) == 1_IK) then
          if (count == k) then
            m = mm; n = S - mm
            return
          end if
          count = count + 1_IK
        end if
      end do
      S = S + 1_IK
    end do
  end subroutine axis_decode

  !| Return the index of a pair of coprime positive integers; the inverse of `axis_decode`.
  !
  pure subroutine axis_encode(m, n, k)
    integer(IK), intent(in)  :: m
    !! First element.
    integer(IK), intent(in)  :: n
    !! Second element.
    integer(IK), intent(out) :: k
    !! 0-based index, or -1 if the pair is not coprime or contains a non-positive element.
    integer(IK) :: S_target, S, count, mm
    if (gcd_ii(m, n) /= 1_IK .or. m < 1_IK .or. n < 1_IK) then
      k = -1_IK; return
    end if
    S_target = m + n
    count = 0_IK
    do S = 2_IK, S_target
      do mm = 1_IK, S - 1_IK
        if (gcd_ii(mm, S) == 1_IK) then
          if (S == S_target .and. mm == m) then
            k = count; return
          end if
          count = count + 1_IK
        end if
      end do
    end do
    k = -1_IK
  end subroutine axis_encode

  !| Return the splitting axis at a given depth by the enumeration of coprime pairs (legacy).
  !
  !  - Depth 0, 1, 2 : the unit vectors along \( q_2, q_3, q_4 \), which determine the octant.
  !    `oct` is not referenced.
  !  - Depth \( d \ge 3 \) : the pair \( (d - 3) \bmod 3 \) is split with the coprime pair
  !    \( (m, n) \) of the index \( \lfloor (d - 3) / 3 \rfloor \). The form of the normal is the same
  !    as that of `ang_axis`, but it is not normalized. At the depths 3, 4 and 5, \( m = n = 1 \).
  !
  pure subroutine so3_axis(depth, oct, axis)
    integer(IK), intent(in) :: depth
    !! Depth of the node, 0-based.
    integer(IK), intent(in) :: oct(3)
    !! Signs \( \pm 1 \) of \( q_2, q_3, q_4 \).
    real(RK), intent(out)   :: axis(4)
    !! Normal of the halfplane (not normalized).
    integer(IK) :: k_total, pair, k_ratio, m, n

    axis = RZERO
    if (depth < 3_IK) then
      axis(depth + 2_IK) = RONE
      return
    end if

    k_total = depth - 3_IK
    pair = MOD(k_total, 3_IK)
    k_ratio = k_total / 3_IK
    call axis_decode(k_ratio, m, n)

    select case (pair)
    case (0_IK)  ! (q2, q3)
      axis(2) = real(n * oct(1), RK)
      axis(3) = real(-m * oct(2), RK)
    case (1_IK)  ! (q2, q4)
      axis(2) = real(n * oct(1), RK)
      axis(4) = real(-m * oct(3), RK)
    case (2_IK)  ! (q3, q4)
      axis(3) = real(n * oct(2), RK)
      axis(4) = real(-m * oct(3), RK)
    end select
  end subroutine so3_axis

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
  !  \( a \) and \( b \). For the initial state, \( m = n = 1 / \sqrt{2} \), which gives the directions of
  !  `so3_axis` at the depths 3, 4 and 5.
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

  !| Return the type of the split at a given depth.
  !
  !  - \( d \ge 3 \) : the phase \( (d - 3) \bmod 4 \), where 0 is V1 (adaptive), 1 is V2
  !    (halfplane), 2 is V3 (halfplane) and 3 is R (radial).
  !  - \( d < 3 \) : `d` itself, meaning the sign split of the octant. These values coincide with
  !    those of V1, V2 and V3, so the caller must distinguish them by the depth.
  !
  pure function split_type(d) result(stype)
    integer(IK), intent(in) :: d
    !! Depth of the node, 0-based.
    integer(IK)             :: stype
    !! Type of the split.
    if (d < 3_IK) then
      stype = d
    else
      stype = MOD(d - 3_IK, 4_IK)
    end if
  end function split_type

  !| Return the pair to be bisected by a V2 or V3 split.
  !
  !  With \( c = \lfloor (d - 3) / 4 \rfloor \), the pair is \( c \bmod 3 \) for V2 and
  !  \( (c + 1) \bmod 3 \) for V3. The result is meaningful only for \( d \ge 3 \) with
  !  `split_type(d)` equal to 1 or 2.
  !
  pure function ang_split_pair(d) result(pair)
    integer(IK), intent(in) :: d
    !! Depth of the node, 0-based.
    integer(IK)             :: pair
    !! Index of the pair, 0, 1 or 2.
    integer(IK)             :: phase, cycle_count
    phase = MOD(d - 3_IK, 4_IK)
    cycle_count = (d - 3_IK) / 4_IK
    pair = MOD(cycle_count + phase - 1_IK, 3_IK)
  end function ang_split_pair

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

end module mod_so3_axis
