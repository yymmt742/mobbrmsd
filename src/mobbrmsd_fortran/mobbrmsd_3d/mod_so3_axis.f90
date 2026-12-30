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
!  - Radial splits, which bisect the rotation angle through
!    \( r = q_2^2 + q_3^2 + q_4^2 = \sin^2(\theta / 2) \).
!
!  All the normals returned by this module have integer components and are not normalized.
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
!### Stern-Brocot bisection
!
!  See `sb_init`, `sb_axis`, `sb_update` and `sb_pair_halfplanes`.
!
!  For each pair, an interval of the ratio \( a / b \) is kept as two fractions
!  \( m_\mathrm{lo}/n_\mathrm{lo} \) and \( m_\mathrm{hi}/n_\mathrm{hi} \), stored as
!  `sb(1:4, pair + 1) = (lo_m, lo_n, hi_m, hi_n)`. The initial interval is
!  \( [0/1,\, 1/0] = [0, \infty] \), and it is split at the mediant
!
!  \[ \frac{m}{n} = \frac{m_\mathrm{lo} + m_\mathrm{hi}}{n_\mathrm{lo} + n_\mathrm{hi}} \]
!
!  The normal of the split is \( \mathbf{n} \cdot \mathbf{q} = n a - m b \):
!
!  - `pair = 0` : \( \mathbf{n} = (0,\; n o_1,\; -m o_2,\; 0) \)
!  - `pair = 1` : \( \mathbf{n} = (0,\; n o_1,\; 0,\; -m o_3) \)
!  - `pair = 2` : \( \mathbf{n} = (0,\; 0,\; n o_2,\; -m o_3) \)
!
!  The LEFT child (\( \mathbf{n} \cdot \mathbf{q} \ge 0 \))
!  replaces the lower bound by the mediant,
!  and the RIGHT child (\( \mathbf{n} \cdot \mathbf{q} \le 0 \))
!  replaces the upper bound.
!
!  Since \( m_\mathrm{hi} n_\mathrm{lo} - m_\mathrm{lo} n_\mathrm{hi} = 1 \) always holds,
!  the width of the interval is \( 1 / (n_\mathrm{lo} n_\mathrm{hi}) \).
!  With \( \varphi = (1 + \sqrt{5})/2 \), it is
!  \( O(\varphi^{-2k}) \) after \( k \) splits if LEFT and RIGHT alternate,
!  e.g. about \( 10^{-5} \) for \( k = 12 \).
!  The convergence is much slower for one-sided paths: \( k \) successive RIGHT splits
!  give \( [0, 1/k] \), and \( k \) successive LEFT splits give \( [k, \infty] \).
!
!  Because \( n a - m b \ge 0 \) is equivalent to \( a / b \ge m / n \),
!  the state represents bounds on the ratio \( a / b \).
!  `sb_pair_halfplanes` decodes it into the two halfplanes that bound the ratio.
!  After a split, the halfplane of the new bound coincides with the one given by the axis:
!  \( \mathbf{n} \) for the LEFT child and \( -\mathbf{n} \) for the RIGHT child.
!
!### Split schedules
!
!  The module provides two independent schedules of the splits.
!
!  1. `split_type` and `sb_split_pair` give a four-phase cycle for depth \( d \ge 3 \),
!     where the phase is \( (d - 3) \bmod 4 \):
!
!     | Phase | Split | Description                                                        |
!     | :---- | :---- | :----------------------------------------------------------------- |
!     | 0     | V1    | Adaptive halfplane at the boundary of \( \sigma \), given by the caller |
!     | 1     | V2    | Stern-Brocot split of the pair \( c \bmod 3 \)                     |
!     | 2     | V3    | Stern-Brocot split of the pair \( (c + 1) \bmod 3 \)               |
!     | 3     | R     | Radial split                                                       |
!
!     Here, \( c = \lfloor (d - 3) / 4 \rfloor \) is the number of completed cycles.
!     The depths 3 to 79 contain 19 V2 and 19 V3 splits,
!     which bisect the pairs 0, 1 and 2 13, 13 and 12 times, respectively.
!     V1 and R leave the Stern-Brocot state unchanged.
!     The resulting width of about \( 10^{-5} \) for alternating splits
!     is far below sigma_gap / G_perp ~ 0.004 rad,
!     the threshold for LAP_delta to fire.
!
!  2. `s_bisect` cycles through the pairs 0, 1, 2 and the radial interval without V1.
!
!### Radial bisection
!
!  See `rad_init`, `rad_decode`, `rad_midpoint_r` and `rad_update`.
!
!  The interval \( [r_1, r_2] \subseteq [0, 1] \) is bisected
!  into two parts of equal volume in SO(3).
!  The volume of the rotations with \( \sin^2(\theta/2) \le r \) is proportional to
!
!  \[ F(r) = \arcsin\sqrt{r} - \sqrt{r (1 - r)}
!          = \frac{\theta - \sin\theta}{2},
!     \qquad F(0) = 0, \quad F(1) = \frac{\pi}{2} \]
!
!  so the splitting point \( r_m \) satisfies \( F(r_m) = ( F(r_1) + F(r_2) ) / 2 \).
!  The state is `rad(2) = (depth, bits)`,
!  where `depth` is the number of the radial splits
!  and the bit \( i - 1 \) of `bits` (counted from the least significant bit, 0-based)
!  is 0 if the \( i \)-th split selected the LEFT child \( [r_1, r_m] \),
!  and 1 if it selected the RIGHT child \( [r_m, r_2] \).
!  Hence, `depth` must not exceed `BIT_SIZE(bits)`.
!
!### Enumeration of coprime pairs (legacy)
!
!  `axis_decode`, `axis_encode` and `so3_axis`
!  give a fixed sequence of the axes without a state.
!  They are kept for unit tests and documentation.
!
module mod_so3_axis
  use mod_params, only: IK, RK, RZERO, RONE
  implicit none
  private

  public :: gcd_ii
  public :: axis_decode
  public :: axis_encode
  public :: so3_axis
  public :: sb_init
  public :: sb_axis
  public :: sb_update
  public :: split_type
  public :: sb_split_pair
  public :: sb_pair_halfplanes
  public :: sb_to_S
  public :: rad_init
  public :: rad_decode
  public :: rad_midpoint_r
  public :: rad_update
  public :: s_init
  public :: s_bisect
  public :: s_to_S

  real(RK), parameter :: RHALF_S = 0.5_RK
  !! \( 1 / 2 \)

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
  !    as that of `sb_axis`. At the depths 3, 4 and 5, \( m = n = 1 \).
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
  ! Stern-Brocot bisection
  !---------------------------------------------------------------------

  !| Initialize the Stern-Brocot state to \( [0/1,\, 1/0] = [0, \infty] \) for all the pairs.
  !
  pure subroutine sb_init(sb)
    integer(IK), intent(out) :: sb(4, 3)
    !! Stern-Brocot state, `(lo_m, lo_n, hi_m, hi_n)` for each pair.
    integer(IK) :: i
    do i = 1, 3
      sb(1, i) = 0_IK  ! lo_m
      sb(2, i) = 1_IK  ! lo_n
      sb(3, i) = 1_IK  ! hi_m
      sb(4, i) = 0_IK  ! hi_n
    end do
  end subroutine sb_init

  !| Return the splitting axis at the mediant \( m / n \) of the current interval of a pair.
  !
  !  The axis satisfies \( \mathbf{n} \cdot \mathbf{q} = n a - m b \); see the module description for
  !  \( a \) and \( b \). For the initial state, \( m = n = 1 \), which gives the same axes as
  !  `so3_axis` at the depths 3, 4 and 5.
  !
  pure subroutine sb_axis(sb, pair, oct, axis)
    integer(IK), intent(in)  :: sb(4, 3)
    !! Stern-Brocot state, `(lo_m, lo_n, hi_m, hi_n)` for each pair.
    integer(IK), intent(in)  :: pair
    !! Index of the pair, 0, 1 or 2.
    integer(IK), intent(in)  :: oct(3)
    !! Signs \( \pm 1 \) of \( q_2, q_3, q_4 \).
    real(RK), intent(out)    :: axis(4)
    !! Normal of the halfplane (not normalized).
    integer(IK) :: med_m, med_n
    axis = RZERO
    med_m = sb(1, pair + 1_IK) + sb(3, pair + 1_IK)
    med_n = sb(2, pair + 1_IK) + sb(4, pair + 1_IK)
    select case (pair)
    case (0_IK)  ! (q2, q3)
      axis(2) = real(med_n * oct(1), RK)
      axis(3) = real(-med_m * oct(2), RK)
    case (1_IK)  ! (q2, q4)
      axis(2) = real(med_n * oct(1), RK)
      axis(4) = real(-med_m * oct(3), RK)
    case (2_IK)  ! (q3, q4)
      axis(3) = real(med_n * oct(2), RK)
      axis(4) = real(-med_m * oct(3), RK)
    end select
  end subroutine sb_axis

  !| Update the Stern-Brocot state for a child node.
  !
  !  The mediant of the interval of `pair` replaces the lower bound for the LEFT child, for which
  !  the axis of `sb_axis` is added to the constraints, and the upper bound for the RIGHT child,
  !  for which the reversed axis is added. The other two pairs are unchanged.
  !
  pure subroutine sb_update(sb, pair, is_left, sb_new)
    integer(IK), intent(in)  :: sb(4, 3)
    !! Stern-Brocot state, `(lo_m, lo_n, hi_m, hi_n)` for each pair.
    integer(IK), intent(in)  :: pair
    !! Index of the pair, 0, 1 or 2.
    logical, intent(in)      :: is_left
    !! `.true.` for the LEFT child, `.false.` for the RIGHT child.
    integer(IK), intent(out) :: sb_new(4, 3)
    !! Stern-Brocot state of the child.
    integer(IK) :: med_m, med_n
    sb_new = sb
    med_m = sb(1, pair + 1_IK) + sb(3, pair + 1_IK)
    med_n = sb(2, pair + 1_IK) + sb(4, pair + 1_IK)
    if (is_left) then
      sb_new(1, pair + 1_IK) = med_m
      sb_new(2, pair + 1_IK) = med_n
    else
      sb_new(3, pair + 1_IK) = med_m
      sb_new(4, pair + 1_IK) = med_n
    end if
  end subroutine sb_update

  !| Return the type of the split at a given depth.
  !
  !  - \( d \ge 3 \) : the phase \( (d - 3) \bmod 4 \), where 0 is V1 (adaptive), 1 is V2
  !    (Stern-Brocot), 2 is V3 (Stern-Brocot) and 3 is R (radial).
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
  pure function sb_split_pair(d) result(pair)
    integer(IK), intent(in) :: d
    !! Depth of the node, 0-based.
    integer(IK)             :: pair
    !! Index of the pair, 0, 1 or 2.
    integer(IK)             :: phase, cycle_count
    phase = MOD(d - 3_IK, 4_IK)
    cycle_count = (d - 3_IK) / 4_IK
    pair = MOD(cycle_count + phase - 1_IK, 3_IK)
  end function sb_split_pair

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
  pure subroutine sb_pair_halfplanes(sb, pair, oct, h1, h2)
    integer(IK), intent(in)  :: sb(4, 3)
    !! Stern-Brocot state, `(lo_m, lo_n, hi_m, hi_n)` for each pair.
    integer(IK), intent(in)  :: pair
    !! Index of the pair, 0, 1 or 2.
    integer(IK), intent(in)  :: oct(3)
    !! Signs \( \pm 1 \) of \( q_2, q_3, q_4 \).
    real(RK), intent(out)    :: h1(4)
    !! Normal \( \mathbf{h}_1 \) for the lower bound (not normalized).
    real(RK), intent(out)    :: h2(4)
    !! Normal \( \mathbf{h}_2 \) for the upper bound (not normalized).
    integer(IK) :: lo_m, lo_n, hi_m, hi_n
    h1 = RZERO; h2 = RZERO
    lo_m = sb(1, pair + 1_IK); lo_n = sb(2, pair + 1_IK)
    hi_m = sb(3, pair + 1_IK); hi_n = sb(4, pair + 1_IK)
    select case (pair)
    case (0_IK)  ! a = oct(1) * q2, b = oct(2) * q3
      h1(2) = real(lo_n * oct(1), RK); h1(3) = real(-lo_m * oct(2), RK)
      h2(2) = real(-hi_n * oct(1), RK); h2(3) = real(hi_m * oct(2), RK)
    case (1_IK)  ! a = oct(1) * q2, b = oct(3) * q4
      h1(2) = real(lo_n * oct(1), RK); h1(4) = real(-lo_m * oct(3), RK)
      h2(2) = real(-hi_n * oct(1), RK); h2(4) = real(hi_m * oct(3), RK)
    case (2_IK)  ! a = oct(2) * q3, b = oct(3) * q4
      h1(3) = real(lo_n * oct(2), RK); h1(4) = real(-lo_m * oct(3), RK)
      h2(3) = real(-hi_n * oct(2), RK); h2(4) = real(hi_m * oct(3), RK)
    end select
  end subroutine sb_pair_halfplanes

  !| Return the halfplanes of all the pairs, i.e. the directional part of the constraint set
  !  \( S = [\mathbf{u}_1, \mathbf{u}_2, \mathbf{v}_1, \mathbf{v}_2, \mathbf{w}_1, \mathbf{w}_2, r_1, r_2] \).
  !
  !  The normals are given by `sb_pair_halfplanes`. The radial part \( r_1, r_2 \) is given by
  !  `rad_decode`.
  !
  pure subroutine sb_to_S(sb, oct, u1, u2, v1, v2, w1, w2)
    integer(IK), intent(in)  :: sb(4, 3)
    !! Stern-Brocot state, `(lo_m, lo_n, hi_m, hi_n)` for each pair.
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
    call sb_pair_halfplanes(sb, 0_IK, oct, u1, u2)
    call sb_pair_halfplanes(sb, 1_IK, oct, v1, v2)
    call sb_pair_halfplanes(sb, 2_IK, oct, w1, w2)
  end subroutine sb_to_S

  !---------------------------------------------------------------------
  ! Radial bisection
  !---------------------------------------------------------------------

  !| Volume function \( F(r) = \arcsin\sqrt{r} - \sqrt{r (1 - r)} \).
  !
  !  It is proportional to the volume of the rotations with \( \sin^2(\theta/2) \le r \) and
  !  increases monotonically from \( F(0) = 0 \) to \( F(1) = \pi / 2 \).
  !
  pure function rad_cumul(r) result(fr)
    real(RK), intent(in) :: r
    !! Squared norm of the vector part. Clamped to \( [0, 1] \).
    real(RK) :: fr
    !! Value of \( F(r) \).
    if (r <= RZERO) then
      fr = RZERO
    else if (r >= RONE) then
      fr = ASIN(RONE)
    else
      fr = ASIN(SQRT(r)) - SQRT(r * (RONE - r))
    end if
  end function rad_cumul

  !| Initialize the radial state to the whole interval \( [0, 1] \).
  !
  pure subroutine rad_init(rad)
    integer(IK), intent(out) :: rad(2)
    !! Radial state, `(depth, bits)`.
    rad(1) = 0_IK
    rad(2) = 0_IK
  end subroutine rad_init

  !| Decode the radial state into the interval \( [r_1, r_2] \).
  !
  !  The interval is obtained by repeating all the splits from \( [0, 1] \), so the cost is
  !  proportional to the depth.
  !
  pure subroutine rad_decode(rad, r1, r2)
    integer(IK), intent(in) :: rad(2)
    !! Radial state, `(depth, bits)`.
    real(RK), intent(out)   :: r1
    !! Lower bound.
    real(RK), intent(out)   :: r2
    !! Upper bound.
    integer(IK) :: depth, bits, i
    real(RK)    :: rm
    depth = rad(1); bits = rad(2)
    r1 = RZERO; r2 = RONE
    do i = 1, depth
      call rad_midpoint_r(r1, r2, rm)
      if (IAND(bits, ISHFT(1_IK, i - 1_IK)) == 0_IK) then
        r2 = rm
      else
        r1 = rm
      end if
    end do
  end subroutine rad_decode

  !| Return the point \( r_m \) that divides \( [r_1, r_2] \) into two parts of equal volume.
  !
  !  Solves \( F(r_m) = ( F(r_1) + F(r_2) ) / 2 \) by 60 iterations of the bisection method,
  !  which reduce the width of the bracket to the level of rounding errors.
  !
  pure subroutine rad_midpoint_r(r1, r2, rm)
    real(RK), intent(in)  :: r1
    !! Lower bound.
    real(RK), intent(in)  :: r2
    !! Upper bound.
    real(RK), intent(out) :: rm
    !! Point of the equal-volume division.
    real(RK)    :: f_target, lo, hi, mid, f_mid
    integer(IK) :: iter
    f_target = RHALF_S * (rad_cumul(r1) + rad_cumul(r2))
    lo = r1; hi = r2
    do iter = 1, 60
      mid = RHALF_S * (lo + hi)
      f_mid = rad_cumul(mid)
      if (f_mid < f_target) then; lo = mid; else; hi = mid; end if
    end do
    rm = RHALF_S * (lo + hi)
  end subroutine rad_midpoint_r

  !| Update the radial state for a child node.
  !
  !  The LEFT child is \( [r_1, r_m] \) (smaller rotation angles) and the RIGHT child is
  !  \( [r_m, r_2] \) (larger rotation angles).
  !
  pure subroutine rad_update(rad, is_left, rad_new)
    integer(IK), intent(in)  :: rad(2)
    !! Radial state, `(depth, bits)`.
    logical, intent(in)      :: is_left
    !! `.true.` for the LEFT child, `.false.` for the RIGHT child.
    integer(IK), intent(out) :: rad_new(2)
    !! Radial state of the child.
    rad_new(1) = rad(1) + 1_IK
    if (is_left) then
      rad_new(2) = rad(2)
    else
      rad_new(2) = IOR(rad(2), ISHFT(1_IK, rad(1)))
    end if
  end subroutine rad_update

  !---------------------------------------------------------------------
  ! Unified bisection of the directional and radial intervals
  !---------------------------------------------------------------------

  !| Initialize both the Stern-Brocot and radial states.
  !
  pure subroutine s_init(sb, rad)
    integer(IK), intent(out) :: sb(4, 3)
    !! Stern-Brocot state; see `sb_init`.
    integer(IK), intent(out) :: rad(2)
    !! Radial state; see `rad_init`.
    call sb_init(sb)
    call rad_init(rad)
  end subroutine s_init

  !| Bisect one of the intervals in the cycle of the pairs 0, 1, 2 and the radial interval.
  !
  !  | `MOD(step, 4)` | Interval                       | `axis`            |
  !  | :------------- | :----------------------------- | :---------------- |
  !  | 0              | pair 0, \( (q_2, q_3) \)       | given by `sb_axis` |
  !  | 1              | pair 1, \( (q_2, q_4) \)       | given by `sb_axis` |
  !  | 2              | pair 2, \( (q_3, q_4) \)       | given by `sb_axis` |
  !  | 3              | radial, \( [r_1, r_2] \)       | zero vector       |
  !
  !  The state of the selected interval is updated for the child, and the others are copied.
  !  For the pairs, the halfplane of the new bound decoded from `sb_new` is `axis` for the LEFT
  !  child and `-axis` for the RIGHT child.
  !
  pure subroutine s_bisect(sb, rad, oct, step, is_left, sb_new, rad_new, axis)
    integer(IK), intent(in)  :: sb(4, 3)
    !! Stern-Brocot state, `(lo_m, lo_n, hi_m, hi_n)` for each pair.
    integer(IK), intent(in)  :: rad(2)
    !! Radial state, `(depth, bits)`.
    integer(IK), intent(in)  :: oct(3)
    !! Signs \( \pm 1 \) of \( q_2, q_3, q_4 \).
    integer(IK), intent(in)  :: step
    !! 0-based count of the splits.
    logical, intent(in)      :: is_left
    !! `.true.` for the LEFT child, `.false.` for the RIGHT child.
    integer(IK), intent(out) :: sb_new(4, 3)
    !! Stern-Brocot state of the child.
    integer(IK), intent(out) :: rad_new(2)
    !! Radial state of the child.
    real(RK), intent(out)    :: axis(4)
    !! Normal of the halfplane (not normalized). It does not depend on `is_left`;
    !! the sign must be reversed for the RIGHT child.
    integer(IK) :: phase
    phase = MOD(step, 4_IK)
    if (phase < 3_IK) then
      call sb_axis(sb, phase, oct, axis)
      call sb_update(sb, phase, is_left, sb_new)
      rad_new = rad
    else
      axis = RZERO
      sb_new = sb
      call rad_update(rad, is_left, rad_new)
    end if
  end subroutine s_bisect

  !| Decode the states into the full constraint set
  !  \( S = [\mathbf{u}_1, \mathbf{u}_2, \mathbf{v}_1, \mathbf{v}_2, \mathbf{w}_1, \mathbf{w}_2, r_1, r_2] \).
  !
  pure subroutine s_to_S(sb, rad, oct, u1, u2, v1, v2, w1, w2, r1, r2)
    integer(IK), intent(in)  :: sb(4, 3)
    !! Stern-Brocot state, `(lo_m, lo_n, hi_m, hi_n)` for each pair.
    integer(IK), intent(in)  :: rad(2)
    !! Radial state, `(depth, bits)`.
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
    call sb_to_S(sb, oct, u1, u2, v1, v2, w1, w2)
    call rad_decode(rad, r1, r2)
  end subroutine s_to_S

end module mod_so3_axis
