!| SO3 splitting-axis enumeration and radial-interval bisection for the quaternion DFS.
!  (Merged from mod_so3_axis + mod_so3_radius.)
!
!  Maps (depth, octant-signs oct(3), SB state sb(4,3)) to a 4-D halfplane normal.
!  Depth 0-2: axis-aligned sign splits on q2, q3, q4 (via so3_axis).
!  Depth >= 3: four-phase cycle, phase = MOD(d-3, 4):
!    0 → V1: adaptive σ-boundary halfplane (computed in dfs_so3, not here)
!    1 → V2: Stern-Brocot axis split, pair = sb_split_pair(d)
!    2 → V3: Stern-Brocot axis split, pair = sb_split_pair(d)  (offset +1)
!    3 → R:  radial split (no halfplane)
!
!  SPLIT-TYPE ENCODING  (split_type / sb_split_pair)
!  --------------------------------------------------
!  split_type(d): returns phase = MOD(d-3, 4) for d >= 3.
!  sb_split_pair(d): SB pair index for V2 (phase=1) or V3 (phase=2) steps.
!    cycle_count = (d-3) / 4
!    V2: pair = MOD(cycle_count,     3)   pairs cycle: 0,1,2,0,1,2,...
!    V3: pair = MOD(cycle_count + 1, 3)   pairs cycle: 1,2,0,1,2,0,...
!  Combined over 19 V2 + 19 V3 steps (depth 3..79, STK_SIZE_E=80):
!    pair 0 receives 13 bisections, pairs 1 and 2 receive 13 and 12.
!  After ~12 bisections per pair: Fibonacci width ≈ phi^{-24} ≈ 10^{-5} rad,
!  far below the sigma_gap / G_perp ~ 0.004 rad threshold for LAP_delta firing.
!
!  STERN-BROCOT BISECTION  (sb_init / sb_axis / sb_update)
!  --------------------------------------------------------
!  State per DFS node: sb(4, 3) integers, one (lo_m, lo_n, hi_m, hi_n) per pair.
!  Initial: lo = 0/1 = 0, hi = 1/0 = INF.
!  Axis at a V2/V3 step uses the mediant of the current lo and hi for the
!  selected pair:
!
!    med_m = lo_m + hi_m,  med_n = lo_n + hi_n
!    pair 0 (q2,q3): axis = (0,  med_n*oct1, -med_m*oct2,          0 )
!    pair 1 (q2,q4): axis = (0,  med_n*oct1,           0, -med_m*oct3 )
!    pair 2 (q3,q4): axis = (0,           0,  med_n*oct2, -med_m*oct3 )
!
!  After LEFT (+axis): lo = mediant.
!  After RIGHT (-axis): hi = mediant.
!  V1 (adaptive) and R (radial) splits leave all three sb entries unchanged.
!
!  CONVERGENCE: Each pair's ratio interval contracts by at least a Fibonacci
!  factor at every split.  After k splits per pair, interval width = O(phi^{-2k}).
!
!  LEGACY COPRIME-PAIR API  (axis_decode / axis_encode / so3_axis)
!  ---------------------------------------------------------------
!  Kept for unit tests and documentation; not used in dfs_so3 any more.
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

contains

  ! GCD of two non-negative integers (Euclidean algorithm).
  pure function gcd_ii(a, b) result(g)
    integer(IK), intent(in) :: a, b
    integer(IK) :: g, aa, bb, tmp
    aa = ABS(a); bb = ABS(b)
    do while (bb /= 0_IK)
      tmp = MOD(aa, bb); aa = bb; bb = tmp
    end do
    g = aa
  end function gcd_ii

  !| Decode k (0-based) -> coprime pair (m >= 1, n >= 1, gcd(m,n) = 1).
  !  Enumerate by S = m+n ascending, m ascending within each shell.
  pure subroutine axis_decode(k, m, n)
    integer(IK), intent(in)  :: k
    integer(IK), intent(out) :: m, n
    integer(IK) :: S, count, mm
    count = 0_IK
    S     = 2_IK
    do
      do mm = 1_IK, S - 1_IK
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

  !| Encode coprime pair (m, n) -> index k.  Returns -1 for non-coprime input.
  pure subroutine axis_encode(m, n, k)
    integer(IK), intent(in)  :: m, n
    integer(IK), intent(out) :: k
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

  !| Splitting axis for SO3 DFS at given depth and octant signs (legacy).
  !  Uses the coprime-pair enumeration (S=m+n order).
  !  At depth 3,4,5 this reproduces the original sd=0,1,2 axes exactly.
  pure subroutine so3_axis(depth, oct, axis)
    integer(IK), intent(in) :: depth, oct(3)
    real(RK), intent(out)   :: axis(4)
    integer(IK) :: k_total, pair, k_ratio, m, n

    axis = RZERO
    if (depth < 3_IK) then
      axis(depth + 2_IK) = RONE
      return
    end if

    k_total = depth - 3_IK
    pair    = MOD(k_total, 3_IK)
    k_ratio = k_total / 3_IK
    call axis_decode(k_ratio, m, n)

    select case (pair)
    case (0_IK)  ! component pair (q2, q3)
      axis(2) = real(n * oct(1), RK)
      axis(3) = real(-m * oct(2), RK)
    case (1_IK)  ! component pair (q2, q4)
      axis(2) = real(n * oct(1), RK)
      axis(4) = real(-m * oct(3), RK)
    case (2_IK)  ! component pair (q3, q4)
      axis(3) = real(n * oct(2), RK)
      axis(4) = real(-m * oct(3), RK)
    end select
  end subroutine so3_axis

  ! ============================================================
  !  Stern-Brocot bisection API
  ! ============================================================

  !| Initialise Stern-Brocot state for 3 pairs.
  !  sb(1:4, i) = (lo_m, lo_n, hi_m, hi_n) with lo=0/1, hi=1/0 (= [0, +inf)).
  pure subroutine sb_init(sb)
    integer(IK), intent(out) :: sb(4, 3)
    integer(IK) :: i
    do i = 1, 3
      sb(1, i) = 0_IK  ! lo_m
      sb(2, i) = 1_IK  ! lo_n
      sb(3, i) = 1_IK  ! hi_m
      sb(4, i) = 0_IK  ! hi_n
    end do
  end subroutine sb_init

  !| Compute split axis from SB state for depth d >= 3.
  !  pair = MOD(d - 3, 3): 0 = (q2,q3), 1 = (q2,q4), 2 = (q3,q4).
  !  axis uses the mediant (lo_m+hi_m, lo_n+hi_n) of the current interval.
  !  At the root (fresh sb from sb_init) mediant = (1,1), reproducing sd=0/1/2.
  pure subroutine sb_axis(sb, pair, oct, axis)
    integer(IK), intent(in)  :: sb(4, 3), pair, oct(3)
    real(RK), intent(out)    :: axis(4)
    integer(IK) :: med_m, med_n
    axis   = RZERO
    med_m  = sb(1, pair + 1_IK) + sb(3, pair + 1_IK)
    med_n  = sb(2, pair + 1_IK) + sb(4, pair + 1_IK)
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

  !| Update SB state for a child node.
  !  is_left = .true.  -> LEFT child  (+axis added): lo = mediant.
  !  is_left = .false. -> RIGHT child (-axis added): hi = mediant.
  !  Only the entry for 'pair' changes; the other two pairs are copied unchanged.
  pure subroutine sb_update(sb, pair, is_left, sb_new)
    integer(IK), intent(in)  :: sb(4, 3), pair
    logical,     intent(in)  :: is_left
    integer(IK), intent(out) :: sb_new(4, 3)
    integer(IK) :: med_m, med_n
    sb_new = sb
    med_m  = sb(1, pair + 1_IK) + sb(3, pair + 1_IK)
    med_n  = sb(2, pair + 1_IK) + sb(4, pair + 1_IK)
    if (is_left) then
      sb_new(1, pair + 1_IK) = med_m
      sb_new(2, pair + 1_IK) = med_n
    else
      sb_new(3, pair + 1_IK) = med_m
      sb_new(4, pair + 1_IK) = med_n
    end if
  end subroutine sb_update

  !| Split phase for depth d >= 3: MOD(d-3, 4).
  !  0 = V1 (adaptive σ-boundary), 1 = V2 (SB), 2 = V3 (SB), 3 = R (radial).
  !  For d < 3 returns d (axis-sign splits handled by so3_axis).
  pure function split_type(d) result(stype)
    integer(IK), intent(in) :: d
    integer(IK)             :: stype
    if (d < 3_IK) then
      stype = d
    else
      stype = MOD(d - 3_IK, 4_IK)
    end if
  end function split_type

  !| SB pair index for a V2 (phase=1) or V3 (phase=2) split at depth d >= 3.
  !  cycle_count = (d-3)/4
  !  V2: pair = MOD(cycle_count,     3)
  !  V3: pair = MOD(cycle_count + 1, 3)
  !  Call only when split_type(d) is 1 or 2; result is undefined for phase 0 or 3.
  pure function sb_split_pair(d) result(pair)
    integer(IK), intent(in) :: d
    integer(IK)             :: pair, phase, cycle_count
    phase       = MOD(d - 3_IK, 4_IK)
    cycle_count = (d - 3_IK) / 4_IK
    pair        = MOD(cycle_count + phase - 1_IK, 3_IK)
  end function sb_split_pair

  !| Compute two halfplane normals (h1, h2) for a given SB pair from its lo/hi bounds.
  !  Ratio for pair p is rp = q_j*oct(j) / (q_i*oct(i)):
  !    pair 0: r0 = q3*oct(2)/(q2*oct(1)); pair 1: r1 = q4*oct(3)/(q2*oct(1)); pair 2: r2 = q4*oct(3)/(q3*oct(2))
  !  h1: q·h1 >= 0  <->  rp >= lo_m/lo_n  (lower bound)
  !  h2: q·h2 >= 0  <->  rp <= hi_m/hi_n  (upper bound)
  pure subroutine sb_pair_halfplanes(sb, pair, oct, h1, h2)
    integer(IK), intent(in)  :: sb(4, 3), pair, oct(3)
    real(RK), intent(out)    :: h1(4), h2(4)
    integer(IK) :: lo_m, lo_n, hi_m, hi_n
    h1 = RZERO; h2 = RZERO
    lo_m = sb(1, pair + 1_IK); lo_n = sb(2, pair + 1_IK)
    hi_m = sb(3, pair + 1_IK); hi_n = sb(4, pair + 1_IK)
    select case (pair)
    case (0_IK)  ! ratio = q3*oct(2) / (q2*oct(1))
      h1(2) = real(-lo_m * oct(1), RK);  h1(3) = real( lo_n * oct(2), RK)
      h2(2) = real( hi_m * oct(1), RK);  h2(3) = real(-hi_n * oct(2), RK)
    case (1_IK)  ! ratio = q4*oct(3) / (q2*oct(1))
      h1(2) = real(-lo_m * oct(1), RK);  h1(4) = real( lo_n * oct(3), RK)
      h2(2) = real( hi_m * oct(1), RK);  h2(4) = real(-hi_n * oct(3), RK)
    case (2_IK)  ! ratio = q4*oct(3) / (q3*oct(2))
      h1(3) = real(-lo_m * oct(2), RK);  h1(4) = real( lo_n * oct(3), RK)
      h2(3) = real( hi_m * oct(2), RK);  h2(4) = real(-hi_n * oct(3), RK)
    end select
  end subroutine sb_pair_halfplanes

  !| Convert SB state to structured S = [u1,u2, v1,v2, w1,w2].
  !  pair 0 -> [u1, u2], pair 1 -> [v1, v2], pair 2 -> [w1, w2].
  !  r1,r2 are obtained separately via rad_decode.
  pure subroutine sb_to_S(sb, oct, u1, u2, v1, v2, w1, w2)
    integer(IK), intent(in)  :: sb(4, 3), oct(3)
    real(RK), intent(out)    :: u1(4), u2(4), v1(4), v2(4), w1(4), w2(4)
    call sb_pair_halfplanes(sb, 0_IK, oct, u1, u2)
    call sb_pair_halfplanes(sb, 1_IK, oct, v1, v2)
    call sb_pair_halfplanes(sb, 2_IK, oct, w1, w2)
  end subroutine sb_to_S

  ! ============================================================
  !  Radial-interval bisection (merged from mod_so3_radius)
  ! ============================================================
  !
  !  The vector-part norm r = |x|² = sin²(θ/2) measures the rotation angle θ.
  !  State: rad(2) = (depth, bits).  Root interval: [0, 1].
  !  Equal-volume CDF: F(r) = arcsin(√r) − √r·√(1−r).

  !| Cumulative equal-volume CDF F(r) = arcsin(√r) − √r·√(1−r).
  pure function rad_cumul(r) result(fr)
    real(RK), intent(in) :: r
    real(RK) :: fr
    if (r <= RZERO) then
      fr = RZERO
    else if (r >= RONE) then
      fr = ASIN(RONE)
    else
      fr = ASIN(SQRT(r)) - SQRT(r * (RONE - r))
    end if
  end function rad_cumul

  !| Initialise radial state: depth=0, bits=0 → interval [0, 1].
  pure subroutine rad_init(rad)
    integer(IK), intent(out) :: rad(2)
    rad(1) = 0_IK
    rad(2) = 0_IK
  end subroutine rad_init

  !| Decode radial state → interval [r1, r2] by replaying the bisection path.
  pure subroutine rad_decode(rad, r1, r2)
    integer(IK), intent(in) :: rad(2)
    real(RK), intent(out)   :: r1, r2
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

  !| Compute equal-volume midpoint rm of [r1, r2] via bisection on F.
  pure subroutine rad_midpoint_r(r1, r2, rm)
    real(RK), intent(in)  :: r1, r2
    real(RK), intent(out) :: rm
    real(RK)    :: f_target, lo, hi, mid, f_mid
    integer(IK) :: iter
    f_target = RHALF_S * (rad_cumul(r1) + rad_cumul(r2))
    lo = r1; hi = r2
    do iter = 1, 60
      mid   = RHALF_S * (lo + hi)
      f_mid = rad_cumul(mid)
      if (f_mid < f_target) then; lo = mid; else; hi = mid; end if
    end do
    rm = RHALF_S * (lo + hi)
  end subroutine rad_midpoint_r

  !| Update radial state for a child node.
  !  is_left → [r1, rm]; otherwise → [rm, r2].
  pure subroutine rad_update(rad, is_left, rad_new)
    integer(IK), intent(in)  :: rad(2)
    logical,     intent(in)  :: is_left
    integer(IK), intent(out) :: rad_new(2)
    rad_new(1) = rad(1) + 1_IK
    if (is_left) then
      rad_new(2) = rad(2)
    else
      rad_new(2) = IOR(rad(2), ISHFT(1_IK, rad(1)))
    end if
  end subroutine rad_update

  ! ============================================================
  !  Unified S bisection: u → v → w → r cycle
  ! ============================================================
  !
  !  S = [u1,u2, v1,v2, w1,w2, r1,r2] is the structured constraint set.
  !  At each step (0-indexed) the cycle bisects one component:
  !    step mod 4 = 0 → pair 0 (u): SB split on (q2, q3)
  !    step mod 4 = 1 → pair 1 (v): SB split on (q2, q4)
  !    step mod 4 = 2 → pair 2 (w): SB split on (q3, q4)
  !    step mod 4 = 3 → r:          radial split
  !  For SB steps the returned axis is the halfplane normal to add to CS.
  !  For the radial step axis = (0,0,0,0) (no halfplane; only rad updates).

  !| Initialise S state: sb_init + rad_init.
  pure subroutine s_init(sb, rad)
    integer(IK), intent(out) :: sb(4, 3), rad(2)
    call sb_init(sb)
    call rad_init(rad)
  end subroutine s_init

  !| Bisect S by one step in the u,v,w,r cycle.
  !  Returns the split axis (halfplane normal for SB steps, zero for radial)
  !  and the updated (sb_new, rad_new) for the chosen child.
  pure subroutine s_bisect(sb, rad, oct, step, is_left, sb_new, rad_new, axis)
    integer(IK), intent(in)  :: sb(4, 3), rad(2), oct(3), step
    logical,     intent(in)  :: is_left
    integer(IK), intent(out) :: sb_new(4, 3), rad_new(2)
    real(RK), intent(out)    :: axis(4)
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

  !| Decode the full S = [u1,u2, v1,v2, w1,w2, r1,r2] from (sb, rad, oct).
  pure subroutine s_to_S(sb, rad, oct, u1, u2, v1, v2, w1, w2, r1, r2)
    integer(IK), intent(in)  :: sb(4, 3), rad(2), oct(3)
    real(RK), intent(out)    :: u1(4), u2(4), v1(4), v2(4), w1(4), w2(4), r1, r2
    call sb_to_S(sb, oct, u1, u2, v1, v2, w1, w2)
    call rad_decode(rad, r1, r2)
  end subroutine s_to_S

end module mod_so3_axis
