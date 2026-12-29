!| Unit tests for `mod_so3_axis`.
!
!  See `mod_so3_axis` for the notation: \( a \) and \( b \) are the components of a pair
!  multiplied by the signs `oct`, and \( m / n \) is a bound of \( a / b \).
!
!### Enumeration of coprime pairs (legacy)
!
!  1. `axis_decode` returns \( m, n \ge 1 \) with \( \gcd(m, n) = 1 \).
!  2. `axis_decode` returns no duplicate pairs.
!  3. `axis_encode` is the inverse of `axis_decode`.
!  4. `so3_axis` returns the unit vectors along \( q_2, q_3, q_4 \) at the depths 0, 1, 2.
!  5. `so3_axis` returns the axes with \( m = n = 1 \) at the depths 3, 4, 5:
!     \( (0, o_1, -o_2, 0),\; (0, o_1, 0, -o_3),\; (0, 0, o_2, -o_3) \).
!  6. The axes of `so3_axis` at different depths are not collinear.
!
!### Stern-Brocot bisection
!
!  7. `sb_init` gives \( [0/1,\, 1/0] \) for all the pairs.
!  8. `sb_axis` for the initial state agrees with the axes of the test 5.
!  9. `sb_update` replaces the lower (LEFT) or upper (RIGHT) bound of the selected pair only.
!  10. The interval width decreases as \( O(\varphi^{-2k}) \) if LEFT and RIGHT alternate,
!      where \( \varphi \) is the golden ratio.
!  11. `sb_pair_halfplanes` for the initial state gives \( a \ge 0 \) and \( b \ge 0 \).
!  12. `sb_pair_halfplanes` after LEFT and RIGHT updates.
!  13. `sb_to_S` gives the halfplanes of all the pairs, which contain a point whose ratios
!      \( a / b \) are in the intervals.
!
!### Unified bisection
!
!  14. `s_init` initializes both of the states.
!  15. `s_bisect` with `MOD(step, 4) = 0, 1, 2` returns the axis of `sb_axis` and does not
!      change the radial state.
!  16. `s_bisect` with `MOD(step, 4) = 3` bisects only the radial interval.
!  17. `s_to_S` after `s_bisect` reflects the update of each interval.
!
!  18. The halfplane of the new bound after `s_bisect` is the returned axis for LEFT and its
!      reverse for RIGHT.
!  19. If a point descends the tree by the sign of \( \mathbf{n} \cdot \mathbf{q} \), it stays in
!      the region decoded from the state, for all the octants.
!
program test_so3_axis
  use mod_params, only: IK, RK
  use mod_so3_axis
  use mod_unittest
  implicit none

  type(unittest) :: u
  integer(IK), parameter :: NCHECK = 120_IK
  !! Number of coprime pairs to be checked.
  integer(IK), parameter :: DMAX   = 54_IK
  !! Number of depths to be checked: 3 unit vectors and 17 coprime pairs for each of 3 pairs.

  ! --- 1. Coprime pairs ---
  call u%init('so3_axis: axis_decode yields coprime pairs (k=0..119)')
  block
    integer(IK) :: k, m, n
    logical     :: ok
    ok = .true.
    do k = 0_IK, NCHECK - 1_IK
      call axis_decode(k, m, n)
      if (m < 1_IK .or. n < 1_IK .or. gcd_ii(m, n) /= 1_IK) then
        ok = .false.; exit
      end if
    end do
    call u%assert_true(ok, 'all pairs have m,n>=1 and gcd(m,n)=1')
  end block

  ! --- 2. No duplicate pairs ---
  call u%init('so3_axis: no duplicate pairs for k=0..119')
  block
    integer(IK) :: ms(NCHECK), ns(NCHECK), k, kk
    logical     :: unique
    do k = 0_IK, NCHECK - 1_IK
      call axis_decode(k, ms(k + 1_IK), ns(k + 1_IK))
    end do
    unique = .true.
    outer: do k = 2_IK, NCHECK
      do kk = 1_IK, k - 1_IK
        if (ms(k) == ms(kk) .and. ns(k) == ns(kk)) then
          unique = .false.; exit outer
        end if
      end do
    end do outer
    call u%assert_true(unique, 'all pairs distinct')
  end block

  ! --- 3. Roundtrip of decode and encode ---
  call u%init('so3_axis: axis_encode(axis_decode(k)) == k (k=0..119)')
  block
    integer(IK) :: k, m, n, k2
    logical     :: ok
    ok = .true.
    do k = 0_IK, NCHECK - 1_IK
      call axis_decode(k, m, n)
      call axis_encode(m, n, k2)
      if (k2 /= k) then; ok = .false.; exit; end if
    end do
    call u%assert_true(ok, 'roundtrip correct')
  end block

  ! --- 4. Unit vectors at depth 0, 1, 2 ---
  call u%init('so3_axis: axis-aligned at depth 0, 1, 2')
  block
    real(RK)    :: ax(4)
    integer(IK) :: oct(3)
    oct = [1_IK, 1_IK, 1_IK]
    call so3_axis(0_IK, oct, ax)
    call u%assert_true( &
      ax(1) == 0.0_RK .and. ax(2) == 1.0_RK .and. ax(3) == 0.0_RK .and. ax(4) == 0.0_RK, &
      'depth=0: e2')
    call so3_axis(1_IK, oct, ax)
    call u%assert_true( &
      ax(1) == 0.0_RK .and. ax(2) == 0.0_RK .and. ax(3) == 1.0_RK .and. ax(4) == 0.0_RK, &
      'depth=1: e3')
    call so3_axis(2_IK, oct, ax)
    call u%assert_true( &
      ax(1) == 0.0_RK .and. ax(2) == 0.0_RK .and. ax(3) == 0.0_RK .and. ax(4) == 1.0_RK, &
      'depth=2: e4')
  end block

  ! --- 5. Axes with m = n = 1 at depth 3, 4, 5 ---
  ! "sd" in the messages is the split index of the original implementation, depth - 3.
  call u%init('so3_axis: depth 3-5 match original sd=0,1,2 formula')
  block
    real(RK)    :: ax(4)
    integer(IK) :: oct(3), o1, o2, o3, s
    do s = 1, 4, 2
      o1 = s - 2;  o2 = 2 - s;  o3 = s - 2   ! oct = (-1, 1, -1) for s = 1 and (1, -1, 1) for s = 3
      oct = [int(o1, IK), int(o2, IK), int(o3, IK)]
      call so3_axis(3_IK, oct, ax)
      call u%assert_true( &
        ax(1)==0.0_RK .and. ax(2)==real(oct(1),RK) .and. &
        ax(3)==-real(oct(2),RK) .and. ax(4)==0.0_RK, &
        'depth=3 pair(q2,q3) m=n=1')
      call so3_axis(4_IK, oct, ax)
      call u%assert_true( &
        ax(1)==0.0_RK .and. ax(2)==real(oct(1),RK) .and. &
        ax(3)==0.0_RK .and. ax(4)==-real(oct(3),RK), &
        'depth=4 pair(q2,q4) m=n=1')
      call so3_axis(5_IK, oct, ax)
      call u%assert_true( &
        ax(1)==0.0_RK .and. ax(2)==0.0_RK .and. &
        ax(3)==real(oct(2),RK) .and. ax(4)==-real(oct(3),RK), &
        'depth=5 pair(q3,q4) m=n=1')
    end do
  end block

  ! --- 6. Axes are not collinear ---
  ! Two axes a and b are collinear if and only if all the 2x2 minors of [a; b] vanish.
  ! The first components are always zero, so only the other three are compared.
  call u%init('so3_axis: distinct halfplane normals for depth=0..53')
  block
    real(RK)    :: axes(4, DMAX)
    integer(IK) :: oct(3), d, dd
    real(RK)    :: a2, a3, a4, b2, b3, b4
    logical     :: unique
    oct = [1_IK, -1_IK, 1_IK]
    do d = 0_IK, DMAX - 1_IK
      call so3_axis(d, oct, axes(:, d + 1_IK))
    end do
    unique = .true.
    outer: do d = 2_IK, DMAX
      a2 = axes(2, d); a3 = axes(3, d); a4 = axes(4, d)
      do dd = 1_IK, d - 1_IK
        b2 = axes(2, dd); b3 = axes(3, dd); b4 = axes(4, dd)
        if (ABS(a2*b3 - a3*b2) < 1.0e-12_RK .and. &
            ABS(a2*b4 - a4*b2) < 1.0e-12_RK .and. &
            ABS(a3*b4 - a4*b3) < 1.0e-12_RK) then
          unique = .false.; exit outer
        end if
      end do
    end do outer
    call u%assert_true(unique, 'all axes non-collinear')
  end block

  ! --- 7. Initial Stern-Brocot state ---
  call u%init('so3_axis: sb_init gives lo=(0,1), hi=(1,0) for all 3 pairs')
  block
    integer(IK) :: sb(4, 3)
    call sb_init(sb)
    call u%assert_true( &
      ALL(sb(1, :) == 0_IK) .and. ALL(sb(2, :) == 1_IK) .and. &
      ALL(sb(3, :) == 1_IK) .and. ALL(sb(4, :) == 0_IK), &
      'sb_init: lo=(0,1) hi=(1,0) for all pairs')
  end block

  ! --- 8. Axes for the initial state ---
  call u%init('so3_axis: sb_axis at root matches original sd=0,1,2')
  block
    integer(IK) :: sb(4, 3), oct(3)
    real(RK)    :: ax(4)
    oct = [1_IK, -1_IK, 1_IK]
    call sb_init(sb)
    ! The mediant is m = n = 1 for all the pairs.
    ! pair 0: (0, oct1, -oct2, 0) = (0, 1, 1, 0)
    call sb_axis(sb, 0_IK, oct, ax)
    call u%assert_true( &
      ax(1)==0.0_RK .and. ax(2)==1.0_RK .and. ax(3)==1.0_RK .and. ax(4)==0.0_RK, &
      'sb_axis pair=0 root = (0,1,1,0)')
    ! pair 1: (0, oct1, 0, -oct3) = (0, 1, 0, -1)
    call sb_axis(sb, 1_IK, oct, ax)
    call u%assert_true( &
      ax(1)==0.0_RK .and. ax(2)==1.0_RK .and. ax(3)==0.0_RK .and. ax(4)==-1.0_RK, &
      'sb_axis pair=1 root = (0,1,0,-1)')
    ! pair 2: (0, 0, oct2, -oct3) = (0, 0, -1, -1)
    call sb_axis(sb, 2_IK, oct, ax)
    call u%assert_true( &
      ax(1)==0.0_RK .and. ax(2)==0.0_RK .and. ax(3)==-1.0_RK .and. ax(4)==-1.0_RK, &
      'sb_axis pair=2 root = (0,0,-1,-1)')
  end block

  ! --- 9. LEFT and RIGHT updates ---
  call u%init('so3_axis: sb_update LEFT/RIGHT update correct entry')
  block
    integer(IK) :: sb(4, 3), sb_l(4, 3), sb_r(4, 3)
    call sb_init(sb)
    ! The mediant of 0/1 and 1/0 is 1/1.
    call sb_update(sb, 0_IK, .true., sb_l)   ! [1/1, 1/0]
    call sb_update(sb, 0_IK, .false., sb_r)  ! [0/1, 1/1]
    call u%assert_true( &
      sb_l(1,1)==1_IK .and. sb_l(2,1)==1_IK .and. &
      sb_l(3,1)==1_IK .and. sb_l(4,1)==0_IK, &
      'LEFT: lo updated to mediant')
    call u%assert_true( &
      sb_r(1,1)==0_IK .and. sb_r(2,1)==1_IK .and. &
      sb_r(3,1)==1_IK .and. sb_r(4,1)==1_IK, &
      'RIGHT: hi updated to mediant')
    ! The other pairs are unchanged (one element for each is compared).
    call u%assert_true( &
      sb_l(1,2)==sb(1,2) .and. sb_l(3,3)==sb(3,3), &
      'Other pairs unchanged after LEFT')
  end block

  ! --- 10. Convergence for alternating LEFT and RIGHT ---
  call u%init('so3_axis: alternating L-R gives Fibonacci interval width')
  block
    integer(IK) :: sb(4, 3), sb2(4, 3), n_steps, i
    real(RK)    :: width
    integer(IK) :: lo_m, lo_n, hi_m, hi_n
    logical     :: is_left
    call sb_init(sb)
    ! The first LEFT gives [1/1, 1/0].
    call sb_update(sb, 0_IK, .true., sb2); sb = sb2
    ! 20 more steps, RIGHT and LEFT alternately.
    n_steps = 20_IK
    is_left = .false.
    do i = 1, n_steps
      call sb_update(sb, 0_IK, is_left, sb2); sb = sb2
      is_left = .not. is_left
    end do
    lo_m = sb(1,1); lo_n = sb(2,1); hi_m = sb(3,1); hi_n = sb(4,1)
    ! The exact width is 1 / (lo_n * hi_n) = 1 / (10946 * 6765) ~ 1.4e-8, where the denominators are
    ! Fibonacci numbers. The threshold is loose enough for the cancellation in single precision.
    width = real(hi_m, RK) / real(hi_n, RK) - real(lo_m, RK) / real(lo_n, RK)
    call u%assert_true(width < 1.0E-4_RK, 'width < 1e-4 after 21 alternating steps')
  end block

  ! --- 11. Halfplanes for the initial state ---
  call u%init('so3_axis: sb_pair_halfplanes at root with oct=(1,1,1)')
  block
    integer(IK) :: sb(4, 3), oct(3)
    real(RK)    :: h1(4), h2(4)
    oct = [1_IK, 1_IK, 1_IK]
    call sb_init(sb)
    ! pair 0: q2 >= 0 and q3 >= 0
    call sb_pair_halfplanes(sb, 0_IK, oct, h1, h2)
    call u%assert_true( &
      h1(1)==0.0_RK .and. h1(2)==1.0_RK .and. h1(3)==0.0_RK .and. h1(4)==0.0_RK .and. &
      h2(1)==0.0_RK .and. h2(2)==0.0_RK .and. h2(3)==1.0_RK .and. h2(4)==0.0_RK, &
      'pair 0: h1=(0,1,0,0) h2=(0,0,1,0)')
    ! pair 1: q2 >= 0 and q4 >= 0
    call sb_pair_halfplanes(sb, 1_IK, oct, h1, h2)
    call u%assert_true( &
      h1(1)==0.0_RK .and. h1(2)==1.0_RK .and. h1(3)==0.0_RK .and. h1(4)==0.0_RK .and. &
      h2(1)==0.0_RK .and. h2(2)==0.0_RK .and. h2(3)==0.0_RK .and. h2(4)==1.0_RK, &
      'pair 1: h1=(0,1,0,0) h2=(0,0,0,1)')
    ! pair 2: q3 >= 0 and q4 >= 0
    call sb_pair_halfplanes(sb, 2_IK, oct, h1, h2)
    call u%assert_true( &
      h1(1)==0.0_RK .and. h1(2)==0.0_RK .and. h1(3)==1.0_RK .and. h1(4)==0.0_RK .and. &
      h2(1)==0.0_RK .and. h2(2)==0.0_RK .and. h2(3)==0.0_RK .and. h2(4)==1.0_RK, &
      'pair 2: h1=(0,0,1,0) h2=(0,0,0,1)')
  end block

  ! --- 12. Halfplanes after LEFT and RIGHT ---
  call u%init('so3_axis: sb_pair_halfplanes after LEFT/RIGHT splits on pair 0')
  block
    integer(IK) :: sb(4, 3), sb_l(4, 3), sb_r(4, 3), sb_lr(4, 3)
    integer(IK) :: oct(3)
    real(RK)    :: h1(4), h2(4)
    oct = [1_IK, 1_IK, 1_IK]
    call sb_init(sb)
    ! LEFT, [1/1, 1/0]: h1 = (0, 1, -1, 0), and h2 = (0, 0, 1, 0) is unchanged.
    call sb_update(sb, 0_IK, .true., sb_l)
    call sb_pair_halfplanes(sb_l, 0_IK, oct, h1, h2)
    call u%assert_true( &
      h1(2)==1.0_RK .and. h1(3)==-1.0_RK .and. &
      h2(2)==0.0_RK .and. h2(3)==1.0_RK, &
      'LEFT: h1=(0,1,-1,0) h2=(0,0,1,0)')
    ! RIGHT, [0/1, 1/1]: h1 = (0, 1, 0, 0) is unchanged, and h2 = (0, -1, 1, 0).
    call sb_update(sb, 0_IK, .false., sb_r)
    call sb_pair_halfplanes(sb_r, 0_IK, oct, h1, h2)
    call u%assert_true( &
      h1(2)==1.0_RK  .and. h1(3)==0.0_RK .and. &
      h2(2)==-1.0_RK .and. h2(3)==1.0_RK, &
      'RIGHT: h1=(0,1,0,0) h2=(0,-1,1,0)')
    ! LEFT and then RIGHT, [1/1, 2/1]: h1 = (0, 1, -1, 0) and h2 = (0, -1, 2, 0).
    call sb_update(sb_l, 0_IK, .false., sb_lr)
    call sb_pair_halfplanes(sb_lr, 0_IK, oct, h1, h2)
    call u%assert_true( &
      h1(2)==1.0_RK  .and. h1(3)==-1.0_RK .and. &
      h2(2)==-1.0_RK .and. h2(3)==2.0_RK, &
      'LEFT+RIGHT: h1=(0,1,-1,0) h2=(0,-1,2,0)')
  end block

  ! --- 13. Halfplanes of all the pairs and containment ---
  call u%init('so3_axis: sb_to_S at root gives 6 halfplanes; containment for q in region')
  block
    integer(IK) :: sb(4, 3), sb_l(4, 3), sb_r(4, 3), oct(3)
    real(RK)    :: u1(4), u2(4), v1(4), v2(4), w1(4), w2(4), q(4)
    logical     :: ok
    oct = [1_IK, 1_IK, 1_IK]
    call sb_init(sb)
    call sb_to_S(sb, oct, u1, u2, v1, v2, w1, w2)
    ! Only the components that are not trivially zero are compared.
    call u%assert_true( &
      u1(2)==1.0_RK .and. u1(3)==0.0_RK .and. u2(2)==0.0_RK .and. u2(3)==1.0_RK .and. &
      v1(2)==1.0_RK .and. v2(4)==1.0_RK .and. &
      w1(3)==1.0_RK .and. w2(4)==1.0_RK, &
      'sb_to_S root: all 6 halfplanes correct')
    ! Containment of q = (1, 2, 3, 4) / |q| in the positive octant.
    ! The ratios a / b are 2/3, 1/2 and 3/4 for the pairs 0, 1 and 2.
    q = [1.0_RK, 2.0_RK, 3.0_RK, 4.0_RK]
    q = q / sqrt(sum(q**2))
    ! Initial state: the whole octant is included.
    ok = DOT_PRODUCT(q, u1) >= 0.0_RK .and. DOT_PRODUCT(q, u2) >= 0.0_RK .and. &
         DOT_PRODUCT(q, v1) >= 0.0_RK .and. DOT_PRODUCT(q, v2) >= 0.0_RK .and. &
         DOT_PRODUCT(q, w1) >= 0.0_RK .and. DOT_PRODUCT(q, w2) >= 0.0_RK
    call u%assert_true(ok, 'containment at root')
    ! RIGHT on pair 0, [0/1, 1/1]: 2/3 is inside.
    call sb_update(sb, 0_IK, .false., sb_r)
    call sb_to_S(sb_r, oct, u1, u2, v1, v2, w1, w2)
    ok = DOT_PRODUCT(q, u1) >= 0.0_RK .and. DOT_PRODUCT(q, u2) >= 0.0_RK .and. &
         DOT_PRODUCT(q, v1) >= 0.0_RK .and. DOT_PRODUCT(q, v2) >= 0.0_RK .and. &
         DOT_PRODUCT(q, w1) >= 0.0_RK .and. DOT_PRODUCT(q, w2) >= 0.0_RK
    call u%assert_true(ok, 'containment after RIGHT pair 0 (ratio=2/3 <= 1)')
    ! Then LEFT on pair 0, [1/2, 1/1]: 2/3 is still inside.
    call sb_update(sb_r, 0_IK, .true., sb_l)
    call sb_to_S(sb_l, oct, u1, u2, v1, v2, w1, w2)
    ok = DOT_PRODUCT(q, u1) >= 0.0_RK .and. DOT_PRODUCT(q, u2) >= 0.0_RK .and. &
         DOT_PRODUCT(q, v1) >= 0.0_RK .and. DOT_PRODUCT(q, v2) >= 0.0_RK .and. &
         DOT_PRODUCT(q, w1) >= 0.0_RK .and. DOT_PRODUCT(q, w2) >= 0.0_RK
    call u%assert_true(ok, 'containment in [1/2,1] for ratio_p0=2/3')
  end block

  ! --- 14. Initialization of both states ---
  call u%init('so3_axis: s_init initialises sb and rad')
  block
    integer(IK) :: sb(4, 3), rad(2)
    call s_init(sb, rad)
    call u%assert_true( &
      ALL(sb(1,:)==0_IK) .and. ALL(sb(2,:)==1_IK) .and. &
      ALL(sb(3,:)==1_IK) .and. ALL(sb(4,:)==0_IK), &
      's_init: sb = sb_init')
    call u%assert_true(rad(1)==0_IK .and. rad(2)==0_IK, 's_init: rad = (0,0)')
  end block

  ! --- 15. Steps 0, 1, 2: Stern-Brocot split ---
  call u%init('so3_axis: s_bisect SB steps (phase 0,1,2) update sb, leave rad')
  block
    integer(IK) :: sb(4, 3), rad(2), sb2(4, 3), rad2(2), oct(3)
    real(RK)    :: axis(4), axis_ref(4)
    integer(IK) :: step, phase
    call s_init(sb, rad)
    oct = [1_IK, -1_IK, 1_IK]
    do step = 0_IK, 2_IK
      phase = MOD(step, 4_IK)
      call sb_axis(sb, phase, oct, axis_ref)
      call s_bisect(sb, rad, oct, step, .true., sb2, rad2, axis)
      call u%assert_true( &
        ALL(axis == axis_ref), &
        'axis matches sb_axis for phase '//CHAR(48+step))
      call u%assert_true(rad2(1)==rad(1) .and. rad2(2)==rad(2), &
        'rad unchanged for SB step '//CHAR(48+step))
    end do
  end block

  ! --- 16. Step 3: radial split ---
  call u%init('so3_axis: s_bisect radial step (phase 3) updates rad, axis=RZERO')
  block
    integer(IK) :: sb(4, 3), rad(2), sb2(4, 3), rad2(2), oct(3)
    real(RK)    :: axis(4), r1, r2, rm
    call s_init(sb, rad)
    oct = [1_IK, 1_IK, 1_IK]
    call s_bisect(sb, rad, oct, 3_IK, .true., sb2, rad2, axis)
    call u%assert_true(ALL(axis == 0.0_RK), 'radial step: axis = RZERO')
    call u%assert_true(ALL(sb2 == sb), 'radial step: sb unchanged')
    call u%assert_true(rad2(1) == 1_IK, 'radial step: depth incremented')
    ! The LEFT child is [0, rm].
    call rad_decode(rad2, r1, r2)
    call rad_midpoint_r(0.0_RK, 1.0_RK, rm)
    call u%assert_true(ABS(r2 - rm) < 1.0E-12_RK, 'LEFT child: r2 = rm')
  end block

  ! --- 17. Decoding after each step ---
  call u%init('so3_axis: s_to_S and 4-step u,v,w,r loop tightens S components')
  block
    integer(IK) :: sb(4, 3), rad(2), sb2(4, 3), rad2(2), oct(3), step
    real(RK)    :: u1(4), u2(4), v1(4), v2(4), w1(4), w2(4), r1, r2
    real(RK)    :: u1b(4), u2b(4), v1b(4), v2b(4), w1b(4), w2b(4), r1b, r2b
    real(RK)    :: axis(4), rm
    logical     :: ok
    call s_init(sb, rad)
    oct = [1_IK, 1_IK, 1_IK]
    call s_to_S(sb, rad, oct, u1, u2, v1, v2, w1, w2, r1, r2)
    ! The initial radial interval is [0, 1].
    call u%assert_true(r1 == 0.0_RK .and. r2 == 1.0_RK, 's_to_S root: r=[0,1]')
    ! Step 0 (pair 0), LEFT: only the lower bound u1 is changed among the halfplanes of pair 0.
    call s_bisect(sb, rad, oct, 0_IK, .true., sb2, rad2, axis)
    call s_to_S(sb2, rad2, oct, u1b, u2b, v1b, v2b, w1b, w2b, r1b, r2b)
    ok = u1b(2) /= u1(2) .or. u1b(3) /= u1(3)
    call u%assert_true(ok, 'step 0 LEFT: u1 tightened')
    call u%assert_true(r1b == 0.0_RK .and. r2b == 1.0_RK, 'step 0 LEFT: r unchanged')
    ! Step 3 (radial), LEFT: the upper bound r2 is replaced by the midpoint.
    call s_bisect(sb, rad, oct, 3_IK, .true., sb2, rad2, axis)
    call s_to_S(sb2, rad2, oct, u1b, u2b, v1b, v2b, w1b, w2b, r1b, r2b)
    call rad_midpoint_r(0.0_RK, 1.0_RK, rm)
    call u%assert_true(ABS(r2b - rm) < 1.0E-10_RK, 'step 3 LEFT: r2 = midpoint')
    ! Steps 0 to 3 in succession, all LEFT.
    call s_init(sb, rad)
    do step = 0_IK, 3_IK
      call s_bisect(sb, rad, oct, step, .true., sb2, rad2, axis)
      sb = sb2; rad = rad2
    end do
    call s_to_S(sb, rad, oct, u1, u2, v1, v2, w1, w2, r1, r2)
    ! The interval of every pair is [1/1, 1/0], and the radial interval is [0, rm].
    ok = u1(3) == -1.0_RK .and. v1(4) == -1.0_RK .and. w1(4) == -1.0_RK
    call u%assert_true(ok, '4-step loop: u1,v1,w1 tightened by pair splits')
    call u%assert_true(r2 < 1.0_RK, '4-step loop: r2 narrowed by radial split')
  end block

  ! --- 18. Decoded halfplanes agree with the axis ---
  call u%init('so3_axis: s_bisect axis agrees with the halfplane decoded by s_to_S')
  block
    integer(IK) :: sb(4, 3), sb2(4, 3), rad(2), rad2(2), oct(3), step
    real(RK)    :: h(4, 2, 3), axis(4), r1, r2
    logical     :: ok_left, ok_right
    oct = [1_IK, -1_IK, 1_IK]
    ok_left = .true.; ok_right = .true.
    call s_init(sb, rad)
    ! Seven cycles; the parent of each step is the LEFT or RIGHT child by turns.
    do step = 0_IK, 27_IK
      if (MOD(step, 4_IK) < 3_IK) then
        call s_bisect(sb, rad, oct, step, .true., sb2, rad2, axis)
        call s_to_S(sb2, rad2, oct, h(:, 1, 1), h(:, 2, 1), h(:, 1, 2), h(:, 2, 2), h(:, 1, 3), h(:, 2, 3), r1, r2)
        ok_left = ok_left .and. ALL(h(:, 1, MOD(step, 4_IK) + 1) == axis)
        call s_bisect(sb, rad, oct, step, .false., sb2, rad2, axis)
        call s_to_S(sb2, rad2, oct, h(:, 1, 1), h(:, 2, 1), h(:, 1, 2), h(:, 2, 2), h(:, 1, 3), h(:, 2, 3), r1, r2)
        ok_right = ok_right .and. ALL(h(:, 2, MOD(step, 4_IK) + 1) == -axis)
      end if
      call s_bisect(sb, rad, oct, step, MOD(step / 4_IK, 2_IK) == 0_IK, sb2, rad2, axis)
      sb = sb2; rad = rad2
    end do
    call u%assert_true(ok_left, 'LEFT: lower-bound halfplane = axis')
    call u%assert_true(ok_right, 'RIGHT: upper-bound halfplane = -axis')
  end block

  ! --- 19. Points stay in the decoded region ---
  call u%init('so3_axis: points descending by the axis sign stay in the decoded region')
  block
    integer(IK), parameter :: NPOINT = 200_IK, NSTEP = 24_IK
#ifdef USE_REAL32
    real(RK), parameter    :: TOL = 1.0E-4_RK
#else
    real(RK), parameter    :: TOL = 1.0E-10_RK
#endif
    integer(IK) :: sb(4, 3), sb2(4, 3), rad(2), rad2(2), oct(3), i, j, step, n_out
    real(RK)    :: q(4), h(4, 6), axis(4), r1, r2, rm, r
    logical     :: is_left
    n_out = 0_IK
    do i = 1, NPOINT
      ! Reproducible point in the octant given by the lowest three bits of i.
      do j = 1, 4
        q(j) = 0.01_RK + ABS(SIN(real(MOD(101_IK * i + 37_IK * j * j, 1009_IK), RK)))
      end do
      do j = 1, 3
        oct(j) = MERGE(-1_IK, 1_IK, BTEST(i, j - 1))
        q(j + 1) = oct(j) * q(j + 1)
      end do
      q = q / SQRT(SUM(q**2))
      r = SUM(q(2:4)**2)
      call s_init(sb, rad)
      do step = 0_IK, NSTEP - 1_IK
        if (MOD(step, 4_IK) < 3_IK) then
          call s_bisect(sb, rad, oct, step, .true., sb2, rad2, axis)
          is_left = DOT_PRODUCT(axis, q) >= 0.0_RK
        else
          call rad_decode(rad, r1, r2)
          call rad_midpoint_r(r1, r2, rm)
          is_left = r <= rm
        end if
        call s_bisect(sb, rad, oct, step, is_left, sb2, rad2, axis)
        sb = sb2; rad = rad2
      end do
      call s_to_S(sb, rad, oct, h(:, 1), h(:, 2), h(:, 3), h(:, 4), h(:, 5), h(:, 6), r1, r2)
      if (ANY(MATMUL(q, h) < -TOL) .or. r < r1 - TOL .or. r > r2 + TOL) n_out = n_out + 1_IK
    end do
    call u%assert_equal(n_out, 0_IK, 'no point is outside of the decoded region')
  end block

  call u%finish_and_terminate()
end program test_so3_axis
