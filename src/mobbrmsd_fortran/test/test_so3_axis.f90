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
!### Halfplane bisection
!
!  7. `ang_init` gives \( [0, \pi/2] \) for all the pairs.
!  8. `ang_axis` for the initial state has the same directions as the axes of the test 5.
!  9. `ang_update` replaces the lower (LEFT) or upper (RIGHT) bound of the selected pair only.
!  10. The interval width is \( 2^{-k} \pi / 2 \) after \( k \) splits for any sequence of LEFT and RIGHT.
!  11. `ang_pair_halfplanes` for the initial state gives \( a \ge 0 \) and \( b \ge 0 \).
!  12. `ang_pair_halfplanes` after LEFT and RIGHT updates.
!  13. `ang_to_S` gives the halfplanes of all the pairs, which contain a point whose ratios
!      \( a / b \) are in the intervals.
!
!### Unified bisection
!
!  14. `s_init` initializes both of the states.
!  15. `s_bisect` with `MOD(step, 4) = 0, 1, 2` returns the axis of `ang_axis` and does not
!      change the radial state.
!  16. `s_bisect` with `MOD(step, 4) = 3` bisects only the radial interval.
!  17. `s_to_S` after `s_bisect` reflects the update of each interval.
!
!  18. The halfplane of the new bound after `s_bisect` is the returned axis for LEFT and its
!      reverse for RIGHT.
!  19. If a point descends the tree by the sign of \( \mathbf{n} \cdot \mathbf{q} \), it stays in
!      the region decoded from the state, for all the octants.
!
!  20. The radial interval is halved in the rotation angle by every split.
!  21. A cycle of `s_bisect` makes 16 children, and every point is in one that has an interior.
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

  ! --- 7. Initial state of the pairs ---
  call u%init('so3_axis: ang_init gives lo=(0,1), hi=(1,0) for all 3 pairs')
  block
    real(RK)    :: ang(4, 3)
    call ang_init(ang)
    call u%assert_true( &
      ALL(ang(1, :) == 0.0_RK) .and. ALL(ang(2, :) == 1.0_RK) .and. &
      ALL(ang(3, :) == 1.0_RK) .and. ALL(ang(4, :) == 0.0_RK), &
      'ang_init: lo=(0,1) hi=(1,0) for all pairs')
  end block

  ! --- 8. Axes for the initial state ---
  call u%init('so3_axis: ang_axis at root matches original sd=0,1,2')
  block
    real(RK)    :: ang(4, 3)
    integer(IK) :: oct(3)
    real(RK)    :: ax(4)
    oct = [1_IK, -1_IK, 1_IK]
    call ang_init(ang)
    ! The middle is m = n = 1 / sqrt(2) for all the pairs.
    ! pair 0: (0, oct1, -oct2, 0) / sqrt(2) = (0, 1, 1, 0) / sqrt(2)
    call ang_axis(ang, 0_IK, oct, ax)
    call u%assert_true( &
      near(ax, [0.0_RK, 1.0_RK, 1.0_RK, 0.0_RK] * SQRT(0.5_RK)), &
      'ang_axis pair=0 root = (0,1,1,0)/sqrt2')
    ! pair 1: (0, oct1, 0, -oct3) / sqrt(2) = (0, 1, 0, -1) / sqrt(2)
    call ang_axis(ang, 1_IK, oct, ax)
    call u%assert_true( &
      near(ax, [0.0_RK, 1.0_RK, 0.0_RK, -1.0_RK] * SQRT(0.5_RK)), &
      'ang_axis pair=1 root = (0,1,0,-1)/sqrt2')
    ! pair 2: (0, 0, oct2, -oct3) / sqrt(2) = (0, 0, -1, -1) / sqrt(2)
    call ang_axis(ang, 2_IK, oct, ax)
    call u%assert_true( &
      near(ax, [0.0_RK, 0.0_RK, -1.0_RK, -1.0_RK] * SQRT(0.5_RK)), &
      'ang_axis pair=2 root = (0,0,-1,-1)/sqrt2')
  end block

  ! --- 9. LEFT and RIGHT updates ---
  call u%init('so3_axis: ang_update LEFT/RIGHT update correct entry')
  block
    real(RK)    :: ang(4, 3), ang_l(4, 3), ang_r(4, 3)
    call ang_init(ang)
    ! The middle of 0 and 90 degrees is 45 degrees.
    call ang_update(ang, 0_IK, .true., ang_l)   ! [45, 90]
    call ang_update(ang, 0_IK, .false., ang_r)  ! [0, 45]
    call u%assert_true(near(ang_l(:, 1), [SQRT(0.5_RK), SQRT(0.5_RK), 1.0_RK, 0.0_RK]), &
                       'LEFT: lo updated to the middle')
    call u%assert_true(near(ang_r(:, 1), [0.0_RK, 1.0_RK, SQRT(0.5_RK), SQRT(0.5_RK)]), &
                       'RIGHT: hi updated to the middle')
    ! The other pairs are unchanged (one element for each is compared).
    call u%assert_true( &
      ang_l(1,2)==ang(1,2) .and. ang_l(3,3)==ang(3,3), &
      'Other pairs unchanged after LEFT')
  end block

  ! --- 10. Width of the interval ---
  call u%init('so3_axis: every split halves the angle')
  block
    integer(IK), parameter :: NSPLIT = 12_IK
    real(RK)    :: ang(4, 3), ang2(4, 3), width
    integer(IK) :: path, i
    logical     :: is_left
    ! All LEFT, all RIGHT, and LEFT and RIGHT alternately
    do path = 0_IK, 2_IK
      call ang_init(ang)
      do i = 1, NSPLIT
        is_left = path == 0_IK .or. (path == 2_IK .and. MOD(i, 2_IK) == 1_IK)
        call ang_update(ang, 0_IK, is_left, ang2); ang = ang2
      end do
      width = ATAN2(ang(3, 1), ang(4, 1)) - ATAN2(ang(1, 1), ang(2, 1))
      call u%assert_true(near([width], [2.0_RK * ATAN(1.0_RK) / 2.0_RK**NSPLIT]), &
                         'width = (pi/2) / 2**12 for path '//CHAR(48 + path))
    end do
  end block

  ! --- 11. Halfplanes for the initial state ---
  call u%init('so3_axis: ang_pair_halfplanes at root with oct=(1,1,1)')
  block
    real(RK)    :: ang(4, 3)
    integer(IK) :: oct(3)
    real(RK)    :: h1(4), h2(4)
    oct = [1_IK, 1_IK, 1_IK]
    call ang_init(ang)
    ! pair 0: q2 >= 0 and q3 >= 0
    call ang_pair_halfplanes(ang, 0_IK, oct, h1, h2)
    call u%assert_true( &
      h1(1)==0.0_RK .and. h1(2)==1.0_RK .and. h1(3)==0.0_RK .and. h1(4)==0.0_RK .and. &
      h2(1)==0.0_RK .and. h2(2)==0.0_RK .and. h2(3)==1.0_RK .and. h2(4)==0.0_RK, &
      'pair 0: h1=(0,1,0,0) h2=(0,0,1,0)')
    ! pair 1: q2 >= 0 and q4 >= 0
    call ang_pair_halfplanes(ang, 1_IK, oct, h1, h2)
    call u%assert_true( &
      h1(1)==0.0_RK .and. h1(2)==1.0_RK .and. h1(3)==0.0_RK .and. h1(4)==0.0_RK .and. &
      h2(1)==0.0_RK .and. h2(2)==0.0_RK .and. h2(3)==0.0_RK .and. h2(4)==1.0_RK, &
      'pair 1: h1=(0,1,0,0) h2=(0,0,0,1)')
    ! pair 2: q3 >= 0 and q4 >= 0
    call ang_pair_halfplanes(ang, 2_IK, oct, h1, h2)
    call u%assert_true( &
      h1(1)==0.0_RK .and. h1(2)==0.0_RK .and. h1(3)==1.0_RK .and. h1(4)==0.0_RK .and. &
      h2(1)==0.0_RK .and. h2(2)==0.0_RK .and. h2(3)==0.0_RK .and. h2(4)==1.0_RK, &
      'pair 2: h1=(0,0,1,0) h2=(0,0,0,1)')
  end block

  ! --- 12. Halfplanes after LEFT and RIGHT ---
  call u%init('so3_axis: ang_pair_halfplanes after LEFT/RIGHT splits on pair 0')
  block
    real(RK)    :: ang(4, 3), ang_l(4, 3), ang_r(4, 3), ang_lr(4, 3)
    integer(IK) :: oct(3)
    real(RK)    :: h1(4), h2(4), a
    oct = [1_IK, 1_IK, 1_IK]
    call ang_init(ang)
    ! LEFT, [45, 90] degrees: h1 = (0, 1, -1, 0) / sqrt(2), and h2 = (0, 0, 1, 0) is unchanged.
    call ang_update(ang, 0_IK, .true., ang_l)
    call ang_pair_halfplanes(ang_l, 0_IK, oct, h1, h2)
    call u%assert_true(near(h1, [0.0_RK, 1.0_RK, -1.0_RK, 0.0_RK] * SQRT(0.5_RK)) .and. &
                       near(h2, [0.0_RK, 0.0_RK, 1.0_RK, 0.0_RK]), 'LEFT')
    ! RIGHT, [0, 45] degrees: h1 = (0, 1, 0, 0) is unchanged, and h2 = (0, -1, 1, 0) / sqrt(2).
    call ang_update(ang, 0_IK, .false., ang_r)
    call ang_pair_halfplanes(ang_r, 0_IK, oct, h1, h2)
    call u%assert_true(near(h1, [0.0_RK, 1.0_RK, 0.0_RK, 0.0_RK]) .and. &
                       near(h2, [0.0_RK, -1.0_RK, 1.0_RK, 0.0_RK] * SQRT(0.5_RK)), 'RIGHT')
    ! LEFT and then RIGHT, [45, 67.5] degrees
    call ang_update(ang_l, 0_IK, .false., ang_lr)
    call ang_pair_halfplanes(ang_lr, 0_IK, oct, h1, h2)
    a = 67.5_RK * ATAN(1.0_RK) / 45.0_RK
    call u%assert_true(near(h1, [0.0_RK, 1.0_RK, -1.0_RK, 0.0_RK] * SQRT(0.5_RK)) .and. &
                       near(h2, [0.0_RK, -COS(a), SIN(a), 0.0_RK]), 'LEFT+RIGHT')
  end block

  ! --- 13. Halfplanes of all the pairs and containment ---
  call u%init('so3_axis: ang_to_S at root gives 6 halfplanes; containment for q in region')
  block
    real(RK)    :: ang(4, 3), ang_l(4, 3), ang_r(4, 3)
    integer(IK) :: oct(3)
    real(RK)    :: u1(4), u2(4), v1(4), v2(4), w1(4), w2(4), q(4)
    logical     :: ok
    oct = [1_IK, 1_IK, 1_IK]
    call ang_init(ang)
    call ang_to_S(ang, oct, u1, u2, v1, v2, w1, w2)
    ! Only the components that are not trivially zero are compared.
    call u%assert_true( &
      u1(2)==1.0_RK .and. u1(3)==0.0_RK .and. u2(2)==0.0_RK .and. u2(3)==1.0_RK .and. &
      v1(2)==1.0_RK .and. v2(4)==1.0_RK .and. &
      w1(3)==1.0_RK .and. w2(4)==1.0_RK, &
      'ang_to_S root: all 6 halfplanes correct')
    ! Containment of q = (1, 2, 3, 4) / |q| in the positive octant.
    ! The ratios a / b are 2/3, 1/2 and 3/4 for the pairs 0, 1 and 2.
    q = [1.0_RK, 2.0_RK, 3.0_RK, 4.0_RK]
    q = q / sqrt(sum(q**2))
    ! Initial state: the whole octant is included.
    ok = DOT_PRODUCT(q, u1) >= 0.0_RK .and. DOT_PRODUCT(q, u2) >= 0.0_RK .and. &
         DOT_PRODUCT(q, v1) >= 0.0_RK .and. DOT_PRODUCT(q, v2) >= 0.0_RK .and. &
         DOT_PRODUCT(q, w1) >= 0.0_RK .and. DOT_PRODUCT(q, w2) >= 0.0_RK
    call u%assert_true(ok, 'containment at root')
    ! RIGHT on pair 0, a / b in [0, 1]: 2/3 is inside.
    call ang_update(ang, 0_IK, .false., ang_r)
    call ang_to_S(ang_r, oct, u1, u2, v1, v2, w1, w2)
    ok = DOT_PRODUCT(q, u1) >= 0.0_RK .and. DOT_PRODUCT(q, u2) >= 0.0_RK .and. &
         DOT_PRODUCT(q, v1) >= 0.0_RK .and. DOT_PRODUCT(q, v2) >= 0.0_RK .and. &
         DOT_PRODUCT(q, w1) >= 0.0_RK .and. DOT_PRODUCT(q, w2) >= 0.0_RK
    call u%assert_true(ok, 'containment after RIGHT pair 0 (ratio=2/3 <= 1)')
    ! Then LEFT on pair 0, a / b in [tan(22.5 deg), 1]: 2/3 is still inside.
    call ang_update(ang_r, 0_IK, .true., ang_l)
    call ang_to_S(ang_l, oct, u1, u2, v1, v2, w1, w2)
    ok = DOT_PRODUCT(q, u1) >= 0.0_RK .and. DOT_PRODUCT(q, u2) >= 0.0_RK .and. &
         DOT_PRODUCT(q, v1) >= 0.0_RK .and. DOT_PRODUCT(q, v2) >= 0.0_RK .and. &
         DOT_PRODUCT(q, w1) >= 0.0_RK .and. DOT_PRODUCT(q, w2) >= 0.0_RK
    call u%assert_true(ok, 'containment in [0.414,1] for ratio_p0=2/3')
  end block

  ! --- 14. Initialization of both states ---
  call u%init('so3_axis: s_init initialises ang and rad')
  block
    real(RK)    :: ang(4, 3), rad(4)
    call s_init(ang, rad)
    call u%assert_true( &
      ALL(ang(1,:)==0.0_RK) .and. ALL(ang(2,:)==1.0_RK) .and. &
      ALL(ang(3,:)==1.0_RK) .and. ALL(ang(4,:)==0.0_RK), &
      's_init: ang = ang_init')
    call u%assert_true(ALL(rad == [0.0_RK, 1.0_RK, 1.0_RK, 0.0_RK]), 's_init: rad = [0, 90] degrees')
  end block

  ! --- 15. Steps 0, 1, 2: halfplane split ---
  call u%init('so3_axis: s_bisect halfplane steps (phase 0,1,2) update ang, leave rad')
  block
    real(RK)    :: ang(4, 3), rad(4), ang2(4, 3), rad2(4)
    integer(IK) :: oct(3)
    real(RK)    :: axis(4), axis_ref(4)
    integer(IK) :: step, phase
    call s_init(ang, rad)
    oct = [1_IK, -1_IK, 1_IK]
    do step = 0_IK, 2_IK
      phase = MOD(step, 4_IK)
      call ang_axis(ang, phase, oct, axis_ref)
      call s_bisect(ang, rad, oct, step, .true., ang2, rad2, axis)
      call u%assert_true( &
        ALL(axis == axis_ref), &
        'axis matches ang_axis for phase '//CHAR(48+step))
      call u%assert_true(ALL(rad2 == rad), &
        'rad unchanged for halfplane step '//CHAR(48+step))
    end do
  end block

  ! --- 16. Step 3: radial split ---
  call u%init('so3_axis: s_bisect radial step (phase 3) updates rad, axis=RZERO')
  block
    real(RK)    :: ang(4, 3), rad(4), ang2(4, 3), rad2(4)
    integer(IK) :: oct(3)
    real(RK)    :: axis(4), r1, r2
    call s_init(ang, rad)
    oct = [1_IK, 1_IK, 1_IK]
    call s_bisect(ang, rad, oct, 3_IK, .true., ang2, rad2, axis)
    call u%assert_true(ALL(axis == 0.0_RK), 'radial step: axis = RZERO')
    call u%assert_true(ALL(ang2 == ang), 'radial step: ang unchanged')
    ! The LEFT child is theta = [0, 90] degrees, i.e. r = [0, 1/2].
    call rad_decode(rad2, r1, r2)
    call u%assert_true(near([r1, r2], [0.0_RK, 0.5_RK]), 'LEFT child: r = [0, 1/2]')
  end block

  ! --- 17. Decoding after each step ---
  call u%init('so3_axis: s_to_S and 4-step u,v,w,r loop tightens S components')
  block
    real(RK)    :: ang(4, 3), rad(4), ang2(4, 3), rad2(4)
    integer(IK) :: oct(3), step
    real(RK)    :: u1(4), u2(4), v1(4), v2(4), w1(4), w2(4), r1, r2
    real(RK)    :: u1b(4), u2b(4), v1b(4), v2b(4), w1b(4), w2b(4), r1b, r2b
    real(RK)    :: axis(4)
    logical     :: ok
    call s_init(ang, rad)
    oct = [1_IK, 1_IK, 1_IK]
    call s_to_S(ang, rad, oct, u1, u2, v1, v2, w1, w2, r1, r2)
    ! The initial radial interval is [0, 1].
    call u%assert_true(r1 == 0.0_RK .and. r2 == 1.0_RK, 's_to_S root: r=[0,1]')
    ! Step 0 (pair 0), LEFT: only the lower bound u1 is changed among the halfplanes of pair 0.
    call s_bisect(ang, rad, oct, 0_IK, .true., ang2, rad2, axis)
    call s_to_S(ang2, rad2, oct, u1b, u2b, v1b, v2b, w1b, w2b, r1b, r2b)
    ok = u1b(2) /= u1(2) .or. u1b(3) /= u1(3)
    call u%assert_true(ok, 'step 0 LEFT: u1 tightened')
    call u%assert_true(r1b == 0.0_RK .and. r2b == 1.0_RK, 'step 0 LEFT: r unchanged')
    ! Step 3 (radial), LEFT: the upper bound r2 is replaced by the midpoint.
    call s_bisect(ang, rad, oct, 3_IK, .true., ang2, rad2, axis)
    call s_to_S(ang2, rad2, oct, u1b, u2b, v1b, v2b, w1b, w2b, r1b, r2b)
    call u%assert_true(near([r2b], [0.5_RK]), 'step 3 LEFT: r2 = midpoint')
    ! Steps 0 to 3 in succession, all LEFT.
    call s_init(ang, rad)
    do step = 0_IK, 3_IK
      call s_bisect(ang, rad, oct, step, .true., ang2, rad2, axis)
      ang = ang2; rad = rad2
    end do
    call s_to_S(ang, rad, oct, u1, u2, v1, v2, w1, w2, r1, r2)
    ! The interval of every pair is [45, 90] degrees, and the radial interval is [0, 1/2].
    ok = near([u1(3), v1(4), w1(4)], [-1.0_RK, -1.0_RK, -1.0_RK] * SQRT(0.5_RK))
    call u%assert_true(ok, '4-step loop: u1,v1,w1 tightened by pair splits')
    call u%assert_true(r2 < 1.0_RK, '4-step loop: r2 narrowed by radial split')
  end block

  ! --- 18. Decoded halfplanes agree with the axis ---
  call u%init('so3_axis: s_bisect axis agrees with the halfplane decoded by s_to_S')
  block
    real(RK)    :: ang(4, 3), rad(4), ang2(4, 3), rad2(4)
    integer(IK) :: oct(3), step
    real(RK)    :: h(4, 2, 3), axis(4), r1, r2
    logical     :: ok_left, ok_right
    oct = [1_IK, -1_IK, 1_IK]
    ok_left = .true.; ok_right = .true.
    call s_init(ang, rad)
    ! Seven cycles; the parent of each step is the LEFT or RIGHT child by turns.
    do step = 0_IK, 27_IK
      if (MOD(step, 4_IK) < 3_IK) then
        call s_bisect(ang, rad, oct, step, .true., ang2, rad2, axis)
        call s_to_S(ang2, rad2, oct, h(:, 1, 1), h(:, 2, 1), h(:, 1, 2), h(:, 2, 2), h(:, 1, 3), h(:, 2, 3), r1, r2)
        ok_left = ok_left .and. ALL(h(:, 1, MOD(step, 4_IK) + 1) == axis)
        call s_bisect(ang, rad, oct, step, .false., ang2, rad2, axis)
        call s_to_S(ang2, rad2, oct, h(:, 1, 1), h(:, 2, 1), h(:, 1, 2), h(:, 2, 2), h(:, 1, 3), h(:, 2, 3), r1, r2)
        ok_right = ok_right .and. ALL(h(:, 2, MOD(step, 4_IK) + 1) == -axis)
      end if
      call s_bisect(ang, rad, oct, step, MOD(step / 4_IK, 2_IK) == 0_IK, ang2, rad2, axis)
      ang = ang2; rad = rad2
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
    real(RK)    :: ang(4, 3), rad(4), ang2(4, 3), rad2(4)
    integer(IK) :: oct(3), i, j, step, n_out
    real(RK)    :: q(4), h(4, 6), axis(4), r1, r2, mid(2), r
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
      call s_init(ang, rad)
      do step = 0_IK, NSTEP - 1_IK
        if (MOD(step, 4_IK) < 3_IK) then
          call s_bisect(ang, rad, oct, step, .true., ang2, rad2, axis)
          is_left = DOT_PRODUCT(axis, q) >= 0.0_RK
        else
          mid = rad_midpoint(rad)
          is_left = r <= mid(1)**2
        end if
        call s_bisect(ang, rad, oct, step, is_left, ang2, rad2, axis)
        ang = ang2; rad = rad2
      end do
      call s_to_S(ang, rad, oct, h(:, 1), h(:, 2), h(:, 3), h(:, 4), h(:, 5), h(:, 6), r1, r2)
      if (ANY(MATMUL(q, h) < -TOL) .or. r < r1 - TOL .or. r > r2 + TOL) n_out = n_out + 1_IK
    end do
    call u%assert_equal(n_out, 0_IK, 'no point is outside of the decoded region')
  end block

  ! --- 20. Radial interval ---
  call u%init('so3_axis: every radial split halves the rotation angle')
  block
    integer(IK), parameter :: NSPLIT = 12_IK
    real(RK)    :: rad(4), rad2(4), width
    integer(IK) :: path, i
    logical     :: is_left
    do path = 0_IK, 2_IK
      call rad_init(rad)
      do i = 1, NSPLIT
        is_left = path == 0_IK .or. (path == 2_IK .and. MOD(i, 2_IK) == 1_IK)
        call rad_update(rad, is_left, rad2); rad = rad2
      end do
      width = 2.0_RK * (ATAN2(rad(3), rad(4)) - ATAN2(rad(1), rad(2)))
      call u%assert_true(near([width], [4.0_RK * ATAN(1.0_RK) / 2.0_RK**NSPLIT]), &
                         'width = pi / 2**12 for path '//CHAR(48 + path))
    end do
  end block

  ! --- 21. Division into 16 ---
  call u%init('so3_axis: a cycle of s_bisect divides a region into 16')
  block
    integer(IK), parameter :: NPOINT = 200_IK, NCYCLE = 4_IK
    real(RK)    :: ang(4, 3), rad(4), ang2(4, 3), rad2(4), ang_c(4, 3, 0:15), rad_c(4, 0:15)
    real(RK)    :: q(4), h(4, 6), axis(4), r1, r2, r
    integer(IK) :: i, j, ic, step, cyc, n_in, n_miss, n_first
    integer(IK), parameter :: OCT(3) = 1_IK
    n_miss = 0_IK; n_first = 0_IK
    do i = 1, NPOINT
      do j = 1, 4
        q(j) = 0.01_RK + ABS(SIN(real(MOD(101_IK * i + 37_IK * j * j, 1009_IK), RK)))
      end do
      q = q / SQRT(SUM(q**2))
      r = SUM(q(2:4)**2)
      call s_init(ang, rad)
      do cyc = 1, NCYCLE
        n_in = -1_IK
        do ic = 0, 15
          ang_c(:, :, ic) = ang; rad_c(:, ic) = rad
          do step = 0, 3
            call s_bisect(ang_c(:, :, ic), rad_c(:, ic), OCT, step, .not. BTEST(ic, step), ang2, rad2, axis)
            ang_c(:, :, ic) = ang2; rad_c(:, ic) = rad2
          end do
          if (.not. ang_has_interior(ang2)) cycle
          if (i == 1 .and. cyc == 1) n_first = n_first + 1_IK
          call s_to_S(ang2, rad2, OCT, h(:, 1), h(:, 2), h(:, 3), h(:, 4), h(:, 5), h(:, 6), r1, r2)
          if (ALL(MATMUL(q, h) >= 0.0_RK) .and. r >= r1 .and. r <= r2) n_in = ic
        end do
        if (n_in < 0) then
          n_miss = n_miss + 1_IK; exit
        end if
        ang = ang_c(:, :, n_in); rad = rad_c(:, n_in)
      end do
    end do
    call u%assert_equal(n_miss, 0_IK, 'every point is in a child with interior')
    ! a > b > c and the other orders, 6 of 8 combinations, for each of the 2 radial intervals
    call u%assert_equal(n_first, 12_IK, '12 of the 16 children of an octant have an interior')
  end block

  call u%finish_and_terminate()

contains

  !| True if all the elements of two arrays agree within the rounding error.
  pure function near(a, b) result(res)
    real(RK), intent(in) :: a(:)
    !! First array.
    real(RK), intent(in) :: b(:)
    !! Second array.
    logical :: res
    !! Result of the comparison.
    res = ALL(ABS(a - b) < 32.0_RK * EPSILON(1.0_RK))
  end function near

end program test_so3_axis
