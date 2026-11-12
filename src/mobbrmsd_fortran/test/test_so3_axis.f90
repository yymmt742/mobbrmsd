!| Unit tests for mod_so3_axis.
!
!  Tests:
!    1) axis_decode yields coprime pairs (m,n) with m,n >= 1 and gcd=1
!    2) No duplicate pairs for k = 0 .. NCHECK-1
!    3) axis_encode(axis_decode(k)) == k  (roundtrip)
!    4) depth < 3  =>  axis-aligned unit vector
!    5) depth 3-5  =>  backward-compatible with original sd=0,1,2 formula
!    6) All axes are geometrically distinct for depth = 0 .. DMAX-1 (fixed oct)
!
program test_so3_axis
  use mod_params, only: IK, RK
  use mod_so3_axis
  use mod_unittest
  implicit none

  type(unittest) :: u
  integer(IK), parameter :: NCHECK = 120_IK
  integer(IK), parameter :: DMAX   = 54_IK   ! 3 + 3*(NCHECK/3) axes

  ! ── 1. Coprime pairs ────────────────────────────────────────────────────────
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

  ! ── 2. No duplicate pairs ───────────────────────────────────────────────────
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

  ! ── 3. Roundtrip ────────────────────────────────────────────────────────────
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

  ! ── 4. Axis-aligned at depth < 3 ───────────────────────────────────────────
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

  ! ── 5. Backward compat at depth 3-5 ─────────────────────────────────────────
  !  Original sd=0: axis(2)=oct1, axis(3)=-oct2, 0
  !  Original sd=1: axis(2)=oct1, axis(4)=-oct3, 0
  !  Original sd=2: axis(3)=oct2, axis(4)=-oct3, 0
  call u%init('so3_axis: depth 3-5 match original sd=0,1,2 formula')
  block
    real(RK)    :: ax(4)
    integer(IK) :: oct(3), o1, o2, o3, s
    do s = 1, 4, 2
      o1 = s - 2;  o2 = 2 - s;  o3 = s - 2   ! cycles (+1,-1) for different oct combos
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

  ! ── 6. All axes geometrically distinct for depth=0..DMAX-1 ──────────────────
  !  Two axes define the same halfplane iff they are positive multiples of each other.
  !  For integer-valued axes: collinear iff all 2x2 minors of [a;b] vanish.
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
        ! collinear iff all three 2x2 cross-products vanish
        if (ABS(a2*b3 - a3*b2) < 1.0e-12_RK .and. &
            ABS(a2*b4 - a4*b2) < 1.0e-12_RK .and. &
            ABS(a3*b4 - a4*b3) < 1.0e-12_RK) then
          unique = .false.; exit outer
        end if
      end do
    end do outer
    call u%assert_true(unique, 'all axes non-collinear')
  end block

  ! ── 7. sb_init gives the canonical [0,inf) interval ────────────────────────
  call u%init('so3_axis: sb_init gives lo=(0,1), hi=(1,0) for all 3 pairs')
  block
    integer(IK) :: sb(4, 3), i
    call sb_init(sb)
    call u%assert_true( &
      ALL(sb(1, :) == 0_IK) .and. ALL(sb(2, :) == 1_IK) .and. &
      ALL(sb(3, :) == 1_IK) .and. ALL(sb(4, :) == 0_IK), &
      'sb_init: lo=(0,1) hi=(1,0) for all pairs')
  end block

  ! ── 8. sb_axis at root reproduces depth 3-5 backward-compat axes ─────────
  call u%init('so3_axis: sb_axis at root matches original sd=0,1,2')
  block
    integer(IK) :: sb(4, 3), oct(3)
    real(RK)    :: ax(4)
    oct = [1_IK, -1_IK, 1_IK]
    call sb_init(sb)
    ! pair 0 -> mediant=(1,1): axis=(0, oct1, -oct2, 0) = (0,1,1,0)
    call sb_axis(sb, 0_IK, oct, ax)
    call u%assert_true( &
      ax(1)==0.0_RK .and. ax(2)==1.0_RK .and. ax(3)==1.0_RK .and. ax(4)==0.0_RK, &
      'sb_axis pair=0 root = (0,1,1,0)')
    ! pair 1 -> mediant=(1,1): axis=(0, oct1, 0, -oct3) = (0,1,0,-1)
    call sb_axis(sb, 1_IK, oct, ax)
    call u%assert_true( &
      ax(1)==0.0_RK .and. ax(2)==1.0_RK .and. ax(3)==0.0_RK .and. ax(4)==-1.0_RK, &
      'sb_axis pair=1 root = (0,1,0,-1)')
    ! pair 2 -> mediant=(1,1): axis=(0, 0, oct2, -oct3) = (0,0,-1,-1)
    call sb_axis(sb, 2_IK, oct, ax)
    call u%assert_true( &
      ax(1)==0.0_RK .and. ax(2)==0.0_RK .and. ax(3)==-1.0_RK .and. ax(4)==-1.0_RK, &
      'sb_axis pair=2 root = (0,0,-1,-1)')
  end block

  ! ── 9. sb_update: LEFT gives lo=mediant; RIGHT gives hi=mediant ──────────
  call u%init('so3_axis: sb_update LEFT/RIGHT update correct entry')
  block
    integer(IK) :: sb(4, 3), sb_l(4, 3), sb_r(4, 3)
    call sb_init(sb)
    ! mediant = (0+1, 1+0) = (1,1)
    call sb_update(sb, 0_IK, .true., sb_l)   ! LEFT: lo = (1,1)
    call sb_update(sb, 0_IK, .false., sb_r)  ! RIGHT: hi = (1,1)
    call u%assert_true( &
      sb_l(1,1)==1_IK .and. sb_l(2,1)==1_IK .and. &
      sb_l(3,1)==1_IK .and. sb_l(4,1)==0_IK, &
      'LEFT: lo updated to mediant')
    call u%assert_true( &
      sb_r(1,1)==0_IK .and. sb_r(2,1)==1_IK .and. &
      sb_r(3,1)==1_IK .and. sb_r(4,1)==1_IK, &
      'RIGHT: hi updated to mediant')
    ! Other pairs unchanged
    call u%assert_true( &
      sb_l(1,2)==sb(1,2) .and. sb_l(3,3)==sb(3,3), &
      'Other pairs unchanged after LEFT')
  end block

  ! ── 10. sb_update: Fibonacci convergence after alternating L-R ──────────
  call u%init('so3_axis: alternating L-R gives Fibonacci interval width')
  block
    integer(IK) :: sb(4, 3), sb2(4, 3), n_steps, i
    real(RK)    :: width, lo_ratio, hi_ratio
    integer(IK) :: lo_m, lo_n, hi_m, hi_n, med_m, med_n
    logical     :: is_left
    call sb_init(sb)
    ! After one LEFT: lo=(1,1), hi=(1,0)
    call sb_update(sb, 0_IK, .true., sb2); sb = sb2
    ! Alternate L-R for 20 more steps
    n_steps = 20_IK
    is_left = .false.
    do i = 1, n_steps
      call sb_update(sb, 0_IK, is_left, sb2); sb = sb2
      is_left = .not. is_left
    end do
    lo_m = sb(1,1); lo_n = sb(2,1); hi_m = sb(3,1); hi_n = sb(4,1)
    ! lo_ratio = lo_m / lo_n, hi_ratio = hi_m / hi_n
    ! interval width = hi_ratio - lo_ratio = 1/(lo_n * hi_n) (Farey property)
    ! Check that width is small (Fibonacci convergence: phi^{-22} ~ 5e-5 at 22 steps)
    width = real(hi_m, RK) / real(hi_n, RK) - real(lo_m, RK) / real(lo_n, RK)
    call u%assert_true(width < 1.0E-4_RK, 'width < 1e-4 after 21 alternating steps')
  end block

  ! ── 11. sb_pair_halfplanes at root gives sign-constraint halfplanes ──────────
  call u%init('so3_axis: sb_pair_halfplanes at root with oct=(1,1,1)')
  block
    integer(IK) :: sb(4, 3), oct(3)
    real(RK)    :: h1(4), h2(4)
    oct = [1_IK, 1_IK, 1_IK]
    call sb_init(sb)
    ! pair 0: lo=(0,1)->h1=(0,0,1,0); hi=(1,0)->h2=(0,1,0,0)
    call sb_pair_halfplanes(sb, 0_IK, oct, h1, h2)
    call u%assert_true( &
      h1(1)==0.0_RK .and. h1(2)==0.0_RK .and. h1(3)==1.0_RK .and. h1(4)==0.0_RK .and. &
      h2(1)==0.0_RK .and. h2(2)==1.0_RK .and. h2(3)==0.0_RK .and. h2(4)==0.0_RK, &
      'pair 0: h1=(0,0,1,0) h2=(0,1,0,0)')
    ! pair 1: lo=(0,1)->h1=(0,0,0,1); hi=(1,0)->h2=(0,1,0,0)
    call sb_pair_halfplanes(sb, 1_IK, oct, h1, h2)
    call u%assert_true( &
      h1(1)==0.0_RK .and. h1(2)==0.0_RK .and. h1(3)==0.0_RK .and. h1(4)==1.0_RK .and. &
      h2(1)==0.0_RK .and. h2(2)==1.0_RK .and. h2(3)==0.0_RK .and. h2(4)==0.0_RK, &
      'pair 1: h1=(0,0,0,1) h2=(0,1,0,0)')
    ! pair 2: lo=(0,1)->h1=(0,0,0,1); hi=(1,0)->h2=(0,0,1,0)
    call sb_pair_halfplanes(sb, 2_IK, oct, h1, h2)
    call u%assert_true( &
      h1(1)==0.0_RK .and. h1(2)==0.0_RK .and. h1(3)==0.0_RK .and. h1(4)==1.0_RK .and. &
      h2(1)==0.0_RK .and. h2(2)==0.0_RK .and. h2(3)==1.0_RK .and. h2(4)==0.0_RK, &
      'pair 2: h1=(0,0,0,1) h2=(0,0,1,0)')
  end block

  ! ── 12. sb_pair_halfplanes update: LEFT/RIGHT give correct new bounds ───────
  call u%init('so3_axis: sb_pair_halfplanes after LEFT/RIGHT splits on pair 0')
  block
    integer(IK) :: sb(4, 3), sb_l(4, 3), sb_r(4, 3), sb_lr(4, 3)
    integer(IK) :: oct(3)
    real(RK)    :: h1(4), h2(4)
    oct = [1_IK, 1_IK, 1_IK]
    call sb_init(sb)
    ! LEFT: lo=(0,1)->(1,1); h1_new=(0,-1,1,0), h2 unchanged=(0,1,0,0)
    call sb_update(sb, 0_IK, .true., sb_l)
    call sb_pair_halfplanes(sb_l, 0_IK, oct, h1, h2)
    call u%assert_true( &
      h1(2)==-1.0_RK .and. h1(3)==1.0_RK .and. &
      h2(2)==1.0_RK  .and. h2(3)==0.0_RK, &
      'LEFT: h1=(0,-1,1,0) h2=(0,1,0,0)')
    ! RIGHT from initial: hi=(1,0)->(1,1); h1 unchanged=(0,0,1,0), h2_new=(0,1,-1,0)
    call sb_update(sb, 0_IK, .false., sb_r)
    call sb_pair_halfplanes(sb_r, 0_IK, oct, h1, h2)
    call u%assert_true( &
      h1(2)==0.0_RK .and. h1(3)==1.0_RK .and. &
      h2(2)==1.0_RK .and. h2(3)==-1.0_RK, &
      'RIGHT: h1=(0,0,1,0) h2=(0,1,-1,0)')
    ! LEFT then RIGHT: [0,INF]->[1,INF]->[1,2]. mediant=(2,1). RIGHT: hi=(2,1)
    ! h1=(0,-1,1,0) [lo=(1,1)], h2=(0,2,-1,0) [hi=(2,1)]
    call sb_update(sb_l, 0_IK, .false., sb_lr)
    call sb_pair_halfplanes(sb_lr, 0_IK, oct, h1, h2)
    call u%assert_true( &
      h1(2)==-1.0_RK .and. h1(3)==1.0_RK .and. &
      h2(2)==2.0_RK  .and. h2(3)==-1.0_RK, &
      'LEFT+RIGHT: h1=(0,-1,1,0) h2=(0,2,-1,0)')
  end block

  ! ── 13. sb_to_S: full structured S and containment ────────────────────────
  call u%init('so3_axis: sb_to_S at root gives 6 halfplanes; containment for q in region')
  block
    integer(IK) :: sb(4, 3), sb_l(4, 3), sb_r(4, 3), oct(3)
    real(RK)    :: u1(4), u2(4), v1(4), v2(4), w1(4), w2(4), q(4)
    logical     :: ok
    oct = [1_IK, 1_IK, 1_IK]
    call sb_init(sb)
    call sb_to_S(sb, oct, u1, u2, v1, v2, w1, w2)
    ! Analytical values at root
    call u%assert_true( &
      u1(2)==0.0_RK .and. u1(3)==1.0_RK .and. u2(2)==1.0_RK .and. u2(3)==0.0_RK .and. &
      v1(4)==1.0_RK .and. v2(2)==1.0_RK .and. &
      w1(4)==1.0_RK .and. w2(3)==1.0_RK, &
      'sb_to_S root: all 6 halfplanes correct')
    ! Containment: q=(1,2,3,4)/norm in positive octant; ratio_p0=3/2, p1=2, p2=4/3
    q = [1.0_RK, 2.0_RK, 3.0_RK, 4.0_RK]
    q = q / sqrt(sum(q**2))
    ! Root [0,INF] for all pairs: all positive-octant q are inside
    ok = DOT_PRODUCT(q, u1) >= 0.0_RK .and. DOT_PRODUCT(q, u2) >= 0.0_RK .and. &
         DOT_PRODUCT(q, v1) >= 0.0_RK .and. DOT_PRODUCT(q, v2) >= 0.0_RK .and. &
         DOT_PRODUCT(q, w1) >= 0.0_RK .and. DOT_PRODUCT(q, w2) >= 0.0_RK
    call u%assert_true(ok, 'containment at root')
    ! After LEFT on pair 0 (ratio_p0=3/2 >= 1=lo_new): q still inside
    call sb_update(sb, 0_IK, .true., sb_l)
    call sb_to_S(sb_l, oct, u1, u2, v1, v2, w1, w2)
    ok = DOT_PRODUCT(q, u1) >= 0.0_RK .and. DOT_PRODUCT(q, u2) >= 0.0_RK .and. &
         DOT_PRODUCT(q, v1) >= 0.0_RK .and. DOT_PRODUCT(q, v2) >= 0.0_RK .and. &
         DOT_PRODUCT(q, w1) >= 0.0_RK .and. DOT_PRODUCT(q, w2) >= 0.0_RK
    call u%assert_true(ok, 'containment after LEFT pair 0 (ratio=3/2 >= 1)')
    ! After also RIGHT (from sb_l): hi=(2,1); ratio_p0=3/2 <= 2=hi_new: q in [1,2]
    call sb_update(sb_l, 0_IK, .false., sb_r)
    call sb_to_S(sb_r, oct, u1, u2, v1, v2, w1, w2)
    ok = DOT_PRODUCT(q, u1) >= 0.0_RK .and. DOT_PRODUCT(q, u2) >= 0.0_RK .and. &
         DOT_PRODUCT(q, v1) >= 0.0_RK .and. DOT_PRODUCT(q, v2) >= 0.0_RK .and. &
         DOT_PRODUCT(q, w1) >= 0.0_RK .and. DOT_PRODUCT(q, w2) >= 0.0_RK
    call u%assert_true(ok, 'containment in [1,2] for ratio_p0=3/2')
  end block

  ! ── 14. s_init initialises both sb and rad correctly ───────────────────────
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

  ! ── 15. s_bisect: SB step updates sb only; axis matches sb_axis ─────────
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

  ! ── 16. s_bisect: radial step (phase 3) updates rad, axis=0, sb unchanged ─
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
    ! LEFT child should have [r1, rm]
    call rad_decode(rad2, r1, r2)
    call rad_midpoint_r(0.0_RK, 1.0_RK, rm)
    call u%assert_true(ABS(r2 - rm) < 1.0E-12_RK, 'LEFT child: r2 = rm')
  end block

  ! ── 17. s_to_S and 4-step u-v-w-r loop narrows each component ──────────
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
    ! Root: r1=0, r2=1
    call u%assert_true(r1 == 0.0_RK .and. r2 == 1.0_RK, 's_to_S root: r=[0,1]')
    ! Step 0 (u/pair 0), LEFT: u1 tightened (new lower bound = mediant)
    call s_bisect(sb, rad, oct, 0_IK, .true., sb2, rad2, axis)
    call s_to_S(sb2, rad2, oct, u1b, u2b, v1b, v2b, w1b, w2b, r1b, r2b)
    ok = u1b(2) /= u1(2) .or. u1b(3) /= u1(3)   ! u1 changed
    call u%assert_true(ok, 'step 0 LEFT: u1 tightened')
    call u%assert_true(r1b == 0.0_RK .and. r2b == 1.0_RK, 'step 0 LEFT: r unchanged')
    ! Step 3 (r), LEFT: r2 tightened
    call s_bisect(sb, rad, oct, 3_IK, .true., sb2, rad2, axis)
    call s_to_S(sb2, rad2, oct, u1b, u2b, v1b, v2b, w1b, w2b, r1b, r2b)
    call rad_midpoint_r(0.0_RK, 1.0_RK, rm)
    call u%assert_true(ABS(r2b - rm) < 1.0E-10_RK, 'step 3 LEFT: r2 = midpoint')
    ! Full 4-step loop: 0=u, 1=v, 2=w, 3=r → all applied LEFT
    call s_init(sb, rad)
    do step = 0_IK, 3_IK
      call s_bisect(sb, rad, oct, step, .true., sb2, rad2, axis)
      sb = sb2; rad = rad2
    end do
    call s_to_S(sb, rad, oct, u1, u2, v1, v2, w1, w2, r1, r2)
    ! After 4 LEFT steps: each pair has lo=(1,1), r2=rm([0,1])
    ok = u1(2) == -1.0_RK .and. v1(4) == 1.0_RK .and. w1(4) == 1.0_RK
    call u%assert_true(ok, '4-step loop: u1,v1,w1 tightened by pair splits')
    call u%assert_true(r2 < 1.0_RK, '4-step loop: r2 narrowed by radial split')
  end block

  call u%finish_and_terminate()
end program test_so3_axis
