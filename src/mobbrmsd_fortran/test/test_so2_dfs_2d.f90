!| Unit tests for `mod_so2_cs` and `mod_so2_dfs`.
!
!  1. `so2_cs_linear` and `so2_cs_max` agree with the trace for the rotation matrices.
!  2. An arc is halved by `so2_cs_bisect`, and the widths of the nodes are \( 2\pi / 2^{l} \) to the last level.
!  3. `so2_cs_upper` is the maximum on the arc, and `so2_cs_argmax` gives the same value and a subgradient.
!  4. The children cover the parent.
!  5. The search finds the maximum of a function with many local maxima, and the stack is never full.
!  6. The stack becomes full if no node is pruned.
program test_so2_dfs
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_so2_cs
  use mod_so2_dfs
  use mod_unittest
  implicit none
  integer, parameter :: LK = SELECTED_INT_KIND(18)
  !! Kind of the integers of the random number generator.
  real(RK), parameter :: PI = 3.141592653589793238_RK
  real(RK), parameter :: TOL = 32.0_RK * EPSILON(RONE)
  type(unittest) :: u
  integer(LK) :: seed = 20270101_LK
  !! State of the random number generator.

  call u%init('so2_cs: trace')
  call test_trace()
  call u%init('so2_dfs: widths')
  call test_width()
  call u%init('so2_cs: upper bound')
  call test_upper()
  call u%init('so2_dfs: search')
  call test_search()
  call u%init('so2_dfs: full stack')
  call test_full()
  call u%finish_and_terminate(passing_score=1.0D0)

contains

  !| Random number uniformly distributed between -1 and 1.
  function rnd() result(res)
    real(RK) :: res
    !! Random number.
    seed = MODULO(seed * 48271_LK, 2147483647_LK)
    res = REAL(2.0D0 * REAL(seed, KIND(0.0D0)) / 2147483647.0D0 - 1.0D0, RK)
  end function rnd

  !| Unit vector of an angle.
  pure function unit(a) result(res)
    real(RK), intent(in) :: a
    !! Angle.
    real(RK) :: res(2)
    !! Unit vector.
    res = [COS(a), SIN(a)]
  end function unit

  !| Trace against the definition.
  subroutine test_trace()
    real(RK) :: C(2, 2), R(2, 2), k(2), q(2), val, err, big
    integer :: i, j
    err = RZERO; big = -RHUGE
    do i = 1, 100
      C = RESHAPE([rnd(), rnd(), rnd(), rnd()], [2, 2])
      call so2_cs_linear(C, k)
      call so2_cs_max(k, val, q)
      err = MAX(err, ABS(DOT_PRODUCT(k, q) - val), ABS(SUM(q**2) - RONE))
      do j = 1, 100
        q = unit(PI * rnd())
        R(:, 1) = q; R(:, 2) = [-q(2), q(1)]
        err = MAX(err, ABS(SUM(TRANSPOSE(R) * C) - DOT_PRODUCT(k, q)))
        big = MAX(big, DOT_PRODUCT(k, q) - val)
      end do
    end do
    call u%assert_true(err <= TOL, 'trace is linear')
    call u%assert_true(big <= TOL, 'not larger than the maximum')
    call so2_cs_max([RZERO, RZERO], val, q)
    call u%assert_true(.not. ABS(val) > RZERO .and. .not. ANY(ABS(q - [RONE, RZERO]) > RZERO), 'zero')
  end subroutine test_trace

  !| The path to random nodes at the last level.
  subroutine test_width()
    type(so2_dfs_node) :: node, c1, c2
    real(RK) :: w, err, err_c
    integer(IK) :: i, l
    logical :: same
    err = RZERO; err_c = RZERO; same = .true.
    do i = 1, 100
      node = so2_dfs_root()
      w = 2.0_RK * PI
      do l = 2, SO2_DFS_MAX_LEVEL
        c1 = so2_dfs_child(node, 1_IK)
        c2 = so2_dfs_child(node, 2_IK)
        w = 0.5_RK * w
        ! The two halves share an end, and the other ends are those of the parent
        same = same .and. .not. ANY(ABS(c1%arc(3:4) - c2%arc(1:2)) > RZERO)
        if (l > 2) same = same .and. .not. ANY(ABS([c1%arc(1:2), c2%arc(3:4)] - node%arc) > RZERO)
        node = c1
        if (rnd() > RZERO) node = c2
        ! Chord between both ends, and that between the center and an end
        err = MAX(err, ABS(SQRT(SUM((node%arc(3:4) - node%arc(1:2))**2)) - 2.0_RK * SIN(0.5_RK * w)))
        err_c = MAX(err_c, ABS(node%radius - 2.0_RK * SIN(0.25_RK * w)))
      end do
    end do
    call u%assert_true(same, 'the children cover the parent')
    call u%assert_true(err <= TOL, 'width is halved')
    call u%assert_true(err_c <= TOL, 'center')
  end subroutine test_width

  !| Bound against the dense points on the arc.
  subroutine test_upper()
    integer(IK), parameter :: N_POINT = 200_IK
    type(so2_dfs_node) :: node
    real(RK) :: k(2), k2(2), m(2), ub, ub2, v, w, a, lo, err, gap, sub
    integer(IK) :: i, j, l, t, ic
    err = -RHUGE; gap = -RHUGE; sub = -RHUGE; v = RZERO
    do i = 1, 200
      node = so2_dfs_root()
      lo = RZERO; w = 2.0_RK * PI
      do l = 1, 8
        ic = MERGE(1_IK, 2_IK, rnd() > RZERO)
        node = so2_dfs_child(node, ic)
        w = 0.5_RK * w
        if (ic == 2) lo = lo + w
        do t = 1, 4
          k = [rnd(), rnd()]
          ub = so2_cs_upper(node%arc, k)
          call so2_cs_argmax(node%arc, k, ub2, m)
          v = MAX(v, ABS(ub - ub2), ABS(DOT_PRODUCT(m, k) - ub), ABS(SUM(m**2) - RONE))
          a = -RHUGE
          do j = 0, N_POINT; a = MAX(a, DOT_PRODUCT(k, unit(lo + w * j / N_POINT))); end do
          err = MAX(err, a - ub)
          gap = MAX(gap, ub - a - SQRT(SUM(k**2)) * 0.125_RK * (w / N_POINT)**2)
          k2 = [rnd(), rnd()]
          sub = MAX(sub, DOT_PRODUCT(m, k2) - so2_cs_upper(node%arc, k2))
        end do
      end do
    end do
    call u%assert_true(err <= TOL, 'not smaller than the values on the arc')
    call u%assert_true(gap <= TOL, 'exact')
    call u%assert_true(v <= TOL, 'argmax gives the same value')
    call u%assert_true(sub <= TOL, 'subgradient')
    ! Both ends of a half of the circle give the same value
    call u%assert_true(ABS(so2_cs_upper(so2_cs_half(.true.), [RZERO, -RONE])) <= TOL, 'half, opposite')
    call u%assert_true(ABS(so2_cs_upper(so2_cs_half(.false.), [RZERO, -RONE]) - RONE) <= TOL, 'half, inside')
    call so2_cs_argmax(node%arc, [RZERO, RZERO], ub, m)
    call u%assert_true(.not. ABS(ub) > RZERO .and. ABS(SUM(m**2) - RONE) <= TOL, 'zero')
  end subroutine test_upper

  !| Maximize \( \sum_j \max_i \mathbf{k}_{ij} \cdot \mathbf{q} \), and compare with the dense points.
  !
  !  The upper bound of a node is the sum of those of the terms.
  subroutine test_search()
    integer(IK), parameter :: M = 4_IK, N = 5_IK, N_POINT = 20000_IK
    real(RK), parameter :: EPS = MERGE(1.0E-4_RK, 1.0E-5_RK, EPSILON(RONE) > 1.0E-10_RK)
    type(so2_dfs_node) :: node, child
    real(RK) :: k(2, M, N), W(SO2_DFS_LEVEL_SIZE, SO2_DFS_MAX_LEVEL), ub(SO2_DFS_N_BRANCH), best, ref, last
    integer(IK) :: S(SO2_DFS_S_SIZE), t, i, j, ic, n_node
    logical :: ok, full, ordered
    ok = .true.; full = .false.; ordered = .true.
    do t = 1, 20
      do j = 1, N; do i = 1, M; k(:, i, j) = [rnd(), rnd()]; end do; end do
      ref = -RHUGE
      do i = 1, N_POINT; ref = MAX(ref, func(k, unit(2.0_RK * PI * i / N_POINT))); end do
      call so2_dfs_init(W, S)
      call u%assert_true(so2_dfs_upperbound(W, S) >= RHUGE, 'before the search')
      best = -RHUGE; n_node = 0; last = RHUGE
      do
        call so2_dfs_top(best + EPS, W, S, node, ic)
        if (so2_dfs_is_empty(S)) exit
        call so2_dfs_visit(ic, W, S)
        full = full .or. so2_dfs_is_full(S)
        if (full .or. n_node > 10000) exit
        n_node = n_node + 1
        do i = 1, SO2_DFS_N_BRANCH
          child = so2_dfs_child(node, i)
          best = MAX(best, func(k, child%center))
          ub(i) = RZERO
          do j = 1, N
            ub(i) = ub(i) + MAXVAL([(so2_cs_upper(child%arc, k(:, ic, j)), ic=1, M)])
          end do
        end do
        call so2_dfs_push(node, ub, W, S)
        ordered = ordered .and. so2_dfs_upperbound(W, S) <= last
        last = so2_dfs_upperbound(W, S)
      end do
      ok = ok .and. so2_dfs_is_empty(S) .and. best >= ref - 2.0_RK * EPS .and. best <= ref + 2.0E-4_RK
    end do
    call u%assert_true(ok, 'maximum')
    call u%assert_false(full, 'the stack is not full')
    call u%assert_true(ordered, 'the upper bound does not increase')
  end subroutine test_search

  !| Function to be maximized.
  pure function func(k, q) result(res)
    real(RK), intent(in) :: k(:, :, :)
    !! \( \mathbf{k}_{ij} \).
    real(RK), intent(in) :: q(2)
    !! Rotation.
    real(RK) :: res
    !! Value.
    integer(IK) :: j
    res = RZERO
    do j = 1, SIZE(k, 3); res = res + MAXVAL(MATMUL(q, k(:, :, j))); end do
  end function func

  !| Visit the nodes without pruning.
  subroutine test_full()
    type(so2_dfs_node) :: node
    real(RK) :: W(SO2_DFS_LEVEL_SIZE, SO2_DFS_MAX_LEVEL)
    integer(IK) :: S(SO2_DFS_S_SIZE), ic, n_node
    call so2_dfs_init(W, S)
    n_node = 0
    do
      call so2_dfs_top(RZERO, W, S, node, ic)
      call so2_dfs_visit(ic, W, S)
      if (so2_dfs_is_full(S) .or. n_node > 1000) exit
      n_node = n_node + 1
      call so2_dfs_push(node, [RONE, RONE], W, S)
    end do
    call u%assert_equal(SO2_DFS_MAX_LEVEL - 1_IK, n_node, 'number of the divided nodes')
    call u%assert_equal(SO2_DFS_MAX_LEVEL, so2_dfs_level(S), 'level')
    call so2_dfs_top(RONE, W, S, node, ic)
    call u%assert_true(so2_dfs_is_empty(S), 'pruned')
  end subroutine test_full

end program test_so2_dfs
