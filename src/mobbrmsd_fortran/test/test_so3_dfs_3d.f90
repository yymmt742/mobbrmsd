!| Unit tests for `mod_so3_dfs`.
!
!  See `mod_so3_dfs` for the tree of the regions and the layout of the stack.
!  The upper bounds are artificial numbers. Neither the molecules nor the constraint sets are used.
!
!  1. The root has 16 children, two for each combination of the signs.
!  2. The children cover the parent without overlaps. This is checked at random quaternions and depths.
!  3. `so3_dfs_top` returns the children in descending order of the upper bound, and prunes the others.
!  4. The nodes returned by the stack are identical to those obtained by `so3_dfs_child` directly.
!  5. The nodes are visited in the same order as by a recursive search, while the threshold is changing.
!     The order is the same if the search is resumed from the copies of the stack at every node.
!  6. The stack can be filled up to `SO3_DFS_MAX_LEVEL` without accessing the outside.
!
program test_so3_dfs
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_so3_axis, only: ang_to_S
  use mod_so3_dfs
  use mod_unittest
  implicit none
  integer, parameter :: LK = SELECTED_INT_KIND(18)
  !! Kind of the integers of the random number generator.
  integer(IK), parameter :: W_SIZE = SO3_DFS_LEVEL_SIZE * SO3_DFS_MAX_LEVEL
  !! Number of the elements of the real stack.
  integer(IK), parameter :: MAX_VISIT = 100000_IK
  !! Maximum number of the nodes to be recorded.

  type(unittest) :: u
  !! Test manager.
  integer(LK) :: seed = 20270102_LK
  !! State of the random number generator.
  integer(IK) :: n_visit
  !! Number of the nodes visited by `visit_recursive`.
  real(RK) :: visited(MAX_VISIT)
  !! Upper bounds of the nodes visited by `visit_recursive`.

  call u%init('so3_dfs: children of the root')
  call test_root()

  call u%init('so3_dfs: children cover the parent')
  call test_cover()

  call u%init('so3_dfs: order and pruning')
  call test_order()

  call u%init('so3_dfs: regions restored from the stack')
  call test_restore()

  call u%init('so3_dfs: vs recursive search')
  call test_recursive()

  call u%init('so3_dfs: full stack')
  call test_full()

  call u%finish_and_terminate()

contains

  !---------------------------------------------------------------------
  ! Helpers
  !---------------------------------------------------------------------

  !| Random number uniformly distributed between -1 and 1, by the Park-Miller generator.
  function rnd() result(res)
    real(RK) :: res
    !! Random number.
    seed = MODULO(seed * 48271_LK, 2147483647_LK)
    res = REAL(2.0D0 * REAL(seed, KIND(0.0D0)) / 2147483647.0D0 - 1.0D0, RK)
  end function rnd

  !| True if a quaternion satisfies all the constraints of a node with a margin.
  function contains_quat(node, q, margin) result(res)
    type(so3_dfs_node), intent(in) :: node
    !! Node, not the root.
    real(RK), intent(in) :: q(4)
    !! Unit quaternion whose scalar part is not negative.
    real(RK), intent(in) :: margin
    !! Margin. The region is extended if this is negative.
    logical :: res
    !! True if `q` is in the region.
    real(RK) :: h(4, 6), s
    call ang_to_S(node%ang, node%oct, h(:, 1), h(:, 2), h(:, 3), h(:, 4), h(:, 5), h(:, 6))
    s = SQRT(SUM(q(2:4)**2))
    res = ALL(MATMUL(q, h) >= margin) .and. ALL(node%oct * q(2:4) >= margin) .and. &
          s >= node%rad(1) + margin .and. s <= node%rad(3) - margin
  end function contains_quat

  !| True if all the elements of two nodes are identical.
  function is_same(a, b) result(res)
    type(so3_dfs_node), intent(in) :: a
    !! Node.
    type(so3_dfs_node), intent(in) :: b
    !! Node.
    logical :: res
    !! True if they are the same.
    res = (a%is_root .eqv. b%is_root) .and. a%ub == b%ub .and. ALL(a%oct == b%oct) .and. &
          ALL(a%ang == b%ang) .and. ALL(a%rad == b%rad)
  end function is_same

  !| Artificial upper bounds of the children, determined by that of the parent.
  !
  !  They are smaller than that of the parent by pseudorandom numbers between 0 and 1.
  function child_bounds(node) result(res)
    type(so3_dfs_node), intent(in) :: node
    !! Parent.
    real(RK) :: res(SO3_DFS_N_BRANCH)
    !! Upper bounds.
    real(RK) :: x
    integer(IK) :: i
    x = MIN(node%ub, RONE)
    do i = 1, SO3_DFS_N_BRANCH
      res(i) = -RHUGE
      if (.not. so3_dfs_has_interior(so3_dfs_child(node, i))) cycle
      res(i) = x - MODULO(ABS(SIN(37.7_RK * x + 12.9898_RK * i)) * 437.5_RK, RONE)
    end do
  end function child_bounds

  !| Threshold that increases with the number of the visited nodes.
  function threshold(n) result(res)
    integer(IK), intent(in) :: n
    !! Number of the visited nodes.
    real(RK) :: res
    !! Threshold.
    res = 0.5_RK + 1.0E-4_RK * n
  end function threshold

  !| Visit a node and its descendants in descending order of the upper bound.
  recursive subroutine visit_recursive(node)
    type(so3_dfs_node), intent(in) :: node
    !! Node that is not pruned.
    type(so3_dfs_node) :: child
    real(RK) :: ub(SO3_DFS_N_BRANCH)
    integer(IK) :: i, ic
    n_visit = n_visit + 1
    visited(n_visit) = node%ub
    ub = child_bounds(node)
    do i = 1, SO3_DFS_N_BRANCH
      ic = MAXLOC(ub, dim=1)
      if (ub(ic) <= threshold(n_visit)) return
      child = so3_dfs_child(node, ic)
      child%ub = ub(ic)
      ub(ic) = -RHUGE
      call visit_recursive(child)
    end do
  end subroutine visit_recursive

  !---------------------------------------------------------------------
  ! Nodes
  !---------------------------------------------------------------------

  !| Signs, intervals and interiors of the children of the root.
  subroutine test_root()
    type(so3_dfs_node) :: root, child(SO3_DFS_N_BRANCH)
    integer(IK) :: i, j, n_lower
    root = so3_dfs_root()
    call u%assert_true(root%is_root, 'is_root')
    do i = 1, SO3_DFS_N_BRANCH
      child(i) = so3_dfs_child(root, i)
      call u%assert_false(child(i)%is_root, 'child is not the root')
      call u%assert_true(so3_dfs_has_interior(child(i)), 'child has interior')
      call u%assert_true(ALL(child(i)%ang == root%ang), 'all the ratios')
    end do
    do i = 0, 7
      n_lower = 0
      do j = 1, SO3_DFS_N_BRANCH
        if (ANY(child(j)%oct /= MERGE(-1_IK, 1_IK, [BTEST(i, 0), BTEST(i, 1), BTEST(i, 2)]))) cycle
        n_lower = n_lower + MERGE(1_IK, 10_IK, child(j)%rad(1) == root%rad(1))
      end do
      call u%assert_equal(11_IK, n_lower, 'lower and upper half of the rotation angle for each sign')
    end do
  end subroutine test_root

  !| Follow the child that contains a random quaternion.
  !
  !  At each depth, at least one child with interior contains it within the rounding errors,
  !  and not more than one contains it with a margin.
  subroutine test_cover()
    real(RK), parameter :: MARGIN = 64.0_RK * EPSILON(RONE)
    integer(IK), parameter :: N = 1000_IK, MAX_DEPTH = 8_IK
    type(so3_dfs_node) :: node, child, next
    real(RK) :: q(4)
    integer(IK) :: i, ic, depth, n_in, n_out
    logical :: is_covered, is_disjoint
    is_covered = .true.; is_disjoint = .true.
    do i = 1, N
      do
        do ic = 1, 4; q(ic) = rnd(); end do
        if (SUM(q**2) <= RONE .and. SUM(q**2) > 0.01_RK) exit
      end do
      q(1) = ABS(q(1))
      if (MODULO(i, 10_IK) == 0) q(MODULO(i / 10_IK, 4_IK) + 1) = RZERO   ! on a boundary
      q = q / SQRT(SUM(q**2))
      node = so3_dfs_root()
      do depth = 1, MAX_DEPTH
        n_out = 0; n_in = 0
        do ic = 1, SO3_DFS_N_BRANCH
          child = so3_dfs_child(node, ic)
          if (.not. so3_dfs_has_interior(child)) cycle
          if (contains_quat(child, q, MARGIN)) n_in = n_in + 1
          if (.not. contains_quat(child, q, -MARGIN)) cycle
          n_out = n_out + 1
          next = child
        end do
        is_covered = is_covered .and. n_out >= 1
        is_disjoint = is_disjoint .and. n_in <= 1
        if (n_out == 0) exit
        node = next
      end do
    end do
    call u%assert_true(is_covered, 'every quaternion is in a child')
    call u%assert_true(is_disjoint, 'no quaternion is inside two children')
  end subroutine test_cover

  !---------------------------------------------------------------------
  ! Stack
  !---------------------------------------------------------------------

  !| Order of the children, ties, pruning, and the end of the search.
  subroutine test_order()
    real(RK) :: W(W_SIZE), ub(SO3_DFS_N_BRANCH)
    integer(IK) :: S(SO3_DFS_S_SIZE), ic, i
    integer(IK), parameter :: expected(4) = [5_IK, 9_IK, 2_IK, 16_IK]
    type(so3_dfs_node) :: node

    call so3_dfs_init(W, S)
    call u%assert_false(so3_dfs_is_empty(S), 'the root is in the stack')
    call so3_dfs_top(100.0_RK, W, S, node, ic)
    call u%assert_true(node%is_root, 'the root is the first')
    call u%assert_equal(1_IK, so3_dfs_level(S), 'level of the root')
    call so3_dfs_visit(ic, W, S)

    ub = RONE
    ub(5) = 9.0_RK; ub(9) = 7.0_RK; ub(2) = 7.0_RK; ub(16) = 5.0_RK
    ub(1) = 3.0_RK   ! equal to the threshold
    call so3_dfs_push(node, ub, W, S)
    do i = 1, 4
      call so3_dfs_top(3.0_RK, W, S, node, ic)
      call u%assert_equal(expected(i), ic, 'descending order, the last one of a tie is the first')
      call u%assert_true(node%ub == ub(ic), 'upper bound')
      call u%assert_equal(2_IK, so3_dfs_level(S), 'level of the children of the root')
      call so3_dfs_top(3.0_RK, W, S, node, ic)
      call u%assert_equal(expected(i), ic, 'the same node until it is visited')
      call so3_dfs_visit(ic, W, S)
    end do
    call so3_dfs_top(3.0_RK, W, S, node, ic)
    call u%assert_true(so3_dfs_is_empty(S), 'the rest is pruned, and the root is not visited again')
    call so3_dfs_top(3.0_RK, W, S, node, ic)
    call u%assert_true(so3_dfs_is_empty(S), 'still empty')

    ! Children without interior are never returned
    call so3_dfs_init(W, S)
    call so3_dfs_top(-RHUGE, W, S, node, ic)
    call so3_dfs_visit(ic, W, S)
    ub = -RHUGE
    call so3_dfs_push(node, ub, W, S)
    call so3_dfs_top(-RHUGE, W, S, node, ic)
    call u%assert_true(so3_dfs_is_empty(S), 'skipped children')
  end subroutine test_order

  !| Two children are visited for each level. The second ones are returned after the levels below them have
  !  been removed.
  subroutine test_restore()
    integer(IK), parameter :: N = 12_IK
    real(RK) :: W(W_SIZE), ub(SO3_DFS_N_BRANCH)
    integer(IK) :: S(SO3_DFS_S_SIZE), ic, i, j, first, second
    type(so3_dfs_node) :: node, next, ref(N)
    do j = 1, 10
      call so3_dfs_init(W, S)
      call so3_dfs_top(RZERO, W, S, node, ic)
      do i = 1, N
        call so3_dfs_visit(ic, W, S)
        first = INT(8.0_RK * (rnd() + RONE), IK)
        second = MODULO(first + 1 + INT(7.0_RK * (rnd() + RONE), IK), SO3_DFS_N_BRANCH) + 1
        first = first + 1
        if (first == second) second = MODULO(second, SO3_DFS_N_BRANCH) + 1
        ub = RZERO; ub(first) = 2.0_RK; ub(second) = RONE
        ref(i) = so3_dfs_child(node, second); ref(i)%ub = RONE
        next = so3_dfs_child(node, first); next%ub = 2.0_RK
        call so3_dfs_push(node, ub, W, S)
        call so3_dfs_top(RZERO, W, S, node, ic)
        call u%assert_true(ic == first .and. is_same(node, next), 'child of the last node')
      end do
      call so3_dfs_visit(ic, W, S)
      do i = N, 1, -1
        call so3_dfs_top(RZERO, W, S, node, ic)
        call u%assert_true(is_same(node, ref(i)), 'sibling')
        call so3_dfs_visit(ic, W, S)
      end do
      call so3_dfs_top(RZERO, W, S, node, ic)
      call u%assert_true(so3_dfs_is_empty(S), 'empty')
    end do
  end subroutine test_restore

  !| The order of the nodes against the recursive search.
  subroutine test_recursive()
    real(RK) :: W(W_SIZE), W_copy(W_SIZE)
    integer(IK) :: S(SO3_DFS_S_SIZE), S_copy(SO3_DFS_S_SIZE), ic, n
    type(so3_dfs_node) :: node
    logical :: ok
    n_visit = 0
    call visit_recursive(so3_dfs_root())
    print '(a,i8)', '# number of the nodes', n_visit
    call u%assert_true(n_visit > 100, 'enough nodes')

    n = 0; ok = .true.
    call so3_dfs_init(W, S)
    do
      call so3_dfs_top(threshold(n), W, S, node, ic)
      if (so3_dfs_is_empty(S)) exit
      call so3_dfs_visit(ic, W, S)
      n = n + 1
      if (n > n_visit) exit
      ok = ok .and. node%ub == visited(n)
      call so3_dfs_push(node, child_bounds(node), W, S)
      ! Destroy the stack, and resume from the copies
      W_copy = W; S_copy = S
      W = -99.0_RK; S = -99_IK
      W = W_copy; S = S_copy
    end do
    call u%assert_equal(n_visit, n, 'number of the nodes')
    call u%assert_true(ok, 'order of the nodes')
  end subroutine test_recursive

  !| The first child is divided until the stack is full.
  subroutine test_full()
    real(RK) :: W(W_SIZE + 1), ub(SO3_DFS_N_BRANCH)
    integer(IK) :: S(SO3_DFS_S_SIZE + 1), ic, n
    type(so3_dfs_node) :: node
    W = -99.0_RK; S = -99_IK
    ub = RONE
    call so3_dfs_init(W, S)
    n = 0
    do
      call so3_dfs_top(RZERO, W, S, node, ic)
      call so3_dfs_visit(ic, W, S)
      if (so3_dfs_is_full(S)) exit
      call so3_dfs_push(node, ub, W, S)
      n = n + 1
      if (n > SO3_DFS_MAX_LEVEL) exit
    end do
    call u%assert_equal(SO3_DFS_MAX_LEVEL - 1_IK, n, 'number of the levels')
    ! All the other children are left in each level
    n = 0
    do
      call so3_dfs_top(RZERO, W, S, node, ic)
      if (so3_dfs_is_empty(S)) exit
      call so3_dfs_visit(ic, W, S)
      n = n + 1
      if (n > W_SIZE) exit
    end do
    call u%assert_equal((SO3_DFS_MAX_LEVEL - 1_IK) * (SO3_DFS_N_BRANCH - 1_IK), n, 'number of the rest')
    call u%assert_true(W(W_SIZE + 1) == -99.0_RK .and. S(SO3_DFS_S_SIZE + 1) == -99_IK, 'outside is not accessed')
  end subroutine test_full

end program test_so3_dfs
