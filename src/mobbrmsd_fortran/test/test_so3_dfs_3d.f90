!| Unit tests for `mod_so3_dfs`.
!
!  See `mod_so3_dfs` for the tree of the regions and the layout of the stack.
!  The molecules are not used. The upper bounds for the stack are artificial numbers.
!
!  1. The root has 16 children, two for each combination of the signs.
!  2. The children cover the parent without overlaps. This is checked at random quaternions and depths.
!  3. `so3_dfs_top` returns the children in descending order of the upper bound, and prunes the others.
!     `so3_dfs_upperbound` is the largest one of those that have not been visited.
!  4. The nodes returned by the stack are identical to those obtained by `so3_dfs_child` directly.
!  5. The nodes are visited in the same order as by a recursive search, while the threshold is changing.
!     The order is the same if the search is resumed from the copies of the stack at every node.
!  6. The stack can be filled up to `SO3_DFS_MAX_LEVEL` without accessing the outside.
!  7. The center of a node is a unit quaternion in the region, and any quaternion \( \mathbf{q} \)
!     in the region is not farther from it than the radius.
!  8. The cone of a node gives the upper bound \( u(K) \ge \mathbf{q}^\top K \mathbf{q} \) for random
!     matrices, including those of rank 1 whose maximum is at \( \mathbf{q} \). The middle of the outer
!     surface, \( \theta = \theta_2 \), is also checked with the matrices for which the value is positive
!     only around there. \( u(I) = 1 \) for the identity matrix.
!  9. The radius and the error of the bound decrease in proportion to the width of the region.
! 10. The tests 7 and 8 for the quaternions on the boundaries, i.e. the identity, half turns and those
!     with zeros.
! 11. The region that is too large is reported by `has_cone`.
!
program test_so3_dfs
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_so3_cs, only: ang_to_S, so3_cs_upper
  use mod_so3_dfs
  use mod_unittest
  implicit none
  integer, parameter :: LK = SELECTED_INT_KIND(18)
  !! Kind of the integers of the random number generator.
  integer(IK), parameter :: W_SIZE = SO3_DFS_LEVEL_SIZE * SO3_DFS_MAX_LEVEL
  !! Number of the elements of the real stack.
  integer(IK), parameter :: MAX_DEPTH = 10_IK
  !! Maximum number of the divisions for the tests of the cones.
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

  call u%init('so3_dfs: cones of random regions')
  call test_cone()

  call u%init('so3_dfs: cones of regions on the boundaries')
  call test_cone_boundary()

  call u%init('so3_dfs: too large region')
  call test_too_large()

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
    call u%assert_true(so3_dfs_upperbound(W, S) == RHUGE, 'upper bound of the root')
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
      call u%assert_true(so3_dfs_upperbound(W, S) == ub(expected(i)), 'largest upper bound')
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
    call u%assert_true(so3_dfs_upperbound(W, S) == -RHUGE, 'upper bound of the empty stack')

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
      call u%assert_true(so3_dfs_upperbound(W, S) == RONE, 'largest upper bound of all the levels')
      W(17) = 3.0_RK   ! an element of the first level
      call u%assert_true(so3_dfs_upperbound(W, S) == 3.0_RK, 'the first level is included')
      W(17) = -RHUGE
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

  !---------------------------------------------------------------------
  ! Cone of a node
  !---------------------------------------------------------------------

  !| Random unit quaternion, uniformly distributed, whose scalar part is not negative.
  function rnd_quat() result(res)
    real(RK) :: res(4)
    !! Unit quaternion.
    integer(IK) :: i
    do
      do i = 1, 4; res(i) = rnd(); end do
      if (SUM(res**2) <= RONE .and. SUM(res**2) > 0.01_RK) exit
    end do
    res = res / SQRT(SUM(res**2))
    if (res(1) < RZERO) res = -res
  end function rnd_quat

  !| Value of \( \mathbf{q}^\top K \mathbf{q} \).
  function quad(q, K) result(res)
    real(RK), intent(in) :: q(4)
    !! Quaternion.
    real(RK), intent(in) :: K(10)
    !! Packed symmetric matrix.
    real(RK) :: res
    !! Value.
    res = DOT_PRODUCT(q, MATMUL(unpack_sym(K), q))
  end function quad

  !| Full matrix of a packed symmetric matrix.
  function unpack_sym(K) result(res)
    real(RK), intent(in) :: K(10)
    !! Packed symmetric matrix.
    real(RK) :: res(4, 4)
    !! Full matrix.
    integer(IK) :: i, j, l
    l = 0
    do i = 1, 4
      do j = i, 4
        l = l + 1
        res(i, j) = K(l); res(j, i) = K(l)
      end do
    end do
  end function unpack_sym

  !| Return the node that contains a quaternion.
  function region_of(q, depth) result(res)
    real(RK), intent(in) :: q(4)
    !! Unit quaternion whose scalar part is not negative.
    integer(IK), intent(in) :: depth
    !! Number of the divisions from the root.
    type(so3_dfs_node) :: res
    !! Node. It is the root if no child contains `q`, which is a failure.
    type(so3_dfs_node) :: child
    integer(IK) :: i, ic
    res = so3_dfs_root()
    do i = 1, depth
      do ic = 1, SO3_DFS_N_BRANCH
        child = so3_dfs_child(res, ic)
        if (.not. so3_dfs_has_interior(child)) cycle
        if (contains_quat(child, q, -8.0_RK * EPSILON(RONE))) exit
      end do
      if (ic > SO3_DFS_N_BRANCH) then
        res = so3_dfs_root(); return
      end if
      res = child
    end do
  end function region_of

  !| Check a region that contains `q`, and return its radius and the largest error of the bound.
  subroutine check_region(q, depth, ok, is_valid, radius, gap)
    real(RK), intent(in) :: q(4)
    !! Unit quaternion whose scalar part is not negative.
    integer(IK), intent(in) :: depth
    !! Number of the divisions, 1 or more.
    logical, intent(inout) :: ok(5)
    !! Results. They are set to false if the check fails.
    logical, intent(out) :: is_valid
    !! True if the bound is available.
    real(RK), intent(out) :: radius
    !! Size of the cone.
    real(RK), intent(out) :: gap
    !! Largest \( ( u(K) - \mathbf{q}^\top K \mathbf{q} ) / \lVert K \rVert \).
    type(so3_dfs_node) :: node
    real(RK), parameter :: TOL = 64.0_RK * EPSILON(RONE)
    real(RK) :: K(10), p(4), c(4), h(4), x, v, nrm
    integer(IK) :: i, j
    real(RK), parameter :: EYE(10) = [RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RONE, RZERO, RONE]
    node = region_of(q, depth)
    ok(1) = ok(1) .and. contains_quat(node, q, -TOL)
    ok(2) = ok(2) .and. ABS(SUM(node%center**2) - RONE) <= TOL .and. contains_quat(node, node%center, -TOL)
    is_valid = node%has_cone
    radius = RZERO; gap = RZERO
    if (.not. is_valid) return
    radius = node%radius
    ok(3) = ok(3) .and. SQRT(SUM((q - node%center)**2)) <= radius + TOL
    ok(4) = ok(4) .and. ABS(so3_cs_upper(node%n_gen, node%gen, node%dinv, EYE) - RONE) <= TOL
    p(1) = node%rad(4)
    p(2:4) = node%rad(3) * node%center(2:4) / SQRT(SUM(node%center(2:4)**2))
    ! (h.q)(c.q) is positive only on the outer side of the plane h, which cuts off p from the region.
    ! The plane is close to p for large i.
    c = node%center
    do i = 0, 12
      h(1) = -node%rad(3) * (RONE - 0.5_RK**i)
      h(2:4) = node%rad(4) * p(2:4) / node%rad(3)
      K = 0.5_RK * [2 * h(1) * c(1), h(1) * c(2) + h(2) * c(1), h(1) * c(3) + h(3) * c(1), &
                    h(1) * c(4) + h(4) * c(1), 2 * h(2) * c(2), h(2) * c(3) + h(3) * c(2), &
                    h(2) * c(4) + h(4) * c(2), 2 * h(3) * c(3), h(3) * c(4) + h(4) * c(3), 2 * h(4) * c(4)]
      ok(5) = ok(5) .and. so3_cs_upper(node%n_gen, node%gen, node%dinv, K) >= quad(p, K) - TOL
    end do
    do i = 1, 5
      if (i == 1) then   ! the maximum is 1 at q
        K = [q(1)**2, q(1) * q(2), q(1) * q(3), q(1) * q(4), q(2)**2, q(2) * q(3), q(2) * q(4), &
             q(3)**2, q(3) * q(4), q(4)**2]
      else
        do j = 1, 10; K(j) = rnd(); end do
      end if
      nrm = SQRT(SUM(unpack_sym(K)**2))
      v = quad(q, K)
      x = so3_cs_upper(node%n_gen, node%gen, node%dinv, K)
      ok(5) = ok(5) .and. x >= v - TOL * nrm
      gap = MAX(gap, (x - v) / nrm)
    end do
  end subroutine check_region

  !| Regions around random quaternions.
  subroutine test_cone()
    integer(IK), parameter :: N = 300_IK
    real(RK) :: q(4), r, g, r_max, g_max, w
    integer(IK) :: depth, i, n_valid
    logical :: ok(5), is_valid
    character(2) :: c
    do depth = 1, MAX_DEPTH
      write (c, '(I2)') depth
      ok = .true.; r_max = RZERO; g_max = RZERO; n_valid = 0
      do i = 1, N
        q = rnd_quat()
        call check_region(q, depth, ok, is_valid, r, g)
        if (.not. is_valid) cycle
        n_valid = n_valid + 1
        r_max = MAX(r_max, r); g_max = MAX(g_max, g)
      end do
      call u%assert_true(ok(1), 'depth '//c//', region contains q')
      call u%assert_true(ok(2), 'depth '//c//', center is in the region')
      call u%assert_true(ok(3), 'depth '//c//', radius')
      call u%assert_true(ok(4), 'depth '//c//', u(I) = 1')
      call u%assert_true(ok(5), 'depth '//c//', u(K) >= q^T K q')
      if (depth < 4) cycle
      w = 0.5_RK**(depth - 1)   ! width of the intervals of the ratios relative to the whole range
      call u%assert_equal(N, n_valid, 'depth '//c//', bound is available')
      call u%assert_true(r_max <= 2.0_RK * w, 'depth '//c//', radius is proportional to the width')
      call u%assert_true(g_max <= 4.0_RK * w, 'depth '//c//', error is proportional to the width')
      print '(a,i3,2f10.4)', '# depth, radius / width, error / width', depth, r_max / w, g_max / w
    end do
  end subroutine test_cone

  !| Regions that touch the boundaries of the whole set.
  subroutine test_cone_boundary()
    real(RK) :: q(4), r, g
    integer(IK) :: depth, i
    logical :: ok(5), is_valid
    ok = .true.
    do depth = 1, MAX_DEPTH
      do i = 0, 15
        if (i == 0) cycle   ! all the elements are zero
        q = MERGE([RONE, -RONE, RONE, -RONE], [RZERO, RZERO, RZERO, RZERO], &
                  [BTEST(i, 0), BTEST(i, 1), BTEST(i, 2), BTEST(i, 3)])
        q = q / SQRT(SUM(q**2))
        call check_region(q, depth, ok, is_valid, r, g)
        if (depth >= 4) call u%assert_true(is_valid, 'bound is available')
      end do
    end do
    call u%assert_true(ok(1), 'region contains q')
    call u%assert_true(ok(2), 'center is in the region')
    call u%assert_true(ok(3), 'radius')
    call u%assert_true(ok(4), 'u(I) = 1')
    call u%assert_true(ok(5), 'u(K) >= q^T K q')
  end subroutine test_cone_boundary

  !| The cone is not available for an octant with the half turns, where some generators are
  !  orthogonal to each other.
  subroutine test_too_large()
    type(so3_dfs_node) :: node
    node = so3_dfs_root()
    call u%assert_false(node%has_cone, 'root')
    node = region_of([RZERO, SQRT(RONE / 3.0_RK), SQRT(RONE / 3.0_RK), SQRT(RONE / 3.0_RK)], 1_IK)
    call u%assert_false(node%is_root, 'octant')
    call u%assert_false(node%has_cone, 'octant, not available')
    call u%assert_true(ABS(SUM(node%center**2) - RONE) < 64.0_RK * EPSILON(RONE), 'octant, center')
  end subroutine test_too_large

end program test_so3_dfs
