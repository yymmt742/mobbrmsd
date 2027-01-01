!| Nodes and stack of the depth-first search (DFS) over SO(3).
!
!  The set of the rotations is divided recursively into 16 regions. This module provides the tree of the
!  regions and the stack for visiting it. The bounds are supplied by the caller,
!  so it knows nothing about the function to be maximized.
!
!### Tree
!
!  - The root, `so3_dfs_root`, is the whole set of the rotations.
!  - A child, `so3_dfs_child`, is given by bisecting the three halfplane intervals and the radial interval.
!    The region is represented by `ang`, `rad` and `oct` of `mod_so3_cs`.
!  - Some of the children have no interior, and can be skipped. See `so3_dfs_has_interior`.
!
!### Region of a node
!
!  With the signs \( o_k \) and \( (a, b, c) = (o_1 q_2, o_2 q_3, o_3 q_4) \), the region is
!
!  \[ \mathcal{C} = \left\{ \mathbf{q} \in S^3 \; \middle| \; a, b, c \ge 0, \;
!     \frac{a}{b} \in [l_1, h_1], \; \frac{a}{c} \in [l_2, h_2], \;
!     \frac{b}{c} \in [l_3, h_3], \; \theta \in [\theta_1, \theta_2] \right\} \]
!
!  where \( \theta \) is the rotation angle. A node, `so3_dfs_node`, has its region and the quantities
!  derived from it: a unit quaternion at the center, and the generators of a convex cone that covers the
!  region. `so3_dfs_child` computes them once when it makes a node, and the caller uses them for
!  the upper bounds of quadratic forms on the region as follows. See `mod_so3_cs` for the bound \( u(K) \).
!
!```fortran
!if (node%has_cone) u = so3_cs_upper(node%n_gen, node%gen, node%dinv, K)
!```
!
!  If `has_cone` is false, the region is too large for the bound.
!  Use the largest eigenvalue of \( K \) instead.
!  The error \( u(K) - \mathbf{q}^\top K \mathbf{q} \) for \( \mathbf{q} \in \mathcal{C} \) decreases in
!  proportion to the size of the region, `radius`.
!
!### Usage
!
!  The maximum is searched for as follows, where `best` is the best value found so far.
!
!```fortran
!call so3_dfs_init(W, S)
!do
!  call so3_dfs_top(best, W, S, node, ic) ! the next node with ub > best
!  if (so3_dfs_is_empty(S)) exit
!  call so3_dfs_visit(ic, W, S)
!  if (so3_dfs_is_full(S)) cycle          ! the proof is incomplete
!  do i = 1, SO3_DFS_N_BRANCH
!    ub(i) = -RHUGE
!    child = so3_dfs_child(node, i)
!    if (so3_dfs_has_interior(child)) ub(i) = ...
!  end do
!  call so3_dfs_push(node, ub, W, S)
!end do
!```
!
!  `W` and `S` have the whole state of the search. It can be stopped at any iteration,
!  and resumed with them or with their copies.
!
!### Stack
!
!  The stack has a fixed size. It has a level for each divided node on the path from the root to the
!  current node. A level has the region of the divided node and the upper bounds of its 16 children,
!  `SO3_DFS_LEVEL_SIZE` = 32 elements. The regions of the children and the derived quantities are not kept,
!  because they are determined by the region of the parent and the index of the child.
!  The first level is an exception, and has the root as its only child.
!
!  The number of the levels is `SO3_DFS_MAX_LEVEL` = `DIGITS(1.0_RK) + 1`, i.e. 54 in double precision and
!  25 in single precision. The widths of the intervals are halved by each division,
!  so those of the last level are comparable to the machine epsilon.
!  A node should be pruned far before that, because the difference of its bounds is then below the tolerance.
!
!### Layout of the real stack `W`
!
!  `W(SO3_DFS_LEVEL_SIZE, SO3_DFS_MAX_LEVEL)` has a level in each column.
!
!  | Row            | Content                                                                       |
!  | :------------- | :---------------------------------------------------------------------------- |
!  | 1 to 12        | Intervals of the ratios of the divided node, `ang`                            |
!  | 13 to 16       | Interval of its rotation angle, `rad`                                         |
!  | 17 to 32       | Upper bounds of its children. `-RHUGE` if visited or without interior         |
!
!### Layout of the integer stack `S`
!
!  | Element        | Content                                                                       |
!  | :------------- | :---------------------------------------------------------------------------- |
!  | 1              | Number of the levels, 0 if the search is finished                             |
!  | 2 to 4         | Signs of \( q_2, q_3, q_4 \), `oct`, common to the third and later levels      |
!
module mod_so3_dfs
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_so3_cs, only: s_init, s_bisect, ang_has_interior, ang_rays, rad_midpoint, SO3_CS_MAX_RAY, SO3_CS_MAX_GEN
  implicit none
  private
  public :: so3_dfs_node
  public :: so3_dfs_root
  public :: so3_dfs_child
  public :: so3_dfs_has_interior
  public :: so3_dfs_init
  public :: so3_dfs_top
  public :: so3_dfs_visit
  public :: so3_dfs_push
  public :: so3_dfs_level
  public :: so3_dfs_upperbound
  public :: so3_dfs_is_empty
  public :: so3_dfs_is_full
  public :: SO3_DFS_N_BRANCH
  public :: SO3_DFS_LEVEL_SIZE
  public :: SO3_DFS_MAX_LEVEL
  public :: SO3_DFS_S_SIZE

  integer(IK), parameter :: SO3_DFS_N_BRANCH = 16_IK
  !! Number of the children of a node, including those without interior.
  integer(IK), parameter :: L_UB = 16_IK
  !! Number of the elements before the upper bounds in a level, those of `ang` and `rad`.
  integer(IK), parameter :: SO3_DFS_LEVEL_SIZE = L_UB + SO3_DFS_N_BRANCH
  !! Number of the elements of a level of the stack.
  integer(IK), parameter :: SO3_DFS_MAX_LEVEL = DIGITS(RONE) + 1_IK
  !! Maximum number of the levels of the stack. See the module description.
  integer(IK), parameter :: SO3_DFS_S_SIZE = 4_IK
  !! Number of the elements of the integer stack.

  !| Node of the search, i.e. a region of the rotations.
  !
  !  The components after `rad` are derived from the region by `so3_dfs_child`.
  !  They are not available for the root and the nodes without interior.
  type so3_dfs_node
    logical :: is_root = .false.
    !! True if the node is the root, where the signs are not determined yet.
    real(RK) :: ub = RHUGE
    !! Upper bound of the function in the region.
    integer(IK) :: oct(3) = 1
    !! Signs of \( q_2, q_3, q_4 \).
    real(RK) :: ang(4, 3) = RZERO
    !! Intervals of the ratios of the pairs. See `mod_so3_cs`.
    real(RK) :: rad(4) = RZERO
    !! Interval of the rotation angle. See `mod_so3_cs`.
    real(RK) :: center(4) = [RONE, RZERO, RZERO, RZERO]
    !! Unit quaternion in the region.
    logical :: has_cone = .false.
    !! True if the cone is available.
    real(RK) :: radius = RONE
    !! Maximum distance between `center` and the generators.
    integer(IK) :: n_gen = 0
    !! Number of the generators of the cone.
    real(RK) :: gen(SO3_CS_MAX_GEN, 4) = RZERO
    !! Generators \( \mathbf{g}_k \), unit quaternions in the first `n_gen` rows.
    real(RK) :: dinv(SO3_CS_MAX_GEN, SO3_CS_MAX_GEN) = RZERO
    !! \( 1 / (\mathbf{g}_k \cdot \mathbf{g}_l) \).
  end type so3_dfs_node

contains

  !---------------------------------------------------------------------
  ! Nodes
  !---------------------------------------------------------------------

  !| Return the node of the whole set of the rotations. The upper bound is `RHUGE`.
  pure function so3_dfs_root() result(res)
    type(so3_dfs_node) :: res
    !! Root node.
    res%is_root = .true.
    res%ub = RHUGE
    res%oct = 1_IK
    call s_init(res%ang, res%rad)
  end function so3_dfs_root

  !| Return a child of a node, which is divided into 16 by bisecting the three halfplane intervals
  !  and the radial interval.
  !
  !  This is a cycle of `s_bisect`, the pairs 0, 1, 2 and the radial interval.
  !  At the root, the three halfplanes are those of the signs of \( q_2, q_3, q_4 \).
  !  The same child is always returned for the same arguments, so the region of a child need not be kept.
  pure function so3_dfs_child(node, ic) result(res)
    type(so3_dfs_node), intent(in) :: node
    !! Node to be divided.
    integer(IK), intent(in) :: ic
    !! Index of the child, 1 to `SO3_DFS_N_BRANCH`.
    type(so3_dfs_node) :: res
    !! Child. The upper bound is that of `node`.
    real(RK) :: ang(4, 3), rad(4), axis(4)
    integer(IK) :: step
    res%ub = node%ub
    res%oct = node%oct
    res%ang = node%ang
    res%rad = node%rad
    do step = 0, 3
      if (node%is_root .and. step < 3) then
        res%oct(step + 1) = MERGE(-1_IK, 1_IK, BTEST(ic - 1_IK, step))
      else
        call s_bisect(res%ang, res%rad, res%oct, step,.not. BTEST(ic - 1_IK, step), ang, rad, axis)
        res%ang = ang; res%rad = rad
      end if
    end do
    if (so3_dfs_has_interior(res)) call node_set_cone(res)
  end function so3_dfs_child

  !| Compute the center of a region and the convex cone that covers it.
  !
  !  Let \( \mathbf{e}_k \) be the extreme rays of the directions, `ang_rays`.
  !  The generators of the cone of \( \mathbf{q} \) are
  !
  !  \[ \mathbf{g} = (\cos\alpha, \; \sin\alpha \, \mathbf{e}_k), \qquad
  !     \alpha = \alpha_1, \, \alpha_2', \qquad \tan\alpha_2' = \frac{\tan\alpha_2}{\rho} \]
  !
  !  where \( \alpha = \theta / 2 \) is a half of the rotation angle, and
  !  \( \rho = \min_k \mathbf{c} \cdot \mathbf{e}_k \) with the center \( \mathbf{c} \) of the directions.
  !  Since \( 1 \le \sum_k \mu_k \le 1 / \rho \) for a unit vector \( \sum_k \mu_k \mathbf{e}_k \) with
  !  \( \mu_k \ge 0 \), the cone contains the whole region.
  pure subroutine node_set_cone(node)
    type(so3_dfs_node), intent(inout) :: node
    !! Node. The components derived from the region are updated.
    real(RK), parameter :: MIN_DOT = 1.0E-3_RK
    real(RK) :: e(3, SO3_CS_MAX_RAY), c(3), t(2), r, rho
    integer(IK) :: i, j, k, n

    call ang_rays(node%ang, n, e)
    c = RONE
    if (n > 0) c = SUM(e(:, 1:n), dim=2)
    c = c / SQRT(SUM(c**2))
    t = rad_midpoint(node%rad)
    node%center = [t(2), t(1) * node%oct * c]
    node%has_cone = .false.
    node%n_gen = 0_IK
    if (n < 1) return

    ! Generators on the outer and inner surfaces
    rho = RONE
    do k = 1, n; rho = MIN(rho, DOT_PRODUCT(c, e(:, k))); end do
    t = [node%rad(3), node%rad(4) * rho]
    t = t / SQRT(SUM(t**2))
    do k = 1, n
      node%gen(k, :) = [t(2), t(1) * node%oct * e(:, k)]
    end do
    node%n_gen = n
    t = node%rad(1:2)
    if (t(1) <= RZERO) n = 1_IK   ! the inner surface is a point, the identity
    do k = 1, n
      node%gen(node%n_gen + k, :) = [t(2), t(1) * node%oct * e(:, k)]
    end do
    node%n_gen = node%n_gen + n

    node%radius = RZERO
    do j = 1, node%n_gen
      node%radius = MAX(node%radius, SQRT(SUM((node%gen(j, :) - node%center)**2)))
      do i = 1, j
        r = DOT_PRODUCT(node%gen(i, :), node%gen(j, :))
        if (r < MIN_DOT) return
        node%dinv(i, j) = RONE / r
        node%dinv(j, i) = node%dinv(i, j)
      end do
    end do
    node%has_cone = .true.
  end subroutine node_set_cone

  !| False if a node has no interior.
  !
  !  This is found from \( a / c = (a / b) (b / c) \). Such a node is covered by the adjacent ones.
  pure function so3_dfs_has_interior(node) result(res)
    type(so3_dfs_node), intent(in) :: node
    !! Node.
    logical :: res
    !! False if the node can be skipped.
    res = ang_has_interior(node%ang)
  end function so3_dfs_has_interior

  !---------------------------------------------------------------------
  ! Stack
  !---------------------------------------------------------------------

  !| Initialize the stack with the root.
  pure subroutine so3_dfs_init(W, S)
    real(RK), intent(inout) :: W(SO3_DFS_LEVEL_SIZE, SO3_DFS_MAX_LEVEL)
    !! Real stack.
    integer(IK), intent(inout) :: S(SO3_DFS_S_SIZE)
    !! Integer stack.
    W(:, 1) = -RHUGE
    W(L_UB + 1, 1) = RHUGE
    S(1) = 1_IK
    S(2:4) = 1_IK
  end subroutine so3_dfs_init

  !| Find the next node, without removing it from the stack.
  !
  !  It is the child with the largest upper bound in the last level.
  !  A level is removed if all of its children have been visited or are pruned.
  !  If no node is left, `so3_dfs_is_empty` becomes true, and `node` and `ic` are not significant.
  !
  !  The same node is returned until `so3_dfs_visit` is called.
  pure subroutine so3_dfs_top(threshold, W, S, node, ic)
    real(RK), intent(in) :: threshold
    !! The nodes whose upper bounds are not larger than this are pruned.
    real(RK), intent(in) :: W(SO3_DFS_LEVEL_SIZE, SO3_DFS_MAX_LEVEL)
    !! Real stack.
    integer(IK), intent(inout) :: S(SO3_DFS_S_SIZE)
    !! Integer stack.
    type(so3_dfs_node), intent(out) :: node
    !! Next node.
    integer(IK), intent(out) :: ic
    !! Index of the next node in the last level.
    integer(IK) :: i, l
    ic = 1_IK
    do while (S(1) > 0)
      l = S(1)
      ic = 1_IK
      do i = 2, SO3_DFS_N_BRANCH
        if (W(L_UB + i, l) >= W(L_UB + ic, l)) ic = i
      end do
      if (W(L_UB + ic, l) > threshold) exit
      S(1) = l - 1_IK
    end do
    if (S(1) < 1) return
    node = so3_dfs_root()
    if (l > 1) then
      if (l > 2) then
        node%is_root = .false.
        node%oct = S(2:4)
        node%ang = RESHAPE(W(1:12, l), [4, 3])
        node%rad = W(13:16, l)
      end if
      node = so3_dfs_child(node, ic)
    end if
    node%ub = W(L_UB + ic, l)
  end subroutine so3_dfs_top

  !| Mark a node of the last level as visited.
  pure subroutine so3_dfs_visit(ic, W, S)
    integer(IK), intent(in) :: ic
    !! Index of the node in the last level, given by `so3_dfs_top`.
    real(RK), intent(inout) :: W(SO3_DFS_LEVEL_SIZE, SO3_DFS_MAX_LEVEL)
    !! Real stack.
    integer(IK), intent(in) :: S(SO3_DFS_S_SIZE)
    !! Integer stack.
    W(L_UB + ic, S(1)) = -RHUGE
  end subroutine so3_dfs_visit

  !| Add a level of a divided node to the stack. `so3_dfs_is_full` must be false.
  pure subroutine so3_dfs_push(node, ub, W, S)
    type(so3_dfs_node), intent(in) :: node
    !! Divided node, given by `so3_dfs_top`.
    real(RK), intent(in) :: ub(SO3_DFS_N_BRANCH)
    !! Upper bounds of the children. `-RHUGE` for those to be skipped.
    real(RK), intent(inout) :: W(SO3_DFS_LEVEL_SIZE, SO3_DFS_MAX_LEVEL)
    !! Real stack.
    integer(IK), intent(inout) :: S(SO3_DFS_S_SIZE)
    !! Integer stack.
    integer(IK) :: l
    l = S(1) + 1_IK
    W(1:12, l) = RESHAPE(node%ang, [12])
    W(13:16, l) = node%rad
    W(L_UB + 1:SO3_DFS_LEVEL_SIZE, l) = ub
    S(1) = l
    S(2:4) = node%oct
  end subroutine so3_dfs_push

  !| Number of the levels in the stack.
  !
  !  After `so3_dfs_top`, it is the level of the returned node, where the root is 1.
  !  The children of the node will be in the next level.
  pure function so3_dfs_level(S) result(res)
    integer(IK), intent(in) :: S(SO3_DFS_S_SIZE)
    !! Integer stack.
    integer(IK) :: res
    !! Number of the levels.
    res = S(1)
  end function so3_dfs_level

  !| Largest upper bound of the nodes that have not been visited.
  !
  !  The function is not larger than this in the regions of these nodes. The visited and the pruned nodes
  !  are not included. It is `-RHUGE` if no node is left, and `RHUGE` before the root is visited.
  pure function so3_dfs_upperbound(W, S) result(res)
    real(RK), intent(in) :: W(SO3_DFS_LEVEL_SIZE, SO3_DFS_MAX_LEVEL)
    !! Real stack.
    integer(IK), intent(in) :: S(SO3_DFS_S_SIZE)
    !! Integer stack.
    real(RK) :: res
    !! Upper bound.
    integer(IK) :: l
    res = -RHUGE
    do l = 1, S(1)
      res = MAX(res, MAXVAL(W(L_UB + 1:SO3_DFS_LEVEL_SIZE, l)))
    end do
  end function so3_dfs_upperbound

  !| True if no node is left.
  pure function so3_dfs_is_empty(S) result(res)
    integer(IK), intent(in) :: S(SO3_DFS_S_SIZE)
    !! Integer stack.
    logical :: res
    !! True if the search is finished.
    res = S(1) < 1
  end function so3_dfs_is_empty

  !| True if no level can be added.
  pure function so3_dfs_is_full(S) result(res)
    integer(IK), intent(in) :: S(SO3_DFS_S_SIZE)
    !! Integer stack.
    logical :: res
    !! True if `so3_dfs_push` must not be called.
    res = S(1) >= SO3_DFS_MAX_LEVEL
  end function so3_dfs_is_full

end module mod_so3_dfs
