!| Nodes and stack of the depth-first search (DFS) over SO(2).
!
!  This is the counterpart of `mod_so3_dfs` in two dimensions, and has the same interface.
!  The bounds are supplied by the caller, so it knows nothing about the function to be maximized.
!
!### Tree
!
!  - The root, `so2_dfs_root`, is the whole set of the rotations, \( \theta \in [0, 2\pi] \).
!  - A child, `so2_dfs_child`, is a half of the interval of the rotation angle.
!    The region is represented by `arc` of `mod_so2_cs`.
!
!  A node has 2 children, while it has 16 in three dimensions,
!  because the rotations have only one degree of freedom.
!
!### Usage
!
!```fortran
!call so2_dfs_init(W, S)
!do
!  call so2_dfs_top(best, W, S, node, ic) ! the next node with ub > best
!  if (so2_dfs_is_empty(S)) exit
!  call so2_dfs_visit(ic, W, S)
!  if (so2_dfs_is_full(S)) cycle          ! the proof is incomplete
!  do i = 1, SO2_DFS_N_BRANCH
!    child = so2_dfs_child(node, i)
!    ub(i) = ...
!  end do
!  call so2_dfs_push(node, ub, W, S)
!end do
!```
!
!  `W` and `S` have the whole state of the search. It can be stopped at any iteration,
!  and resumed with them or with their copies.
!
!### Stack
!
!  The stack has a fixed size. It has a level for each divided node on the path from the root to the
!  current node. A level has the region of the divided node and the upper bounds of its 2 children.
!  The first level is an exception, and has the root as its only child.
!
!  The number of the levels is `SO2_DFS_MAX_LEVEL` = `DIGITS(1.0_RK) + 1`, i.e. 54 in double precision and
!  25 in single precision. The interval is halved by each division,
!  so that of the last level is comparable to the machine epsilon.
!  A node should be pruned far before that, because the difference of its bounds is then below the tolerance.
!
!### Layout of the real stack `W`
!
!  `W(SO2_DFS_LEVEL_SIZE, SO2_DFS_MAX_LEVEL)` has a level in each column.
!
!  | Row    | Content                                       |
!  | :----- | :-------------------------------------------- |
!  | 1 to 4 | Arc of the divided node, `arc`                |
!  | 5 to 6 | Upper bounds of its children. `-RHUGE` if visited |
!
!  The integer stack `S` has one element, the number of the levels. It is 0 if the search is finished.
!
module mod_so2_dfs
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_so2_cs, only: so2_cs_half, so2_cs_center, so2_cs_bisect
  implicit none
  private
  public :: so2_dfs_node
  public :: so2_dfs_root
  public :: so2_dfs_child
  public :: so2_dfs_has_interior
  public :: so2_dfs_init
  public :: so2_dfs_top
  public :: so2_dfs_visit
  public :: so2_dfs_push
  public :: so2_dfs_level
  public :: so2_dfs_upperbound
  public :: so2_dfs_is_empty
  public :: so2_dfs_is_full
  public :: SO2_DFS_N_BRANCH
  public :: SO2_DFS_LEVEL_SIZE
  public :: SO2_DFS_MAX_LEVEL
  public :: SO2_DFS_S_SIZE

  integer(IK), parameter :: SO2_DFS_N_BRANCH = 2_IK
  !! Number of the children of a node.
  integer(IK), parameter :: L_UB = 4_IK
  !! Number of the elements before the upper bounds in a level, those of `arc`.
  integer(IK), parameter :: SO2_DFS_LEVEL_SIZE = L_UB + SO2_DFS_N_BRANCH
  !! Number of the elements of a level of the stack.
  integer(IK), parameter :: SO2_DFS_MAX_LEVEL = DIGITS(RONE) + 1_IK
  !! Maximum number of the levels of the stack. See the module description.
  integer(IK), parameter :: SO2_DFS_S_SIZE = 1_IK
  !! Number of the elements of the integer stack.

  !| Node of the search, i.e. an interval of the rotation angle.
  !
  !  The components after `arc` are derived from it by `so2_dfs_child`. They are not available for the root.
  type so2_dfs_node
    logical :: is_root = .false.
    !! True if the node is the root, which is not represented by `arc`.
    real(RK) :: ub = RHUGE
    !! Upper bound of the function in the region.
    real(RK) :: arc(4) = RZERO
    !! Unit vectors of both ends. See `mod_so2_cs`.
    real(RK) :: center(2) = [RONE, RZERO]
    !! Unit vector at the center.
    logical :: has_cone = .false.
    !! True if `so2_cs_upper` is available for `arc`. It is false only for the root.
    real(RK) :: radius = RONE
    !! Maximum distance between `center` and the ends.
  end type so2_dfs_node

contains

  !---------------------------------------------------------------------
  ! Nodes
  !---------------------------------------------------------------------

  !| Return the node of the whole set of the rotations. The upper bound is `RHUGE`.
  pure function so2_dfs_root() result(res)
    type(so2_dfs_node) :: res
    !! Root node.
    res%is_root = .true.
    res%ub = RHUGE
  end function so2_dfs_root

  !| Return a child of a node, which is a half of it.
  !
  !  The same child is always returned for the same arguments, so the region of a child need not be kept.
  pure function so2_dfs_child(node, ic) result(res)
    type(so2_dfs_node), intent(in) :: node
    !! Node to be divided.
    integer(IK), intent(in) :: ic
    !! Index of the child, 1 to `SO2_DFS_N_BRANCH`.
    type(so2_dfs_node) :: res
    !! Child. The upper bound is that of `node`.
    res%ub = node%ub
    if (node%is_root) then
      res%arc = so2_cs_half(ic == 1_IK)
    else
      res%arc = so2_cs_bisect(node%arc, ic == 1_IK)
    end if
    res%center = so2_cs_center(res%arc)
    res%radius = SQRT(MAX(SUM((res%arc(1:2) - res%center)**2), SUM((res%arc(3:4) - res%center)**2)))
    res%has_cone = .true.
  end function so2_dfs_child

  !| Always true, because both halves of an interval are necessary. This is for the same interface
  !  as `mod_so3_dfs`.
  pure function so2_dfs_has_interior(node) result(res)
    type(so2_dfs_node), intent(in) :: node
    !! Node.
    logical :: res
    !! False if the node can be skipped.
    res = node%is_root .or. node%has_cone
  end function so2_dfs_has_interior

  !---------------------------------------------------------------------
  ! Stack
  !---------------------------------------------------------------------

  !| Initialize the stack with the root.
  pure subroutine so2_dfs_init(W, S)
    real(RK), intent(inout) :: W(SO2_DFS_LEVEL_SIZE, SO2_DFS_MAX_LEVEL)
    !! Real stack.
    integer(IK), intent(inout) :: S(SO2_DFS_S_SIZE)
    !! Integer stack.
    W(:, 1) = -RHUGE
    W(L_UB + 1, 1) = RHUGE
    S(1) = 1_IK
  end subroutine so2_dfs_init

  !| Find the next node, without removing it from the stack.
  !
  !  It is the child with the largest upper bound in the last level.
  !  A level is removed if all of its children have been visited or are pruned.
  !  If no node is left, `so2_dfs_is_empty` becomes true, and `node` and `ic` are not significant.
  !
  !  The same node is returned until `so2_dfs_visit` is called.
  pure subroutine so2_dfs_top(threshold, W, S, node, ic)
    real(RK), intent(in) :: threshold
    !! The nodes whose upper bounds are not larger than this are pruned.
    real(RK), intent(in) :: W(SO2_DFS_LEVEL_SIZE, SO2_DFS_MAX_LEVEL)
    !! Real stack.
    integer(IK), intent(inout) :: S(SO2_DFS_S_SIZE)
    !! Integer stack.
    type(so2_dfs_node), intent(out) :: node
    !! Next node.
    integer(IK), intent(out) :: ic
    !! Index of the next node in the last level.
    integer(IK) :: l
    ic = 1_IK
    do while (S(1) > 0)
      l = S(1)
      ic = MERGE(2_IK, 1_IK, W(L_UB + 2, l) > W(L_UB + 1, l))
      if (W(L_UB + ic, l) > threshold) exit
      S(1) = l - 1_IK
    end do
    if (S(1) < 1) return
    node = so2_dfs_root()
    if (l > 1) then
      if (l > 2) then
        node%is_root = .false.
        node%arc = W(1:L_UB, l)
      end if
      node = so2_dfs_child(node, ic)
    end if
    node%ub = W(L_UB + ic, l)
  end subroutine so2_dfs_top

  !| Mark a node of the last level as visited.
  pure subroutine so2_dfs_visit(ic, W, S)
    integer(IK), intent(in) :: ic
    !! Index of the node in the last level, given by `so2_dfs_top`.
    real(RK), intent(inout) :: W(SO2_DFS_LEVEL_SIZE, SO2_DFS_MAX_LEVEL)
    !! Real stack.
    integer(IK), intent(in) :: S(SO2_DFS_S_SIZE)
    !! Integer stack.
    W(L_UB + ic, S(1)) = -RHUGE
  end subroutine so2_dfs_visit

  !| Add a level of a divided node to the stack. `so2_dfs_is_full` must be false.
  pure subroutine so2_dfs_push(node, ub, W, S)
    type(so2_dfs_node), intent(in) :: node
    !! Divided node, given by `so2_dfs_top`.
    real(RK), intent(in) :: ub(SO2_DFS_N_BRANCH)
    !! Upper bounds of the children.
    real(RK), intent(inout) :: W(SO2_DFS_LEVEL_SIZE, SO2_DFS_MAX_LEVEL)
    !! Real stack.
    integer(IK), intent(inout) :: S(SO2_DFS_S_SIZE)
    !! Integer stack.
    integer(IK) :: l
    l = S(1) + 1_IK
    W(1:L_UB, l) = node%arc
    W(L_UB + 1:SO2_DFS_LEVEL_SIZE, l) = ub
    S(1) = l
  end subroutine so2_dfs_push

  !| Number of the levels in the stack.
  !
  !  After `so2_dfs_top`, it is the level of the returned node, where the root is 1.
  !  The children of the node will be in the next level.
  pure function so2_dfs_level(S) result(res)
    integer(IK), intent(in) :: S(SO2_DFS_S_SIZE)
    !! Integer stack.
    integer(IK) :: res
    !! Number of the levels.
    res = S(1)
  end function so2_dfs_level

  !| Largest upper bound of the nodes that have not been visited.
  !
  !  The function is not larger than this in the regions of these nodes. The visited and the pruned nodes
  !  are not included. It is `-RHUGE` if no node is left, and `RHUGE` before the root is visited.
  pure function so2_dfs_upperbound(W, S) result(res)
    real(RK), intent(in) :: W(SO2_DFS_LEVEL_SIZE, SO2_DFS_MAX_LEVEL)
    !! Real stack.
    integer(IK), intent(in) :: S(SO2_DFS_S_SIZE)
    !! Integer stack.
    real(RK) :: res
    !! Upper bound.
    integer(IK) :: l
    res = -RHUGE
    do l = 1, S(1)
      res = MAX(res, W(L_UB + 1, l), W(L_UB + 2, l))
    end do
  end function so2_dfs_upperbound

  !| True if no node is left.
  pure function so2_dfs_is_empty(S) result(res)
    integer(IK), intent(in) :: S(SO2_DFS_S_SIZE)
    !! Integer stack.
    logical :: res
    !! True if the search is finished.
    res = S(1) < 1
  end function so2_dfs_is_empty

  !| True if no level can be added.
  pure function so2_dfs_is_full(S) result(res)
    integer(IK), intent(in) :: S(SO2_DFS_S_SIZE)
    !! Integer stack.
    logical :: res
    !! True if `so2_dfs_push` must not be called.
    res = S(1) >= SO2_DFS_MAX_LEVEL
  end function so2_dfs_is_full

end module mod_so2_dfs
