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
!    The region is represented by `ang`, `rad` and `oct` of `mod_so3_axis`.
!  - Some of the children have no interior, and can be skipped. See `so3_dfs_has_interior`.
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
!  `SO3_DFS_LEVEL_SIZE` = 32 elements. The regions of the children are not kept,
!  because they are determined by that of the parent and the index of the child.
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
  use mod_so3_axis, only: s_init, s_bisect, ang_has_interior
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
  type so3_dfs_node
    logical :: is_root = .false.
    !! True if the node is the root, where the signs are not determined yet.
    real(RK) :: ub = RHUGE
    !! Upper bound of the function in the region.
    integer(IK) :: oct(3) = 1
    !! Signs of \( q_2, q_3, q_4 \).
    real(RK) :: ang(4, 3) = RZERO
    !! Intervals of the ratios of the pairs. See `mod_so3_axis`.
    real(RK) :: rad(4) = RZERO
    !! Interval of the rotation angle. See `mod_so3_axis`.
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
    res = node
    res%is_root = .false.
    do step = 0, 3
      if (node%is_root .and. step < 3) then
        res%oct(step + 1) = MERGE(-1_IK, 1_IK, BTEST(ic - 1_IK, step))
      else
        call s_bisect(res%ang, res%rad, res%oct, step,.not. BTEST(ic - 1_IK, step), ang, rad, axis)
        res%ang = ang; res%rad = rad
      end if
    end do
  end function so3_dfs_child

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
