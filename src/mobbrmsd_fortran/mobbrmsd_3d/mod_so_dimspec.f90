!| Interface between `mod_so_bb` and the modules for the rotations in three dimensions.
!
!  `mod_so_bb` does not depend on the dimension \( D \). Everything that depends on it is given by this module,
!  which has the same name and the same interface for each dimension.
!
!  A rotation \( R \) is represented by a unit vector \( \mathbf{q} \) of `SO_NQ` elements,
!  and a cross-covariance matrix \( C \) is converted to a vector \( \mathbf{k} \) of `SO_NK` elements, so that
!
!  \[ \mathrm{tr}[R(\mathbf{q}) C] = \mathbf{m}(\mathbf{q}) \cdot \mathbf{k}(C) \]
!
!  where both \( \mathbf{m}(\mathbf{q}) \) and \( \mathbf{k}(C) \) are given by this module.
!  \( \mathbf{k} \) is linear in \( C \).
!
!  Here, \( \mathbf{q} \) is a unit quaternion, scalar first, and \( \mathbf{k} \) is the packed upper triangle of
!  the 4-by-4 symmetric matrix \( K \) of `build_K`. The trace is the quadratic form
!  \( \mathbf{q}^\top K \mathbf{q} \). See `mod_so3_cs` and `mod_so3_dfs`.
!
!### Starting points of the initial AO
!
!  They are the rotation groups of the regular polyhedra. See `mod_so3_ao`.
!
!  | `start`               | `mod_so3_ao`               | Points |
!  | :-------------------- | :------------------------- | -----: |
!  | `SO_AO_START_SINGLE`  | `SO3_AO_START_SINGLE`      |      1 |
!  | `SO_AO_START_SMALL`   | `SO3_AO_START_TETRAHEDRAL` |     12 |
!  | `SO_AO_START_MEDIUM`  | `SO3_AO_START_OCTAHEDRAL`  |     24 |
!  | `SO_AO_START_LARGE`   | `SO3_AO_START_ICOSAHEDRAL` |     60 |
!
module mod_so_dimspec
  use mod_params, only: IK, RK, RZERO, RONE
  use mod_constrained_rotation, only: build_K
  use mod_eigh4, only: eigh4
  use mod_so3_ao, only: so3_ao_num_starts, so3_ao_start_quat, &
                        SO_AO_START_SINGLE => SO3_AO_START_SINGLE, &
                        SO_AO_START_SMALL => SO3_AO_START_TETRAHEDRAL, &
                        SO_AO_START_MEDIUM => SO3_AO_START_OCTAHEDRAL, &
                        SO_AO_START_LARGE => SO3_AO_START_ICOSAHEDRAL
  use mod_so3_cs, only: so3_cs_upper, so3_cs_argmax, so3_cs_bilinear
  use mod_so3_dfs, only: so_dfs_node => so3_dfs_node, &
                         so_dfs_root => so3_dfs_root, &
                         so_dfs_child => so3_dfs_child, &
                         so_dfs_has_interior => so3_dfs_has_interior, &
                         so_dfs_init => so3_dfs_init, &
                         so_dfs_top => so3_dfs_top, &
                         so_dfs_visit => so3_dfs_visit, &
                         so_dfs_push => so3_dfs_push, &
                         so_dfs_level => so3_dfs_level, &
                         so_dfs_upperbound => so3_dfs_upperbound, &
                         so_dfs_is_empty => so3_dfs_is_empty, &
                         so_dfs_is_full => so3_dfs_is_full, &
                         SO_DFS_N_BRANCH => SO3_DFS_N_BRANCH, &
                         SO_DFS_LEVEL_SIZE => SO3_DFS_LEVEL_SIZE, &
                         SO_DFS_MAX_LEVEL => SO3_DFS_MAX_LEVEL, &
                         SO_DFS_S_SIZE => SO3_DFS_S_SIZE
  implicit none
  private
  public :: so_dfs_node
  public :: so_dfs_root
  public :: so_dfs_child
  public :: so_dfs_has_interior
  public :: so_dfs_init
  public :: so_dfs_top
  public :: so_dfs_visit
  public :: so_dfs_push
  public :: so_dfs_level
  public :: so_dfs_upperbound
  public :: so_dfs_is_empty
  public :: so_dfs_is_full
  public :: SO_DFS_N_BRANCH
  public :: SO_DFS_LEVEL_SIZE
  public :: SO_DFS_MAX_LEVEL
  public :: SO_DFS_S_SIZE
  public :: SO_NQ
  public :: SO_NK
  public :: SO_IDENTITY
  public :: so_kvec
  public :: so_mvec
  public :: so_max
  public :: so_upper
  public :: so_argmax
  public :: so_rotation
  public :: so_ao_num_starts
  public :: so_ao_start_point
  public :: SO_AO_START_SINGLE
  public :: SO_AO_START_SMALL
  public :: SO_AO_START_MEDIUM
  public :: SO_AO_START_LARGE

  integer(IK), parameter :: SO_NQ = 4_IK
  !! Number of the elements of \( \mathbf{q} \).
  integer(IK), parameter :: SO_NK = 10_IK
  !! Number of the elements of \( \mathbf{k} \) and \( \mathbf{m} \).
  real(RK), parameter :: SO_IDENTITY(SO_NQ) = [RONE, RZERO, RZERO, RZERO]
  !! \( \mathbf{q} \) of the identity rotation.

contains

  !| Vector \( \mathbf{k} \) of a cross-covariance matrix.
  pure subroutine so_kvec(C, k)
    real(RK), intent(in)  :: C(3, 3)
    !! Cross-covariance matrix \( \sum_t \mathbf{y}_t \mathbf{x}_t^\top \).
    real(RK), intent(out) :: k(SO_NK)
    !! \( \mathbf{k} \).
    call build_K(C, k)
  end subroutine so_kvec

  !| Coefficients \( \mathbf{m} \) of a rotation.
  pure function so_mvec(q) result(res)
    real(RK), intent(in) :: q(SO_NQ)
    !! Rotation.
    real(RK) :: res(SO_NK)
    !! \( \mathbf{m}(\mathbf{q}) \).
    res = so3_cs_bilinear(q, q)
  end function so_mvec

  !| Maximum of the trace over all the rotations.
  pure subroutine so_max(k, val, q)
    real(RK), intent(in)  :: k(SO_NK)
    !! \( \mathbf{k} \).
    real(RK), intent(out) :: val
    !! Maximum.
    real(RK), intent(out) :: q(SO_NQ)
    !! Rotation that gives it.
    real(RK) :: lam(4), V(4, 4), W(40)
    call eigh4(k, lam, V, W)
    val = lam(4)
    q = V(:, 4)
  end subroutine so_max

  !| Upper bound of the trace over the region of a node, \( u(\mathbf{k}) \).
  pure function so_upper(node, k) result(res)
    type(so_dfs_node), intent(in) :: node
    !! Node. `has_cone` must be true.
    real(RK), intent(in) :: k(SO_NK)
    !! \( \mathbf{k} \).
    real(RK) :: res
    !! Upper bound.
    res = so3_cs_upper(node%n_gen, node%gen, node%dinv, k)
  end function so_upper

  !| Value of `so_upper`, and its subgradient with respect to \( \mathbf{k} \).
  pure subroutine so_argmax(node, k, ub, m)
    type(so_dfs_node), intent(in) :: node
    !! Node. `has_cone` must be true.
    real(RK), intent(in)  :: k(SO_NK)
    !! \( \mathbf{k} \).
    real(RK), intent(out) :: ub
    !! Upper bound.
    real(RK), intent(out) :: m(SO_NK)
    !! Subgradient, \( u(\mathbf{k}) = \mathbf{m} \cdot \mathbf{k} \).
    call so3_cs_argmax(node%n_gen, node%gen, node%dinv, k, ub, m)
  end subroutine so_argmax

  !| Convert \( \mathbf{q} \) to the rotation matrix.
  pure subroutine so_rotation(q, R)
    real(RK), intent(in)  :: q(SO_NQ)
    !! Rotation.
    real(RK), intent(out) :: R(3, 3)
    !! Rotation matrix.
    real(RK) :: q0, q1, q2, q3
    q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4)
    R(1, 1) = RONE - 2.0_RK * (q2 * q2 + q3 * q3)
    R(2, 1) = 2.0_RK * (q1 * q2 + q0 * q3)
    R(3, 1) = 2.0_RK * (q1 * q3 - q0 * q2)
    R(1, 2) = 2.0_RK * (q1 * q2 - q0 * q3)
    R(2, 2) = RONE - 2.0_RK * (q1 * q1 + q3 * q3)
    R(3, 2) = 2.0_RK * (q2 * q3 + q0 * q1)
    R(1, 3) = 2.0_RK * (q1 * q3 + q0 * q2)
    R(2, 3) = 2.0_RK * (q2 * q3 - q0 * q1)
    R(3, 3) = RONE - 2.0_RK * (q1 * q1 + q2 * q2)
  end subroutine so_rotation

  !| Number of the starting points of a set.
  pure function so_ao_num_starts(start) result(res)
    integer(IK), intent(in) :: start
    !! Set, one of `SO_AO_START_*`.
    integer(IK) :: res
    !! Number of the starting points.
    res = so3_ao_num_starts(start)
  end function so_ao_num_starts

  !| Starting point of the initial AO. The first one is the identity rotation for every set.
  pure function so_ao_start_point(start, i) result(res)
    integer(IK), intent(in) :: start
    !! Set, one of `SO_AO_START_*`.
    integer(IK), intent(in) :: i
    !! Index, 1 to `so_ao_num_starts(start)`.
    real(RK) :: res(SO_NQ)
    !! Rotation.
    res = so3_ao_start_quat(start, i)
  end function so_ao_start_point

end module mod_so_dimspec
