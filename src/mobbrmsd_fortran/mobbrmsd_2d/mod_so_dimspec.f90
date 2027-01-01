!| Interface between `mod_so_bb` and the modules for the rotations in two dimensions.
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
!  Here, \( \mathbf{q} = (\cos\theta, \sin\theta) \) and \( \mathbf{m}(\mathbf{q}) = \mathbf{q} \).
!  See `mod_so2_cs` and `mod_so2_dfs`.
!
!### Starting points of the initial AO
!
!  They are the rotations by the multiples of \( 2\pi / n \), i.e. the rotation group of the regular \( n \)-gon.
!
!  | `start`               | Points |
!  | :-------------------- | -----: |
!  | `SO_AO_START_SINGLE`  |      1 |
!  | `SO_AO_START_SMALL`   |      4 |
!  | `SO_AO_START_MEDIUM`  |      8 |
!  | `SO_AO_START_LARGE`   |     16 |
!
module mod_so_dimspec
  use mod_params, only: IK, RK, RZERO, RONE
  use mod_so2_cs, only: so2_cs_linear, so2_cs_max, so2_cs_upper, so2_cs_argmax
  use mod_so2_dfs, only: so_dfs_node => so2_dfs_node, &
                         so_dfs_root => so2_dfs_root, &
                         so_dfs_child => so2_dfs_child, &
                         so_dfs_has_interior => so2_dfs_has_interior, &
                         so_dfs_init => so2_dfs_init, &
                         so_dfs_top => so2_dfs_top, &
                         so_dfs_visit => so2_dfs_visit, &
                         so_dfs_push => so2_dfs_push, &
                         so_dfs_level => so2_dfs_level, &
                         so_dfs_upperbound => so2_dfs_upperbound, &
                         so_dfs_is_empty => so2_dfs_is_empty, &
                         so_dfs_is_full => so2_dfs_is_full, &
                         SO_DFS_N_BRANCH => SO2_DFS_N_BRANCH, &
                         SO_DFS_LEVEL_SIZE => SO2_DFS_LEVEL_SIZE, &
                         SO_DFS_MAX_LEVEL => SO2_DFS_MAX_LEVEL, &
                         SO_DFS_S_SIZE => SO2_DFS_S_SIZE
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
  public :: so_upper_exact
  public :: so_argmax_exact
  public :: so_rotation
  public :: so_ao_num_starts
  public :: so_ao_start_point
  public :: SO_AO_START_SINGLE
  public :: SO_AO_START_SMALL
  public :: SO_AO_START_MEDIUM
  public :: SO_AO_START_LARGE

  integer(IK), parameter :: SO_NQ = 2_IK
  !! Number of the elements of \( \mathbf{q} \).
  integer(IK), parameter :: SO_NK = 2_IK
  !! Number of the elements of \( \mathbf{k} \) and \( \mathbf{m} \).
  real(RK), parameter :: SO_IDENTITY(SO_NQ) = [RONE, RZERO]
  !! \( \mathbf{q} \) of the identity rotation.

  integer(IK), parameter :: SO_AO_START_SINGLE = 0_IK
  !! Start from the identity rotation only.
  integer(IK), parameter :: SO_AO_START_SMALL = 1_IK
  !! Start from 4 rotations.
  integer(IK), parameter :: SO_AO_START_MEDIUM = 2_IK
  !! Start from 8 rotations (default).
  integer(IK), parameter :: SO_AO_START_LARGE = 3_IK
  !! Start from 16 rotations.
  integer(IK), parameter :: N_START(0:3) = [1_IK, 4_IK, 8_IK, 16_IK]
  !! Number of the starting points, indexed by `SO_AO_START_*`.

  interface so_upper_exact
    module procedure so_upper
  end interface so_upper_exact
  !! The same as `so_upper`, because it is exact in two dimensions.
  interface so_argmax_exact
    module procedure so_argmax
  end interface so_argmax_exact
  !! The same as `so_argmax`, because it is exact in two dimensions.

contains

  !| Vector \( \mathbf{k} \) of a cross-covariance matrix.
  pure subroutine so_kvec(C, k)
    real(RK), intent(in)  :: C(2, 2)
    !! Cross-covariance matrix \( \sum_t \mathbf{y}_t \mathbf{x}_t^\top \).
    real(RK), intent(out) :: k(SO_NK)
    !! \( \mathbf{k} \).
    call so2_cs_linear(C, k)
  end subroutine so_kvec

  !| Coefficients \( \mathbf{m} \) of a rotation.
  pure function so_mvec(q) result(res)
    real(RK), intent(in) :: q(SO_NQ)
    !! Rotation.
    real(RK) :: res(SO_NK)
    !! \( \mathbf{m}(\mathbf{q}) \).
    res = q
  end function so_mvec

  !| Maximum of the trace over all the rotations.
  pure subroutine so_max(k, val, q)
    real(RK), intent(in)  :: k(SO_NK)
    !! \( \mathbf{k} \).
    real(RK), intent(out) :: val
    !! Maximum.
    real(RK), intent(out) :: q(SO_NQ)
    !! Rotation that gives it.
    call so2_cs_max(k, val, q)
  end subroutine so_max

  !| Upper bound of the trace over the region of a node, \( u(\mathbf{k}) \). It is exact.
  pure function so_upper(node, k) result(res)
    type(so_dfs_node), intent(in) :: node
    !! Node. `has_cone` must be true.
    real(RK), intent(in) :: k(SO_NK)
    !! \( \mathbf{k} \).
    real(RK) :: res
    !! Upper bound.
    res = so2_cs_upper(node%arc, k)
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
    call so2_cs_argmax(node%arc, k, ub, m)
  end subroutine so_argmax

  !| Convert \( \mathbf{q} \) to the rotation matrix.
  pure subroutine so_rotation(q, R)
    real(RK), intent(in)  :: q(SO_NQ)
    !! Rotation.
    real(RK), intent(out) :: R(2, 2)
    !! Rotation matrix.
    R(1, 1) = q(1); R(2, 1) = q(2)
    R(1, 2) = -q(2); R(2, 2) = q(1)
  end subroutine so_rotation

  !| Number of the starting points of a set.
  pure function so_ao_num_starts(start) result(res)
    integer(IK), intent(in) :: start
    !! Set, one of `SO_AO_START_*`.
    integer(IK) :: res
    !! Number of the starting points.
    res = N_START(start)
  end function so_ao_num_starts

  !| Starting point of the initial AO. The first one is the identity rotation for every set.
  pure function so_ao_start_point(start, i) result(res)
    integer(IK), intent(in) :: start
    !! Set, one of `SO_AO_START_*`.
    integer(IK), intent(in) :: i
    !! Index, 1 to `so_ao_num_starts(start)`.
    real(RK) :: res(SO_NQ)
    !! Rotation.
    real(RK), parameter :: PI2 = 6.283185307179586476925_RK
    real(RK) :: a
    a = PI2 * (i - 1_IK) / N_START(start)
    res = [COS(a), SIN(a)]
  end function so_ao_start_point

end module mod_so_dimspec
