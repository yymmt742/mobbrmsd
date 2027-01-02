!| Branch-and-bound over SO(2) or SO(3) for the RMSD with molecular permutations.
!
!  Let \( \mathbf{x}_{i,t} \) and \( \mathbf{y}_{i,t} \)
!  be the coordinates of the atom \( t \) of the molecule \( i \)
!  in the reference and target structures,
!  relative to the centroid of the whole system.
!  This module maximizes
!
!  \[ f(\sigma, \mathbf{q}) = \sum_{i} \max_{s} \mathrm{tr}[R(\mathbf{q}) C_{i, \sigma(i), s}], \qquad
!     C_{ijs} = \sum_{t} \mathbf{y}_{j, s(t)} \mathbf{x}_{i,t}^\top \]
!
!  where \( \sigma \) is a permutation of the molecules within each kind
!  and \( s \) is an intramolecular symmetry operation.
!  \( R(\mathbf{q}) \) is the rotation that superposes the target structure on the reference,
!  represented by a unit vector \( \mathbf{q} \).
!
!### Dimension
!
!  This module is common to two and three dimensions.
!  Everything that depends on the dimension is given by `mod_so_dimspec`:
!
!  |                                     | Two dimensions                    | Three dimensions                |
!  | :---------------------------------- | :-------------------------------- | :------------------------------ |
!  | \( \mathbf{q} \)                   | \( (\cos\theta, \sin\theta) \)  | Unit quaternion, scalar first   |
!  | \( K \), made from \( C \)          | Vector of 2 elements              | Packed 4-by-4 symmetric matrix  |
!  | \( \mathrm{tr}[R(\mathbf{q}) C] \) | \( K \cdot \mathbf{q} \)          | \( \mathbf{q}^\top K \mathbf{q} \) |
!  | Region of a node                    | Interval of the rotation angle    | See `mod_so3_dfs`               |
!  | Number of the children              | 2                                 | 16                              |
!  | Bound of a term in a region         | Exact                             | Generators of a convex cone     |
!  | Nodes, stack                        | `mod_so2_dfs`                     | `mod_so3_dfs`                   |
!  | Constraints, bounds                 | `mod_so2_cs`                      | `mod_so3_cs`                    |
!
!  In both cases the trace is linear in \( K \), and \( \mathrm{tr}[R(\mathbf{q}) C] = \mathbf{m}(\mathbf{q}) \cdot K \)
!  with the coefficients \( \mathbf{m}(\mathbf{q}) \) of `so_mvec`. The bounds below use only this property.
!
!  With \( G = \sum_{i,t} ( \lVert \mathbf{x}_{i,t} \rVert^2 + \lVert \mathbf{y}_{i,t} \rVert^2 ) \)
!  and the number of the atoms \( N \), the maximum \( f^* \) gives the RMSD,
!
!  \[ N \, \mathrm{RMSD}^2 = G - 2 f^* \]
!
!### Search
!
!  `so_cuf_bb` is a depth-first branch-and-bound that subdivides the set of the rotations.
!  The initial lower bound of the maximum is given by alternating optimization (AO),
!  which repeats solving the linear assignment problem (LAP) at a fixed rotation
!  and finding the best rotation for the assignment.
!
!  A node is a region of the rotations. All of its children are smaller than it by a constant factor,
!  and its bounds converge to each other.
!
!### Bounds
!
!  - Lower bound: AO from the center of the region. See `bb_update_lower`.
!  - Upper bound: the smaller of `upper_by_pairs` and `upper_by_split`.
!    The former is an LAP on the bounds of the pairs, where each pair may choose its own rotation.
!    The latter makes the rotations of the pairs close to each other by the split matrices.
!
!### Split matrices
!
!  For any \( A_i \) and \( B_j \) in the same form as \( K \), which are vectors in two dimensions,
!
!  \[ \sum_i K_{i, \sigma(i), s_i} = \left( \sum_i A_i + \sum_j B_j \right)
!     + \sum_i \left( K_{i, \sigma(i), s_i} - A_i - B_{\sigma(i)} \right) \]
!
!  because \( \sigma \) is a permutation. The bounds of the two terms give
!
!  \[ u(A, B) = u\left( \sum_i A_i + \sum_j B_j \right)
!     + \max_{\sigma} \sum_i \max_s u( K_{i, \sigma(i), s} - A_i - B_{\sigma(i)} ) \]
!
!  which is an upper bound of the node for any \( A \) and \( B \), and is convex with respect to them.
!  `split_optimize` minimizes it by a subgradient method. This is a Lagrangian decomposition:
!  \( A \) and \( B \) are the multipliers for the constraint that all the terms have the same rotation.
!
!  The initial matrices are made from the best solution at the center of the node (`split_reference`) and
!  the matrices of the parent node, which are kept in `W` for the first `SPLIT_MAX_LEVEL` levels.
!  The iterations can be stopped at any time without losing the exactness of the search.
!  Their maximum number is given by the argument `ub_iter` of `so_cuf_bb`.
!
!  The bound \( u(K) \) of a term is `so_upper`. If the argument `exact` of `so_cuf_bb` is true, it is
!  `so_upper_exact`, the maximum in the region. It reduces the number of the nodes, but it is so slow in three
!  dimensions that the search takes more time. It is for comparison. They are the same in two dimensions.
!  It is computed only for the terms that are necessary for the LAP. See `upper_by_exact`.
!  The argument `exact_depth` limits it to the large regions: `so_upper_exact` is used for the nodes at the depth
!  `exact_depth` or smaller, and `so_upper` for the others. The depth of the root is 0, and that of its children is 1.
!
!  A node is pruned if its upper bound does not exceed the best value by more than `BB_TOL` \( G \).
!  The solution is therefore exact within this tolerance when the stack is empty.
!
!@note
!    Only the rotations are branched. The permutation of each node is given by an LAP,
!    which takes \( O(n^3) \) time.
!    Do not add branching on the permutation without the approval of the owner,
!    because the number of the nodes would grow exponentially with the number of the molecules.
!@endnote
!
!### Usage
!
!  1. `so_bb_init` makes the parameter block `q` from the specifications of the molecules.
!  2. Allocate `W` with `so_bb_memsize(q)` elements and `S` with `so_bb_statsize(q)` elements.
!  3. `so_bb_setup` computes the cross-covariance matrices.
!  4. Call `so_cuf_bb`. The starting points of the initial AO can be selected by `ao_start`.
!  5. `so_bb_upperbound` returns \( -f \) of the best solution,
!     and `so_bb_gtotal` returns \( G \).
!     `S(1:n)` is the permutation, and `so_bb_rotation` returns the rotation.
!     `so_bb_symmetry` returns the symmetry operations,
!     and `so_bb_swap_indices` converts them and the permutation to the indices of the atoms.
!  6. `so_bb_is_done` returns true if the search has been finished,
!     and `so_bb_is_exact` returns true if the solution is proved to be optimal.
!     The result is a valid solution even if they are false.
!  7. `so_bb_restart` resumes the search if it has been stopped by a condition.
!
!### Stop and restart
!
!  `q`, `W` and `S` have the whole state of the search, so a stopped search is resumed by calling
!  `so_bb_restart` with them, or with their copies. The conditions for the stop are those of `bb_list_run`.
!  Let \( L \) and \( U \) be `so_bb_lowerbound` and `so_bb_upperbound`,
!  i.e. the bounds of the minimum of \( -f \), and let \( r(v) = \sqrt{(G + 2 v) / N} \) be
!  the RMSD for \( -f = v \).
!
!  | Argument    | The search is stopped if                                                            |
!  | :---------- | :---------------------------------------------------------------------------------- |
!  | `cutoff`    | \( r(L) \ge \) `cutoff`, i.e. the RMSD is proved to be `cutoff` or larger           |
!  | `ub_cutoff` | \( r(U) \ge \) `ub_cutoff` after dividing a node, i.e. the best solution is still not better |
!  | `difflim`   | \( r(U)^2 - r(L)^2 < \) `difflim` \( G / N \), or 2 `difflim`**2 if `difflim_absolute` is true |
!  | `maxeval`   | `so_bb_n_nodes` is `maxeval` or larger. It is the total since `so_bb_setup`       |
!  | `max_iter`  | `max_iter` nodes have been divided in the call                                      |
!
!  They are examined at every node, and the search is stopped if one of them is satisfied.
!  They do not discard any nodes. Therefore the search can be resumed with other conditions,
!  and the final result and the number of the nodes are the same as those of the search without a stop
!  if `ub_iter`, `exact` and `exact_depth` are the same.
!
!```fortran
!call so_bb_setup(b%q, W, S, X, Y)
!call so_cuf_bb(b%q, W, S, difflim=0.1_RK)   ! approximate solution
!call so_bb_restart(b%q, W, S, maxeval=1000) ! improve it
!do while (.not. so_bb_is_done(b%q, S))
!  if (time_is_over()) exit                   ! W and S have the best solution found so far
!  call so_bb_restart(b%q, W, S, max_iter=1000)
!end do
!```
!
!  Call `so_bb_setup` to start the search from the beginning.
!
!### Related modules
!
!  - `mod_so2_dfs` and `mod_so3_dfs`: the nodes, i.e. the divided regions, and the stack of the depth-first search.
!    The stack has a fixed size.
!    If a node remained at its last level,
!    which is as small as the machine epsilon,
!    it would be discarded without division,
!    and `so_bb_is_exact` would return false.
!    The proof is therefore never claimed wrongly.
!  - `mod_so2_cs` and `mod_so3_cs`: the constraints of the regions, and the upper bound of a term.
!  - `mod_so_dimspec`: the starting points of the initial AO, and the interface to the modules above.
!
!### Layout of the parameter block `q`
!
!  | Position                      | Content                                                      |
!  | :---------------------------- | :----------------------------------------------------------- |
!  | 1                             | Number of the kinds of the molecules                         |
!  | 2                             | Total number of the molecules                                |
!  | 3                             | Total number of the atoms                                    |
!  | \( 3k + 1, \dots, 3k + 3 \)   | `nmol`, `napm` and `nsym` of the kind \( k = 1, 2, \dots \)  |
!  | The rest                      | `sym(napm, nsym - 1)` of each kind with `nsym` > 1, in order |
!
!### Layout of the real state `W`
!
!  | Order | Size                          | Content                                               |
!  | :---- | :---------------------------- | :---------------------------------------------------- |
!  | 1     | 1                             | \( -f \) of the best solution found so far            |
!  | 2     | 1                             | Largest upper bound of \( f \) of the nodes discarded at the last level |
!  | 3     | `cl * nmol` for each kind     | Cross-covariance block                                |
!  | 4     | `SO_NQ`                       | \( \mathbf{q} \) of the best solution                 |
!  | 5     | `SO_DFS_LEVEL_SIZE * SO_DFS_MAX_LEVEL` | Real stack of `so_dfs_*`                   |
!  | 6     | See below                     | Split matrices of the nodes in the stack              |
!
!  The split matrices are `(SO_NK, n, 2, SO_DFS_N_BRANCH)` for each of `SPLIT_MAX_LEVEL` levels of the stack
!  from the second one,
!  where `n` is the total number of the molecules.
!
!  The cross-covariance block of a kind is made of the blocks of `cb = 1 + DD * nsym` elements
!  for each pair of the molecule \( i \) and the position \( j \).
!  The block of a pair starts at the 0-based offset
!  `cb * (i - 1) + cl * (j - 1)` with `cl = cb * nmol`, and contains
!
!  - \( G_{ij} = \sum_t ( \lVert \mathbf{x}_{i,t} \rVert^2 + \lVert \mathbf{y}_{j,t} \rVert^2 ) \),
!    1 element, followed by
!  - \( C_{ijs} \) in column-major order, `DD` elements for each \( s \), the identity first.
!
!### Layout of the integer state `S`
!
!  | Order | Size                  | Content                                                          |
!  | :---- | :-------------------- | :--------------------------------------------------------------- |
!  | 1     | Number of molecules   | Position of each molecule in the best solution, 1-based within the kind |
!  | 2     | 1                     | Number of the nodes divided since `so_bb_setup`                 |
!  | 3     | 1                     | Status: 0 before the search, 1 during the search, 2 if finished  |
!  | 4     | 1                     | 1 if a node was discarded at the last level, 0 otherwise         |
!  | 5     | `SO_DFS_S_SIZE`      | Integer stack of `so_dfs_*`                                   |
!
module mod_so_bb
  use mod_dimspec_functions, only: D, DD, compute_com
  use mod_so_dimspec, only: so_dfs_node, so_dfs_child, so_dfs_has_interior, &
                            so_dfs_init, so_dfs_top, so_dfs_visit, so_dfs_push, &
                            so_dfs_level, so_dfs_upperbound, so_dfs_is_empty, so_dfs_is_full, &
                            SO_DFS_N_BRANCH, SO_DFS_LEVEL_SIZE, SO_DFS_MAX_LEVEL, SO_DFS_S_SIZE, &
                            SO_NQ, SO_NK, SO_IDENTITY, so_kvec, so_mvec, so_max, so_upper, so_argmax, &
                            so_argmax_exact, &
                            so_rotation, so_ao_num_starts, so_ao_start_point, &
                            SO_AO_START_SINGLE, SO_AO_START_SMALL, SO_AO_START_MEDIUM, SO_AO_START_LARGE
  use mod_params, only: IK, RK, RZERO, RONE, RHALF, RHUGE
  implicit none
  private

  public :: so_bb_mol_spec
  public :: so_bb
  public :: so_bb_init
  public :: so_bb_destroy
  public :: so_bb_memsize
  public :: so_bb_statsize
  public :: so_bb_setup
  public :: so_cuf_bb
  public :: so_bb_restart
  public :: so_bb_upperbound
  public :: so_bb_lowerbound
  public :: so_bb_gtotal
  public :: so_bb_rotation
  public :: so_bb_n_nodes
  public :: so_bb_n_kinds
  public :: so_bb_n_mols
  public :: so_bb_n_atoms
  public :: so_bb_log_n_comb
  public :: so_bb_symmetry
  public :: so_bb_swap_indices
  public :: so_bb_is_done
  public :: so_bb_is_exact
  public :: so_bb_region_bound
  public :: SO_AO_START_SINGLE
  public :: SO_AO_START_SMALL
  public :: SO_AO_START_MEDIUM
  public :: SO_AO_START_LARGE

  !---------------------------------------------------------------------
  ! Layout of W and q
  !---------------------------------------------------------------------

  integer(IK), parameter :: W_UPPERBOUND = 1_IK
  !! Position of the best value, \( -f \), in `W`.
  integer(IK), parameter :: W_CUT = 2_IK
  !! Position of the largest upper bound of the nodes discarded at the last level in `W`.
  integer(IK), parameter :: W_XCOV_BASE = 3_IK
  !! Position of the first element of the cross-covariance blocks in `W`.

  integer(IK), parameter :: S_NODES = 1_IK
  !! Position of the number of the nodes in `S`, after the permutation.
  integer(IK), parameter :: S_STATUS = 2_IK
  !! Position of the status in `S`, after the permutation. It is one of `STATUS_*`.
  integer(IK), parameter :: S_CUT = 3_IK
  !! Position of the flag of the nodes discarded at the last level in `S`, after the permutation.
  integer(IK), parameter :: S_STACK = 4_IK
  !! Position of the integer stack in `S`, after the permutation.
  integer(IK), parameter :: S_SIZE = S_STACK + SO_DFS_S_SIZE - 1_IK
  !! Number of the elements of `S` after the permutation.

  integer(IK), parameter :: STATUS_INIT = 0_IK
  !! The search has not been started.
  integer(IK), parameter :: STATUS_RUN = 1_IK
  !! The search has been started, and is not finished.
  integer(IK), parameter :: STATUS_DONE = 2_IK
  !! The search has been finished.

  integer(IK), parameter :: QI_NKIND = 1_IK
  !! Position of the number of the kinds in `q`.
  integer(IK), parameter :: QI_TNMOL = 2_IK
  !! Position of the total number of the molecules in `q`.
  integer(IK), parameter :: QI_TNATM = 3_IK
  !! Position of the total number of the atoms in `q`.
  integer(IK), parameter :: QI_HEADER = 3_IK
  !! Number of the elements of `q` before the parameters of each kind.

  !---------------------------------------------------------------------
  ! Parameters of so_cuf_bb
  !---------------------------------------------------------------------

  integer(IK), parameter :: MAX_AO = 50_IK
  !! Maximum number of the iterations of AO.
  integer(IK), parameter :: SPLIT_MAX_ITER = 30_IK
  !! Default of the maximum number of the iterations of `split_optimize`.
  integer(IK), parameter :: SPLIT_CHECK = 5_IK
  !! Interval of the iterations at which the progress of `split_optimize` is checked.
  integer(IK), parameter :: SPLIT_MAX_LEVEL = 5_IK
  !! Number of the levels whose split matrices are kept in `W`, from the children of the root.
  !! The deeper nodes start from `split_reference` only.
  real(RK), parameter :: SPLIT_MAX_GROWTH = 8.0_RK
  !! Limit of the elements of the split matrices relative to the initial ones.
  !! It keeps the rounding error of the bound smaller than `BB_TOL`.
#ifdef USE_REAL32
  real(RK), parameter :: BB_TOL = 1.0E-5_RK
  !! Tolerance of \( f \) relative to \( G \). It must be larger than the rounding error of the bounds.
#else
  real(RK), parameter :: BB_TOL = 1.0E-10_RK
  !! Tolerance of \( f \) relative to \( G \). It must be larger than the rounding error of the bounds.
#endif

  !| Quantities that are unchanged during the search.
  type bb_problem
    integer(IK) :: nkind = 0
    !! Number of the kinds.
    integer(IK) :: n = 0
    !! Total number of the molecules.
    integer(IK), allocatable :: off(:)
    !! Number of the molecules before each kind.
    integer(IK), allocatable :: nmol(:)
    !! Number of the molecules of each kind.
    integer(IK) :: nmol_max = 0
    !! Largest number of the molecules of a kind, i.e. the largest size of the LAPs.
    integer(IK), allocatable :: nsym(:)
    !! Number of the symmetry operations of each kind.
    real(RK), allocatable :: K(:, :, :, :)
    !! \( K_{ijs} \) as `K(:, s, i, j)`. `i` and `j` are counted through all the kinds.
    real(RK), allocatable :: lam(:, :, :)
    !! Maximum of \( \mathrm{tr}[R C_{ijs}] \) over all the rotations as `lam(s, i, j)`.
    real(RK) :: tol = RZERO
    !! Tolerance of \( f \).
    real(RK) :: scale = RZERO
    !! Typical value of \( f \) per molecule, \( G / M \) with the number of the molecules \( M \).
    logical :: exact = .false.
    !! If true, `so_upper_exact` is used for the bounds of the terms.
  end type bb_problem

  !| Specification of a kind of molecules.
  type so_bb_mol_spec
    integer(IK) :: nmol = 0
    !! Number of the molecules.
    integer(IK) :: napm = 0
    !! Number of the atoms per molecule.
    integer(IK) :: nsym = 1
    !! Number of the intramolecular symmetry operations, including the identity.
    integer(IK), allocatable :: sym(:, :)
    !! Permutations of the atoms for the operations other than the identity, `sym(napm, nsym - 1)`.
    !! The atom `t` of the reference corresponds to the atom `sym(t, s - 1)` of the target for the
    !! operation `s`.
  end type so_bb_mol_spec

  !| Header that holds the parameter block. Only `so_bb_init` and `so_bb_destroy` change it.
  type so_bb
    sequence
    integer(IK), allocatable :: q(:)
    !! Parameter block. See the module description for the layout.
  end type so_bb

contains

  !---------------------------------------------------------------------
  ! Layout of q
  !---------------------------------------------------------------------

  !| Number of the elements of the parameter block.
  pure function q_size(n_kinds, spec) result(res)
    integer(IK), intent(in) :: n_kinds
    !! Number of the kinds of the molecules.
    type(so_bb_mol_spec), intent(in) :: spec(n_kinds)
    !! Specification of each kind.
    integer(IK) :: res
    !! Number of the elements.
    integer(IK) :: k
    res = QI_HEADER + 3 * n_kinds
    do k = 1, n_kinds
      if (spec(k)%nsym > 1) res = res + spec(k)%napm * (spec(k)%nsym - 1)
    end do
  end function q_size

  !| Number of the molecules of a kind.
  pure function kind_nmol(q, k) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK), intent(in) :: k
    !! Index of the kind, 1-based.
    integer(IK) :: res
    !! Number of the molecules.
    res = q(QI_HEADER + 3 * (k - 1) + 1)
  end function kind_nmol

  !| Number of the atoms per molecule of a kind.
  pure function kind_napm(q, k) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK), intent(in) :: k
    !! Index of the kind, 1-based.
    integer(IK) :: res
    !! Number of the atoms per molecule.
    res = q(QI_HEADER + 3 * (k - 1) + 2)
  end function kind_napm

  !| Number of the symmetry operations of a kind, including the identity.
  pure function kind_nsym(q, k) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK), intent(in) :: k
    !! Index of the kind, 1-based.
    integer(IK) :: res
    !! Number of the symmetry operations.
    res = q(QI_HEADER + 3 * (k - 1) + 3)
  end function kind_nsym

  !| Position of the table of the symmetry operations of a kind.
  !
  !  The operations 2 to `nsym` are stored consecutively, `napm` elements each.
  pure function kind_sym_base(q, k) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK), intent(in) :: k
    !! Index of the kind, 1-based.
    integer(IK) :: res
    !! Position of the first element in `q`, 1-based.
    integer(IK) :: j
    res = QI_HEADER + 3 * q(QI_NKIND) + 1
    do j = 1, k - 1
      res = res + kind_napm(q, j) * MAX(0_IK, kind_nsym(q, j) - 1_IK)
    end do
  end function kind_sym_base

  !---------------------------------------------------------------------
  ! Layout of the cross-covariance blocks and the coordinates
  !---------------------------------------------------------------------

  !| Number of the elements for a pair of a molecule and a position, `cb = 1 + DD * nsym`.
  pure function xcov_cb(q, k) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK), intent(in) :: k
    !! Index of the kind, 1-based.
    integer(IK) :: res
    !! Stride between consecutive molecules.
    res = 1_IK + DD * kind_nsym(q, k)
  end function xcov_cb

  !| Number of the elements for a position, `cl = cb * nmol`.
  pure function xcov_cl(q, k) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK), intent(in) :: k
    !! Index of the kind, 1-based.
    integer(IK) :: res
    !! Stride between consecutive positions.
    res = xcov_cb(q, k) * kind_nmol(q, k)
  end function xcov_cl

  !| Number of the elements of the cross-covariance block of a kind, `cl * nmol`.
  pure function xcov_kind_sz(q, k) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK), intent(in) :: k
    !! Index of the kind, 1-based.
    integer(IK) :: res
    !! Number of the elements.
    res = xcov_cl(q, k) * kind_nmol(q, k)
  end function xcov_kind_sz

  !| Position of the cross-covariance block of a kind.
  pure function xcov_woff(q, k) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK), intent(in) :: k
    !! Index of the kind, 1-based.
    integer(IK) :: res
    !! Position of the first element in `W`, 1-based.
    integer(IK) :: j
    res = W_XCOV_BASE
    do j = 1, k - 1
      res = res + xcov_kind_sz(q, j)
    end do
  end function xcov_woff

  !| Position of the rotation \( \mathbf{q} \) of the best solution in `W`.
  pure function w_rot(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK) :: res
    !! Position of the first element.
    res = xcov_woff(q, q(QI_NKIND) + 1_IK)
  end function w_rot

  !| Position of the stack in `W`.
  pure function w_stack(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK) :: res
    !! Position of the first element.
    res = w_rot(q) + SO_NQ
  end function w_stack

  !| Position of the split matrices in `W`.
  pure function w_split(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK) :: res
    !! Position of the first element.
    res = w_stack(q) + SO_DFS_LEVEL_SIZE * SO_DFS_MAX_LEVEL
  end function w_split

  !| Number of the split matrices of a level in `W`, in elements.
  pure function split_level_size(n) result(res)
    integer(IK), intent(in) :: n
    !! Total number of the molecules.
    integer(IK) :: res
    !! Number of the elements.
    res = 2_IK * SO_NK * n * SO_DFS_N_BRANCH
  end function split_level_size

  !| Position of the coordinates of a kind.
  pure function xy_kind_off(q, k) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK), intent(in) :: k
    !! Index of the kind, 1-based.
    integer(IK) :: res
    !! Position of the first element in `X` and `Y`, 1-based.
    integer(IK) :: j
    res = 1_IK
    do j = 1, k - 1
      res = res + D * kind_nmol(q, j) * kind_napm(q, j)
    end do
  end function xy_kind_off

  !---------------------------------------------------------------------
  ! Public procedures except for the search
  !---------------------------------------------------------------------

  !| Make the parameter block from the specifications of the molecules.
  !
  !  The previous parameter block is discarded. `sym` of a kind with `nsym` > 1 should be allocated.
  !  Otherwise, its table is left zero.
  pure subroutine so_bb_init(this, n_kinds, spec)
    type(so_bb), intent(inout) :: this
    !! Header to be initialized.
    integer(IK), intent(in) :: n_kinds
    !! Number of the kinds of the molecules.
    type(so_bb_mol_spec), intent(in) :: spec(n_kinds)
    !! Specification of each kind.
    integer(IK) :: k, j, qsz, total_nmol, total_natm, sym_size
    total_nmol = 0; total_natm = 0
    do k = 1, n_kinds
      total_nmol = total_nmol + spec(k)%nmol
      total_natm = total_natm + spec(k)%nmol * spec(k)%napm
    end do
    qsz = q_size(n_kinds, spec)
    if (ALLOCATED(this%q)) deallocate (this%q)
    allocate (this%q(qsz))
    this%q = 0
    this%q(QI_NKIND) = n_kinds
    this%q(QI_TNMOL) = total_nmol
    this%q(QI_TNATM) = total_natm
    j = QI_HEADER + 1
    do k = 1, n_kinds
      this%q(j) = spec(k)%nmol; j = j + 1
      this%q(j) = spec(k)%napm; j = j + 1
      this%q(j) = spec(k)%nsym; j = j + 1
    end do
    do k = 1, n_kinds
      if (spec(k)%nsym <= 1) cycle
      sym_size = spec(k)%napm * (spec(k)%nsym - 1)
      if (ALLOCATED(spec(k)%sym)) then
        this%q(j:j + sym_size - 1) = RESHAPE(spec(k)%sym, [sym_size])
      end if
      j = j + sym_size
    end do
  end subroutine so_bb_init

  !| Number of the elements of the real state `W`. See the module description for the layout.
  pure function so_bb_memsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK) :: res
    !! Number of the elements.
    res = w_split(q) + split_level_size(q(QI_TNMOL)) * SPLIT_MAX_LEVEL - 1_IK
  end function so_bb_memsize

  !| Number of the elements of the integer state `S`. See the module description for the layout.
  pure function so_bb_statsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK) :: res
    !! Number of the elements.
    res = q(QI_TNMOL) + S_SIZE
  end function so_bb_statsize

  !| Compute the cross-covariance matrices and initialize the state.
  !
  !  The state is initialized with the identity permutation, the identity rotation and the best value of
  !  zero, which is a lower bound of the maximum of \( f \) because the average of
  !  \( \mathrm{tr}[R C] \) over the rotations is zero.
  !  The coordinates are ordered as `(D, napm, nmol)` for each kind, one kind after another.
  !  If a search has been stopped, it is discarded.
  pure subroutine so_bb_setup(q, W, S, X, Y, remove_com)
    integer(IK), intent(in)    :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    real(RK), intent(inout)    :: W(*)
    !! Real state of the search. See the module description for the layout.
    integer(IK), intent(inout) :: S(*)
    !! Integer state of the search. See the module description for the layout.
    real(RK), intent(in)       :: X(*)
    !! Reference coordinates.
    real(RK), intent(in)       :: Y(*)
    !! Target coordinates.
    logical, intent(in), optional :: remove_com
    !! If true, the centroids are removed. Otherwise, the origin is used instead of them. The default is true.
    integer(IK) :: k, i, n
    real(RK) :: CX_global(D), CY_global(D)
    n = 0_IK
    do k = 1, q(QI_NKIND)
      do i = 1, kind_nmol(q, k); S(n + i) = i; end do
      n = n + kind_nmol(q, k)
    end do
    S(n + 1:n + S_SIZE) = 0_IK
    S(n + S_STATUS) = STATUS_INIT
    call compute_com(D, q(QI_TNATM), X, CX_global)
    call compute_com(D, q(QI_TNATM), Y, CY_global)
    if (PRESENT(remove_com)) then
      if (.not. remove_com) then
        CX_global = RZERO
        CY_global = RZERO
      end if
    end if
    do k = 1, q(QI_NKIND)
      call xcov_setup_kind(q, k, W, X(xy_kind_off(q, k)), Y(xy_kind_off(q, k)), CX_global, CY_global)
    end do
    W(W_UPPERBOUND) = RZERO
    W(W_CUT) = -RHUGE
    n = w_rot(q)
    W(n:n + SO_NQ - 1) = SO_IDENTITY
  end subroutine so_bb_setup

  !| Best value found so far, \( -f = (N \, \mathrm{RMSD}^2 - G) / 2 \).
  pure function so_bb_upperbound(q, W) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    real(RK), intent(in)    :: W(*)
    !! Real state of the search. See the module description for the layout.
    real(RK) :: res
    !! \( -f \) of the best solution.
    res = W(W_UPPERBOUND)
  end function so_bb_upperbound

  !| Lower bound of the minimum of \( -f \).
  !
  !  It is obtained from the nodes that are left. It increases during the search, and is not larger than
  !  `so_bb_upperbound`. They become equal if the solution is proved to be optimal.
  !  The nodes are pruned with the tolerance `BB_TOL`\( \, G \), and it is not included in the bound.
  !
  !  It is \( -G / 2 \), i.e. that for the RMSD of zero, before the root is divided.
  pure function so_bb_lowerbound(q, W, S) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    real(RK), intent(in)    :: W(*)
    !! Real state of the search. See the module description for the layout.
    integer(IK), intent(in) :: S(*)
    !! Integer state of the search. See the module description for the layout.
    real(RK) :: res
    !! Lower bound of \( -f \).
    integer(IK) :: n, is
    n = q(QI_TNMOL)
    res = -RHALF * so_bb_gtotal(q, W)
    if (S(n + S_STATUS) /= STATUS_INIT) then
      is = w_stack(q)
      res = MAX(res, -MAX(W(W_CUT), so_dfs_upperbound(W(is), S(n + S_STACK))))
    end if
    res = MIN(res, W(W_UPPERBOUND))
  end function so_bb_lowerbound

  !| Rotation matrix \( R \) of the best solution. \( R \mathbf{y} \) is superposed on \( \mathbf{x} \).
  pure function so_bb_rotation(q, W) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    real(RK), intent(in)    :: W(*)
    !! Real state of the search. See the module description for the layout.
    real(RK) :: res(D, D)
    !! Rotation matrix.
    call so_rotation(W(w_rot(q)), res)
  end function so_bb_rotation

  !| Number of the nodes divided since `so_bb_setup`, including the root.
  !
  !  If the search has been stopped and resumed, this is the total of all the calls of `so_cuf_bb`.
  !  The bounds are computed for `SO_DFS_N_BRANCH` children or less per node.
  pure function so_bb_n_nodes(q, S) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK), intent(in) :: S(*)
    !! Integer state of the search. See the module description for the layout.
    integer(IK) :: res
    !! Number of the nodes.
    res = S(q(QI_TNMOL) + S_NODES)
  end function so_bb_n_nodes

  !| True if the search has been finished.
  !
  !  This is false before the search, and if it has been stopped by one of the conditions.
  pure function so_bb_is_done(q, S) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK), intent(in) :: S(*)
    !! Integer state of the search. See the module description for the layout.
    logical :: res
    !! True if no node is left.
    res = S(q(QI_TNMOL) + S_STATUS) == STATUS_DONE
  end function so_bb_is_done

  !| True if the solution is proved to be optimal.
  !
  !  This is false if the search has not been finished, or if a node was discarded at the last level of
  !  the stack. The solution may be optimal even if this is false.
  pure function so_bb_is_exact(q, S) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK), intent(in) :: S(*)
    !! Integer state of the search. See the module description for the layout.
    logical :: res
    !! True if no node that may contain a better solution is left.
    res = so_bb_is_done(q, S) .and. S(q(QI_TNMOL) + S_CUT) == 0_IK
  end function so_bb_is_exact

  !| Number of the kinds of the molecules.
  pure function so_bb_n_kinds(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK) :: res
    !! Number of the kinds.
    res = q(QI_NKIND)
  end function so_bb_n_kinds

  !| Total number of the molecules.
  pure function so_bb_n_mols(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK) :: res
    !! Number of the molecules.
    res = q(QI_TNMOL)
  end function so_bb_n_mols

  !| Total number of the atoms.
  pure function so_bb_n_atoms(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK) :: res
    !! Number of the atoms.
    res = q(QI_TNATM)
  end function so_bb_n_atoms

  !| Logarithm of the number of the nodes of the tree of the permutations and the symmetry operations.
  !
  !  The tree of a kind of \( n \) molecules with \( n_\mathrm{sym} \) operations has
  !  \( N_l = \prod_{i=1}^{l} (n - i + 1) n_\mathrm{sym} \) nodes at the level \( l \).
  !  The result is \( \sum \log \sum_{l=1}^{n} N_l \), where the first sum is for the kinds.
  !  It is the size of the exhaustive search, and is not used in the search over the rotations.
  pure function so_bb_log_n_comb(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    real(RK) :: res
    !! Logarithm of the number.
    integer(IK) :: k, i
    real(RK) :: r, log_n
    res = RZERO
    do k = 1, q(QI_NKIND)
      if (kind_nmol(q, k) < 1) cycle
      ! N_1 + ... + N_n = N_n (1 + (1 + (1 + ...) / b_2) / b_3 ... / b_n), where b_l is the number of the branches
      r = RZERO
      log_n = RZERO
      do i = kind_nmol(q, k), 1, -1
        associate (b => REAL(i * MAX(kind_nsym(q, k), 1_IK), RK))
          r = RONE + r / b
          log_n = log_n + LOG(b)
        end associate
      end do
      res = res + log_n + LOG(r)
    end do
  end function so_bb_log_n_comb

  !| Symmetry operations of the best solution.
  !
  !  \( s \) that maximizes \( \mathrm{tr}[R C_{i, \sigma(i), s}] \) is selected for each molecule,
  !  where \( R \) and \( \sigma \) are the rotation and the permutation of the best solution.
  pure subroutine so_bb_symmetry(q, W, S, isym)
    integer(IK), intent(in)    :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    real(RK), intent(in)       :: W(*)
    !! Real state of the search. See the module description for the layout.
    integer(IK), intent(in)    :: S(q(QI_TNMOL))
    !! Integer state of the search. Only the permutation is used.
    integer(IK), intent(inout) :: isym(q(QI_TNMOL))
    !! Symmetry operation of each molecule, 1-based. 1 is the identity.
    integer(IK) :: k, i, is, n, iw
    real(RK) :: R(D, D), v, best
    R = TRANSPOSE(so_bb_rotation(q, W))
    n = 0_IK
    do k = 1, q(QI_NKIND)
      do i = 1, kind_nmol(q, k)
        iw = xcov_woff(q, k) + xcov_cl(q, k) * (S(n + i) - 1) + xcov_cb(q, k) * (i - 1) + 1
        best = -RHUGE
        isym(n + i) = 1_IK
        do is = 1, kind_nsym(q, k)
          v = DOT_PRODUCT(RESHAPE(R, [DD]), W(iw:iw + DD - 1))
          if (v > best) then
            best = v
            isym(n + i) = is
          end if
          iw = iw + DD
        end do
      end do
      n = n + kind_nmol(q, k)
    end do
  end subroutine so_bb_symmetry

  !| Indices of the target atoms that correspond to the reference atoms.
  !
  !  The atom \( t \) of the molecule \( i \) of the reference corresponds to the atom \( s_i(t) \) of the
  !  molecule \( \sigma(i) \) of the target. The atoms are counted from 1 through all the kinds.
  pure subroutine so_bb_swap_indices(q, S, isym, IX)
    integer(IK), intent(in)    :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK), intent(in)    :: S(q(QI_TNMOL))
    !! Integer state of the search. Only the permutation is used.
    integer(IK), intent(in)    :: isym(q(QI_TNMOL))
    !! Symmetry operations given by `so_bb_symmetry`.
    integer(IK), intent(inout) :: IX(q(QI_TNATM))
    !! Index of the target atom for each reference atom.
    integer(IK) :: k, i, t, u, n, m, napm
    n = 0_IK; m = 0_IK
    do k = 1, q(QI_NKIND)
      napm = kind_napm(q, k)
      do i = 1, kind_nmol(q, k)
        do t = 1, napm
          u = t
          if (isym(n + i) > 1) u = q(kind_sym_base(q, k) + napm * (isym(n + i) - 2) + t - 1)
          IX(m + napm * (i - 1) + t) = m + napm * (S(n + i) - 1) + u
        end do
      end do
      n = n + kind_nmol(q, k)
      m = m + kind_nmol(q, k) * napm
    end do
  end subroutine so_bb_swap_indices

  !| Sum of the squared distances from the centroids, \( G = \sum_i G_{ii} \).
  !
  !  This is independent of the permutation and the rotation.
  pure function so_bb_gtotal(q, W) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    real(RK), intent(in)    :: W(*)
    !! Real state of the search. See the module description for the layout.
    real(RK) :: res
    !! \( G \).
    integer(IK) :: k, i, nmol, woff, cb_k, cl_k
    res = RZERO
    do k = 1, q(QI_NKIND)
      nmol = kind_nmol(q, k)
      woff = xcov_woff(q, k)
      cb_k = xcov_cb(q, k)
      cl_k = xcov_cl(q, k)
      do i = 1, nmol
        res = res + W(woff + (cl_k + cb_k) * (i - 1_IK))
      end do
    end do
  end function so_bb_gtotal

  !| Deallocate the parameter block. This does nothing if it is not allocated.
  pure elemental subroutine so_bb_destroy(this)
    type(so_bb), intent(inout) :: this
    !! Header to be finalized.
    if (ALLOCATED(this%q)) deallocate (this%q)
  end subroutine so_bb_destroy

  !---------------------------------------------------------------------
  ! Cross-covariance matrices
  !---------------------------------------------------------------------

  !| Compute the cross-covariance block of a kind.
  !
  !  Stores \( G_{ij} \) and \( C_{ijs} \) for all the pairs of the molecule \( i \) and the position
  !  \( j \). See the module description for the definition and the layout.
  pure subroutine xcov_setup_kind(q, k, W, X_k, Y_k, CX_in, CY_in)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK), intent(in) :: k
    !! Index of the kind, 1-based.
    real(RK), intent(inout) :: W(*)
    !! Real state of the search. See the module description for the layout.
    !! Only the block of the kind `k` is changed.
    real(RK), intent(in)    :: X_k(*)
    !! Reference coordinates of the kind, `(D, napm, nmol)`.
    real(RK), intent(in)    :: Y_k(*)
    !! Target coordinates of the kind, `(D, napm, nmol)`.
    real(RK), intent(in)    :: CX_in(D)
    !! Centroid of the whole reference structure.
    real(RK), intent(in)    :: CY_in(D)
    !! Centroid of the whole target structure.
    integer(IK) :: nmol, napm, nsym, cb_k, cl_k, woff, sym_b
    integer(IK) :: mol_i, pos_j, sym_s, atom_t, alpha
    real(RK)    :: CX(D), CY(D), GX_i, GY_j, val
    integer(IK) :: g_addr, c_addr

    nmol = kind_nmol(q, k)
    napm = kind_napm(q, k)
    nsym = kind_nsym(q, k)
    cb_k = xcov_cb(q, k)
    cl_k = xcov_cl(q, k)
    woff = xcov_woff(q, k)
    sym_b = kind_sym_base(q, k)

    CX = CX_in; CY = CY_in

    do mol_i = 1, nmol
      GX_i = RZERO
      do atom_t = 1, napm
        do alpha = 1, D
          val = X_k(alpha + D * (atom_t - 1) + D * napm * (mol_i - 1)) - CX(alpha)
          GX_i = GX_i + val * val
        end do
      end do

      do pos_j = 1, nmol
        GY_j = RZERO
        do atom_t = 1, napm
          do alpha = 1, D
            val = Y_k(alpha + D * (atom_t - 1) + D * napm * (pos_j - 1)) - CY(alpha)
            GY_j = GY_j + val * val
          end do
        end do

        g_addr = woff + cl_k * (pos_j - 1) + cb_k * (mol_i - 1)
        W(g_addr) = GX_i + GY_j

        do sym_s = 1, nsym
          c_addr = g_addr + DD * (sym_s - 1) + 1
          call xcov_pair(q, X_k, Y_k, CX, CY, napm, mol_i, pos_j, sym_s, sym_b, W(c_addr))
        end do
      end do
    end do
  end subroutine xcov_setup_kind

  !| Compute the cross-covariance matrix of a pair for a symmetry operation.
  !
  !  \[ C_{ijs} = \sum_{t=1}^{n_\mathrm{apm}} ( \mathbf{y}_{j, s(t)} - \bar{\mathbf{y}} )
  !     ( \mathbf{x}_{i,t} - \bar{\mathbf{x}} )^\top \]
  !
  !  where \( s(t) \) is the image of the atom \( t \) under the operation \( s \).
  pure subroutine xcov_pair(q, X_k, Y_k, CX, CY, napm, mol_i, pos_j, sym_s, sym_b, Cij_out)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    integer(IK), intent(in) :: napm
    !! Number of the atoms per molecule.
    integer(IK), intent(in) :: mol_i
    !! Molecule \( i \) of the reference.
    integer(IK), intent(in) :: pos_j
    !! Position \( j \), i.e. the molecule of the target.
    integer(IK), intent(in) :: sym_s
    !! Symmetry operation \( s \). 1 is the identity.
    integer(IK), intent(in) :: sym_b
    !! Position of the table of the symmetry operations in `q`.
    real(RK), intent(in)    :: X_k(*)
    !! Reference coordinates of the kind, `(D, napm, nmol)`.
    real(RK), intent(in)    :: Y_k(*)
    !! Target coordinates of the kind, `(D, napm, nmol)`.
    real(RK), intent(in)    :: CX(D)
    !! Centroid \( \bar{\mathbf{x}} \).
    real(RK), intent(in)    :: CY(D)
    !! Centroid \( \bar{\mathbf{y}} \).
    real(RK), intent(out)   :: Cij_out(DD)
    !! \( C_{ijs} \) in column-major order.
    integer(IK) :: atom_t, atom_s, alpha, beta
    real(RK)    :: Xc_t(D), Ycs_t(D), Cij(D, D)
    Cij = RZERO
    do atom_t = 1, napm
      do alpha = 1, D
        Xc_t(alpha) = X_k(alpha + D * (atom_t - 1) + D * napm * (mol_i - 1)) - CX(alpha)
      end do
      if (sym_s == 1) then
        atom_s = atom_t
      else
        atom_s = q(sym_b + napm * (sym_s - 2) + atom_t - 1)
      end if
      do alpha = 1, D
        Ycs_t(alpha) = Y_k(alpha + D * (atom_s - 1) + D * napm * (pos_j - 1)) - CY(alpha)
      end do
      do beta = 1, D
        do alpha = 1, D
          Cij(alpha, beta) = Cij(alpha, beta) + Ycs_t(alpha) * Xc_t(beta)
        end do
      end do
    end do
    Cij_out(1:DD) = RESHAPE(Cij, [DD])
  end subroutine xcov_pair

  !---------------------------------------------------------------------
  ! Linear assignment problem
  !---------------------------------------------------------------------

  !| Solve the linear assignment problem by the Hungarian algorithm.
  !
  !  \[ \min_{\pi} \sum_{a=1}^{n} F_{a, \pi(a)} \]
  pure subroutine xL_root(nmol, ld, Fa, xL_out, perm_out, dual)
    integer(IK), intent(in)  :: nmol
    !! Number of the rows and columns, \( n \).
    integer(IK), intent(in)  :: ld
    !! Leading dimension of `Fa`, `nmol` or more.
    real(RK), intent(in)     :: Fa(ld, nmol)
    !! Cost matrix \( F \), in the first `nmol` rows.
    real(RK), intent(out)    :: xL_out
    !! Minimum of the total cost.
    integer(IK), intent(out) :: perm_out(nmol)
    !! Optimal permutation. `perm_out(a)` is the column \( \pi(a) \) assigned to the row `a`.
    real(RK), intent(out), optional :: dual(nmol)
    !! Dual variable \( y_b \) of each column. The reduced cost
    !! \( ( F_{ab} - y_b ) - ( F_{a, \pi(a)} - y_{\pi(a)} ) \) is not negative.
    real(RK)    :: Fa_c(nmol, nmol), Wh(MAX(6, nmol + nmol + 6))
    integer(IK) :: i, j
    do j = 1, nmol
      do i = 1, nmol; Fa_c(i, j) = Fa(i, j); end do
    end do
    call bb_hungarian_perm(nmol, nmol, Fa_c(1, 1), Wh(1), perm_out(1))
    xL_out = Wh(1)
    if (PRESENT(dual)) dual = Wh(5:nmol + 4)
  end subroutine xL_root

  !---------------------------------------------------------------------
  ! Hungarian algorithm
  ! These are copies of get_piv and Hungarian_perm in mod_Hungarian. gfortran 10.x cannot access PURE
  ! module procedures with "use mod_xxx, only:", and generates wrong calling conventions without it.
  ! Private procedures are not affected.
  !---------------------------------------------------------------------

  !| Solve the linear assignment problem and return the permutation.
  !
  !  \[ \min_{\pi} \sum_{a=1}^{m} C_{a, \pi(a)} \]
  !
  !  If `m` or `n` is zero, the minimum is zero and `perm_out` is not set.
  pure subroutine bb_hungarian_perm(m, n, C, W, perm_out)
    integer(IK), intent(in)    :: m
    !! Number of the rows. Must not be larger than `n`.
    integer(IK), intent(in)    :: n
    !! Number of the columns.
    real(RK), intent(in)    :: C(*)
    !! Cost matrix, `(m, n)`.
    real(RK), intent(inout) :: W(*)
    !! Working memory of `2 * n + 6` elements. On exit, `W(1)` is the minimum, and
    !! `W(5:n + 4)` is the dual variables of the columns.
    integer(IK), intent(out)   :: perm_out(*)
    !! Column assigned to each row.
    integer(IK) :: iw(3 * (m + 1))
    integer(IK) :: j
    if (n == 0 .or. m == 0) then
      W(1) = RZERO
      return
    end if
    call bb_get_piv(m, n, C, iw(1), iw(n + 2), iw(2 * n + 3), &
                    W(5), W(n + 5), W(2), W(3), W(4), W(1))
    perm_out(1:m) = 0
    do j = 1, n
      if (iw(j) >= 1 .and. iw(j) <= m) perm_out(iw(j)) = j
    end do
  end subroutine bb_hungarian_perm

  !| Hungarian algorithm with the shortest augmenting paths.
  !
  !  The rows are assigned one by one. For each row, the shortest path to a free column is searched for,
  !  and the assignments along the path are exchanged. The column \( n + 1 \) is a dummy from which the
  !  search starts.
  pure subroutine bb_get_piv(m, n, C, piv, is_visited, prv, y, cij, minc, edge, cedg, res)
    integer(IK), intent(in)    :: m
    !! Number of the rows.
    integer(IK), intent(in)    :: n
    !! Number of the columns.
    real(RK), intent(in)    :: C(m, n)
    !! Cost matrix.
    integer(IK), intent(inout) :: piv(*)
    !! Row assigned to each column, or -1 if the column is free. `n + 1` elements.
    integer(IK), intent(inout) :: is_visited(*)
    !! 1 if the column is already on the tree of the paths. `n + 1` elements.
    integer(IK), intent(inout) :: prv(*)
    !! Previous column on the path. `n + 1` elements.
    real(RK), intent(inout) :: y(*)
    !! Dual variable of each column. `n + 1` elements.
    real(RK), intent(inout) :: cij(*)
    !! Length of the shortest path to each column. `n + 1` elements.
    real(RK), intent(inout) :: minc
    !! Scratch, the minimum of `cij`.
    real(RK), intent(inout) :: edge
    !! Scratch, the length of an edge.
    real(RK), intent(inout) :: cedg
    !! Scratch, the length of a path.
    real(RK), intent(inout) :: res
    !! Minimum of the total cost, or `RHUGE` if there is no assignment.
    integer(IK)                :: l, i, j, ic, ix
    l = n + 1
    do concurrent(i=1:l); piv(i) = -1; end do
    do concurrent(i=1:l); y(i) = RZERO; end do
    res = RZERO
    j_loop: do j = 1, m
      do concurrent(i=1:l); is_visited(i) = 0; end do
      do concurrent(i=1:l); prv(i) = -1; end do
      do concurrent(i=1:n); cij(i) = RHUGE; end do
      cij(l) = RZERO
      ic = l
      piv(ic) = j
      do while (piv(ic) /= -1)
        minc = RHUGE
        is_visited(ic) = 1
        ix = -1
        do i = 1, n
          if (is_visited(i) == 0) then
            edge = C(piv(ic), i) - y(i)
            if (ic < l) edge = edge - C(piv(ic), ic) + y(ic)
            cedg = cij(ic) + edge
            if (cij(i) > cedg) then; prv(i) = ic; cij(i) = cedg; end if
            if (minc > cij(i)) then; ix = i; minc = cij(i); end if
          end if
        end do
        ic = ix
        if (ic == -1) then; res = RHUGE; exit j_loop; end if
      end do
      do concurrent(i=1:n)
        if (i /= ic) cij(i) = MIN(cij(i), cij(ic))
      end do
      do concurrent(i=1:n); y(i) = y(i) + cij(i); end do
      res = res + y(ic)
      do while (ic /= l); i = prv(ic); piv(ic) = piv(i); ic = i; end do
    end do j_loop
  end subroutine bb_get_piv

  !---------------------------------------------------------------------
  ! Branch-and-bound, stage 1: setup
  !---------------------------------------------------------------------

  !| Make \( K_{ijs} \) and the maxima of \( \mathrm{tr}[R C_{ijs}] \) from the cross-covariance matrices.
  pure subroutine bb_prepare(q, W, p)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    real(RK), intent(in) :: W(*)
    !! Real state of the search, initialized by `so_bb_setup`.
    type(bb_problem), intent(out) :: p
    !! Quantities that are unchanged during the search.
    real(RK) :: q_max(SO_NQ)
    integer(IK) :: k, i, j, is, n, a, ig, jg, max_nsym
    p%nkind = q(QI_NKIND)
    p%n = q(QI_TNMOL)
    allocate (p%off(p%nkind), p%nmol(p%nkind), p%nsym(p%nkind))
    n = 0_IK; max_nsym = 1_IK
    do k = 1, p%nkind
      p%off(k) = n
      p%nmol(k) = kind_nmol(q, k)
      p%nsym(k) = kind_nsym(q, k)
      n = n + p%nmol(k)
      max_nsym = MAX(max_nsym, p%nsym(k))
    end do
    p%nmol_max = MAXVAL(p%nmol)
    allocate (p%K(SO_NK, max_nsym, n, n), p%lam(max_nsym, n, n))
    do k = 1, p%nkind
      do j = 1, p%nmol(k)
        do i = 1, p%nmol(k)
          ig = p%off(k) + i; jg = p%off(k) + j
          do is = 1, p%nsym(k)
            a = xcov_woff(q, k) + xcov_cl(q, k) * (j - 1) + xcov_cb(q, k) * (i - 1) + DD * (is - 1) + 1
            call so_kvec(RESHAPE(W(a:a + DD - 1), [D, D]), p%K(:, is, ig, jg))
            call so_max(p%K(:, is, ig, jg), p%lam(is, ig, jg), q_max)
          end do
        end do
      end do
    end do
    p%tol = BB_TOL * so_bb_gtotal(q, W)
    p%scale = so_bb_gtotal(q, W) / p%n
  end subroutine bb_prepare

  !| Obtain the initial lower bound by AO.
  !
  !  See `mod_so_dimspec` for the starting points.
  pure subroutine bb_initial_solution(p, ao_start, best, q_best, perm_best)
    type(bb_problem), intent(in) :: p
    !! Problem.
    integer(IK), intent(in) :: ao_start
    !! Set of starting points, one of `SO_AO_START_*`.
    !! `SO_AO_START_MEDIUM` is used for any other value.
    real(RK), intent(inout) :: best
    !! \( -f \) of the best solution.
    real(RK), intent(inout) :: q_best(SO_NQ)
    !! Rotation of the best solution.
    integer(IK), intent(inout) :: perm_best(*)
    !! Permutation of the best solution.
    integer(IK) :: i, set, perm(p%n)
    select case (ao_start)
    case (SO_AO_START_SINGLE, SO_AO_START_SMALL, SO_AO_START_LARGE)
      set = ao_start
    case default
      set = SO_AO_START_MEDIUM
    end select
    do i = 1, so_ao_num_starts(set)
      call bb_update_lower(p, so_ao_start_point(set, i), best, q_best, perm_best, perm)
    end do
  end subroutine bb_initial_solution

  !---------------------------------------------------------------------
  ! Branch-and-bound, stage 2: branching
  !---------------------------------------------------------------------

  !| Divide a node, and update the upper bounds of the children and the best solution.
  !
  !  The children without interior are skipped.
  pure subroutine node_divide(p, node, ub_iter, T_node, best, q_best, perm_best, ub, T)
    type(bb_problem), intent(in) :: p
    !! Problem.
    type(so_dfs_node), intent(in) :: node
    !! Node to be divided.
    integer(IK), intent(in) :: ub_iter
    !! Maximum number of the iterations of `split_optimize`.
    real(RK), intent(in) :: T_node(SO_NK, p%n, 2)
    !! Split matrices of `node`. The first element is `RHUGE` if they are not available.
    real(RK), intent(inout) :: best
    !! \( -f \) of the best solution.
    real(RK), intent(inout) :: q_best(SO_NQ)
    !! Rotation of the best solution.
    integer(IK), intent(inout) :: perm_best(*)
    !! Permutation of the best solution.
    real(RK), intent(out) :: ub(SO_DFS_N_BRANCH)
    !! Upper bounds of the children. It is `-RHUGE` if the child has no interior.
    real(RK), intent(out) :: T(SO_NK, p%n, 2, SO_DFS_N_BRANCH)
    !! Split matrices of the children, in the same form as `T_node`.
    type(so_dfs_node) :: child
    integer(IK) :: ic
    do ic = 1, SO_DFS_N_BRANCH
      ub(ic) = -RHUGE
      T(:, :, :, ic) = RHUGE
      child = so_dfs_child(node, ic)
      if (.not. so_dfs_has_interior(child)) cycle
      call node_evaluate(p, child, ub_iter, T_node, best, q_best, perm_best, T(:, :, :, ic))
      ub(ic) = child%ub
    end do
  end subroutine node_divide

  !---------------------------------------------------------------------
  ! Branch-and-bound, stage 3: bounding
  !---------------------------------------------------------------------

  !| Update the upper bound of a node, and the best solution.
  !
  !  The latter two steps are skipped if the node is pruned by the first upper bound.
  pure subroutine node_evaluate(p, node, ub_iter, T_parent, best, q_best, perm_best, T)
    type(bb_problem), intent(in) :: p
    !! Problem.
    type(so_dfs_node), intent(inout) :: node
    !! Node. `ub` is updated.
    integer(IK), intent(in) :: ub_iter
    !! Maximum number of the iterations of `split_optimize`.
    real(RK), intent(in) :: T_parent(SO_NK, p%n, 2)
    !! Split matrices of the parent. The first element is `RHUGE` if they are not available.
    real(RK), intent(inout) :: best
    !! \( -f \) of the best solution.
    real(RK), intent(inout) :: q_best(SO_NQ)
    !! Rotation of the best solution.
    integer(IK), intent(inout) :: perm_best(*)
    !! Permutation of the best solution.
    real(RK), intent(inout) :: T(SO_NK, p%n, 2)
    !! Split matrices of the node. They are not changed if the last step is skipped.
    real(RK) :: ub
    integer(IK) :: perm(p%n)
    node%ub = MIN(node%ub, upper_by_pairs(p, node, prune_threshold(p, best)))
    if (node%ub <= prune_threshold(p, best)) return
    call bb_update_lower(p, node%center, best, q_best, perm_best, perm)
    if (.not. (node%has_cone .or. p%exact)) return
    call split_optimize(p, node, perm, prune_threshold(p, best), ub_iter, T_parent, ub, T)
    node%ub = MIN(node%ub, ub)
  end subroutine node_evaluate

  !| Value that the upper bound of a node must exceed. Otherwise, the node is pruned,
  !  because it has no solution better than the best one by more than the tolerance.
  pure function prune_threshold(p, best) result(res)
    type(bb_problem), intent(in) :: p
    !! Problem.
    real(RK), intent(in) :: best
    !! \( -f \) of the best solution.
    real(RK) :: res
    !! Threshold of the upper bound of \( f \).
    res = -best + p%tol
  end function prune_threshold

  !| First upper bound of a node: the LAP on the bounds of the pairs.
  !
  !  \[ u_1 = \max_{\sigma} \sum_i \max_s u(K_{i, \sigma(i), s}) \]
  !
  !  where \( u(K) \) is the smaller of `so_upper` and the maximum over all the rotations.
  !  If `p%exact` is true, it is `so_upper_exact`. See `upper_by_exact`.
  pure function upper_by_pairs(p, node, target) result(res)
    type(bb_problem), intent(in) :: p
    !! Problem.
    type(so_dfs_node), intent(in) :: node
    !! Node. Only the maxima over all the rotations are used if `has_cone` and `p%exact` are false.
    real(RK), intent(in) :: target
    !! Value with which the node is pruned. It is used only if `p%exact` is true.
    real(RK) :: res
    !! Upper bound.
    real(RK) :: F(p%nmol_max, p%nmol_max), v, u, cost
    integer(IK) :: k, i, j, is, ig, jg, perm_k(p%nmol_max)
    if (p%exact) then
      call upper_by_exact(p, node, target, res)
      return
    end if
    res = RZERO
    do k = 1, p%nkind
      do j = 1, p%nmol(k)
        do i = 1, p%nmol(k)
          ig = p%off(k) + i; jg = p%off(k) + j
          v = -RHUGE
          do is = 1, p%nsym(k)
            u = p%lam(is, ig, jg)
            if (u <= v) cycle
            if (node%has_cone) u = MIN(u, so_upper(node, p%K(:, is, ig, jg)))
            v = MAX(v, u)
          end do
          F(i, j) = -v
        end do
      end do
      call xL_root(p%nmol(k), p%nmol_max, F, cost, perm_k)
      res = res - cost
    end do
  end function upper_by_pairs

  !| Second upper bound of a node for given split matrices, \( u(A, B) \) of the module description.
  !
  !  The direction is the opposite of a subgradient of \( u(A, B) \). Let \( \mathbf{m}_0 \) be the coefficients
  !  that give the maximum of the first term, and \( \mathbf{m}_i \) be those of the molecule \( i \)
  !  in the optimal assignment. See `so_argmax`.
  !
  !  \[ \Delta A_i = \Delta B_{\sigma(i)} = \mathbf{m}_i - \mathbf{m}_0 \]
  !
  !  It is zero if all the terms choose the same rotation.
  pure subroutine upper_by_split(p, node, target, T, ub, dT)
    type(bb_problem), intent(in) :: p
    !! Problem.
    type(so_dfs_node), intent(in) :: node
    !! Node. `has_cone` must be true if `p%exact` is false.
    real(RK), intent(in) :: target
    !! Value with which the node is pruned. It is used only if `p%exact` is true.
    real(RK), intent(in) :: T(SO_NK, p%n, 2)
    !! Split matrices, \( A_i \) as `T(:, i, 1)` and \( B_j \) as `T(:, j, 2)`.
    !! `i` and `j` are counted through all the kinds.
    real(RK), intent(out) :: ub
    !! Upper bound.
    real(RK), intent(out) :: dT(SO_NK, p%n, 2)
    !! Direction in which the bound decreases, in the same form as `T`.
    !! It is not significant if `p%exact` is true and `ub` is not larger than `target`.
    real(RK) :: F(p%nmol_max, p%nmol_max), q_max(SO_NQ), m0(SO_NK), m(SO_NK), x, x_max, cost
    integer(IK) :: k, i, j, is, ig, jg, perm_k(p%nmol_max)
    if (p%exact) then
      call upper_by_exact(p, node, target, ub, T, dT)
      return
    end if
    m = SUM(T(:, :, 1), 2) + SUM(T(:, :, 2), 2)
    call so_argmax(node, m, ub, m0)
    call so_max(m, x, q_max)
    if (x < ub) then
      ub = x
      m0 = so_mvec(q_max)
    end if
    do k = 1, p%nkind
      do j = 1, p%nmol(k)
        jg = p%off(k) + j
        do i = 1, p%nmol(k)
          ig = p%off(k) + i
          x_max = -RHUGE
          do is = 1, p%nsym(k)
            x_max = MAX(x_max, so_upper(node, p%K(:, is, ig, jg) - T(:, ig, 1) - T(:, jg, 2)))
          end do
          F(i, j) = -x_max
        end do
      end do
      call xL_root(p%nmol(k), p%nmol_max, F, cost, perm_k)
      ub = ub - cost
      do i = 1, p%nmol(k)
        ig = p%off(k) + i; jg = p%off(k) + perm_k(i)
        x_max = -RHUGE
        do is = 1, p%nsym(k)
          call so_argmax(node, p%K(:, is, ig, jg) - T(:, ig, 1) - T(:, jg, 2), x, m)
          if (x <= x_max) cycle
          x_max = x
          dT(:, ig, 1) = m - m0
        end do
        dT(:, jg, 2) = dT(:, ig, 1)
      end do
    end do
  end subroutine upper_by_split

  !| The bounds of `upper_by_pairs` and `upper_by_split` with the exact maxima of the terms.
  !
  !  `so_argmax_exact` is slow, so it is called only for the terms that are necessary.
  !
  !  1. Solve the LAPs with the bounds that are easily obtained: `so_upper`, or the maxima over all the rotations
  !     if it is not available.
  !  2. Replace the terms in the optimal assignment with the exact maxima, and solve the LAP again.
  !  3. Repeat 2 until all the terms in the optimal assignment are exact.
  !
  !  The result is the same as that with the exact maxima of all the terms: the LAP is solved with upper bounds
  !  of them, so its value is not smaller, and the assignment obtained at the end has the value with the exact ones,
  !  so it is not larger. The LAP gives an upper bound at every step, and the rest of the steps are skipped
  !  if it is not larger than `target`. Then, the result is larger than that with the exact maxima, but the node
  !  is pruned by either of them.
  pure subroutine upper_by_exact(p, node, target, ub, T, dT)
    type(bb_problem), intent(in) :: p
    !! Problem.
    type(so_dfs_node), intent(in) :: node
    !! Node. `has_cone` may be false.
    real(RK), intent(in) :: target
    !! Value with which the node is pruned.
    real(RK), intent(out) :: ub
    !! Upper bound.
    real(RK), intent(in), optional :: T(SO_NK, p%n, 2)
    !! Split matrices. See `upper_by_split`. They are zero if this is not given.
    real(RK), intent(out), optional :: dT(SO_NK, p%n, 2)
    !! Direction in which the bound decreases. It is zero if `ub` is not larger than `target`.
    real(RK) :: F(p%nmol_max, p%nmol_max, p%nkind), G(SO_NK, p%nmol_max, p%nmol_max), cost(p%nkind)
    real(RK) :: K(SO_NK), m0(SO_NK), m(SO_NK), u0, x
    integer(IK) :: kd, i, j, is, perm(p%nmol_max, p%nkind)
    logical :: is_exact(p%nmol_max, p%nmol_max), is_changed

    if (PRESENT(dT)) dT = RZERO
    u0 = RZERO
    K = RZERO
    if (PRESENT(T)) then
      K = SUM(T(:, :, 1), 2) + SUM(T(:, :, 2), 2)
      call easy_bound(K, u0)
    end if
    do kd = 1, p%nkind
      do j = 1, p%nmol(kd)
        do i = 1, p%nmol(kd)
          F(i, j, kd) = RHUGE
          do is = 1, p%nsym(kd)
            call pair_bound(kd, i, j, is, x)
            F(i, j, kd) = MIN(F(i, j, kd), -x)
          end do
        end do
      end do
      call xL_root(p%nmol(kd), p%nmol_max, F(1, 1, kd), cost(kd), perm(1, kd))
    end do
    ub = u0 - SUM(cost)
    if (ub <= target) return

    if (PRESENT(T)) then
      call so_argmax_exact(node, K, x, m0)
      u0 = MIN(u0, x)
      ub = u0 - SUM(cost)
      if (ub <= target) return
    end if

    do kd = 1, p%nkind
      is_exact = .false.
      do
        is_changed = .false.
        do i = 1, p%nmol(kd)
          j = perm(i, kd)
          if (is_exact(i, j)) cycle
          call pair_exact(kd, i, j, F(i, j, kd), G(:, i, j))
          is_exact(i, j) = .true.
          is_changed = .true.
        end do
        if (.not. is_changed) exit
        call xL_root(p%nmol(kd), p%nmol_max, F(1, 1, kd), cost(kd), perm(1, kd))
        ub = u0 - SUM(cost)
        if (ub <= target) then
          if (PRESENT(dT)) dT = RZERO
          return
        end if
      end do
      if (.not. PRESENT(dT)) cycle
      do i = 1, p%nmol(kd)
        j = perm(i, kd)
        m = G(:, i, j) - m0
        dT(:, p%off(kd) + i, 1) = m
        dT(:, p%off(kd) + j, 2) = m
      end do
    end do

  contains

    !| Bound of a term without `so_argmax_exact`.
    pure subroutine easy_bound(K, x)
      real(RK), intent(in) :: K(SO_NK)
      !! Matrix of the term.
      real(RK), intent(out) :: x
      !! Upper bound.
      real(RK) :: q(SO_NQ)
      if (node%has_cone) then
        x = so_upper(node, K)
      else
        call so_max(K, x, q)
      end if
    end subroutine easy_bound

    !| Matrix of a pair of molecules.
    pure function pair_matrix(kd, i, j, is) result(res)
      integer(IK), intent(in) :: kd
      !! Kind.
      integer(IK), intent(in) :: i
      !! Molecule of the reference, 1-based within the kind.
      integer(IK), intent(in) :: j
      !! Molecule of the target, 1-based within the kind.
      integer(IK), intent(in) :: is
      !! Symmetry operation.
      real(RK) :: res(SO_NK)
      !! Matrix.
      res = p%K(:, is, p%off(kd) + i, p%off(kd) + j)
      if (PRESENT(T)) res = res - T(:, p%off(kd) + i, 1) - T(:, p%off(kd) + j, 2)
    end function pair_matrix

    !| Bound of a pair without `so_argmax_exact`.
    pure subroutine pair_bound(kd, i, j, is, x)
      integer(IK), intent(in) :: kd, i, j, is
      !! See `pair_matrix`.
      real(RK), intent(out) :: x
      !! Upper bound.
      if (PRESENT(T)) then
        call easy_bound(pair_matrix(kd, i, j, is), x)
      else
        x = p%lam(is, p%off(kd) + i, p%off(kd) + j)
        if (node%has_cone) x = MIN(x, so_upper(node, pair_matrix(kd, i, j, is)))
      end if
    end subroutine pair_bound

    !| Exact maximum of a pair for the best symmetry operation.
    !
    !  The operations are examined in the order of `pair_bound`, until the rest cannot be the best.
    pure subroutine pair_exact(kd, i, j, f, m)
      integer(IK), intent(in) :: kd, i, j
      !! See `pair_matrix`.
      real(RK), intent(out) :: f
      !! Maximum with the opposite sign.
      real(RK), intent(out) :: m(SO_NK)
      !! Subgradient.
      real(RK) :: u(p%nsym(kd)), x, mx(SO_NK)
      integer(IK) :: is, l
      do is = 1, p%nsym(kd)
        call pair_bound(kd, i, j, is, u(is))
      end do
      f = RHUGE
      m = RZERO
      do l = 1, p%nsym(kd)
        is = MAXLOC(u, 1)
        if (u(is) <= -f) exit
        call so_argmax_exact(node, pair_matrix(kd, i, j, is), x, mx)
        x = MIN(x, u(is))
        u(is) = -RHUGE
        if (x <= -f) cycle
        f = -x
        m = mx
      end do
    end subroutine pair_exact

  end subroutine upper_by_exact

  !| Minimize `upper_by_split` with respect to the split matrices, until the node is pruned.
  !
  !  1. Start from `split_reference`, or from the mean of it and the matrices of the parent
  !     if the latter gives the smaller bound. The matrices of the parent are for the whole region of the
  !     parent, and `split_reference` is for the center of the node. Their mean is usually better than both.
  !  2. Move along the direction of `upper_by_split` with the step of Polyak,
  !     \( ( u - u_{\mathrm{target}} ) / \lVert \Delta \rVert^2 \), where \( u_{\mathrm{target}} \) is the
  !     threshold of the pruning. If the direction has a negative component along the last one,
  !     a part of the last one is added for avoiding zigzags
  !     (P. M. Camerini, L. Fratta and F. Maffioli, Math. Program. Study 3, 26 (1975)).
  !  3. Stop if the bound is not larger than the target, or if it is not expected to reach the target in
  !     the rest of the iterations at the present rate.
  !
  !  The bound does not decrease monotonically, so the best one is returned.
  pure subroutine split_optimize(p, node, perm, target, max_iter, T_parent, ub, T)
    type(bb_problem), intent(in) :: p
    !! Problem.
    type(so_dfs_node), intent(in) :: node
    !! Node. `has_cone` must be true if `p%exact` is false.
    integer(IK), intent(in) :: perm(p%n)
    !! Best permutation at the center, 1-based within the kind.
    real(RK), intent(in) :: target
    !! Value with which the node is pruned.
    integer(IK), intent(in) :: max_iter
    !! Maximum number of the iterations. If it is not positive, only the bound of `split_reference` is computed.
    real(RK), intent(in) :: T_parent(SO_NK, p%n, 2)
    !! Split matrices of the parent. The first element is `RHUGE` if they are not available.
    real(RK), intent(out) :: ub
    !! Upper bound.
    real(RK), intent(out) :: T(SO_NK, p%n, 2)
    !! Split matrices that give `ub`.
    real(RK), parameter :: DEFLECTION = 1.5_RK
    real(RK) :: Tx(SO_NK, p%n, 2), dT(SO_NK, p%n, 2), dx(SO_NK, p%n, 2), dl(SO_NK, p%n, 2), x, last, nrm, T_max
    integer(IK) :: it
    call split_reference(p, node, perm, T)
    call upper_by_split(p, node, target, T, ub, dT)
    if (max_iter < 1 .or. ub <= target) return
    T_max = SPLIT_MAX_GROWTH * MAX(p%scale, MAXVAL(ABS(T)))
    if (T_parent(1, 1, 1) < RHUGE) then
      Tx = 0.5_RK * (T + T_parent)
      call upper_by_split(p, node, target, Tx, x, dx)
      if (x < ub) then
        ub = x; T = Tx; dT = dx
      end if
    end if
    Tx = T; x = ub; last = ub; dl = RZERO; nrm = RZERO
    do it = 1, max_iter
      if (ub <= target) exit
      if (nrm > RZERO) dT = dT + MAX(RZERO, -DEFLECTION * SUM(dl * dT) / nrm) * dl
      nrm = SUM(dT**2)
      if (nrm <= EPSILON(RONE)) exit   ! all the terms choose the same rotation
      dl = dT
      Tx = Tx + (x - target) / nrm * dT
      if (MAXVAL(ABS(Tx)) > T_max) exit
      call upper_by_split(p, node, target, Tx, x, dT)
      if (x < ub) then
        ub = x; T = Tx
      end if
      if (it == 1) last = ub
      if (MODULO(it, SPLIT_CHECK) /= 0) cycle
      if ((last - ub) * (max_iter - it) < (ub - target) * SPLIT_CHECK) exit
      last = ub
    end do
  end subroutine split_optimize

  !| Second upper bound of a region, for testing `split_optimize` without the search.
  !
  !  The search does not show an error of the bound if AO finds the best solution by chance,
  !  so the bound should be compared with the values of \( f \) in the region.
  pure subroutine so_bb_region_bound(q, W, node, target, ub_iter, T_parent, ub, T, exact)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    real(RK), intent(in) :: W(*)
    !! Real state of the search, initialized by `so_bb_setup`.
    type(so_dfs_node), intent(in) :: node
    !! Region.
    real(RK), intent(in) :: target
    !! Value of \( f \) at which the iterations are stopped.
    integer(IK), intent(in) :: ub_iter
    !! Maximum number of the iterations.
    real(RK), intent(in) :: T_parent(SO_NK, q(2), 2)
    !! Split matrices of the parent. The first element is `RHUGE` if they are not available.
    real(RK), intent(out) :: ub
    !! Upper bound of \( f \) in the region. It is `RHUGE` if the region is too large.
    real(RK), intent(out) :: T(SO_NK, q(2), 2)
    !! Split matrices that give `ub`.
    logical, intent(in), optional :: exact
    !! If true, the exact maxima of the terms are used. See `so_cuf_bb`. The default is false.
    type(bb_problem) :: p
    real(RK) :: best, q_best(SO_NQ)
    integer(IK) :: perm(q(2)), perm_best(q(2))
    ub = RHUGE
    T = RHUGE
    call bb_prepare(q, W, p)
    if (PRESENT(exact)) p%exact = exact
    if (node%is_root .or. .not. (node%has_cone .or. p%exact)) return
    best = RZERO
    call bb_update_lower(p, node%center, best, q_best, perm_best, perm)
    call split_optimize(p, node, perm, target, ub_iter, T_parent, ub, T)
  end subroutine so_bb_region_bound

  !| Split matrices made from the best solution at the center of a node, the reference.
  !
  !  The positions are relabeled so that the reference permutation is the identity. Let \( K^0_{ij} \) be
  !  \( K_{ijs} \) with the best \( s \) at the center of the node. The matrices are
  !
  !  \[ A_i = U_i, \qquad B_j = K^0_{jj} - U_j \]
  !
  !  with \( U_i \) of `reference_potential`. Then, \( \sum_i A_i + \sum_j B_j = \sum_i K^0_{ii} \)
  !  is the matrix of the reference, and the other term of `upper_by_split` is the gain from the reference,
  !
  !  \[ \sum_i K_{i, \sigma(i), s} - \sum_i K^0_{ii} = \sum_i D_{i, \sigma(i), s}, \qquad
  !     D_{ijs} = K_{ijs} - K^0_{jj} - U_i + U_j \]
  !
  !  The LAP gives zero if the reference is the best everywhere in the node. Then, the bound is not larger
  !  than the maximum over the rotations for the reference, which is the value of a solution, and the node is
  !  pruned. The search would not terminate with `upper_by_pairs` only, because its error is proportional
  !  to the size of the node, whereas the decrease of \( f \) around the optimum is quadratic.
  pure subroutine split_reference(p, node, perm, T)
    type(bb_problem), intent(in) :: p
    !! Problem.
    type(so_dfs_node), intent(in) :: node
    !! Node.
    integer(IK), intent(in) :: perm(p%n)
    !! Permutation of the reference, 1-based within the kind. It must be the best one at the center.
    real(RK), intent(out) :: T(SO_NK, p%n, 2)
    !! Split matrices, in the same form as those of `upper_by_split`.
    real(RK) :: F(p%nmol_max, p%nmol_max), K0(SO_NK, p%nmol_max, p%nmol_max), U(SO_NK, p%nmol_max), m(SO_NK), x, x_max
    integer(IK) :: k, i, j, is, ig, jg
    m = so_mvec(node%center)
    do k = 1, p%nkind
      do j = 1, p%nmol(k)
        jg = p%off(k) + perm(p%off(k) + j)
        do i = 1, p%nmol(k)
          ig = p%off(k) + i
          x_max = -RHUGE
          do is = 1, p%nsym(k)
            x = DOT_PRODUCT(m, p%K(:, is, ig, jg))
            if (x <= x_max) cycle
            x_max = x
            K0(:, i, j) = p%K(:, is, ig, jg)
          end do
          F(i, j) = -x_max
        end do
      end do
      call reference_potential(p%nmol(k), p%nmol_max, F, K0, p%scale, node%radius, U)
      do j = 1, p%nmol(k)
        jg = p%off(k) + perm(p%off(k) + j)
        T(:, p%off(k) + j, 1) = U(:, j)
        T(:, jg, 2) = K0(:, j, j) - U(:, j)
      end do
    end do
  end subroutine split_reference

  !| Matrices \( U_i \) of `split_reference`.
  !
  !  They are the solution of the weighted least squares
  !
  !  \[ \min_U \sum_{i \ne j} w_{ij} \lVert K^0_{ij} - K^0_{jj} - U_i + U_j \rVert^2, \qquad
  !     w_{ij} = ( r_{ij} + \delta )^{-2} \]
  !
  !  where \( r_{ij} \ge 0 \) is the reduced cost of the LAP at the center, and \( \delta \) is proportional
  !  to the size of the node. The pairs with \( r_{ij} \approx 0 \) may belong to another assignment as good
  !  as the reference. Their \( D_{ij} \) cancel each other in the sum but not in the sum of the bounds, and
  !  therefore must be small individually. Any \( U_i \) gives a valid bound, so the error of the solution
  !  does not matter.
  !
  !  The normal equations have the Laplacian of the graph with the weights \( w_{ij} + w_{ji} \). It is
  !  solved by elimination with \( U_1 = 0 \), where the diagonal is always minus the sum of the others.
  pure subroutine reference_potential(n, ld, F, K0, scale, radius, U)
    integer(IK), intent(in) :: n
    !! Number of the molecules of the kind.
    integer(IK), intent(in) :: ld
    !! Leading dimension of `F` and `K0`, `n` or more.
    real(RK), intent(in) :: F(ld, n)
    !! Cost matrix at the center of the node. The identity must be the best assignment.
    real(RK), intent(in) :: K0(SO_NK, ld, n)
    !! \( K^0_{ij} \).
    real(RK), intent(in) :: scale
    !! Typical value of `F`.
    real(RK), intent(in) :: radius
    !! Size of the node.
    real(RK), intent(out) :: U(SO_NK, n)
    !! \( U_i \).
    real(RK) :: wt(n, n), L(n, n), y(n), cost, a
    integer(IK) :: i, j, perm_k(n)
    U = RZERO
    if (n < 2 .or. scale <= RZERO) return
    call xL_root(n, ld, F, cost, perm_k, y)
    do j = 1, n
      do i = 1, n
        wt(i, j) = (MAX(RZERO, F(i, j) - F(i, i) + y(i) - y(j)) / scale + radius + EPSILON(RONE))**(-2)
      end do
    end do
    do j = 1, n
      do i = 1, n
        L(i, j) = wt(i, j) + wt(j, i)
        if (i == j) cycle
        U(:, i) = U(:, i) + wt(i, j) * (K0(:, i, j) - K0(:, j, j)) - wt(j, i) * (K0(:, j, i) - K0(:, i, i))
      end do
    end do
    do i = n, 2, -1
      L(i, i) = SUM(L(i, 1:i - 1))
      do j = 1, i - 1
        a = L(j, i) / L(i, i)
        L(j, 1:i - 1) = L(j, 1:i - 1) + a * L(i, 1:i - 1)
        U(:, j) = U(:, j) + a * U(:, i)
      end do
    end do
    U(:, 1) = RZERO
    do i = 2, n
      do j = 2, i - 1
        U(:, i) = U(:, i) + L(i, j) * U(:, j)
      end do
      U(:, i) = U(:, i) / L(i, i)
    end do
  end subroutine reference_potential

  !| Update the lower bound, i.e. the best solution, by AO from a rotation.
  !
  !  AO repeats `ao_step` until the value is not improved. The permutation of the first step is also
  !  returned. It is the best one at the starting point, and is used as the reference of
  !  `split_reference`.
  pure subroutine bb_update_lower(p, q_start, best, q_best, perm_best, perm)
    type(bb_problem), intent(in) :: p
    !! Problem.
    real(RK), intent(in) :: q_start(SO_NQ)
    !! Starting point.
    real(RK), intent(inout) :: best
    !! \( -f \) of the best solution.
    real(RK), intent(inout) :: q_best(SO_NQ)
    !! Rotation of the best solution.
    integer(IK), intent(inout) :: perm_best(*)
    !! Permutation of the best solution.
    integer(IK), intent(out) :: perm(p%n)
    !! Best permutation at `q_start`, 1-based within the kind.
    real(RK) :: q_cur(SO_NQ), q_new(SO_NQ), val, val_prev
    integer(IK) :: it, perm_cur(p%n)
    q_cur = q_start
    val_prev = -RHUGE
    do it = 1, MAX_AO
      call ao_step(p, q_cur, perm_cur, q_new, val)
      if (it == 1) perm = perm_cur
      if (val > -best) then
        best = -val
        q_best = q_new
        perm_best(1:p%n) = perm_cur
      end if
      if (val <= val_prev + p%tol) exit
      val_prev = val
      q_cur = q_new
    end do
  end subroutine bb_update_lower

  !| One step of AO: the best assignment at a rotation, and the best rotation for the assignment.
  pure subroutine ao_step(p, q_cur, perm, q_new, val)
    type(bb_problem), intent(in) :: p
    !! Problem.
    real(RK), intent(in) :: q_cur(SO_NQ)
    !! Rotation at which the LAP is solved.
    integer(IK), intent(out) :: perm(p%n)
    !! Permutation, 1-based within the kind.
    real(RK), intent(out) :: q_new(SO_NQ)
    !! Best rotation for the assignment.
    real(RK), intent(out) :: val
    !! Value of the solution, \( \sum_i \mathrm{tr}[R C_{i, \sigma(i), s_i}] \) at `q_new`.
    real(RK) :: F(p%nmol_max, p%nmol_max), K_sum(SO_NK), m(SO_NK), v, u
    integer(IK) :: k, i, j, is, ig, jg, is_best(p%nmol_max, p%nmol_max), perm_k(p%nmol_max)
    m = so_mvec(q_cur)
    K_sum = RZERO
    perm = 0_IK
    do k = 1, p%nkind
      do j = 1, p%nmol(k)
        do i = 1, p%nmol(k)
          ig = p%off(k) + i; jg = p%off(k) + j
          v = -RHUGE
          is_best(i, j) = 1_IK
          do is = 1, p%nsym(k)
            u = DOT_PRODUCT(m, p%K(:, is, ig, jg))
            if (u > v) then
              v = u; is_best(i, j) = is
            end if
          end do
          F(i, j) = -v
        end do
      end do
      call xL_root(p%nmol(k), p%nmol_max, F, v, perm_k)
      do i = 1, p%nmol(k)
        ig = p%off(k) + i; j = perm_k(i)
        perm(ig) = j
        K_sum = K_sum + p%K(:, is_best(i, j), ig, p%off(k) + j)
      end do
    end do
    call so_max(K_sum, val, q_new)
  end subroutine ao_step

  !---------------------------------------------------------------------
  ! Branch-and-bound
  !---------------------------------------------------------------------

  !| Depth-first branch-and-bound over the rotations.
  !
  !  1. Setup: compute \( K_{ijs} \) (`bb_prepare`), and obtain the initial lower bound by AO
  !     (`bb_initial_solution`). Push the root (`so_dfs_init`).
  !  2. Take the next node that is not pruned (`so_dfs_top`).
  !  3. Divide it into `SO_DFS_N_BRANCH` children, and update the upper bound of each child and
  !     the lower bound (`node_divide`).
  !     Push the children (`so_dfs_push`).
  !  4. Repeat 2 and 3 until the stack is empty, or one of the conditions for the stop is satisfied.
  !
  !  See the module description for the nodes, the bounds, the stack and the conditions.
  !
  !  If the search is stopped, the result is the best solution found so far, and `so_bb_is_done`
  !  returns false. It can be resumed by `so_bb_restart`. If this is called for a stopped search,
  !  it is the same as `so_bb_restart`. Nothing is done if the search has been finished.
  !
  !  The number of the molecules is not limited.
  !  If there are no molecules, the search is finished without dividing a node.
  pure subroutine so_cuf_bb(q, W, S, max_iter, ao_start, ub_iter, &
                             cutoff, ub_cutoff, difflim, maxeval, difflim_absolute, exact, exact_depth)
    integer(IK), intent(in)           :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    real(RK), intent(inout)           :: W(*)
    !! Real state of the search, initialized by `so_bb_setup`.
    integer(IK), intent(inout)        :: S(*)
    !! Integer state of the search, initialized by `so_bb_setup`.
    integer(IK), intent(in), optional :: max_iter
    !! Maximum number of the nodes to be divided in this call.
    !! The default is `HUGE(max_iter)`, i.e. not limited.
    integer(IK), intent(in), optional :: ao_start
    !! Set of starting points of the initial AO, one of `SO_AO_START_*`. See `mod_so_dimspec`.
    !! The default is `SO_AO_START_MEDIUM`, which is also used for any other value.
    !! It changes the initial lower bound, and does not change the exactness.
    !! It is ignored if the search is resumed.
    integer(IK), intent(in), optional :: ub_iter
    !! Maximum number of the iterations of the upper bound of a node, `split_optimize`.
    !! The default is `SPLIT_MAX_ITER`. The larger it is, the fewer the nodes are, and the longer
    !! the time per node is. The bound is not iterated if it is zero or less.
    !! It does not change the exactness.
    real(RK), intent(in), optional    :: cutoff
    !! The search is stopped if the lower bound of the RMSD is `cutoff` or larger.
    !! The default is not limited.
    real(RK), intent(in), optional    :: ub_cutoff
    !! The search is stopped if the upper bound of the RMSD, i.e. the RMSD of the best solution found so far,
    !! is `ub_cutoff` or larger after dividing a node. The default is not limited.
    real(RK), intent(in), optional    :: difflim
    !! The search is stopped if the difference between the squares of the upper and lower bounds of the RMSD
    !! is smaller than `difflim` \( G / N \) with the number of the atoms \( N \). The default is zero.
    integer(IK), intent(in), optional :: maxeval
    !! The search is stopped if the total number of the nodes, `so_bb_n_nodes`, is `maxeval` or larger.
    !! If it is zero, a node is divided regardless of the number and the other conditions except `max_iter`.
    !! If it is negative, the number is not limited, which is the default.
    logical, intent(in), optional     :: difflim_absolute
    !! If true, the threshold for `difflim` is 2 `difflim`**2 instead of `difflim` \( G / N \).
    !! The default is false.
    logical, intent(in), optional     :: exact
    !! If true, the exact maximum in the region is used as the bound of a term. See the module description.
    !! It does not change the exactness of the solution. The default is false.
    integer(IK), intent(in), optional :: exact_depth
    !! Largest depth of the nodes for which `exact` is effective, where that of the children of the root is 1.
    !! It is the same as `exact=.false.` if it is zero. If it is negative, the depth is not limited,
    !! which is the default.
    integer(IK) :: start
    start = SO_AO_START_MEDIUM
    if (PRESENT(ao_start)) start = ao_start
    call bb_search(q, W, S, start, max_iter, ub_iter, cutoff, ub_cutoff, difflim, maxeval, difflim_absolute, &
                   exact, exact_depth)
  end subroutine so_cuf_bb

  !| Resume the search that has been stopped by one of the conditions.
  !
  !  The search is continued from the next node with the best solution found so far.
  !  The conditions of the previous calls are not kept, and those of this call are used.
  !  The search is continued to the end if none of them is given.
  !
  !  Nothing is done if the search has been finished. If it has not been started after `so_bb_setup`,
  !  this is the same as `so_cuf_bb`.
  pure subroutine so_bb_restart(q, W, S, max_iter, ub_iter, &
                                 cutoff, ub_cutoff, difflim, maxeval, difflim_absolute, exact, exact_depth)
    integer(IK), intent(in)           :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    real(RK), intent(inout)           :: W(*)
    !! Real state of the search, given by the previous call.
    integer(IK), intent(inout)        :: S(*)
    !! Integer state of the search, given by the previous call.
    integer(IK), intent(in), optional :: max_iter
    !! Maximum number of the nodes to be divided in this call.
    !! The default is `HUGE(max_iter)`, i.e. not limited.
    integer(IK), intent(in), optional :: ub_iter
    !! Maximum number of the iterations of the upper bound of a node, `split_optimize`.
    !! The default is `SPLIT_MAX_ITER`. The larger it is, the fewer the nodes are, and the longer
    !! the time per node is. The bound is not iterated if it is zero or less.
    !! It does not change the exactness.
    real(RK), intent(in), optional    :: cutoff
    !! The search is stopped if the lower bound of the RMSD is `cutoff` or larger.
    !! The default is not limited.
    real(RK), intent(in), optional    :: ub_cutoff
    !! The search is stopped if the upper bound of the RMSD, i.e. the RMSD of the best solution found so far,
    !! is `ub_cutoff` or larger after dividing a node. The default is not limited.
    real(RK), intent(in), optional    :: difflim
    !! The search is stopped if the difference between the squares of the upper and lower bounds of the RMSD
    !! is smaller than `difflim` \( G / N \) with the number of the atoms \( N \). The default is zero.
    integer(IK), intent(in), optional :: maxeval
    !! The search is stopped if the total number of the nodes, `so_bb_n_nodes`, is `maxeval` or larger.
    !! If it is zero, a node is divided regardless of the number and the other conditions except `max_iter`.
    !! If it is negative, the number is not limited, which is the default.
    logical, intent(in), optional     :: difflim_absolute
    !! If true, the threshold for `difflim` is 2 `difflim`**2 instead of `difflim` \( G / N \).
    !! The default is false.
    logical, intent(in), optional     :: exact
    !! If true, the exact maximum in the region is used as the bound of a term. See the module description.
    !! It does not change the exactness of the solution. The default is false.
    integer(IK), intent(in), optional :: exact_depth
    !! Largest depth of the nodes for which `exact` is effective, where that of the children of the root is 1.
    !! It is the same as `exact=.false.` if it is zero. If it is negative, the depth is not limited,
    !! which is the default.
    call bb_search(q, W, S, SO_AO_START_MEDIUM, max_iter, ub_iter, &
                   cutoff, ub_cutoff, difflim, maxeval, difflim_absolute, exact, exact_depth)
  end subroutine so_bb_restart

  !| Main loop of `so_cuf_bb` and `so_bb_restart`. See them for the optional arguments.
  pure subroutine bb_search(q, W, S, ao_start, max_iter, ub_iter, &
                            cutoff, ub_cutoff, difflim, maxeval, difflim_absolute, exact, exact_depth)
    integer(IK), intent(in)           :: q(*)
    !! Parameter block of the problem, `so_bb%q`.
    real(RK), intent(inout)           :: W(*)
    !! Real state of the search, initialized by `so_bb_setup`.
    integer(IK), intent(inout)        :: S(*)
    !! Integer state of the search, initialized by `so_bb_setup`.
    integer(IK), intent(in)           :: ao_start
    !! Set of starting points of the initial AO. It is ignored if the search is resumed.
    integer(IK), intent(in), optional :: max_iter
    !! Maximum number of the nodes to be divided in this call.
    integer(IK), intent(in), optional :: ub_iter
    !! Maximum number of the iterations of the upper bound of a node.
    real(RK), intent(in), optional    :: cutoff
    !! Limit of the lower bound of the RMSD.
    real(RK), intent(in), optional    :: ub_cutoff
    !! Limit of the RMSD of the best solution.
    real(RK), intent(in), optional    :: difflim
    !! Limit of the difference between the bounds.
    integer(IK), intent(in), optional :: maxeval
    !! Limit of the total number of the nodes.
    logical, intent(in), optional     :: difflim_absolute
    !! If true, `difflim` is an absolute value.
    logical, intent(in), optional     :: exact
    !! If true, the exact maximum in the region is used as the bound of a term.
    integer(IK), intent(in), optional :: exact_depth
    !! Largest depth of the nodes for which `exact` is effective. It is not limited if it is negative.
    type(bb_problem)                  :: p
    type(so_dfs_node)                :: node
    real(RK), allocatable             :: T_node(:, :, :), T(:, :, :, :)
    real(RK)                          :: ub(SO_DFS_N_BRANCH), g, lb, lb_max, ub_max, diff
    integer(IK)                       :: n, iq, is, ic, it, l, iw, n_iter, max_nodes, max_split, max_total, max_exact
    logical                           :: is_single

    n = q(QI_TNMOL)
    if (n < 1) S(n + S_STATUS) = STATUS_DONE
    if (S(n + S_STATUS) == STATUS_DONE) return
    max_nodes = HUGE(max_nodes)
    if (PRESENT(max_iter)) max_nodes = max_iter
    max_split = SPLIT_MAX_ITER
    if (PRESENT(ub_iter)) max_split = ub_iter
    ! Conditions in terms of -f
    g = so_bb_gtotal(q, W)
    lb_max = RHUGE
    if (PRESENT(cutoff)) lb_max = RHALF * (cutoff**2 * q(QI_TNATM) - g)
    ub_max = RHUGE
    if (PRESENT(ub_cutoff)) ub_max = RHALF * (ub_cutoff**2 * q(QI_TNATM) - g)
    diff = RZERO
    if (PRESENT(difflim)) then
      diff = MAX(RZERO, RHALF * g * difflim)
      if (PRESENT(difflim_absolute)) then
        if (difflim_absolute) diff = difflim**2 * q(QI_TNATM)
      end if
    end if
    max_total = HUGE(max_total)
    is_single = .false.
    if (PRESENT(maxeval)) then
      if (maxeval > 0) max_total = maxeval
      is_single = maxeval == 0
    end if
    if (is_single) max_nodes = MIN(max_nodes, 1_IK)
    iq = w_rot(q)
    is = w_stack(q)
    it = n + S_STACK

    max_exact = 0_IK
    if (PRESENT(exact)) max_exact = MERGE(HUGE(max_exact), 0_IK, exact)
    if (PRESENT(exact_depth)) then
      if (exact_depth >= 0) max_exact = MIN(max_exact, exact_depth)
    end if

    call bb_prepare(q, W, p)
    if (S(n + S_STATUS) == STATUS_INIT) then
      call bb_initial_solution(p, ao_start, W(W_UPPERBOUND), W(iq:iq + SO_NQ - 1), S)
      call so_dfs_init(W(is), S(it))
      S(n + S_STATUS) = STATUS_RUN
    end if

    allocate (T_node(SO_NK, n, 2), T(SO_NK, n, 2, SO_DFS_N_BRANCH))
    n_iter = 0_IK
    do
      call so_dfs_top(prune_threshold(p, W(W_UPPERBOUND)), W(is), S(it), node, ic)
      if (so_dfs_is_empty(S(it))) then
        S(n + S_STATUS) = STATUS_DONE
        exit
      end if
      if (n_iter >= max_nodes) exit
      if (.not. is_single) then
        lb = so_bb_lowerbound(q, W, S)
        if (S(n + S_NODES) >= max_total) exit
        if (lb >= lb_max .or. W(W_UPPERBOUND) - lb < diff) exit
        if (n_iter > 0 .and. W(W_UPPERBOUND) >= ub_max) exit
      end if
      call so_dfs_visit(ic, W(is), S(it))
      if (so_dfs_is_full(S(it))) then
        S(n + S_CUT) = 1_IK
        W(W_CUT) = MAX(W(W_CUT), node%ub)
        cycle
      end if
      n_iter = n_iter + 1_IK
      S(n + S_NODES) = S(n + S_NODES) + 1_IK
      ! Split matrices of the node. The root does not have them
      l = so_dfs_level(S(it))
      T_node = RHUGE
      if (l >= 2 .and. l <= SPLIT_MAX_LEVEL + 1) then
        iw = w_split(q) + split_level_size(n) * (l - 2) + 2 * SO_NK * n * (ic - 1)
        T_node = RESHAPE(W(iw:iw + 2 * SO_NK * n - 1), [SO_NK, n, 2_IK])
      end if
      p%exact = l <= max_exact   ! the depth of the children is l
      call node_divide(p, node, max_split, T_node, W(W_UPPERBOUND), W(iq:iq + SO_NQ - 1), S, ub, T)
      if (l <= SPLIT_MAX_LEVEL) then
        iw = w_split(q) + split_level_size(n) * (l - 1)
        W(iw:iw + split_level_size(n) - 1) = RESHAPE(T, [split_level_size(n)])
      end if
      call so_dfs_push(node, ub, W(is), S(it))
    end do
  end subroutine bb_search

end module mod_so_bb
