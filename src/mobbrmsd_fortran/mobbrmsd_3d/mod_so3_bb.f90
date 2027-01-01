!| Branch-and-bound over SO(3) for the RMSD with molecular permutations.
!
!  Let \( \mathbf{x}_{i,t} \) and \( \mathbf{y}_{i,t} \)
!  be the coordinates of the atom \( t \) of the molecule \( i \)
!  in the reference and target structures,
!  relative to the centroid of the whole system.
!  This module maximizes
!
!  \[ f(\sigma, \mathbf{q}) = \sum_{i} \max_{s}
!     \mathbf{q}^\top K_{i, \sigma(i), s} \mathbf{q},
!     \qquad \mathbf{q} \in S^3 \]
!
!  where \( \sigma \) is a permutation of the molecules within each kind
!  and \( s \) is an intramolecular symmetry operation.
!  \( K_{ijs} \) is the 4-by-4 matrix made by `build_K`
!  in `mod_constrained_rotation` from the cross-covariance matrix \( C_{ijs} \),
!  and satisfies
!
!  \[ \mathbf{q}^\top K_{ijs} \mathbf{q} = \mathrm{tr}[R(\mathbf{q}) C_{ijs}], \qquad
!     C_{ijs} = \sum_{t} \mathbf{y}_{j, s(t)} \mathbf{x}_{i,t}^\top \]
!
!  \( R(\mathbf{q}) \) is the rotation that superposes the target structure on the reference.
!  With \( G = \sum_{i,t} ( \lVert \mathbf{x}_{i,t} \rVert^2 + \lVert \mathbf{y}_{i,t} \rVert^2 ) \)
!  and the number of the atoms \( N \), the maximum \( f^* \) gives the RMSD,
!
!  \[ N \, \mathrm{RMSD}^2 = G - 2 f^* \]
!
!### Search
!
!  `so3_cuf_bb` is a depth-first branch-and-bound that subdivides the set of the rotations.
!  The initial lower bound of the maximum is given by alternating optimization (AO),
!  which repeats solving the linear assignment problem (LAP) at a fixed rotation
!  and finding the best rotation for the assignment.
!
!### Region of a node
!
!  Let \( o_k = \pm 1 \) be the signs of \( q_2, q_3, q_4 \), and
!  \( (a, b, c) = (o_1 q_2, o_2 q_3, o_3 q_4) \).
!  The region of a node is given by the signs, the intervals of the three ratios,
!  and that of the rotation angle \( \theta \):
!
!  \[ a, b, c \ge 0, \quad
!     \frac{a}{b} \in [l_1, h_1], \quad \frac{a}{c} \in [l_2, h_2], \quad
!     \frac{b}{c} \in [l_3, h_3], \quad \theta \in [\theta_1, \theta_2] \]
!
!  The region and its bisection are implemented in `mod_so3_axis`.
!  A bound of a ratio is a halfplane through the origin.
!  A node is divided into 16 by bisecting the four intervals at the same time.
!  The root has the whole range \( \theta \in [0, \pi] \),
!  and is divided by the three signs and the rotation angle.
!
!  The ratios are bisected by the angle \( \arctan(a / b) \) and the radial interval by \( \theta \),
!  so that the widths are halved by every division.
!
!### Bounds
!
!  - Lower bound: AO from the center of the region. See `bb_update_lower`.
!  - Upper bound: the smaller of the two LAPs, `upper_by_pairs` and `upper_by_reference`.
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
!  1. `so3_bb_init` makes the parameter block `q` from the specifications of the molecules.
!  2. Allocate `W` with `so3_bb_memsize(q)` elements and `S` with `so3_bb_statsize(q)` elements.
!  3. `so3_bb_setup` computes the cross-covariance matrices.
!  4. Call `so3_cuf_bb`.
!  5. `so3_bb_upperbound` returns \( -f \) of the best solution,
!     and `so3_bb_gtotal` returns \( G \).
!     `S(1:n)` is the permutation, and `so3_bb_rotation` returns the rotation.
!  6. `so3_bb_is_done` returns true if the search has not been stopped by the limit of the nodes,
!     and `so3_bb_is_exact` returns true if the solution is proved to be optimal.
!     The result is a valid solution even if they are false.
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
!  | 2     | `cl * nmol` for each kind     | Cross-covariance block                                |
!  | 3     | 4                             | Quaternion of the best solution, scalar first         |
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
!  | 2     | 1                     | Number of the nodes divided in the last search                   |
!  | 3     | 1                     | 1 if the last search was not stopped by the limit, 0 otherwise   |
!  | 4     | 1                     | 1 if the solution is proved to be optimal, 0 otherwise           |
!
module mod_so3_bb
  use mod_dimspec_functions, only: D, DD, compute_com
  use mod_constrained_rotation, only: build_K
  use mod_eigh4, only: eigh4
  ! mod_Hungarian is not used here. gfortran 10.x cannot access PURE module procedures with "only:",
  ! and generates wrong calling conventions without it. The private copies bb_get_piv and
  ! bb_hungarian_perm in this module are used instead.
  use mod_so3_ao, only: so3_ao_num_starts, so3_ao_start_quat, SO3_AO_START_OCTAHEDRAL
  use mod_so3_axis, only: s_init, s_bisect, ang_to_S, ang_has_interior, rad_midpoint
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  implicit none
  private

  public :: so3_bb_mol_spec
  public :: so3_bb
  public :: so3_bb_init
  public :: so3_bb_destroy
  public :: so3_bb_memsize
  public :: so3_bb_statsize
  public :: so3_bb_setup
  public :: so3_cuf_bb
  public :: so3_bb_upperbound
  public :: so3_bb_gtotal
  public :: so3_bb_rotation
  public :: so3_bb_n_nodes
  public :: so3_bb_is_done
  public :: so3_bb_is_exact

  !---------------------------------------------------------------------
  ! Layout of W and q
  !---------------------------------------------------------------------

  integer(IK), parameter :: W_UPPERBOUND = 1_IK
  !! Position of the best value, \( -f \), in `W`.
  integer(IK), parameter :: W_XCOV_BASE = 2_IK
  !! Position of the first element of the cross-covariance blocks in `W`.

  integer(IK), parameter :: QI_NKIND = 1_IK
  !! Position of the number of the kinds in `q`.
  integer(IK), parameter :: QI_TNMOL = 2_IK
  !! Position of the total number of the molecules in `q`.
  integer(IK), parameter :: QI_TNATM = 3_IK
  !! Position of the total number of the atoms in `q`.
  integer(IK), parameter :: QI_HEADER = 3_IK
  !! Number of the elements of `q` before the parameters of each kind.

  integer(IK), parameter :: MAX_NMOL = 20_IK
  !! Maximum number of the molecules.

  !---------------------------------------------------------------------
  ! Parameters of so3_cuf_bb
  !---------------------------------------------------------------------

  integer(IK), parameter :: N_BRANCH = 16_IK
  !! Number of the children of a node, including those without interior.
  integer(IK), parameter :: N_RAY = 15_IK
  !! Maximum number of the extreme rays, the number of the pairs of the 6 planes. It is 6 or less in practice.
  integer(IK), parameter :: N_GEN = 2_IK * N_RAY
  !! Maximum number of the generators of the cone of a node.
  integer(IK), parameter :: N_PAIR = N_GEN * (N_GEN + 1_IK) / 2_IK
  !! Maximum number of the pairs of the generators.
  integer(IK), parameter :: INIT_STACK = 256_IK
  !! Initial size of the stack.
  integer(IK), parameter :: MAX_AO = 50_IK
  !! Maximum number of the iterations of AO.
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
    integer(IK), allocatable :: nsym(:)
    !! Number of the symmetry operations of each kind.
    real(RK), allocatable :: K(:, :, :, :)
    !! \( K_{ijs} \) as `K(:, s, i, j)`. `i` and `j` are counted through all the kinds.
    real(RK), allocatable :: lam(:, :, :)
    !! Largest eigenvalue of \( K_{ijs} \) as `lam(s, i, j)`.
    real(RK) :: tol = RZERO
    !! Tolerance of \( f \).
    real(RK) :: scale = RZERO
    !! Typical value of \( f \) per molecule, \( G / M \) with the number of the molecules \( M \).
  end type bb_problem

  !| Node of the search. See the module description for the region.
  type bb_node
    logical :: is_root = .false.
    !! True if the node is the root, where the signs are not determined yet.
    real(RK) :: ub = RHUGE
    !! Upper bound of \( f \).
    integer(IK) :: oct(3) = 1
    !! Signs of \( q_2, q_3, q_4 \).
    real(RK) :: ang(4, 3) = RZERO
    !! Intervals of the ratios of the pairs. See `mod_so3_axis`.
    real(RK) :: rad(4) = RZERO
    !! Interval of the rotation angle. See `mod_so3_axis`.
  end type bb_node

  !| Convex cone that covers the region of a node. See `node_hull`.
  type bb_hull
    logical :: is_valid = .false.
    !! False if the node is too large for `hull_max`.
    integer(IK) :: n = 0
    !! Number of the pairs of the generators.
    real(RK) :: center(4) = RZERO
    !! Unit quaternion in the region.
    real(RK) :: radius = RONE
    !! Maximum distance between `center` and the generators.
    real(RK) :: P(N_PAIR, 10)
    !! Coefficients of \( \mathbf{g}_k^\top K \mathbf{g}_l / (\mathbf{g}_k \cdot \mathbf{g}_l) \).
  end type bb_hull

  !| Specification of a kind of molecules.
  type so3_bb_mol_spec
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
  end type so3_bb_mol_spec

  !| Header that holds the parameter block. Only `so3_bb_init` and `so3_bb_destroy` change it.
  type so3_bb
    sequence
    integer(IK), allocatable :: q(:)
    !! Parameter block. See the module description for the layout.
  end type so3_bb

contains

  !---------------------------------------------------------------------
  ! Layout of q
  !---------------------------------------------------------------------

  !| Number of the elements of the parameter block.
  pure function q_size(n_kinds, spec) result(res)
    integer(IK), intent(in) :: n_kinds
    !! Number of the kinds of the molecules.
    type(so3_bb_mol_spec), intent(in) :: spec(n_kinds)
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
    !! Parameter block of the problem, `so3_bb%q`.
    integer(IK), intent(in) :: k
    !! Index of the kind, 1-based.
    integer(IK) :: res
    !! Number of the molecules.
    res = q(QI_HEADER + 3 * (k - 1) + 1)
  end function kind_nmol

  !| Number of the atoms per molecule of a kind.
  pure function kind_napm(q, k) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
    integer(IK), intent(in) :: k
    !! Index of the kind, 1-based.
    integer(IK) :: res
    !! Number of the atoms per molecule.
    res = q(QI_HEADER + 3 * (k - 1) + 2)
  end function kind_napm

  !| Number of the symmetry operations of a kind, including the identity.
  pure function kind_nsym(q, k) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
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
    !! Parameter block of the problem, `so3_bb%q`.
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
    !! Parameter block of the problem, `so3_bb%q`.
    integer(IK), intent(in) :: k
    !! Index of the kind, 1-based.
    integer(IK) :: res
    !! Stride between consecutive molecules.
    res = 1_IK + DD * kind_nsym(q, k)
  end function xcov_cb

  !| Number of the elements for a position, `cl = cb * nmol`.
  pure function xcov_cl(q, k) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
    integer(IK), intent(in) :: k
    !! Index of the kind, 1-based.
    integer(IK) :: res
    !! Stride between consecutive positions.
    res = xcov_cb(q, k) * kind_nmol(q, k)
  end function xcov_cl

  !| Number of the elements of the cross-covariance block of a kind, `cl * nmol`.
  pure function xcov_kind_sz(q, k) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
    integer(IK), intent(in) :: k
    !! Index of the kind, 1-based.
    integer(IK) :: res
    !! Number of the elements.
    res = xcov_cl(q, k) * kind_nmol(q, k)
  end function xcov_kind_sz

  !| Position of the cross-covariance block of a kind.
  pure function xcov_woff(q, k) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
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

  !| Position of the quaternion of the best solution in `W`.
  pure function w_quat(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
    integer(IK) :: res
    !! Position of the first element.
    res = so3_bb_memsize(q) - 3_IK
  end function w_quat

  !| Position of the coordinates of a kind.
  pure function xy_kind_off(q, k) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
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
  pure subroutine so3_bb_init(this, n_kinds, spec)
    type(so3_bb), intent(inout) :: this
    !! Header to be initialized.
    integer(IK), intent(in) :: n_kinds
    !! Number of the kinds of the molecules.
    type(so3_bb_mol_spec), intent(in) :: spec(n_kinds)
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
  end subroutine so3_bb_init

  !| Number of the elements of the real state `W`. See the module description for the layout.
  pure function so3_bb_memsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
    integer(IK) :: res
    !! Number of the elements.
    integer(IK) :: k
    res = W_XCOV_BASE - 1_IK
    do k = 1, q(QI_NKIND)
      res = res + xcov_kind_sz(q, k)
    end do
    res = res + 4_IK
  end function so3_bb_memsize

  !| Number of the elements of the integer state `S`. See the module description for the layout.
  pure function so3_bb_statsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
    integer(IK) :: res
    !! Number of the elements.
    res = q(QI_TNMOL) + 3_IK
  end function so3_bb_statsize

  !| Compute the cross-covariance matrices and initialize the state.
  !
  !  The state is initialized with the identity permutation, the identity rotation and the best value of
  !  zero, which is a lower bound of the maximum of \( f \) because \( K \) is traceless.
  !  The coordinates are ordered as `(D, napm, nmol)` for each kind, one kind after another.
  subroutine so3_bb_setup(q, W, S, X, Y)
    integer(IK), intent(in)    :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
    real(RK), intent(inout)    :: W(*)
    !! Real state of the search. See the module description for the layout.
    integer(IK), intent(inout) :: S(*)
    !! Integer state of the search. See the module description for the layout.
    real(RK), intent(in)       :: X(*)
    !! Reference coordinates.
    real(RK), intent(in)       :: Y(*)
    !! Target coordinates.
    integer(IK) :: k, i, n
    real(RK) :: CX_global(D), CY_global(D)
    n = 0_IK
    do k = 1, q(QI_NKIND)
      do i = 1, kind_nmol(q, k); S(n + i) = i; end do
      n = n + kind_nmol(q, k)
    end do
    S(n + 1) = 0_IK   ! number of the nodes
    S(n + 2) = 0_IK   ! not done
    S(n + 3) = 0_IK   ! not proved
    call compute_com(D, q(QI_TNATM), X, CX_global)
    call compute_com(D, q(QI_TNATM), Y, CY_global)
    do k = 1, q(QI_NKIND)
      call xcov_setup_kind(q, k, W, X(xy_kind_off(q, k)), Y(xy_kind_off(q, k)), CX_global, CY_global)
    end do
    W(W_UPPERBOUND) = RZERO
    n = w_quat(q)
    W(n:n + 3) = [RONE, RZERO, RZERO, RZERO]
  end subroutine so3_bb_setup

  !| Best value found so far, \( -f = (N \, \mathrm{RMSD}^2 - G) / 2 \).
  pure function so3_bb_upperbound(q, W) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
    real(RK), intent(in)    :: W(*)
    !! Real state of the search. See the module description for the layout.
    real(RK) :: res
    !! \( -f \) of the best solution.
    res = W(W_UPPERBOUND)
  end function so3_bb_upperbound

  !| Rotation matrix \( R \) of the best solution. \( R \mathbf{y} \) is superposed on \( \mathbf{x} \).
  pure function so3_bb_rotation(q, W) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
    real(RK), intent(in)    :: W(*)
    !! Real state of the search. See the module description for the layout.
    real(RK) :: res(3, 3)
    !! Rotation matrix.
    call quat_rot(W(w_quat(q)), res)
  end function so3_bb_rotation

  !| Number of the nodes divided in the last search, including the root.
  !
  !  The bounds are computed for 16 children or less per node.
  pure function so3_bb_n_nodes(q, S) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
    integer(IK), intent(in) :: S(*)
    !! Integer state of the search. See the module description for the layout.
    integer(IK) :: res
    !! Number of the nodes.
    res = S(q(QI_TNMOL) + 1)
  end function so3_bb_n_nodes

  !| True if the last search was not stopped by the limit of the nodes.
  !
  !  This is false before the search, and if the number of the molecules is not supported.
  pure function so3_bb_is_done(q, S) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
    integer(IK), intent(in) :: S(*)
    !! Integer state of the search. See the module description for the layout.
    logical :: res
    !! True if no node is left.
    res = S(q(QI_TNMOL) + 2) == 1_IK
  end function so3_bb_is_done

  !| True if the solution is proved to be optimal by the last search.
  !
  !  This is false if the search was stopped by the limit of the nodes. The solution may be optimal even
  !  if this is false.
  pure function so3_bb_is_exact(q, S) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
    integer(IK), intent(in) :: S(*)
    !! Integer state of the search. See the module description for the layout.
    logical :: res
    !! True if no node that may contain a better solution is left.
    res = S(q(QI_TNMOL) + 3) == 1_IK
  end function so3_bb_is_exact

  !| Sum of the squared distances from the centroids, \( G = \sum_i G_{ii} \).
  !
  !  This is independent of the permutation and the rotation.
  pure function so3_bb_gtotal(q, W) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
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
  end function so3_bb_gtotal

  !| Deallocate the parameter block. This does nothing if it is not allocated.
  pure elemental subroutine so3_bb_destroy(this)
    type(so3_bb), intent(inout) :: this
    !! Header to be finalized.
    if (ALLOCATED(this%q)) deallocate (this%q)
  end subroutine so3_bb_destroy

  !---------------------------------------------------------------------
  ! Cross-covariance matrices
  !---------------------------------------------------------------------

  !| Compute the cross-covariance block of a kind.
  !
  !  Stores \( G_{ij} \) and \( C_{ijs} \) for all the pairs of the molecule \( i \) and the position
  !  \( j \). See the module description for the definition and the layout.
  pure subroutine xcov_setup_kind(q, k, W, X_k, Y_k, CX_in, CY_in)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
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
    !! Parameter block of the problem, `so3_bb%q`.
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
  pure subroutine xL_root(nmol, Fa, xL_out, perm_out, dual)
    integer(IK), intent(in)  :: nmol
    !! Number of the rows and columns, \( n \).
    real(RK), intent(in)     :: Fa(MAX_NMOL, MAX_NMOL)
    !! Cost matrix \( F \), in the upper-left `nmol` by `nmol` part.
    real(RK), intent(out)    :: xL_out
    !! Minimum of the total cost.
    integer(IK), intent(out) :: perm_out(MAX_NMOL)
    !! Optimal permutation. `perm_out(a)` is the column \( \pi(a) \) assigned to the row `a`.
    real(RK), intent(out), optional :: dual(MAX_NMOL)
    !! Dual variable \( y_b \) of each column. The reduced cost
    !! \( ( F_{ab} - y_b ) - ( F_{a, \pi(a)} - y_{\pi(a)} ) \) is not negative.
    real(RK)    :: Fa_c(nmol, nmol), Wh(MAX(6, nmol + nmol + 6))
    integer(IK) :: i, j
    do j = 1, nmol
      do i = 1, nmol; Fa_c(i, j) = Fa(i, j); end do
    end do
    call bb_hungarian_perm(nmol, nmol, Fa_c(1, 1), Wh(1), perm_out(1))
    xL_out = Wh(1)
    if (PRESENT(dual)) then
      dual = RZERO
      dual(1:nmol) = Wh(5:nmol + 4)
    end if
  end subroutine xL_root

  !---------------------------------------------------------------------
  ! Conversion of the rotation
  !---------------------------------------------------------------------

  !| Convert a unit quaternion to the rotation matrix.
  !
  !  The matrix satisfies \( \mathbf{q}^\top K \mathbf{q} = \mathrm{tr}[R C] \) for \( K \) made from
  !  \( C \) by `build_K`.
  pure subroutine quat_rot(q, R)
    real(RK), intent(in)  :: q(4)
    !! Unit quaternion, scalar first.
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
  end subroutine quat_rot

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

  !| Make the matrices \( K_{ijs} \) and their largest eigenvalues from the cross-covariance matrices.
  pure subroutine bb_prepare(q, W, p)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
    real(RK), intent(in) :: W(*)
    !! Real state of the search, initialized by `so3_bb_setup`.
    type(bb_problem), intent(out) :: p
    !! Quantities that are unchanged during the search.
    real(RK) :: lam(4), V(4, 4), We(40)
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
    allocate (p%K(10, max_nsym, n, n), p%lam(max_nsym, n, n))
    do k = 1, p%nkind
      do j = 1, p%nmol(k)
        do i = 1, p%nmol(k)
          ig = p%off(k) + i; jg = p%off(k) + j
          do is = 1, p%nsym(k)
            a = xcov_woff(q, k) + xcov_cl(q, k) * (j - 1) + xcov_cb(q, k) * (i - 1) + DD * (is - 1) + 1
            call build_K(RESHAPE(W(a:a + DD - 1), [3, 3]), p%K(:, is, ig, jg))
            call eigh4(p%K(:, is, ig, jg), lam, V, We)
            p%lam(is, ig, jg) = lam(4)
          end do
        end do
      end do
    end do
    p%tol = BB_TOL * so3_bb_gtotal(q, W)
    p%scale = so3_bb_gtotal(q, W) / p%n
  end subroutine bb_prepare

  !| Obtain the initial lower bound by AO from the 24 rotations of the octahedral group.
  !
  !  See `mod_so3_ao` for the starting points.
  pure subroutine bb_initial_solution(p, best, q_best, perm_best)
    type(bb_problem), intent(in) :: p
    !! Problem.
    real(RK), intent(inout) :: best
    !! \( -f \) of the best solution.
    real(RK), intent(inout) :: q_best(4)
    !! Quaternion of the best solution.
    integer(IK), intent(inout) :: perm_best(*)
    !! Permutation of the best solution.
    integer(IK) :: i, perm(MAX_NMOL)
    do i = 1, so3_ao_num_starts(SO3_AO_START_OCTAHEDRAL)
      call bb_update_lower(p, so3_ao_start_quat(SO3_AO_START_OCTAHEDRAL, i), best, q_best, perm_best, perm)
    end do
  end subroutine bb_initial_solution

  !| Return the node of the whole set of the rotations.
  pure function node_root() result(res)
    type(bb_node) :: res
    !! Root node.
    res%is_root = .true.
    res%ub = RHUGE
    res%oct = 1_IK
    call s_init(res%ang, res%rad)
  end function node_root

  !---------------------------------------------------------------------
  ! Branch-and-bound, stage 2: branching
  !---------------------------------------------------------------------

  !| Divide a node into 16 by bisecting the three halfplane intervals and the radial interval.
  !
  !  This is a cycle of `s_bisect`, the pairs 0, 1, 2 and the radial interval.
  !  At the root, the three halfplanes are those of the signs of \( q_2, q_3, q_4 \).
  !  The children without interior are not returned. They are found from
  !  \( a / c = (a / b) (b / c) \), and are covered by the adjacent children.
  pure subroutine node_split(node, child, n_child)
    type(bb_node), intent(in) :: node
    !! Node to be divided.
    type(bb_node), intent(out) :: child(N_BRANCH)
    !! Children. The upper bound is that of `node`.
    integer(IK), intent(out) :: n_child
    !! Number of the children.
    type(bb_node) :: c
    real(RK) :: ang(4, 3), rad(4), axis(4)
    integer(IK) :: ic, step
    n_child = 0_IK
    do ic = 0, N_BRANCH - 1
      c = node
      c%is_root = .false.
      do step = 0, 3
        if (node%is_root .and. step < 3) then
          c%oct(step + 1) = MERGE(-1_IK, 1_IK, BTEST(ic, step))
        else
          call s_bisect(c%ang, c%rad, c%oct, step, .not. BTEST(ic, step), ang, rad, axis)
          c%ang = ang; c%rad = rad
        end if
      end do
      if (.not. ang_has_interior(c%ang)) cycle
      n_child = n_child + 1_IK
      child(n_child) = c
    end do
  end subroutine node_split

  !---------------------------------------------------------------------
  ! Branch-and-bound, stage 3: bounding
  !---------------------------------------------------------------------

  !| Update the upper bound of a node, and the best solution.
  !
  !  The latter two steps are skipped if the node is pruned by the first upper bound.
  pure subroutine node_evaluate(p, node, best, q_best, perm_best)
    type(bb_problem), intent(in) :: p
    !! Problem.
    type(bb_node), intent(inout) :: node
    !! Node. `ub` is updated.
    real(RK), intent(inout) :: best
    !! \( -f \) of the best solution.
    real(RK), intent(inout) :: q_best(4)
    !! Quaternion of the best solution.
    integer(IK), intent(inout) :: perm_best(*)
    !! Permutation of the best solution.
    type(bb_hull) :: hull
    integer(IK) :: perm(MAX_NMOL)
    call node_hull(node, hull)
    node%ub = MIN(node%ub, upper_by_pairs(p, hull))
    if (is_pruned(p, node, best)) return
    call bb_update_lower(p, hull%center, best, q_best, perm_best, perm)
    if (hull%is_valid) node%ub = MIN(node%ub, upper_by_reference(p, hull, perm))
  end subroutine node_evaluate

  !| True if a node has no solution better than the best one by more than the tolerance.
  pure function is_pruned(p, node, best) result(res)
    type(bb_problem), intent(in) :: p
    !! Problem.
    type(bb_node), intent(in) :: node
    !! Node.
    real(RK), intent(in) :: best
    !! \( -f \) of the best solution.
    logical :: res
    !! True if the node can be discarded.
    res = node%ub <= -best + p%tol
  end function is_pruned

  !| Make the convex cone that covers the region of a node, and prepare the bound of quadratic forms.
  !
  !  The directions \( (a, b, c) \) of a node form a convex cone, whose extreme rays \( \mathbf{e}_k \) are
  !  the intersections of two of the six planes. The generators of the cone of \( \mathbf{q} \) are
  !
  !  \[ \mathbf{g} = (\cos\alpha, \; \sin\alpha \, \mathbf{e}_k), \qquad
  !     \alpha = \alpha_1, \, \alpha_2', \qquad \tan\alpha_2' = \frac{\tan\alpha_2}{\rho} \]
  !
  !  where \( \alpha = \theta / 2 \) is a half of the rotation angle, and
  !  \( \rho = \min_k \mathbf{c} \cdot \mathbf{e}_k \) with the center \( \mathbf{c} \).
  !  Since \( 1 \le \sum_k \mu_k \le 1 / \rho \) for a unit vector \( \sum_k \mu_k \mathbf{e}_k \) with
  !  \( \mu_k \ge 0 \), the cone contains the whole region.
  pure subroutine node_hull(node, hull)
    type(bb_node), intent(in) :: node
    !! Node.
    type(bb_hull), intent(out) :: hull
    !! Cone.
    real(RK), parameter :: TOL = 16.0_RK * EPSILON(RONE)
    real(RK), parameter :: MIN_DOT = 1.0E-3_RK
    integer(IK), parameter :: POSITIVE(3) = 1_IK
    real(RK) :: h4(4, 6), h(3, 6), e(3, N_RAY), g(4, N_GEN), v(3), c(3), t(2), r, rho
    integer(IK) :: i, j, k, n_ray_, m

    ! Planes of the three pairs for (a, b, c), i.e. without the signs
    call ang_to_S(node%ang, POSITIVE, h4(:, 1), h4(:, 2), h4(:, 3), h4(:, 4), h4(:, 5), h4(:, 6))
    h = h4(2:4, :)

    ! Extreme rays. The tolerance is for not missing a ray; an excess one does not break the bound.
    n_ray_ = 0_IK
    do i = 1, 5
      do j = i + 1, 6
        v = [h(2, i) * h(3, j) - h(3, i) * h(2, j), &
             h(3, i) * h(1, j) - h(1, i) * h(3, j), &
             h(1, i) * h(2, j) - h(2, i) * h(1, j)]
        r = SQRT(SUM(v**2))
        if (r < TOL) cycle
        v = v / r
        if (SUM(v) < RZERO) v = -v
        if (ANY(MATMUL(v, h) < -TOL)) cycle
        do k = 1, n_ray_
          if (SUM((e(:, k) - v)**2) < TOL**2) exit
        end do
        if (k <= n_ray_) cycle
        n_ray_ = n_ray_ + 1_IK
        e(:, n_ray_) = v
      end do
    end do

    hull%n = 0_IK
    hull%is_valid = n_ray_ > 0
    c = RONE
    if (n_ray_ > 0) c = SUM(e(:, 1:n_ray_), dim=2)
    c = c / SQRT(SUM(c**2))
    t = rad_midpoint(node%rad)
    hull%center = [t(2), t(1) * node%oct * c]
    if (.not. hull%is_valid) return

    ! Generators on the outer and inner surfaces
    rho = RONE
    do k = 1, n_ray_; rho = MIN(rho, DOT_PRODUCT(c, e(:, k))); end do
    t = [node%rad(3), node%rad(4) * rho]
    t = t / SQRT(SUM(t**2))
    m = 0_IK
    do k = 1, n_ray_
      m = m + 1_IK; g(:, m) = [t(2), t(1) * node%oct * e(:, k)]
    end do
    t = node%rad(1:2)
    if (t(1) <= RZERO) n_ray_ = 1_IK   ! the inner surface is a point, the identity
    do k = 1, n_ray_
      m = m + 1_IK; g(:, m) = [t(2), t(1) * node%oct * e(:, k)]
    end do

    hull%radius = RZERO
    do i = 1, m
      hull%radius = MAX(hull%radius, SQRT(SUM((g(:, i) - hull%center)**2)))
    end do

    ! Coefficients of the bound
    do j = 1, m
      do i = 1, j
        r = DOT_PRODUCT(g(:, i), g(:, j))
        if (r < MIN_DOT) then
          hull%is_valid = .false.; return
        end if
        hull%n = hull%n + 1_IK
        hull%P(hull%n, :) = bilinear(g(:, i), g(:, j)) / r
      end do
    end do
  end subroutine node_hull

  !| Upper bound of a quadratic form on the cone of a node.
  !
  !  For \( \mathbf{q} = \sum_k \mu_k \mathbf{g}_k \) with \( \mu_k \ge 0 \),
  !
  !  \[ \frac{\mathbf{q}^\top K \mathbf{q}}{\mathbf{q}^\top \mathbf{q}}
  !     = \frac{\sum_{kl} \mu_k \mu_l \, \mathbf{g}_k^\top K \mathbf{g}_l}
  !            {\sum_{kl} \mu_k \mu_l \, \mathbf{g}_k \cdot \mathbf{g}_l}
  !     \le \max_{k \le l} \frac{\mathbf{g}_k^\top K \mathbf{g}_l}{\mathbf{g}_k \cdot \mathbf{g}_l} \]
  !
  !  if all of \( \mathbf{g}_k \cdot \mathbf{g}_l \) are positive.
  pure function hull_max(hull, K) result(res)
    type(bb_hull), intent(in) :: hull
    !! Cone. `is_valid` must be true.
    real(RK), intent(in) :: K(10)
    !! Packed symmetric matrix.
    real(RK) :: res
    !! Upper bound.
    real(RK) :: v(hull%n)
    integer(IK) :: i
    v = hull%P(1:hull%n, 1) * K(1)
    do i = 2, 10
      v = v + hull%P(1:hull%n, i) * K(i)
    end do
    res = MAXVAL(v)
  end function hull_max

  !| Coefficients \( \mathbf{m} \) that give \( \mathbf{a}^\top K \mathbf{b} = \mathbf{m} \cdot K \)
  !  for the packed matrix of `build_K`.
  pure function bilinear(a, b) result(res)
    real(RK), intent(in) :: a(4)
    !! Left vector.
    real(RK), intent(in) :: b(4)
    !! Right vector.
    real(RK) :: res(10)
    !! Coefficients.
    res = [a(1) * b(1), a(1) * b(2) + a(2) * b(1), a(1) * b(3) + a(3) * b(1), a(1) * b(4) + a(4) * b(1), &
           a(2) * b(2), a(2) * b(3) + a(3) * b(2), a(2) * b(4) + a(4) * b(2), &
           a(3) * b(3), a(3) * b(4) + a(4) * b(3), a(4) * b(4)]
  end function bilinear

  !| First upper bound of a node: the LAP on the bounds of the pairs.
  !
  !  \[ u_1 = \max_{\sigma} \sum_i \max_s u(K_{i, \sigma(i), s}) \]
  !
  !  where \( u(K) \) is the smaller of `hull_max` and the largest eigenvalue.
  pure function upper_by_pairs(p, hull) result(res)
    type(bb_problem), intent(in) :: p
    !! Problem.
    type(bb_hull), intent(in) :: hull
    !! Cone of the node. Only the eigenvalues are used if `is_valid` is false.
    real(RK) :: res
    !! Upper bound.
    real(RK) :: F(MAX_NMOL, MAX_NMOL), v, u, cost
    integer(IK) :: k, i, j, is, ig, jg, perm_k(MAX_NMOL)
    res = RZERO
    do k = 1, p%nkind
      do j = 1, p%nmol(k)
        do i = 1, p%nmol(k)
          ig = p%off(k) + i; jg = p%off(k) + j
          v = -RHUGE
          do is = 1, p%nsym(k)
            u = p%lam(is, ig, jg)
            if (u <= v) cycle
            if (hull%is_valid) u = MIN(u, hull_max(hull, p%K(:, is, ig, jg)))
            v = MAX(v, u)
          end do
          F(i, j) = -v
        end do
      end do
      call xL_root(p%nmol(k), F, cost, perm_k)
      res = res - cost
    end do
  end function upper_by_pairs

  !| Second upper bound of a node: the gain from a reference solution.
  !
  !  The positions are relabeled so that the reference permutation is the identity. Let \( K^0_{ij} \) be
  !  \( K_{ijs} \) with the best \( s \) at the center of the node. For any matrices \( U_i \),
  !
  !  \[ \sum_i K_{i, \sigma(i), s} = \sum_i K^0_{ii} + \sum_i D_{i, \sigma(i), s}, \qquad
  !     D_{ijs} = K_{ijs} - K^0_{jj} - U_i + U_j \]
  !
  !  because \( \sigma \) is a permutation. The first term does not depend on \( \sigma \),
  !  and the second one is bounded by an LAP in the same way as `upper_by_pairs`:
  !
  !  \[ u_2 = u\left( \sum_i K^0_{ii} \right)
  !     + \max_{\sigma} \sum_i \max_s u( D_{i, \sigma(i), s} ) \]
  !
  !  The LAP gives zero if the reference is the best everywhere in the node. Then, \( u_2 \) is not larger
  !  than the largest eigenvalue for the reference, which is the value of a solution, and the node is
  !  pruned. The search would not terminate with `upper_by_pairs` only, because its error is proportional
  !  to the size of the node, whereas the decrease of \( f \) around the optimum is quadratic.
  !
  !  \( U_i \) is given by `reference_potential` to make \( u_2 \) small.
  pure function upper_by_reference(p, hull, perm) result(res)
    type(bb_problem), intent(in) :: p
    !! Problem.
    type(bb_hull), intent(in) :: hull
    !! Cone of the node. `is_valid` must be true.
    integer(IK), intent(in) :: perm(MAX_NMOL)
    !! Permutation of the reference, 1-based within the kind. It must be the best one at the center.
    real(RK) :: res
    !! Upper bound.
    real(RK) :: F(MAX_NMOL, MAX_NMOL), K0(10, MAX_NMOL, MAX_NMOL), U(10, MAX_NMOL), K_sum(10), m(10)
    real(RK) :: lam(4), V(4, 4), We(40), x, x_max, cost
    integer(IK) :: k, i, j, is, ig, jg, perm_k(MAX_NMOL)
    res = RZERO
    K_sum = RZERO
    m = bilinear(hull%center, hull%center)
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
        K_sum = K_sum + K0(:, j, j)
      end do
      call reference_potential(p%nmol(k), F, K0, p%scale, hull%radius, U)
      do j = 1, p%nmol(k)
        jg = p%off(k) + perm(p%off(k) + j)
        do i = 1, p%nmol(k)
          ig = p%off(k) + i
          x_max = -RHUGE
          do is = 1, p%nsym(k)
            x_max = MAX(x_max, hull_max(hull, p%K(:, is, ig, jg) - K0(:, j, j) - U(:, i) + U(:, j)))
          end do
          F(i, j) = -x_max
        end do
      end do
      call xL_root(p%nmol(k), F, cost, perm_k)
      res = res - cost
    end do
    call eigh4(K_sum, lam, V, We)
    res = res + MIN(lam(4), hull_max(hull, K_sum))
  end function upper_by_reference

  !| Matrices \( U_i \) of `upper_by_reference`.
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
  pure subroutine reference_potential(n, F, K0, scale, radius, U)
    integer(IK), intent(in) :: n
    !! Number of the molecules of the kind.
    real(RK), intent(in) :: F(MAX_NMOL, MAX_NMOL)
    !! Cost matrix at the center of the node. The identity must be the best assignment.
    real(RK), intent(in) :: K0(10, MAX_NMOL, MAX_NMOL)
    !! \( K^0_{ij} \).
    real(RK), intent(in) :: scale
    !! Typical value of `F`.
    real(RK), intent(in) :: radius
    !! Size of the node.
    real(RK), intent(out) :: U(10, MAX_NMOL)
    !! \( U_i \).
    real(RK) :: wt(MAX_NMOL, MAX_NMOL), L(MAX_NMOL, MAX_NMOL), y(MAX_NMOL), cost, a
    integer(IK) :: i, j, perm_k(MAX_NMOL)
    U = RZERO
    if (n < 2 .or. scale <= RZERO) return
    call xL_root(n, F, cost, perm_k, y)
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

  !| Update the lower bound, i.e. the best solution, by AO from a quaternion.
  !
  !  AO repeats `ao_step` until the value is not improved. The permutation of the first step is also
  !  returned. It is the best one at the starting point, and is used as the reference of
  !  `upper_by_reference`.
  pure subroutine bb_update_lower(p, q_start, best, q_best, perm_best, perm)
    type(bb_problem), intent(in) :: p
    !! Problem.
    real(RK), intent(in) :: q_start(4)
    !! Starting point, a unit quaternion.
    real(RK), intent(inout) :: best
    !! \( -f \) of the best solution.
    real(RK), intent(inout) :: q_best(4)
    !! Quaternion of the best solution.
    integer(IK), intent(inout) :: perm_best(*)
    !! Permutation of the best solution.
    integer(IK), intent(out) :: perm(MAX_NMOL)
    !! Best permutation at `q_start`, 1-based within the kind.
    real(RK) :: q_cur(4), q_new(4), val, val_prev
    integer(IK) :: it, perm_cur(MAX_NMOL)
    q_cur = q_start
    val_prev = -RHUGE
    do it = 1, MAX_AO
      call ao_step(p, q_cur, perm_cur, q_new, val)
      if (it == 1) perm = perm_cur
      if (val > -best) then
        best = -val
        q_best = q_new
        perm_best(1:p%n) = perm_cur(1:p%n)
      end if
      if (val <= val_prev + p%tol) exit
      val_prev = val
      q_cur = q_new
    end do
  end subroutine bb_update_lower

  !| One step of AO: the best assignment at a quaternion, and the best quaternion for the assignment.
  pure subroutine ao_step(p, q_cur, perm, q_new, val)
    type(bb_problem), intent(in) :: p
    !! Problem.
    real(RK), intent(in) :: q_cur(4)
    !! Unit quaternion at which the LAP is solved.
    integer(IK), intent(out) :: perm(MAX_NMOL)
    !! Permutation, 1-based within the kind.
    real(RK), intent(out) :: q_new(4)
    !! Best quaternion for the assignment.
    real(RK), intent(out) :: val
    !! Value of the solution, \( \sum_i \mathbf{q}^\top K_{i, \sigma(i), s_i} \mathbf{q} \) at `q_new`.
    real(RK) :: F(MAX_NMOL, MAX_NMOL), K_sum(10), m(10), v, u, lam(4), Vec(4, 4), We(40)
    integer(IK) :: k, i, j, is, ig, jg, is_best(MAX_NMOL, MAX_NMOL), perm_k(MAX_NMOL)
    m = bilinear(q_cur, q_cur)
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
      call xL_root(p%nmol(k), F, v, perm_k)
      do i = 1, p%nmol(k)
        ig = p%off(k) + i; j = perm_k(i)
        perm(ig) = j
        K_sum = K_sum + p%K(:, is_best(i, j), ig, p%off(k) + j)
      end do
    end do
    call eigh4(K_sum, lam, Vec, We)
    q_new = Vec(:, 4)
    val = lam(4)
  end subroutine ao_step

  !---------------------------------------------------------------------
  ! Branch-and-bound, stage 4: stack and pruning
  !---------------------------------------------------------------------

  !| Push the children that are not pruned, so that the one with the largest upper bound is popped first.
  !
  !  The stack is extended if necessary.
  pure subroutine stack_push(p, child, n_child, best, stack, n_stack)
    type(bb_problem), intent(in) :: p
    !! Problem.
    type(bb_node), intent(in) :: child(N_BRANCH)
    !! Children.
    integer(IK), intent(in) :: n_child
    !! Number of the children.
    real(RK), intent(in) :: best
    !! \( -f \) of the best solution.
    type(bb_node), allocatable, intent(inout) :: stack(:)
    !! Stack.
    integer(IK), intent(inout) :: n_stack
    !! Number of the nodes in the stack.
    type(bb_node), allocatable :: larger(:)
    integer(IK) :: i, j, base
    if (n_stack + n_child > SIZE(stack)) then
      allocate (larger(2 * SIZE(stack) + n_child))
      larger(1:n_stack) = stack(1:n_stack)
      call MOVE_ALLOC(larger, stack)
    end if
    base = n_stack
    do i = 1, n_child
      if (is_pruned(p, child(i), best)) cycle
      j = n_stack
      do while (j > base)
        if (stack(j)%ub <= child(i)%ub) exit
        stack(j + 1) = stack(j)
        j = j - 1
      end do
      stack(j + 1) = child(i)
      n_stack = n_stack + 1_IK
    end do
  end subroutine stack_push

  !---------------------------------------------------------------------
  ! Branch-and-bound
  !---------------------------------------------------------------------

  !| Depth-first branch-and-bound over SO(3).
  !
  !  1. Setup: compute \( K_{ijs} \) (`bb_prepare`), and obtain the initial lower bound by AO
  !     (`bb_initial_solution`). Push the root.
  !  2. Pop a node. Discard it if it is pruned. Otherwise, divide it into 16 (`node_split`).
  !  3. Update the upper bound of each child and the lower bound (`node_evaluate`), and push the children
  !     that are not pruned (`stack_push`).
  !  4. Repeat 2 and 3 until the stack is empty.
  !
  !  See the module description for the nodes and the bounds. The depth of the tree is not limited.
  !
  !  If the search is stopped by `max_iter`, the result is the best solution found so far, and
  !  `so3_bb_is_exact` returns false. Nothing is searched if the number of the molecules is not between 1
  !  and `MAX_NMOL`.
  pure subroutine so3_cuf_bb(q, W, S, max_iter)
    integer(IK), intent(in)           :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
    real(RK), intent(inout)           :: W(*)
    !! Real state of the search, initialized by `so3_bb_setup`. The best value and quaternion are updated.
    integer(IK), intent(inout)        :: S(*)
    !! Integer state of the search, initialized by `so3_bb_setup`.
    integer(IK), intent(in), optional :: max_iter
    !! Maximum number of the nodes to be divided. The default is `HUGE(max_iter)`, i.e. not limited.
    type(bb_problem) :: p
    type(bb_node) :: node, child(N_BRANCH)
    type(bb_node), allocatable :: stack(:)
    integer(IK) :: n, iq, i, n_stack, n_child, n_nodes, max_nodes

    n = q(QI_TNMOL)
    S(n + 1:n + 3) = 0_IK
    if (n < 1 .or. n > MAX_NMOL) return
    max_nodes = HUGE(max_nodes)
    if (PRESENT(max_iter)) max_nodes = max_iter
    iq = w_quat(q)

    call bb_prepare(q, W, p)
    call bb_initial_solution(p, W(W_UPPERBOUND), W(iq:iq + 3), S)
    allocate (stack(INIT_STACK))
    stack(1) = node_root()
    n_stack = 1_IK
    n_nodes = 0_IK

    do while (n_stack > 0)
      node = stack(n_stack)
      if (is_pruned(p, node, W(W_UPPERBOUND))) then
        n_stack = n_stack - 1_IK
        cycle
      end if
      if (n_nodes >= max_nodes) exit
      n_stack = n_stack - 1_IK
      n_nodes = n_nodes + 1_IK
      call node_split(node, child, n_child)
      do i = 1, n_child
        call node_evaluate(p, child(i), W(W_UPPERBOUND), W(iq:iq + 3), S)
      end do
      call stack_push(p, child, n_child, W(W_UPPERBOUND), stack, n_stack)
    end do

    S(n + 1) = n_nodes
    S(n + 2:n + 3) = MERGE(1_IK, 0_IK, n_stack == 0)
  end subroutine so3_cuf_bb

end module mod_so3_bb
