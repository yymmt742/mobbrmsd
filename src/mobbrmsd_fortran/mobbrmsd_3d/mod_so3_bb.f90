!| Branch-and-bound over SO(3) for the RMSD with molecular permutations.
!
!  Let \( \mathbf{x}_{i,t} \) and \( \mathbf{y}_{i,t} \)
!  be the coordinates of the atom \( t \) of the molecule \( i \)
!  in the reference and target structures,
!  relative to the centroid of the whole system.
!  This module maximizes
!
!  \[ f(\sigma, \mathbf{q}) = \sum_{i} \max_{s} \mathbf{q}^\top K_{i, \sigma(i), s} \mathbf{q},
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
!  `so3_cuf_bb` is a depth-first search that subdivides the set of the rotations with halfspaces of
!  \( \mathbb{R}^4 \). It is started from the best result of alternating optimization (AO), which
!  repeats solving the linear assignment problem (LAP) at a fixed rotation and finding the best
!  rotation for the assignment.
!
!@note
!    Only the rotations are branched. The permutation of each node is given by an LAP, which takes
!    \( O(n^3) \) time. Do not add branching on the permutation without the approval of the owner,
!    because the number of the nodes would grow exponentially with the number of the molecules.
!@endnote
!
!### Usage
!
!  1. `so3_bb_init` makes the parameter block `q` from the specifications of the molecules.
!  2. Allocate `W` with `so3_bb_memsize(q)` elements and `S` with `so3_bb_statsize(q)` elements.
!  3. `so3_bb_setup` computes the cross-covariance matrices.
!  4. Call `so3_cuf_bb`.
!  5. `so3_bb_upperbound` returns \( -f \) of the best solution, and `so3_bb_gtotal` returns \( G \).
!     `S(1:n)` is the permutation, and `so3_bb_rotation` returns the rotation.
!  6. `so3_bb_is_done` returns true if the search has not been stopped by the limit of the nodes, and
!     `so3_bb_is_exact` returns true if the solution is proved to be optimal. The result is a valid
!     solution even if they are false.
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
!  The cross-covariance block of a kind is made of the blocks of `cb = 1 + DD * nsym` elements for each
!  pair of the molecule \( i \) and the position \( j \). The block of a pair starts at the 0-based
!  offset `cb * (i - 1) + cl * (j - 1)` with `cl = cb * nmol`, and contains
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
!  | 2     | 1                     | Number of the nodes processed in the last search                 |
!  | 3     | 1                     | 1 if the last search was not stopped by the limit, 0 otherwise   |
!  | 4     | 1                     | 1 if the solution is proved to be optimal, 0 otherwise           |
!
!@warning
!    `so3_cuf_bb` keeps its stack in saved module variables. It must not be called from several threads
!    at the same time.
!@endwarning
!
module mod_so3_bb
  use mod_dimspec_functions, only: D, DD, compute_com
  use mod_constrained_rotation, only: build_K, eigh4, qtKq, constrained_upper_nc
  ! mod_Hungarian is not used here. gfortran 10.x cannot access PURE module procedures with "only:",
  ! and generates wrong calling conventions without it. The private copies bb_get_piv and
  ! bb_hungarian_perm in this module are used instead.
  use mod_so3_cs, only: so3_cs_halfplane_nrm, so3_cs_radial_nrm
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
  ! Stack of so3_cuf_bb
  ! This is a set of saved module variables because it is too large for automatic arrays.
  !---------------------------------------------------------------------

  integer(IK), parameter :: CUF_STK_MAX = 10000_IK
  !! Maximum number of the nodes in the stack of `so3_cuf_bb`. The search is depth-first, so the stack
  !! never has more than 16 nodes of the root split and one for each of the `MAX_NCS_CUF - 4` splits.
  integer(IK), parameter :: MAX_NCS_CUF = 100_IK
  !! Maximum number of the normals of a node of `so3_cuf_bb`, 4 for the root split and 96 for the
  !! subsequent splits. `N_CS_MAX` of `constrained_upper_nc` must not be smaller than this.
  integer(IK), parameter :: CUF_AO_MAX = 50_IK
  !! Maximum number of the iterations of AO in the search of `so3_cuf_bb`.
  integer(IK), save :: cuf_stk_sz = 0_IK
  !! Number of the nodes in the stack of `so3_cuf_bb`.
  real(RK), save :: cuf_stk_ub(CUF_STK_MAX)
  !! Upper bounds of the nodes in the stack.
  integer(IK), save :: cuf_stk_ncs(CUF_STK_MAX)
  !! Numbers of the normals of the nodes in the stack.
  real(RK), save :: cuf_stk_nrm(4, MAX_NCS_CUF, CUF_STK_MAX)
  !! Normals of the halfspaces that define the regions of the nodes in the stack.
  real(RK), save :: cuf_stk_qhint(4, CUF_STK_MAX)
  !! Quaternions from which AO is started at the nodes in the stack.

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

  !| Number of the nodes processed in the last search. This does not include the root split.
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
  !  This is false in the cases listed in the description of `so3_cuf_bb`. The solution may be optimal
  !  even if this is false.
  pure function so3_bb_is_exact(q, S) result(res)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
    integer(IK), intent(in) :: S(*)
    !! Integer state of the search. See the module description for the layout.
    logical :: res
    !! True if the search is done without discarding a node that may contain a better solution.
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
  ! Linear assignment problem at a fixed rotation
  !---------------------------------------------------------------------

  !| Evaluate the cost matrix of a kind at a fixed quaternion.
  !
  !  \[ F_{ab} = -\max_{s} \mathbf{q}_c^\top K_{i_a, j_b, s} \mathbf{q}_c \]
  !
  !  where \( i_a \) is the \( a \)-th remaining molecule and \( j_b \) is the \( b \)-th remaining
  !  position. The sign is reversed so that maximizing \( f \) becomes a minimization of the cost.
  pure subroutine fa_eval_qc(q, k, W, nmol_rem, rem_mols, rem_pos, q_c, Fa)
    integer(IK), intent(in) :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
    integer(IK), intent(in) :: k
    !! Index of the kind, 1-based.
    integer(IK), intent(in) :: nmol_rem
    !! Number of the remaining molecules.
    integer(IK), intent(in) :: rem_mols(nmol_rem)
    !! Remaining molecules, 1-based within the kind.
    integer(IK), intent(in) :: rem_pos(nmol_rem)
    !! Remaining positions, 1-based within the kind.
    real(RK), intent(in)    :: W(*)
    !! Real state of the search. See the module description for the layout.
    real(RK), intent(in)    :: q_c(4)
    !! Unit quaternion, scalar first.
    real(RK), intent(out)   :: Fa(MAX_NMOL, MAX_NMOL)
    !! Cost matrix. Only the upper-left `nmol_rem` by `nmol_rem` part is set.
    integer(IK) :: nsym, cb_k, cl_k, woff, ia, ib, s, addr
    real(RK)    :: Kij(10), Cij(3, 3), val_s, val_max
    nsym = kind_nsym(q, k)
    cb_k = xcov_cb(q, k)
    cl_k = xcov_cl(q, k)
    woff = xcov_woff(q, k)
    do ib = 1, nmol_rem
      do ia = 1, nmol_rem
        val_max = -RHUGE
        do s = 1, nsym
          addr = woff + cl_k * (rem_pos(ib) - 1) + cb_k * (rem_mols(ia) - 1) + 9 * (s - 1) + 1
          Cij = RESHAPE(W(addr:addr + 8), [3, 3])
          call build_K(Cij, Kij)
          val_s = qtKq(Kij, q_c)
          if (val_s > val_max) val_max = val_s
        end do
        Fa(ia, ib) = -val_max
      end do
    end do
  end subroutine fa_eval_qc

  !| Solve the linear assignment problem by the Hungarian algorithm.
  !
  !  \[ \min_{\pi} \sum_{a=1}^{n} F_{a, \pi(a)} \]
  pure subroutine xL_root(nmol, Fa, xL_out, perm_out)
    integer(IK), intent(in)  :: nmol
    !! Number of the rows and columns, \( n \).
    real(RK), intent(in)     :: Fa(MAX_NMOL, MAX_NMOL)
    !! Cost matrix \( F \), in the upper-left `nmol` by `nmol` part.
    real(RK), intent(out)    :: xL_out
    !! Minimum of the total cost.
    integer(IK), intent(out) :: perm_out(MAX_NMOL)
    !! Optimal permutation. `perm_out(a)` is the column \( \pi(a) \) assigned to the row `a`.
    real(RK)    :: Fa_c(nmol, nmol), Wh(MAX(6, nmol + nmol + 6))
    integer(IK) :: i, j
    do j = 1, nmol
      do i = 1, nmol; Fa_c(i, j) = Fa(i, j); end do
    end do
    call bb_hungarian_perm(nmol, nmol, Fa_c(1, 1), Wh(1), perm_out(1))
    xL_out = Wh(1)
  end subroutine xL_root

  !---------------------------------------------------------------------
  ! Helpers of so3_cuf_bb
  !---------------------------------------------------------------------

  !| Push a node onto the stack of `so3_cuf_bb`.
  !
  !  The node is discarded if the stack is full, but this does not occur. See `CUF_STK_MAX`.
  subroutine cuf_stack_push(ub, nrm, ncs, q_hint)
    real(RK), intent(in) :: ub
    !! Upper bound of the node.
    real(RK), intent(in) :: nrm(4, *)
    !! Normals of the halfspaces that define the region.
    real(RK), intent(in) :: q_hint(4)
    !! Quaternion from which AO is started at the node. This is usually the result of AO at the parent.
    integer(IK), intent(in) :: ncs
    !! Number of the normals.
    integer(IK) :: jj
    if (cuf_stk_sz >= CUF_STK_MAX) return
    cuf_stk_sz = cuf_stk_sz + 1_IK
    cuf_stk_ub(cuf_stk_sz) = ub
    cuf_stk_ncs(cuf_stk_sz) = ncs
    cuf_stk_qhint(:, cuf_stk_sz) = q_hint
    do jj = 1, ncs
      cuf_stk_nrm(:, jj, cuf_stk_sz) = nrm(:, jj)
    end do
  end subroutine cuf_stack_push

  !| Pop the last node from the stack of `so3_cuf_bb`. The stack must not be empty.
  subroutine cuf_stack_pop(ub, nrm, ncs, q_hint)
    real(RK), intent(out) :: ub
    !! Upper bound of the node.
    real(RK), intent(out) :: nrm(4, *)
    !! Normals of the halfspaces that define the region.
    real(RK), intent(out) :: q_hint(4)
    !! Quaternion from which AO is started at the node.
    integer(IK), intent(out) :: ncs
    !! Number of the normals.
    integer(IK) :: jj
    ub = cuf_stk_ub(cuf_stk_sz)
    ncs = cuf_stk_ncs(cuf_stk_sz)
    q_hint = cuf_stk_qhint(:, cuf_stk_sz)
    do jj = 1, ncs
      nrm(:, jj) = cuf_stk_nrm(:, jj, cuf_stk_sz)
    end do
    cuf_stk_sz = cuf_stk_sz - 1_IK
  end subroutine cuf_stack_pop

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

  !| Solve the linear assignment problem.
  !
  !  All the permutations are enumerated in lexicographic order if `nm` is 7 or less, and the first one
  !  of those with the lowest cost is returned. Otherwise, `xL_root` is used, and the choice among the
  !  permutations with the same cost is not specified.
  subroutine lap_firstlex(nm, Fa, perm_out)
    integer(IK), intent(in)  :: nm
    !! Number of the rows and columns.
    real(RK), intent(in)  :: Fa(MAX_NMOL, MAX_NMOL)
    !! Cost matrix, in the upper-left `nm` by `nm` part.
    integer(IK), intent(out) :: perm_out(MAX_NMOL)
    !! Optimal permutation. `perm_out(a)` is the column assigned to the row `a`.
    integer(IK), parameter   :: BF_THRESH = 7_IK
    integer(IK) :: perm(MAX_NMOL), perm_best(MAX_NMOL), ia, i, j, tmp_p
    real(RK)    :: cost, best_cost, xL_dummy
    logical     :: done
    if (nm > BF_THRESH) then
      call xL_root(nm, Fa, xL_dummy, perm_out)
      return
    end if
    do ia = 1, nm; perm(ia) = ia; end do
    best_cost = RHUGE
    done = .false.
    do while (.not. done)
      cost = RZERO
      do ia = 1, nm; cost = cost + Fa(ia, perm(ia)); end do
      if (cost < best_cost) then
        best_cost = cost
        perm_best(1:nm) = perm(1:nm)
      end if
      ! Next permutation in lexicographic order
      i = nm - 1
      do while (i >= 1)
        if (perm(i) < perm(i + 1)) exit
        i = i - 1
      end do
      if (i < 1) then
        done = .true.
      else
        j = nm
        do while (perm(j) <= perm(i)); j = j - 1; end do
        tmp_p = perm(i); perm(i) = perm(j); perm(j) = tmp_p
        ia = i + 1; j = nm
        do while (ia < j)
          tmp_p = perm(ia); perm(ia) = perm(j); perm(j) = tmp_p
          ia = ia + 1; j = j - 1
        end do
      end if
    end do
    perm_out(1:nm) = perm_best(1:nm)
  end subroutine lap_firstlex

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
    !! Working memory of `2 * n + 6` elements. `W(1)` is the minimum on exit.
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
  ! Search
  !---------------------------------------------------------------------

  !| Branch-and-bound by the subdivision with halfspaces.
  !
  !  "CUF" in the name stands for the constrained maximum computed by `constrained_upper_nc`.
  !
  !  The best solution in `W` and `S` is taken over if it is better than the initial solution. The search
  !  itself always starts from the root, so it cannot be continued after `max_iter`.
  !
  !### Node
  !
  !  The region of a node is
  !
  !  \[ \mathcal{C} = \{ \mathbf{q} \in S^3 \mid \mathbf{n}_k \cdot \mathbf{q} \ge 0, \;
  !     k = 1, \dots, n_\mathrm{cs} \} \]
  !
  !  The root is split into 16 regions at once by the signs of 4 normals, the axes of \( q_1 \),
  !  \( q_2 \) and \( q_3 \) and the quaternion of the initial solution. After that, each split adds
  !  one normal and makes two children.
  !
  !### Bounds
  !
  !  The upper bound is the result of the LAP on the constrained maximum of each pair,
  !
  !  \[ u(\mathcal{C}) = \max_{\sigma} \sum_i \max_{\mathbf{q} \in \mathcal{C}}
  !     \mathbf{q}^\top K_{i, \sigma(i)} \mathbf{q} \; \ge \;
  !     \max_{\sigma, \, \mathbf{q} \in \mathcal{C}} f(\sigma, \mathbf{q}) \]
  !
  !  With the permutation of the LAP, \( \sigma_\mathrm{LAP} \), the constrained maximum of
  !  \( \sum_i K_{i, \sigma_\mathrm{LAP}(i)} \) is the value of a solution, and it updates the best one.
  !
  !  The cost of the constrained maximum grows as \( \binom{n_\mathrm{cs}}{3} \), so 5 normals are used at
  !  most. They are the first 5 when a node is processed, and the 4 of the root split and the last one
  !  when the upper bound of a child is computed. The region of fewer normals contains
  !  \( \mathcal{C} \), therefore the upper bound is still valid.
  !
  !### Procedure
  !
  !  1. Run AO from 17 rotations, the identity and the 8 directions of the diagonals of a cube with 2
  !     angles, to obtain the initial solution.
  !  2. Compute the bounds of the 16 regions, and run AO from each of them. Push the regions that are not
  !     discarded, in ascending order of the upper bound.
  !  3. Pop a node. Discard it if its upper bound does not exceed the best value.
  !  4. Solve the LAP, update the best solution by the constrained maximum, and run AO from 5 quaternions.
  !  5. Split the region with the normal along the quaternion of the constrained maximum. If one of the
  !     children is empty, try the eigenvectors instead. Push the children that are not discarded.
  !  6. Repeat 3 to 5 until the stack is empty or the number of the nodes reaches `max_iter`.
  !
  !@note
  !    Do not stop splitting by the depth or other heuristics while the upper bound of a node exceeds the
  !    best value, because the node may contain the optimal solution.
  !@endnote
  !
  !@warning
  !    The optimal solution can be missed in the following cases, and `so3_bb_is_exact` returns false.
  !    At present this is the case for most of the problems with 3 or more molecules, because of the
  !    second one.
  !
  !    - The number of the nodes reaches `max_iter`.
  !    - None of the splits in 5 makes two nonempty children, and the node is discarded.
  !    - The number of the normals reaches `MAX_NCS_CUF`, and the node is discarded.
  !    - There is a kind with `nsym` > 1. The operations other than the identity are not implemented, and
  !      AO does not update the permutation of the kind.
  !    - The number of the molecules is not between 1 and `MAX_NMOL`. Nothing is searched.
  !@endwarning
  subroutine so3_cuf_bb(q, W, S, max_iter)
    integer(IK), intent(in)           :: q(*)
    !! Parameter block of the problem, `so3_bb%q`.
    real(RK), intent(inout)           :: W(*)
    !! Real state of the search, initialized by `so3_bb_setup`. The best value and quaternion are updated.
    integer(IK), intent(inout)        :: S(*)
    !! Integer state of the search, initialized by `so3_bb_setup`.
    integer(IK), intent(in), optional :: max_iter
    !! Maximum number of the nodes to be processed. The default is `MAXIT_CUF`.
    integer(IK), parameter :: MAXIT_CUF = 1000000_IK
    integer(IK) :: maxit_loc
    integer(IK), parameter :: MAX_AO = 50_IK
#ifdef USE_REAL32
    real(RK), parameter :: ISO_TOL = 1.0E-5_RK   ! must be larger than the rounding error of f
#else
    real(RK), parameter :: ISO_TOL = 1.0E-10_RK
#endif
    integer(IK) :: nkind, nmol_total
    integer(IK) :: kind_off_arr(MAX_NMOL), kind_nmol_arr(MAX_NMOL)
    integer(IK) :: kind_woff_arr(MAX_NMOL), kind_cb_arr(MAX_NMOL), kind_cl_arr(MAX_NMOL)
    integer(IK) :: kind_nsym_arr(MAX_NMOL)
    integer(IK) :: flat_kind_arr(MAX_NMOL), flat_local_arr(MAX_NMOL)
    integer(IK) :: mols_k(MAX_NMOL), pos_k(MAX_NMOL), perm_k(MAX_NMOL)
    real(RK)    :: Fa_k(MAX_NMOL, MAX_NMOL), Fa_cuf(MAX_NMOL, MAX_NMOL)
    ! Normals and quaternions
    integer(IK) :: ch_signs(4), ic_signs, ic2, iao_start
    real(RK)    :: q_best(4)                     ! quaternion of the initial solution
    real(RK)    :: q_hint_ch(4)                  ! quaternion of the constrained maximum
    real(RK)    :: q_split_dir(4)                ! normal of the split
    real(RK)    :: q_hint_node(4)                ! starting point of AO given by the parent
    real(RK)    :: cs_node(4, MAX_NCS_CUF)       ! normals of the node
    real(RK)    :: cs_child(4, MAX_NCS_CUF)      ! normals of a child
    real(RK)    :: cs_5(4, 5)                    ! 4 normals of the root split and that of the last split
    integer(IK) :: n_cs_node, n_cs_child
    real(RK)    :: ub_node                       ! constrained maximum for the permutation of the LAP
    real(RK)    :: W_cu_dfs(71)                  ! working memory of constrained_upper_nc
    integer(IK) :: perm_tmp(MAX_NMOL), perm_prev(MAX_NMOL), perm_best(MAX_NMOL)
    real(RK)    :: Cij(3, 3), Kij(10)
    real(RK)    :: q_cur(4), q_new(4), lam4(4), V4(4, 4), V4_initial(4, 4)
    real(RK)    :: K_tot(10), K_tot_ch(10), lam4_ch(4), V4_ch(4, 4), W_e4_ch(40)
    real(RK)    :: val_best, val_new, par_ub, ub_ch
    real(RK)    :: W_e4(40)
    integer(IK) :: iq                            ! position of the best quaternion in W
    logical     :: is_exact                      ! false if there is an operation not implemented
    real(RK)    :: ub_lost                       ! maximum of the upper bounds of the nodes discarded
                                                 ! although they may contain a better solution
    integer(IK) :: k, ia, ib, it, n_nodes, jj, i_alt, n_pushed_now
    logical     :: jj2_was_empty, jj1_empty_alt, jj2_empty_alt
    integer(IK) :: off_k, nmol_k, addr, woff_k, cb_k, cl_k
    integer(IK) :: ka, kb, ia_loc, ib_loc
    integer(IK) :: ic
    ! K of each pair with its eigenvalues and eigenvectors. They are unchanged during the search.
    ! These are allocated on the heap, because 20 molecules need about 100 KB.
    real(RK), allocatable :: Kpre(:, :, :)       ! (10, nmol, nmol), K
    real(RK), allocatable :: lampre(:, :, :)     ! (4, nmol, nmol), eigenvalues
    real(RK), allocatable :: Vpre(:, :, :, :)   ! (4, 4, nmol, nmol), eigenvectors
    logical, allocatable :: pair_active(:, :)  ! (nmol, nmol), true if the constrained maximum is computed

    nkind = q(QI_NKIND)
    nmol_total = q(QI_TNMOL)
    S(nmol_total + 1) = 0_IK
    S(nmol_total + 2) = 0_IK
    S(nmol_total + 3) = 0_IK
    if (nmol_total < 1 .or. nmol_total > MAX_NMOL) return
    iq = w_quat(q)
    is_exact = .true.
    ub_lost = -RHUGE

    ! Tables of the kinds. "Flat" indices run through all the kinds of the molecules.
    kind_off_arr(1) = 0_IK
    do k = 1, nkind
      kind_nmol_arr(k) = kind_nmol(q, k)
      kind_woff_arr(k) = xcov_woff(q, k)
      kind_cb_arr(k) = xcov_cb(q, k)
      kind_cl_arr(k) = xcov_cl(q, k)
      kind_nsym_arr(k) = kind_nsym(q, k)
      if (k < nkind) kind_off_arr(k + 1) = kind_off_arr(k) + kind_nmol_arr(k)
    end do
    do k = 1, nkind
      off_k = kind_off_arr(k)
      nmol_k = kind_nmol_arr(k)
      do ia = 1, nmol_k
        flat_kind_arr(off_k + ia) = k
        flat_local_arr(off_k + ia) = ia
      end do
    end do

    maxit_loc = MAXIT_CUF
    if (PRESENT(max_iter)) maxit_loc = max_iter

    ! 1. AO from 17 rotations. The solution on entry is kept if it is better, e.g. that of the previous
    !    search.
    q_best = W(iq:iq + 3)   ! unless updated below
    val_best = -W(W_UPPERBOUND)
    block
      real(RK), parameter :: AO_STARTS(3, 17) = RESHAPE([ &
                                                        RZERO, RZERO, RZERO, &
                                                        RONE, RONE, RONE, &
                                                        RONE, RONE, -RONE, &
                                                        RONE, -RONE, RONE, &
                                                        RONE, -RONE, -RONE, &
                                                        -RONE, RONE, RONE, &
                                                        -RONE, RONE, -RONE, &
                                                        -RONE, -RONE, RONE, &
                                                        -RONE, -RONE, -RONE, &
                                                        RONE, RONE, RONE, &
                                                        RONE, RONE, -RONE, &
                                                        RONE, -RONE, RONE, &
                                                        RONE, -RONE, -RONE, &
                                                        -RONE, RONE, RONE, &
                                                        -RONE, RONE, -RONE, &
                                                        -RONE, -RONE, RONE, &
                                                        -RONE, -RONE, -RONE], [3, 17])
      real(RK), parameter :: CORNER_SCALE = 1.5707963267948966_RK
      real(RK), parameter :: OUTER_SCALE = 2.3561944901923448_RK
      real(RK) :: r3s(3), r3s_norm, q_start(4), scale_s
      integer(IK) :: is
      do is = 1, 17
        scale_s = MERGE(OUTER_SCALE, CORNER_SCALE, is > 9)
        r3s = AO_STARTS(:, is) * scale_s
        r3s_norm = SQRT(SUM(r3s**2))
        if (r3s_norm < 1.0E-14_RK) then
          q_start = [RONE, RZERO, RZERO, RZERO]
        else
          q_start(1) = COS(r3s_norm / 2.0_RK)
          q_start(2:4) = SIN(r3s_norm / 2.0_RK) / r3s_norm * r3s
        end if
        q_cur = q_start
        perm_prev(1:nmol_total) = -1_IK
        do it = 1, MAX_AO
          K_tot = RZERO
          do k = 1, nkind
            off_k = kind_off_arr(k)
            nmol_k = kind_nmol_arr(k)
            do ia = 1, nmol_k; mols_k(ia) = ia; pos_k(ia) = ia; end do
            call fa_eval_qc(q, k, W, nmol_k, mols_k(1:nmol_k), pos_k(1:nmol_k), q_cur, Fa_k)
            call lap_firstlex(nmol_k, Fa_k, perm_k)
            woff_k = kind_woff_arr(k)
            cb_k = kind_cb_arr(k)
            cl_k = kind_cl_arr(k)
            do ia = 1, nmol_k
              ib = perm_k(ia)
              addr = woff_k + cl_k * (ib - 1) + cb_k * (ia - 1) + 1
              Cij = RESHAPE(W(addr:addr + 8), [3, 3])
              call build_K(Cij, Kij); K_tot = K_tot + Kij
            end do
            perm_tmp(off_k + 1:off_k + nmol_k) = perm_k(1:nmol_k)
          end do
          call eigh4(K_tot, lam4, V4, W_e4)
          q_new = V4(:, 4); if (q_new(1) < RZERO) q_new = -q_new
          val_new = lam4(4)
          if (val_new > val_best) then
            val_best = val_new
            q_best = q_new               ! used for the root split
            perm_best(1:nmol_total) = perm_tmp(1:nmol_total)
          end if
          if (ALL(perm_tmp(1:nmol_total) == perm_prev(1:nmol_total))) exit
          perm_prev(1:nmol_total) = perm_tmp(1:nmol_total)
          q_cur = q_new
        end do
      end do
    end block
    ! Update the state only if the initial solution is better than that on entry
    if (val_best > -W(W_UPPERBOUND)) then
      W(W_UPPERBOUND) = -val_best
      W(iq:iq + 3) = q_best
      S(1:nmol_total) = perm_best(1:nmol_total)
    end if

    ! K of each pair with its eigenvalues and eigenvectors
    allocate (Kpre(10, nmol_total, nmol_total))
    allocate (lampre(4, nmol_total, nmol_total))
    allocate (Vpre(4, 4, nmol_total, nmol_total))
    allocate (pair_active(nmol_total, nmol_total))
    pair_active = .false.
    do ib = 1, nmol_total
      kb = flat_kind_arr(ib)
      ib_loc = flat_local_arr(ib)
      woff_k = kind_woff_arr(kb)
      cb_k = kind_cb_arr(kb)
      cl_k = kind_cl_arr(kb)
      do ia = 1, nmol_total
        ka = flat_kind_arr(ia)
        if (ka /= kb) cycle
        ia_loc = flat_local_arr(ia)
        ! Identity operation
        addr = woff_k + cl_k * (ib_loc - 1) + cb_k * (ia_loc - 1) + 1
        Cij = RESHAPE(W(addr:addr + DD - 1), [3, 3])
        call build_K(Cij, Kpre(:, ia, ib))
        call eigh4(Kpre(:, ia, ib), lampre(:, ia, ib), Vpre(:, :, ia, ib), W_e4)
        pair_active(ia, ib) = .true.
        if (kind_nsym_arr(kb) > 1_IK) then
          ! The other operations are not implemented, so the result is not guaranteed.
          ! The pair is marked as inactive, and the
          ! unconstrained maximum of the identity operation is used as its upper bound.
          pair_active(ia, ib) = .false.
          is_exact = .false.
        end if
      end do
    end do

    ! 2. Split of the root
    cuf_stk_sz = 0_IK
    n_nodes = 0_IK

    ! The normals of the 16 regions are (+-e_2, +-e_3, +-e_4, +-q_best), where e_2, e_3 and e_4 are the
    ! axes of q_1, q_2 and q_3. The bits of ic_signs are the signs.
    block
      real(RK)    :: ch_ubs(16), ch_nrms(4, MAX_NCS_CUF, 16)
      integer(IK) :: n_valid_ch, ic2
      real(RK)    :: ub_tmp, cs_tmp(4, MAX_NCS_CUF)
      integer(IK) :: ao_it, ia_ao, ib_ao
      integer(IK) :: perm_prev_ch(MAX_NMOL)
      real(RK)    :: q_hint_tmp(4, 16)   ! result of AO at each region

      n_valid_ch = 0_IK
      do ic_signs = 0, 15
        do ic2 = 1, 4
          ch_signs(ic2) = 1_IK - 2_IK * IAND(ISHFT(ic_signs, -(ic2 - 1)), 1_IK)
        end do
        call so3_cs_halfplane_nrm(2_IK, ch_signs(1) > 0, cs_child(:, 1))
        call so3_cs_halfplane_nrm(3_IK, ch_signs(2) > 0, cs_child(:, 2))
        call so3_cs_halfplane_nrm(4_IK, ch_signs(3) > 0, cs_child(:, 3))
        call so3_cs_radial_nrm(q_best, ch_signs(4) > 0, cs_child(:, 4))

        ! Constrained maximum of each pair
        do ib = 1, nmol_total
          do ia = 1, nmol_total
            if (.not. pair_active(ia, ib)) then
              Fa_cuf(ia, ib) = lampre(4, ia, ib)
            else
              call constrained_upper_nc(Kpre(:, ia, ib), lampre(:, ia, ib), Vpre(:, :, ia, ib), &
                                        cs_child, 4_IK, RZERO, RONE, ISO_TOL, &
                                        Fa_cuf(ia, ib), W_cu_dfs)
            end if
          end do
        end do

        ! Upper bound by the LAP, and its permutation
        ub_ch = RZERO
        do k = 1, nkind
          off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
          Fa_k(1:nmol_k, 1:nmol_k) = -Fa_cuf(off_k + 1:off_k + nmol_k, off_k + 1:off_k + nmol_k)
          call lap_firstlex(nmol_k, Fa_k, perm_k)
          do ia = 1, nmol_k
            perm_tmp(off_k + ia) = perm_k(ia)
            ub_ch = ub_ch + Fa_cuf(off_k + ia, off_k + perm_k(ia))
          end do
        end do
        val_best = -W(W_UPPERBOUND)
        if (ub_ch <= val_best + ISO_TOL) cycle   ! discarded by the upper bound

        ! Sum of K for the permutation
        K_tot_ch = RZERO
        do k = 1, nkind
          off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
          do ia = 1, nmol_k
            K_tot_ch = K_tot_ch + Kpre(:, off_k + ia, off_k + perm_tmp(off_k + ia))
          end do
        end do
        call eigh4(K_tot_ch, lam4_ch, V4_ch, W_e4_ch)

        ! Constrained maximum of the sum, which is the value of a solution at q_hint_ch
        call constrained_upper_nc(K_tot_ch, lam4_ch, V4_ch, cs_child, 4_IK, RZERO, RONE, ISO_TOL, &
                                  ub_node, W_cu_dfs, q_hint_ch)
        val_best = -W(W_UPPERBOUND)
        if (ub_node > val_best + ISO_TOL) then
          W(W_UPPERBOUND) = -ub_node
          S(1:nmol_total) = perm_tmp(1:nmol_total)
          W(iq:iq + 3) = q_hint_ch
        end if

        ! AO from the quaternion of the initial solution if it is in the region, or from that of the
        ! constrained maximum otherwise. AO itself is not constrained to the region.
        q_cur = q_hint_ch
        if (ALL([(DOT_PRODUCT(q_best, cs_child(:, ic2)), ic2=1, 4)] >= -ISO_TOL)) q_cur = q_best
        if (q_cur(1) < RZERO) q_cur = -q_cur
        perm_prev_ch(1:nmol_total) = perm_tmp(1:nmol_total)
        do ao_it = 1, CUF_AO_MAX
          do ib_ao = 1, nmol_total
            do ia_ao = 1, nmol_total
              if (.not. pair_active(ia_ao, ib_ao)) cycle
              Fa_cuf(ia_ao, ib_ao) = qtKq(Kpre(:, ia_ao, ib_ao), q_cur)
            end do
          end do
          do k = 1, nkind
            off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
            Fa_k(1:nmol_k, 1:nmol_k) = -Fa_cuf(off_k + 1:off_k + nmol_k, off_k + 1:off_k + nmol_k)
            call lap_firstlex(nmol_k, Fa_k, perm_k)
            do ia = 1, nmol_k
              perm_tmp(off_k + ia) = perm_k(ia)
            end do
          end do
          if (ALL(perm_tmp(1:nmol_total) == perm_prev_ch(1:nmol_total))) exit
          perm_prev_ch(1:nmol_total) = perm_tmp(1:nmol_total)
          K_tot_ch = RZERO
          do k = 1, nkind
            off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
            do ia = 1, nmol_k
              K_tot_ch = K_tot_ch + Kpre(:, off_k + ia, off_k + perm_tmp(off_k + ia))
            end do
          end do
          call eigh4(K_tot_ch, lam4_ch, V4_ch, W_e4_ch)
          q_cur = V4_ch(:, 4)
          if (q_cur(1) < RZERO) q_cur = -q_cur
          if (lam4_ch(4) > -W(W_UPPERBOUND) + ISO_TOL) then
            W(W_UPPERBOUND) = -lam4_ch(4)
            S(1:nmol_total) = perm_tmp(1:nmol_total)
            W(iq:iq + 3) = q_cur
          end if
        end do

        ! Keep the region with the upper bound
        val_best = -W(W_UPPERBOUND)
        if (ub_ch > val_best + ISO_TOL) then
          n_valid_ch = n_valid_ch + 1_IK
          ch_ubs(n_valid_ch) = ub_ch
          ch_nrms(:, :, n_valid_ch) = cs_child
          q_hint_tmp(:, n_valid_ch) = q_cur   ! starting point of AO at the node
        end if
      end do

      ! Insertion sort in ascending order of the upper bound. The last one is popped first.
      do ic = 2, n_valid_ch
        ub_tmp = ch_ubs(ic)
        cs_tmp = ch_nrms(:, :, ic)
        q_hint_ch = q_hint_tmp(:, ic)   ! used as a temporary
        it = ic - 1
        do while (it >= 1)
          if (ch_ubs(it) <= ub_tmp) exit
          ch_ubs(it + 1) = ch_ubs(it)
          ch_nrms(:, :, it + 1) = ch_nrms(:, :, it)
          q_hint_tmp(:, it + 1) = q_hint_tmp(:, it)
          it = it - 1
        end do
        ch_ubs(it + 1) = ub_tmp
        ch_nrms(:, :, it + 1) = cs_tmp
        q_hint_tmp(:, it + 1) = q_hint_ch
      end do
      do ic = 1, n_valid_ch
        call cuf_stack_push(ch_ubs(ic), ch_nrms(:, :, ic), 4_IK, q_hint_tmp(:, ic))
      end do
    end block

    ! 3-6. Main loop. par_ub is the upper bound computed when the node was pushed.
    do while (cuf_stk_sz > 0 .and. n_nodes < maxit_loc)
      call cuf_stack_pop(par_ub, cs_node, n_cs_node, q_hint_node)
      val_best = -W(W_UPPERBOUND)
      if (par_ub <= val_best + ISO_TOL) cycle   ! discarded by the upper bound
      n_nodes = n_nodes + 1_IK

      ! 4. Constrained maximum of each pair for the first 5 normals at most. The region of these normals
      !    contains that of the node.
      do ib = 1, nmol_total
        do ia = 1, nmol_total
          if (.not. pair_active(ia, ib)) then
            Fa_cuf(ia, ib) = lampre(4, ia, ib)
          else
            call constrained_upper_nc(Kpre(:, ia, ib), lampre(:, ia, ib), Vpre(:, :, ia, ib), &
                                      cs_node, MIN(n_cs_node, 5_IK), RZERO, RONE, ISO_TOL, &
                                      Fa_cuf(ia, ib), W_cu_dfs)
          end if
        end do
      end do

      ! Permutation of the LAP and the sum of K
      do k = 1, nkind
        off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
        Fa_k(1:nmol_k, 1:nmol_k) = -Fa_cuf(off_k + 1:off_k + nmol_k, off_k + 1:off_k + nmol_k)
        call lap_firstlex(nmol_k, Fa_k, perm_k)
        do ia = 1, nmol_k
          perm_tmp(off_k + ia) = perm_k(ia)
        end do
      end do
      K_tot = RZERO
      do k = 1, nkind
        off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
        do ia = 1, nmol_k
          K_tot = K_tot + Kpre(:, off_k + ia, off_k + perm_tmp(off_k + ia))
        end do
      end do
      call eigh4(K_tot, lam4, V4, W_e4)

      ! Constrained maximum of the sum. Its quaternion is used for the split. The result of AO is not
      ! suitable, because it may be outside the region, and then one of the children would be the same as
      ! the parent.
      call constrained_upper_nc(K_tot, lam4, V4, cs_node, MIN(n_cs_node, 5_IK), RZERO, RONE, ISO_TOL, &
                                ub_node, W_cu_dfs, q_hint_ch)
      q_split_dir = q_hint_ch

      ! Update the best solution
      if (ub_node > val_best + ISO_TOL) then
        W(W_UPPERBOUND) = -ub_node
        S(1:nmol_total) = perm_tmp(1:nmol_total)
        W(iq:iq + 3) = q_hint_ch
        val_best = ub_node
      end if

      ! AO from 5 quaternions,
      !   1.    the result of AO at the parent,
      !   2.    the quaternion of the constrained maximum, and
      !   3-5.  the eigenvectors of the sum of K other than that of the largest eigenvalue.
      ! 3 to 5 are for reaching the permutations other than that of the LAP. AO is not constrained to
      ! the region, so its result is always a valid solution.
      V4_initial = V4   ! V4 is overwritten by AO
      do iao_start = 1, 5
        if (iao_start == 1) then
          q_cur = q_hint_node
        else if (iao_start == 2) then
          q_cur = q_hint_ch
        else
          q_cur = V4_initial(:, iao_start - 2)   ! eigenvectors 1 to 3
        end if
        if (q_cur(1) < RZERO) q_cur = -q_cur
        perm_prev(1:nmol_total) = perm_tmp(1:nmol_total)
        do it = 1, CUF_AO_MAX
          do ib = 1, nmol_total
            do ia = 1, nmol_total
              if (.not. pair_active(ia, ib)) cycle
              Fa_cuf(ia, ib) = qtKq(Kpre(:, ia, ib), q_cur)
            end do
          end do
          do k = 1, nkind
            off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
            Fa_k(1:nmol_k, 1:nmol_k) = -Fa_cuf(off_k + 1:off_k + nmol_k, off_k + 1:off_k + nmol_k)
            call lap_firstlex(nmol_k, Fa_k, perm_k)
            do ia = 1, nmol_k; perm_tmp(off_k + ia) = perm_k(ia); end do
          end do
          if (ALL(perm_tmp(1:nmol_total) == perm_prev(1:nmol_total))) exit
          perm_prev(1:nmol_total) = perm_tmp(1:nmol_total)
          K_tot = RZERO
          do k = 1, nkind
            off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
            do ia = 1, nmol_k
              K_tot = K_tot + Kpre(:, off_k + ia, off_k + perm_tmp(off_k + ia))
            end do
          end do
          call eigh4(K_tot, lam4, V4, W_e4)
          q_cur = V4(:, 4)
          if (q_cur(1) < RZERO) q_cur = -q_cur
          if (lam4(4) > -W(W_UPPERBOUND) + ISO_TOL) then
            W(W_UPPERBOUND) = -lam4(4)
            S(1:nmol_total) = perm_tmp(1:nmol_total)
            W(iq:iq + 3) = q_cur
          end if
        end do
        if (iao_start == 1) q_new = q_cur   ! passed to the children
      end do
      q_cur = q_new   ! result of the first AO

      ! 5. Split by the quaternion of the constrained maximum. The upper bound is valid for any normal, and
      !    the choice affects only the number of the nodes.
      if (n_cs_node >= MAX_NCS_CUF) then
        ! No more normals can be stored.
        if (par_ub > -W(W_UPPERBOUND) + ISO_TOL) then
          ! The node may contain the optimal solution, but it is discarded. To avoid this, increase
          ! MAX_NCS_CUF and N_CS_MAX of constrained_upper_nc.
          ub_lost = MAX(ub_lost, par_ub)
        end if
        cycle
      end if
      ! If the quaternion is on the boundary of the region, the child on the negative side (jj=2) is
      ! empty, and the other is the same as the parent. Pushing the latter would repeat the same split
      ! until MAX_NCS_CUF. In this case the pushed child is removed, and the other normals are tried
      ! after this loop.
      n_cs_child = n_cs_node + 1_IK
      jj2_was_empty = .false.
      n_pushed_now = 0_IK
      do jj = 1, 2
        cs_child(1:4, 1:n_cs_node) = cs_node(1:4, 1:n_cs_node)
        call so3_cs_radial_nrm(q_split_dir, jj == 1, cs_child(:, n_cs_child))

        ! Skip the child if the new normal is parallel to one of the normals. If they are in the same
        ! direction, the region is unchanged. If they are in the opposite directions, the region has no
        ! volume, but the constrained maximum would still be finite.
        ub_ch = RZERO
        do ic2 = 1, n_cs_node
          if (ABS(DOT_PRODUCT(cs_child(:, ic2), cs_child(:, n_cs_child))) > RONE - ISO_TOL) then
            ub_ch = -RHUGE; exit
          end if
        end do

        if (ub_ch >= RZERO) then
          ! Use the 4 normals of the root split and the new one. The region of these normals contains
          ! that of the child, so the upper bound is valid.
          cs_5(:, 1:4) = cs_child(:, 1:4)
          cs_5(:, 5) = cs_child(:, n_cs_child)
          ! Constrained maximum of each pair
          do ib = 1, nmol_total
            do ia = 1, nmol_total
              if (.not. pair_active(ia, ib)) then
                Fa_cuf(ia, ib) = lampre(4, ia, ib)
              else
                call constrained_upper_nc(Kpre(:, ia, ib), lampre(:, ia, ib), Vpre(:, :, ia, ib), &
                                          cs_5, 5_IK, RZERO, RONE, ISO_TOL, &
                                          Fa_cuf(ia, ib), W_cu_dfs)
              end if
            end do
          end do

          ! Upper bound by the LAP. If the region is empty, the constrained maximum is -HUGE, which would
          ! overflow in the LAP. This is checked before the LAP, and the permutation is checked after it.
          ub_ch = RZERO
          do k = 1, nkind
            off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
            if (ANY(Fa_cuf(off_k + 1:off_k + nmol_k, off_k + 1:off_k + nmol_k) < -0.5_RK * RHUGE)) then
              ub_ch = -RHUGE; exit   ! empty region
            end if
            Fa_k(1:nmol_k, 1:nmol_k) = -Fa_cuf(off_k + 1:off_k + nmol_k, off_k + 1:off_k + nmol_k)
            call lap_firstlex(nmol_k, Fa_k, perm_k)
            if (ANY(perm_k(1:nmol_k) < 1_IK) .or. ANY(perm_k(1:nmol_k) > nmol_k)) then
              ub_ch = -RHUGE; exit   ! overflow in the LAP
            end if
            do ia = 1, nmol_k
              perm_tmp(off_k + ia) = perm_k(ia)
              ub_ch = ub_ch + Fa_cuf(off_k + ia, off_k + perm_k(ia))
            end do
          end do
        end if
        if (ub_ch < RZERO) then
          if (jj == 2) jj2_was_empty = .true.   ! try the other normals
          cycle   ! empty or skipped
        end if

        ! Starting point of AO at the child. The result of AO is passed if it satisfies the new constraint.
        ! The other constraints are not checked.
        if (DOT_PRODUCT(q_cur, cs_child(:, n_cs_child)) >= RZERO) then
          q_new = q_cur
        else
          q_new = q_hint_ch
        end if

        val_best = -W(W_UPPERBOUND)
        if (ub_ch > val_best + ISO_TOL) then
          call cuf_stack_push(ub_ch, cs_child, n_cs_child, q_new)
          n_pushed_now = n_pushed_now + 1_IK
        end if
      end do

      ! One of the children is empty. Try the eigenvectors 3, 2 and 1 as the normal. Note that V4 is that
      ! of the last iteration of AO, if AO has changed the permutation.
      if (jj2_was_empty) then
        if (n_pushed_now > 0_IK) cuf_stk_sz = cuf_stk_sz - n_pushed_now  ! remove the child already pushed

        alt_loop: do i_alt = 3, 1, -1
          q_split_dir = V4(:, i_alt)
          if (q_split_dir(1) < RZERO) q_split_dir = -q_split_dir

          n_pushed_now = 0_IK
          jj1_empty_alt = .false.
          jj2_empty_alt = .false.
          do jj = 1, 2
            cs_child(1:4, 1:n_cs_node) = cs_node(1:4, 1:n_cs_node)
            call so3_cs_radial_nrm(q_split_dir, jj == 1, cs_child(:, n_cs_child))

            ! The rest is the same as the above loop
            ub_ch = RZERO
            do ic2 = 1, n_cs_node
              if (ABS(DOT_PRODUCT(cs_child(:, ic2), cs_child(:, n_cs_child))) > RONE - ISO_TOL) then
                ub_ch = -RHUGE; exit
              end if
            end do

            if (ub_ch >= RZERO) then
              cs_5(:, 1:4) = cs_child(:, 1:4)
              cs_5(:, 5) = cs_child(:, n_cs_child)
              do ib = 1, nmol_total
                do ia = 1, nmol_total
                  if (.not. pair_active(ia, ib)) then
                    Fa_cuf(ia, ib) = lampre(4, ia, ib)
                  else
                    call constrained_upper_nc(Kpre(:, ia, ib), lampre(:, ia, ib), Vpre(:, :, ia, ib), &
                                              cs_5, 5_IK, RZERO, RONE, ISO_TOL, &
                                              Fa_cuf(ia, ib), W_cu_dfs)
                  end if
                end do
              end do

              ub_ch = RZERO
              do k = 1, nkind
                off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
                if (ANY(Fa_cuf(off_k + 1:off_k + nmol_k, off_k + 1:off_k + nmol_k) < -0.5_RK * RHUGE)) then
                  ub_ch = -RHUGE; exit
                end if
                Fa_k(1:nmol_k, 1:nmol_k) = -Fa_cuf(off_k + 1:off_k + nmol_k, off_k + 1:off_k + nmol_k)
                call lap_firstlex(nmol_k, Fa_k, perm_k)
                if (ANY(perm_k(1:nmol_k) < 1_IK) .or. ANY(perm_k(1:nmol_k) > nmol_k)) then
                  ub_ch = -RHUGE; exit
                end if
                do ia = 1, nmol_k
                  perm_tmp(off_k + ia) = perm_k(ia)
                  ub_ch = ub_ch + Fa_cuf(off_k + ia, off_k + perm_k(ia))
                end do
              end do
            end if
            if (ub_ch < RZERO) then
              if (jj == 1) jj1_empty_alt = .true.
              if (jj == 2) jj2_empty_alt = .true.
              cycle
            end if

            if (DOT_PRODUCT(q_cur, cs_child(:, n_cs_child)) >= RZERO) then
              q_new = q_cur
            else
              q_new = q_hint_ch
            end if

            val_best = -W(W_UPPERBOUND)
            if (ub_ch > val_best + ISO_TOL) then
              call cuf_stack_push(ub_ch, cs_child, n_cs_child, q_new)
              n_pushed_now = n_pushed_now + 1_IK
            end if
          end do

          ! Finish if both children are nonempty
          if (.not. jj1_empty_alt .and. .not. jj2_empty_alt) exit alt_loop

          ! Otherwise, remove the child and try the next
          if (n_pushed_now > 0_IK) cuf_stk_sz = cuf_stk_sz - n_pushed_now
        end do alt_loop
        ! If all of them fail, i.e. the loop is not terminated by exit, the node is discarded although it
        ! may contain the optimal solution.
        if (i_alt < 1) ub_lost = MAX(ub_lost, par_ub)
      end if
    end do
    S(nmol_total + 1) = n_nodes
    if (cuf_stk_sz == 0) then
      S(nmol_total + 2) = 1_IK
      if (is_exact .and. ub_lost <= -W(W_UPPERBOUND) + ISO_TOL) S(nmol_total + 3) = 1_IK
    end if
  end subroutine so3_cuf_bb

end module mod_so3_bb
