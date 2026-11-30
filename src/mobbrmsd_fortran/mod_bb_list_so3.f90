!| SO3 branch-and-bound RMSD minimisation (3-D).
!
!  Implements the **IsometryOpt B&B** algorithm:
!  Rodrigues-ball 8-way cubic subdivision with a min-heap frontier,
!  block-diagonal K-best Kabsch lower bound, and alternating-optimisation
!  upper-bound tightening.  For D≠3 all entry points are no-ops.
!
!  Supports multiple molecule kinds (multi-kind) and multi-atom-per-molecule
!  (napm>1) systems.  Intra-molecular symmetry operations (nsym>1) are handled
!  through the xcov covariance block.
!
!  **Interface convention**
!  - `q(*)` – packed integer parameter block (allocated by `bb_list_so3_init`)
!  - `W(*)` – real workspace: slot 1 = best upper bound (negated SSD/2),
!             slots 2.. = per-kind cross-covariance data
!  - `S(*)` – integer state: best permutation (1-indexed position for each mol)
module mod_bb_list_so3
  use mod_dimspec_functions, only: D, DD, compute_com
  use mod_constrained_rotation, only: build_K, eigh4, constrained_upper_flat
  use mod_Hungarian, only: Hungarian, Hungarian_perm

  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  implicit none
  private

  public :: bb_list_so3_mol_spec
  public :: bb_list_so3
  public :: bb_list_so3_init
  public :: bb_list_so3_destroy
  public :: bb_list_so3_blocksize
  public :: bb_list_so3_memsize
  public :: bb_list_so3_worksize
  public :: bb_list_so3_statsize
  public :: bb_list_so3_setup
  public :: bb_list_so3_run_iso
  public :: iso_debug_last_nodes
  public :: iso_best_rot
  public :: bb_list_so3_upperbound
  public :: bb_list_so3_n_kinds
  public :: bb_list_so3_total_nmol
  public :: bb_list_so3_total_natm
  public :: bb_list_so3_gtotal
  public :: bb_list_so3_INDEX_UPPERBOUND

  ! W layout: slot 1 = best upper bound, slot 2.. = per-kind xcov data
  integer(IK), parameter :: W_UPPERBOUND = 1_IK
  integer(IK), parameter :: W_XCOV_BASE = 2_IK

  ! q layout
  integer(IK), parameter :: QI_NKIND = 1_IK
  integer(IK), parameter :: QI_TNMOL = 2_IK
  integer(IK), parameter :: QI_TNATM = 3_IK
  integer(IK), parameter :: QI_HEADER = 3_IK

  integer(IK), parameter :: bb_list_so3_INDEX_UPPERBOUND = W_UPPERBOUND

  integer(IK), parameter :: MAX_NMOL = 20_IK
  integer(IK), parameter :: ISO_KMAX = 20_IK

  !--- IsometryOpt B&B heap (Rodrigues ball, 8-way cubic split) ---
  integer(IK), parameter :: ISO_HP_MAX = 1000000_IK
  integer(IK), save      :: iso_hp_sz = 0_IK
  integer(IK), save      :: iso_hp_push_count = 0_IK  ! FIFO counter (matches Python heapq)
  real(RK),    save      :: iso_hp_lb(ISO_HP_MAX)   ! min-heap key (LB_SSD)
  real(RK),    save      :: iso_hp_ub(ISO_HP_MAX)   ! UB (stale check)
  real(RK),    save      :: iso_hp_r3(3, ISO_HP_MAX)
  real(RK),    save      :: iso_hp_d(ISO_HP_MAX)
  integer(IK), save      :: iso_hp_cnt(ISO_HP_MAX)  ! push order (FIFO tiebreak)
  integer(IK), save      :: iso_debug_last_nodes = 0_IK
  real(RK),    save      :: iso_best_rot(3, 3)         !! Best rotation matrix from last iso_bb call.

  !--- DFS joint sigma-SO3 stack (used by dfs_so3_joint) ---
  integer(IK), parameter :: DFS_MAX_STK = 2000_IK
  integer(IK), parameter :: DFS_MAX_CS  = 68_IK
  real(RK),    save :: dfs_normals(4, DFS_MAX_CS, DFS_MAX_STK)
  integer(IK), save :: dfs_n_cs(DFS_MAX_STK)
  integer(IK), save :: dfs_so3dep(DFS_MAX_STK)
  real(RK),    save :: dfs_K_pref(4, 4, DFS_MAX_STK)
  integer(IK), save :: dfs_rem_m(MAX_NMOL, DFS_MAX_STK)
  integer(IK), save :: dfs_rem_p(MAX_NMOL, DFS_MAX_STK)
  integer(IK), save :: dfs_n_rem(DFS_MAX_STK)
  integer(IK), save :: dfs_perm(MAX_NMOL, DFS_MAX_STK)
  integer(IK), save :: dfs_slvl(DFS_MAX_STK)
  logical,     save :: dfs_fa_ok(DFS_MAX_STK)
  real(RK),    save :: dfs_Fa(MAX_NMOL, MAX_NMOL, DFS_MAX_STK)

!| Molecule-type specification.  sym(napm, nsym-1) lists atom permutations for sym ops 2..nsym.
  type bb_list_so3_mol_spec
    integer(IK) :: nmol = 0
    !! number of molecules of this kind
    integer(IK) :: napm = 0
    !! number of atoms per molecule
    integer(IK) :: nsym = 1
    !! number of intra-molecular symmetry operations (including identity)
    integer(IK), allocatable :: sym(:, :)
    !! atom-index permutations for sym ops 2..nsym, shape (napm, nsym-1)
  end type bb_list_so3_mol_spec

!| Header type holding q(:).  Only init and destroy touch the allocatable.
  type bb_list_so3
    sequence
    integer(IK), allocatable :: q(:)
    !! packed integer parameter block; sized by bb_list_so3_init
  end type bb_list_so3

contains

  ! -- q layout helpers ---------------------------------------------------------

  pure function q_size(n_kinds, spec) result(res)
    integer(IK), intent(in) :: n_kinds
    type(bb_list_so3_mol_spec), intent(in) :: spec(n_kinds)
    integer(IK) :: res, k
    res = QI_HEADER + 3 * n_kinds
    do k = 1, n_kinds
      if (spec(k)%nsym > 1) res = res + spec(k)%napm * (spec(k)%nsym - 1)
    end do
  end function q_size

  pure function kind_nmol(q, k) result(res)
    integer(IK), intent(in) :: q(*), k
    integer(IK) :: res
    res = q(QI_HEADER + 3 * (k - 1) + 1)
  end function kind_nmol

  pure function kind_napm(q, k) result(res)
    integer(IK), intent(in) :: q(*), k
    integer(IK) :: res
    res = q(QI_HEADER + 3 * (k - 1) + 2)
  end function kind_napm

  pure function kind_nsym(q, k) result(res)
    integer(IK), intent(in) :: q(*), k
    integer(IK) :: res
    res = q(QI_HEADER + 3 * (k - 1) + 3)
  end function kind_nsym

  ! 1-indexed q position of kind k's sym table (sym ops 2..nsym, stored consecutively)
  pure function kind_sym_base(q, k) result(res)
    integer(IK), intent(in) :: q(*), k
    integer(IK) :: res, j
    res = QI_HEADER + 3 * q(QI_NKIND) + 1
    do j = 1, k - 1
      res = res + kind_napm(q, j) * MAX(0_IK, kind_nsym(q, j) - 1_IK)
    end do
  end function kind_sym_base

  ! -- xcov layout helpers -------------------------------------------------------
  !
  ! For kind k with nmol molecules, nsym sym ops, atoms-per-mol = napm:
  !   cb = 1 + DD*nsym   (elements per (mol_i, pos_j) block)
  !   cl = cb * nmol     (column stride)
  !   Total = cl * nmol
  !
  ! Within xcov starting at W(woff):
  !   G(mol_i, pos_j)      = W(woff + cl*(pos_j-1) + cb*(mol_i-1))
  !   Cij_s(mol_i, pos_j)  = W(woff + cl*(pos_j-1) + cb*(mol_i-1) + DD*(s-1) + 1)
  !                            ... W(... + DD*s)

  pure function xcov_cb(q, k) result(res)
    integer(IK), intent(in) :: q(*), k
    integer(IK) :: res
    res = 1_IK + DD * kind_nsym(q, k)
  end function xcov_cb

  pure function xcov_cl(q, k) result(res)
    integer(IK), intent(in) :: q(*), k
    integer(IK) :: res
    res = xcov_cb(q, k) * kind_nmol(q, k)
  end function xcov_cl

  pure function xcov_kind_sz(q, k) result(res)
    integer(IK), intent(in) :: q(*), k
    integer(IK) :: res
    res = xcov_cl(q, k) * kind_nmol(q, k)
  end function xcov_kind_sz

  ! 1-indexed W position of the first xcov element for kind k
  pure function xcov_woff(q, k) result(res)
    integer(IK), intent(in) :: q(*), k
    integer(IK) :: res, j
    res = W_XCOV_BASE
    do j = 1, k - 1
      res = res + xcov_kind_sz(q, j)
    end do
  end function xcov_woff

  ! 1-indexed X/Y coordinate offset for kind k
  pure function xy_kind_off(q, k) result(res)
    integer(IK), intent(in) :: q(*), k
    integer(IK) :: res, j
    res = 1_IK
    do j = 1, k - 1
      res = res + D * kind_nmol(q, j) * kind_napm(q, j)
    end do
  end function xy_kind_off

  ! -- public API ----------------------------------------------------------------

!| Initialise header from molecule-type specifications; allocates q(:).
  pure subroutine bb_list_so3_init(this, n_kinds, spec)
    type(bb_list_so3), intent(inout) :: this
    integer(IK), intent(in) :: n_kinds
    type(bb_list_so3_mol_spec), intent(in) :: spec(n_kinds)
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
  end subroutine bb_list_so3_init

!| Return the size of q(:) (0 if not yet initialised).
  pure function bb_list_so3_blocksize(this) result(res)
    type(bb_list_so3), intent(in) :: this
    integer(IK) :: res
    if (ALLOCATED(this%q)) then
      res = SIZE(this%q, kind=IK)
    else
      res = 0_IK
    end if
  end function bb_list_so3_blocksize

!| W size = 1 (UB slot) + sum_k cl_k * nmol_k
  pure function bb_list_so3_memsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res, k
    res = W_XCOV_BASE - 1_IK
    do k = 1, q(QI_NKIND)
      res = res + xcov_kind_sz(q, k)
    end do
  end function bb_list_so3_memsize

!| Additional real work array size (currently 0; reserved for future use).
  pure function bb_list_so3_worksize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = 0_IK
  end function bb_list_so3_worksize

!| S size = total number of molecules (one entry per mol: best assigned position)
  pure function bb_list_so3_statsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = q(QI_TNMOL)
  end function bb_list_so3_statsize

!| Compute xcov for all kinds and initialise W(UB) = 0, S = 0.
  subroutine bb_list_so3_setup(q, W, S, X, Y)
    integer(IK), intent(in)    :: q(*)
    real(RK), intent(inout)    :: W(*)
    integer(IK), intent(inout) :: S(*)
    real(RK), intent(in)       :: X(*), Y(*)
    integer(IK) :: k
    real(RK) :: CX_global(D), CY_global(D)
    S(1:q(QI_TNMOL)) = 0_IK
    call compute_com(D, q(QI_TNATM), X, CX_global)
    call compute_com(D, q(QI_TNATM), Y, CY_global)
    do k = 1, q(QI_NKIND)
      call xcov_setup_kind(q, k, W, X(xy_kind_off(q, k)), Y(xy_kind_off(q, k)), CX_global, CY_global)
    end do
    W(W_UPPERBOUND) = RZERO
  end subroutine bb_list_so3_setup

!| Return the current best upper bound stored in W(1) (negative of best RMSD² / 2).
  pure function bb_list_so3_upperbound(q, W) result(res)
    integer(IK), intent(in) :: q(*)
    real(RK), intent(in)    :: W(*)
    real(RK) :: res
    res = W(W_UPPERBOUND)
  end function bb_list_so3_upperbound

!| Return the number of distinct molecule kinds.
  pure function bb_list_so3_n_kinds(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = q(QI_NKIND)
  end function bb_list_so3_n_kinds

!| Return the total number of molecules across all kinds.
  pure function bb_list_so3_total_nmol(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = q(QI_TNMOL)
  end function bb_list_so3_total_nmol

!| Return the total number of atoms across all molecules and kinds.
  pure function bb_list_so3_total_natm(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = q(QI_TNATM)
  end function bb_list_so3_total_natm

!| Sum of G(i,i) = ||X_i||^2 + ||Y_i||^2 for all molecules (permutation-independent).
  pure function bb_list_so3_gtotal(q, W) result(res)
    integer(IK), intent(in) :: q(*)
    real(RK), intent(in)    :: W(*)
    real(RK) :: res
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
  end function bb_list_so3_gtotal

!| Deallocate q(:); safe to call on an uninitialised header.
  pure elemental subroutine bb_list_so3_destroy(this)
    type(bb_list_so3), intent(inout) :: this
    if (ALLOCATED(this%q)) deallocate (this%q)
  end subroutine bb_list_so3_destroy

  ! -- private: xcov setup -------------------------------------------------------

!| Fill the cross-covariance block W for molecule kind k.
!
!  For each pair (mol_i, pos_j) stores:
!  - `G(mol_i,pos_j)` = ||Xc_i||² + ||Yc_j||²  (sum-of-squares, permutation-free part)
!  - `C_{ij,s}` = Yc_{sym_s(j)} Xc_i^T  (3×3 covariance, stored row-major as 9 reals)
!    for s = 1..nsym (identity first).
!
!  Atom coordinates are centred against the **global** system centroid `CX_in/CY_in`.
  pure subroutine xcov_setup_kind(q, k, W, X_k, Y_k, CX_in, CY_in)
    !! X_k(D,napm,nmol_k): reference coordinates for kind k.
    !! Y_k(D,napm,nmol_k): target coordinates for kind k.
    !! CX_in(D), CY_in(D): global centre-of-mass of the whole system (pre-computed by caller).
    integer(IK), intent(in) :: q(*), k
    real(RK), intent(inout) :: W(*)
    real(RK), intent(in)    :: X_k(*), Y_k(*), CX_in(D), CY_in(D)
    integer(IK) :: nmol, napm, nsym, cb_k, cl_k, woff, sym_b
    integer(IK) :: mol_i, pos_j, sym_s, atom_t, atom_s, alpha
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
          call xcov_pair(q, k, X_k, Y_k, CX, CY, napm, mol_i, pos_j, sym_s, sym_b, W(c_addr))
        end do
      end do
    end do
  end subroutine xcov_setup_kind

!| Compute one 3×3 covariance block C_{ij,s}.
!
!  C_{ij,s}[α,β] = Σ_t  Yc[α, sym_s(t), pos_j] · Xc[β, t, mol_i]
!
!  where Xc / Yc are global-centroid-subtracted coordinates and sym_s maps
!  atom index t to its image under intra-molecular symmetry operation s.
  pure subroutine xcov_pair(q, k, X_k, Y_k, CX, CY, napm, mol_i, pos_j, sym_s, sym_b, Cij_out)
    !! Cij_out(DD): 3×3 covariance, stored column-major (Fortran order).
    integer(IK), intent(in) :: q(*), k, napm, mol_i, pos_j, sym_s, sym_b
    real(RK), intent(in)    :: X_k(*), Y_k(*), CX(D), CY(D)
    real(RK), intent(out)   :: Cij_out(DD)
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

!| Evaluate the assignment cost matrix Fa at a fixed quaternion q_c (negated alignment score).
!
!  Fa(ia,ib) = -max_s  q_c^T K_{rem_mols(ia), rem_pos(ib), s}  q_c
!
!  where K_{i,j,s} is the 4×4 Davenport K-matrix built from the covariance C_{i,j,s}.
!  Taking the maximum over symmetry operations s selects the best orientation for each pair.
!  The negation makes Fa a *minimisation* cost suitable for the Hungarian LAP.
  pure subroutine fa_eval_qc(q, k, W, nmol_rem, rem_mols, rem_pos, q_c, Fa)
    !! rem_mols(nmol_rem): 1-indexed molecule indices for the remaining rows.
    !! rem_pos(nmol_rem): 1-indexed position indices for the remaining columns.
    !! q_c(4): unit quaternion [q0,q1,q2,q3] (scalar first) at which to evaluate.
    !! Fa(MAX_NMOL,MAX_NMOL): output cost matrix (only the nmol_rem×nmol_rem block is filled).
    integer(IK), intent(in) :: q(*), k, nmol_rem, rem_mols(nmol_rem), rem_pos(nmol_rem)
    real(RK), intent(in)    :: W(*), q_c(4)
    real(RK), intent(out)   :: Fa(MAX_NMOL, MAX_NMOL)
    integer(IK) :: nsym, cb_k, cl_k, woff, ia, ib, s, addr
    real(RK)    :: Kij(4, 4), Cij(3, 3), val_s, val_max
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
          val_s = DOT_PRODUCT(q_c, MATMUL(Kij, q_c))
          if (val_s > val_max) val_max = val_s
        end do
        Fa(ia, ib) = -val_max
      end do
    end do
  end subroutine fa_eval_qc

!| Solve the linear assignment problem on the nmol×nmol cost submatrix of Fa.
!
!  Calls `Hungarian_perm` and returns both the minimum cost `xL_out` and
!  the optimal permutation `perm_out(1..nmol)` (row i → column perm_out(i)).
  pure subroutine xL_root(nmol, Fa, xL_out, perm_out)
    integer(IK), intent(in)  :: nmol
    real(RK), intent(in)     :: Fa(MAX_NMOL, MAX_NMOL)
    real(RK), intent(out)    :: xL_out
    integer(IK), intent(out) :: perm_out(MAX_NMOL)
    real(RK)    :: Fa_c(nmol, nmol), Wh(MAX(6, nmol + nmol + 6))
    integer(IK) :: i, j
    do j = 1, nmol
      do i = 1, nmol; Fa_c(i, j) = Fa(i, j); end do
    end do
    call Hungarian_perm(nmol, nmol, Fa_c(1, 1), Wh(1), perm_out(1))
    xL_out = Wh(1)
  end subroutine xL_root

!--- IsometryOpt B&B: Rodrigues ball + 8-way cubic split ----------------------

!| Entry point: run the IsometryOpt B&B to global optimality.
!
!  Clears the min-heap and calls `iso_bb`.  On return:
!  - `W(1)` = −val_best  (negated best Kabsch value, i.e. −Σ_i λ_max(K_{σ(i),i}))
!  - `S(1..total_nmol)` = best permutation (1-indexed position for each molecule)
!  - `iso_debug_last_nodes` = number of B&B nodes expanded
!
!  No-op for D≠3 or total_nmol outside [1, MAX_NMOL].
!  Max iterations: 1 000 000 (IsometryOpt C++ default; do not change without profiling).
  subroutine bb_list_so3_run_iso(q, W, S, X, Y)
    integer(IK), intent(in)    :: q(*)
    real(RK),    intent(inout) :: W(*)
    integer(IK), intent(inout) :: S(*)
    real(RK),    intent(in)    :: X(*), Y(*)
    if (D /= 3) return
    if (q(QI_TNMOL) < 1 .or. q(QI_TNMOL) > MAX_NMOL) return
    call dfs_so3_joint(q, W, S, X, Y)
  end subroutine bb_list_so3_run_iso

!| Core IsometryOpt branch-and-bound over SO(3).
!
!  **Algorithm overview** (matches the C++ IsometryOpt reference implementation):
!
!  1. *Warmstart AO* – alternating optimisation from the identity rotation:
!     repeat { LAP(Fa(q)) → σ ; Kabsch(σ) → q } until convergence (≤50 iter).
!     Provides an initial upper bound UB₀ stored in W(1).
!
!  2. *Root push* – push the full Rodrigues ball (centre=(0,0,0), diam=π) onto
!     the min-heap keyed by its LAP lower bound (0 at the root).
!
!  3. *B&B loop* – pop the cheapest node; if its stale-UB or stale-LB check
!     prunes it, skip.  Otherwise subdivide into 8 cubic children:
!     - **Lipschitz UB** (`iso_lip_ub`): inflated LAP upper bound.
!     - **K-best Kabsch LB** (`iso_kbest_perm`): block-diagonal M_lb matrix
!       (centroid distance for napm=1 kinds; dual-of-UB Fa_inf for napm>1 kinds)
!       with Murty K-best LAP (nm>7) or brute-force (nm≤7).
!       Factorial perturbation ensures unique permutation costs.
!     - **Eager AO**: if the centre permutation value exceeds UB, run local AO
!       to tighten the upper bound before deciding to push.
!     - If not pruned, push the child with its LB and UB.
!
!  **Convergence**: terminates when the heap is empty or MAXIT_ISO nodes are
!  expanded.  On exit W(1) = −val_best (best Kabsch value negated).
  subroutine iso_bb(q, W, S, X, Y)
    integer(IK), intent(in)    :: q(*)
    real(RK),    intent(inout) :: W(*)
    integer(IK), intent(inout) :: S(*)
    real(RK),    intent(in)    :: X(*), Y(*)
    integer(IK), parameter :: MAXIT_ISO = 1000000_IK
    integer(IK), parameter :: MAX_AO    = 50_IK
    integer(IK), parameter :: ISO_KMAX  = 20_IK
    real(RK),    parameter :: ISO_PI    = 3.14159265358979323846_RK
    real(RK),    parameter :: ISO_TOL   = 1.0E-10_RK
    real(RK),    parameter :: AO_TOL    = 1.0E-10_RK
    real(RK),    parameter :: LB_TOL    = 1.0E-10_RK
    ! Direction order matches Python: for s1 in (1,-1): for s2 in (1,-1): for s3 in (1,-1):
    ! (1,1,1),(1,1,-1),(1,-1,1),(1,-1,-1),(-1,1,1),(-1,1,-1),(-1,-1,1),(-1,-1,-1)
    real(RK), parameter :: DIRS(3, 8) = RESHAPE([ &
       RONE, RONE, RONE,  RONE, RONE,-RONE, &
       RONE,-RONE, RONE,  RONE,-RONE,-RONE, &
      -RONE, RONE, RONE, -RONE, RONE,-RONE, &
      -RONE,-RONE, RONE, -RONE,-RONE,-RONE  ], [3, 8])

    ! Multi-kind arrays
    integer(IK) :: nkind, nmol_total
    integer(IK) :: kind_off_arr(MAX_NMOL), kind_nmol_arr(MAX_NMOL), kind_napm_arr(MAX_NMOL)
    integer(IK) :: kind_woff_arr(MAX_NMOL), kind_cb_arr(MAX_NMOL), kind_cl_arr(MAX_NMOL)
    integer(IK) :: flat_kind_arr(MAX_NMOL), flat_local_arr(MAX_NMOL)
    integer(IK) :: mols_k(MAX_NMOL), pos_k(MAX_NMOL), perm_k(MAX_NMOL)
    real(RK)    :: Fa_k(MAX_NMOL, MAX_NMOL), xL_k
    real(RK)    :: S_lam(MAX_NMOL, MAX_NMOL), G_flat(MAX_NMOL, MAX_NMOL)
    real(RK)    :: A_c_flat(3, MAX_NMOL), B_c_flat(3, MAX_NMOL)
    real(RK)    :: A_norms_flat(MAX_NMOL), B_norms_flat(MAX_NMOL)
    real(RK)    :: sum_sq
    real(RK)    :: Fa_inf(MAX_NMOL, MAX_NMOL)
    integer(IK) :: perm_tmp(MAX_NMOL), perm_best(MAX_NMOL)
    real(RK)    :: Cij(3, 3), Kij(4, 4), lij(4), Vij(4, 4)
    real(RK)    :: q_cur(4), q_new(4), lam4(4), V4(4, 4)
    real(RK)    :: K_tot(4, 4), val_new, val_best
    real(RK)    :: ub_node, lb_node, r3_node(3), d_node
    real(RK)    :: cc(3), cc_norm, q0c(4), th, child_diam, ub_c
    real(RK)    :: R_c(3, 3), RA_c_flat(3, MAX_NMOL)
    real(RK)    :: M_lb(MAX_NMOL, MAX_NMOL), dist_ij, gamma_lb_sc
    real(RK)    :: M_iso_val, M_mobb_val
    real(RK)    :: lb_costs(ISO_KMAX), lb_child, best_sum_lb
    integer(IK) :: lb_perms(MAX_NMOL, ISO_KMAX), n_found, K_lb, s_idx
    logical     :: pruned
    integer(IK) :: k, ia, ib, kd, it, n_nodes, ia_flat, ib_flat
    integer(IK) :: off_k, nmol_k, addr, woff_k, cb_k, cl_k, ia_local, ib_local, xy_off_k
    real(RK)    :: CX_k(3), CY_k(3)
    integer(IK) :: perm_prev(MAX_NMOL)
    real(RK)    :: val_c_lb_node, s_lam_perm
    real(RK)    :: nm_norm_k, nm_pow_ia
    real(RK)    :: q_cjg(4)

    nkind      = q(QI_NKIND)
    nmol_total = q(QI_TNMOL)
    if (nmol_total < 1 .or. nmol_total > MAX_NMOL) return

    !-- Setup per-kind lookup tables
    kind_off_arr(1) = 0_IK
    do k = 1, nkind
      kind_nmol_arr(k) = kind_nmol(q, k)
      kind_napm_arr(k) = kind_napm(q, k)
      kind_woff_arr(k) = xcov_woff(q, k)
      kind_cb_arr(k)   = xcov_cb(q, k)
      kind_cl_arr(k)   = xcov_cl(q, k)
      if (k < nkind) kind_off_arr(k + 1) = kind_off_arr(k) + kind_nmol_arr(k)
    end do
    do k = 1, nkind
      off_k  = kind_off_arr(k)
      nmol_k = kind_nmol_arr(k)
      do ia = 1, nmol_k
        flat_kind_arr(off_k + ia)  = k
        flat_local_arr(off_k + ia) = ia
      end do
    end do

    !-- Precompute block-diagonal S_lam and G_flat from xcov data
    S_lam  = RZERO
    G_flat = RZERO
    do k = 1, nkind
      off_k  = kind_off_arr(k)
      nmol_k = kind_nmol_arr(k)
      woff_k = kind_woff_arr(k)
      cb_k   = kind_cb_arr(k)
      cl_k   = kind_cl_arr(k)
      do ib = 1, nmol_k
        do ia = 1, nmol_k
          addr = woff_k + cl_k*(ib - 1) + cb_k*(ia - 1)
          G_flat(off_k + ia, off_k + ib) = W(addr)
          Cij = RESHAPE(W(addr + 1:addr + 9), [3, 3])
          call build_K(Cij, Kij)
          call eigh4(Kij, lij, Vij)
          S_lam(off_k + ia, off_k + ib) = lij(4)
        end do
      end do
    end do

    !-- Precompute centroid A_c/B_c for napm=1 kinds using global system centroid
    A_c_flat    = RZERO
    B_c_flat    = RZERO
    A_norms_flat = RZERO
    call compute_com(D, q(QI_TNATM), X, CX_k)
    call compute_com(D, q(QI_TNATM), Y, CY_k)
    do k = 1, nkind
      if (kind_napm_arr(k) /= 1) cycle
      off_k    = kind_off_arr(k)
      nmol_k   = kind_nmol_arr(k)
      xy_off_k = xy_kind_off(q, k)
      do ia = 1, nmol_k
        do kd = 1, D
          A_c_flat(kd, off_k + ia) = X(xy_off_k - 1 + kd + D*(ia - 1)) - CX_k(kd)
          B_c_flat(kd, off_k + ia) = Y(xy_off_k - 1 + kd + D*(ia - 1)) - CY_k(kd)
        end do
        A_norms_flat(off_k + ia) = SQRT(SUM(A_c_flat(:, off_k + ia)**2))
        B_norms_flat(off_k + ia) = SQRT(SUM(B_c_flat(:, off_k + ia)**2))
      end do
    end do

    sum_sq = bb_list_so3_gtotal(q, W)

    !-- Warmstart AO from q0 = [1,0,0,0] (perm-convergence matches Python _local_ao)
    q_cur      = [RONE, RZERO, RZERO, RZERO]
    val_best   = -RHUGE
    iso_best_rot = reshape([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])
    perm_prev(1:nmol_total) = -1_IK
    do it = 1, MAX_AO
      q_cjg = q_cur; q_cjg(2:4) = -q_cjg(2:4)
      K_tot = RZERO
      do k = 1, nkind
        off_k  = kind_off_arr(k)
        nmol_k = kind_nmol_arr(k)
        do ia = 1, nmol_k; mols_k(ia) = ia; pos_k(ia) = ia; end do
        call fa_eval_qc(q, k, W, nmol_k, mols_k(1:nmol_k), pos_k(1:nmol_k), q_cjg, Fa_k)
        call lap_firstlex(nmol_k, Fa_k, perm_k)
        woff_k = kind_woff_arr(k)
        cb_k   = kind_cb_arr(k)
        cl_k   = kind_cl_arr(k)
        do ia = 1, nmol_k
          ib   = perm_k(ia)
          addr = woff_k + cl_k*(ib - 1) + cb_k*(ia - 1) + 1
          Cij  = RESHAPE(W(addr:addr + 8), [3, 3])
          call build_K(Cij, Kij); K_tot = K_tot + Kij
        end do
        perm_tmp(off_k + 1:off_k + nmol_k) = perm_k(1:nmol_k)
      end do
      call eigh4(K_tot, lam4, V4)
      q_new   = V4(:, 4); if (q_new(1) < RZERO) q_new = -q_new
      val_new = lam4(4)
      if (val_new > val_best) then
        val_best = val_new
        perm_best(1:nmol_total) = perm_tmp(1:nmol_total)
        call iso_quat_rot(q_new, iso_best_rot)
      end if
      if (ALL(perm_tmp(1:nmol_total) == perm_prev(1:nmol_total))) exit
      perm_prev(1:nmol_total) = perm_tmp(1:nmol_total)
      q_cur = q_new
    end do
    W(W_UPPERBOUND) = -val_best
    S(1:nmol_total) = perm_best(1:nmol_total)
    !-- Push root (center=(0,0,0), diam=pi) to min-heap
    q0c = [RONE, RZERO, RZERO, RZERO]
    call iso_lip_ub(q, W, nkind, kind_off_arr, kind_nmol_arr, S_lam, q0c, ISO_PI, &
                    ub_c, perm_tmp, Fa_inf)
    call iso_push_lb(RZERO, ub_c, [RZERO, RZERO, RZERO], ISO_PI)

    !-- Main B&B loop
    n_nodes = 0
    do while (iso_hp_sz > 0 .and. n_nodes < MAXIT_ISO)
      call iso_pop_lb(lb_node, ub_node, r3_node, d_node)
      val_best = -W(W_UPPERBOUND)
      if (ub_node <= val_best + ISO_TOL) cycle   ! stale UB
      best_sum_lb = sum_sq - 2.0_RK * val_best
      if (lb_node > best_sum_lb - LB_TOL) cycle  ! stale LB

      n_nodes    = n_nodes + 1
      child_diam = d_node / 2.0_RK

      do kd = 1, 8
        cc      = r3_node + DIRS(:, kd) * child_diam
        cc_norm = SQRT(SUM(cc**2))
        if (cc_norm >= child_diam + ISO_PI) cycle  ! outside Rodrigues ball

        ! Rodrigues center → quaternion
        th = cc_norm
        if (th < 1.0E-14_RK) then
          q0c = [RONE, RZERO, RZERO, RZERO]
        else
          q0c(1) = COS(th / 2.0_RK); q0c(2:4) = SIN(th / 2.0_RK) / th * cc
        end if

        ! Lipschitz UB for child (also returns Fa_inf for dual-of-UB LB)
        call iso_lip_ub(q, W, nkind, kind_off_arr, kind_nmol_arr, S_lam, q0c, child_diam, &
                        ub_c, perm_tmp, Fa_inf)
        val_best = -W(W_UPPERBOUND)
        if (ub_c <= val_best + ISO_TOL) cycle   ! UB prune

        !-- K-best Kabsch LB (block-diagonal M_lb: centroid for napm=1, dual-of-UB for napm>1)
        K_lb = MIN(ISO_KMAX, MAX(1_IK, INT(NINT(LOG(ISO_PI / child_diam) / LOG(2.0_RK)), IK)))
        call iso_quat_rot(q0c, R_c)
        do ia_flat = 1, nmol_total
          if (kind_napm_arr(flat_kind_arr(ia_flat)) == 1) then
            RA_c_flat(:, ia_flat) = MATMUL(R_c, A_c_flat(:, ia_flat))
          end if
        end do
        gamma_lb_sc = 2.0_RK * SIN(MIN(SQRT(3.0_RK)*child_diam/2.0_RK, ISO_PI/2.0_RK))

        M_lb = RHUGE  ! RHUGE for cross-kind (pruned by iso_kbest_perm automatically)
        do k = 1, nkind
          off_k  = kind_off_arr(k)
          nmol_k = kind_nmol_arr(k)
          do ib_flat = off_k + 1, off_k + nmol_k
            do ia_flat = off_k + 1, off_k + nmol_k
              if (kind_napm_arr(k) == 1) then
                dist_ij    = SQRT(SUM((B_c_flat(:, ib_flat) - RA_c_flat(:, ia_flat))**2))
                M_iso_val  = MAX(RZERO, dist_ij - gamma_lb_sc*A_norms_flat(ia_flat))**2
                M_mobb_val = MAX(RZERO, dist_ij**2 - 2.0_RK*gamma_lb_sc &
                                        *A_norms_flat(ia_flat)*B_norms_flat(ib_flat))
                M_lb(ia_flat, ib_flat) = MAX(M_iso_val, M_mobb_val)
              else
                M_lb(ia_flat, ib_flat) = MAX(RZERO, G_flat(ia_flat, ib_flat) + &
                                             2.0_RK * Fa_inf(ia_flat, ib_flat))
              end if
            end do
          end do
        end do
        ! Factorial perturbation: M_lb[m,j] += 1e-6 * nm^m * j / (nm^nm - 1).
        ! Guarantees all nm! perm costs are unique; min gap = 3*1e-6/(nm^nm-1)
        ! >> floating-point noise in M_lb perm sum (~ nm*2.2e-16*max_M_lb ~1e-14).
        ! Matches Python: M_lb += 1e-6 * outer(nm^arange(nm), arange(nm)) / (nm^nm-1).
        do k = 1, nkind
          off_k  = kind_off_arr(k)
          nmol_k = kind_nmol_arr(k)
          if (nmol_k >= 2) then
            nm_norm_k = real(nmol_k, RK)**nmol_k - RONE
            do ia_flat = off_k + 1, off_k + nmol_k
              ia_local  = ia_flat - off_k - 1          ! 0-indexed row (A molecule)
              nm_pow_ia = real(nmol_k, RK)**ia_local   ! nm^m
              do ib_flat = off_k + 1, off_k + nmol_k
                ib_local = ib_flat - off_k - 1         ! 0-indexed col (B molecule)
                M_lb(ia_flat, ib_flat) = M_lb(ia_flat, ib_flat) + &
                  1.0e-6_RK * nm_pow_ia * real(ib_local, RK) / nm_norm_k
              end do
            end do
          end if
        end do
        call iso_kbest_perm(nmol_total, M_lb, K_lb, lb_costs, lb_perms, n_found)

        pruned   = .false.
        lb_child = RZERO
        do s_idx = 1, n_found
          val_best    = -W(W_UPPERBOUND)
          best_sum_lb = sum_sq - 2.0_RK * val_best
          if (lb_costs(s_idx) > best_sum_lb - LB_TOL) then
            pruned = .true.; exit
          end if
          lb_child = lb_costs(s_idx)
          ! Kabsch for this K-best permutation
          K_tot = RZERO
          do ia_flat = 1, nmol_total
            ib_flat  = lb_perms(ia_flat, s_idx)
            k        = flat_kind_arr(ia_flat)
            ia_local = flat_local_arr(ia_flat)
            ib_local = flat_local_arr(ib_flat)
            addr     = kind_woff_arr(k) + kind_cl_arr(k)*(ib_local - 1) + &
                       kind_cb_arr(k)*(ia_local - 1) + 1
            Cij  = RESHAPE(W(addr:addr + 8), [3, 3])
            call build_K(Cij, Kij); K_tot = K_tot + Kij
          end do
          call eigh4(K_tot, lam4, V4); val_new = lam4(4)
          if (val_new > -W(W_UPPERBOUND) + ISO_TOL) then
            W(W_UPPERBOUND) = -val_new
            do ia_flat = 1, nmol_total
              S(ia_flat) = flat_local_arr(lb_perms(ia_flat, s_idx))
            end do
            if (ub_c <= val_new + ISO_TOL) then
              pruned = .true.; exit
            end if
          end if
        end do
        if (pruned) cycle

        !-- Eager AO: if center perm value exceeds current best, run local AO (matches Python)
        s_lam_perm = RZERO
        do k = 1, nkind
          off_k  = kind_off_arr(k)
          nmol_k = kind_nmol_arr(k)
          do ia = 1, nmol_k
            s_lam_perm = s_lam_perm + S_lam(off_k+ia, off_k + perm_tmp(off_k+ia))
          end do
        end do
        val_c_lb_node = ub_c - 2.0_RK * gamma_lb_sc * s_lam_perm

        val_best = -W(W_UPPERBOUND)
        if (val_c_lb_node > val_best) then
          q_cur = q0c
          perm_prev(1:nmol_total) = -1_IK
          do it = 1, MAX_AO
            q_cjg = q_cur; q_cjg(2:4) = -q_cjg(2:4)
            K_tot = RZERO
            do k = 1, nkind
              off_k  = kind_off_arr(k)
              nmol_k = kind_nmol_arr(k)
              do ia = 1, nmol_k; mols_k(ia) = ia; pos_k(ia) = ia; end do
              call fa_eval_qc(q, k, W, nmol_k, mols_k(1:nmol_k), pos_k(1:nmol_k), q_cjg, Fa_k)
              call lap_firstlex(nmol_k, Fa_k, perm_k)
              woff_k = kind_woff_arr(k)
              cb_k   = kind_cb_arr(k)
              cl_k   = kind_cl_arr(k)
              do ia = 1, nmol_k
                ib   = perm_k(ia)
                addr = woff_k + cl_k*(ib - 1) + cb_k*(ia - 1) + 1
                Cij  = RESHAPE(W(addr:addr + 8), [3, 3])
                call build_K(Cij, Kij); K_tot = K_tot + Kij
              end do
              perm_tmp(off_k + 1:off_k + nmol_k) = perm_k(1:nmol_k)
            end do
            call eigh4(K_tot, lam4, V4)
            q_new   = V4(:, 4); if (q_new(1) < RZERO) q_new = -q_new
            val_new = lam4(4)
            if (val_new > val_best + ISO_TOL) then
              W(W_UPPERBOUND) = -val_new
              S(1:nmol_total) = perm_tmp(1:nmol_total)
              val_best = val_new
              call iso_quat_rot(q_new, iso_best_rot)
            end if
            if (ALL(perm_tmp(1:nmol_total) == perm_prev(1:nmol_total))) exit
            perm_prev(1:nmol_total) = perm_tmp(1:nmol_total)
            q_cur = q_new
          end do
          if (ub_c <= val_best + ISO_TOL) cycle
        end if

        !-- Push child to min-heap
        val_best = -W(W_UPPERBOUND)
        if (ub_c > val_best + ISO_TOL) then
          call iso_push_lb(lb_child, ub_c, cc, child_diam)
        end if
      end do
    end do
    iso_debug_last_nodes = n_nodes
  end subroutine iso_bb

!| Compute the Lipschitz upper bound for a Rodrigues-ball node.
!
!  For each kind k, builds the inflated cost matrix
!    Fa_inf(i,j) = Fa_pure(i,j) − 2γ · S_lam(i,j)
!  where γ = 2 sin(min(√3·diam/2, π/2)) is the Lipschitz constant and
!  S_lam(i,j) = λ_max(K_{ij}) is the maximum-eigenvalue of the Davenport matrix.
!  The LAP of Fa_inf gives the upper bound contribution from kind k.
!
!  Also returns `Fa_inf_out` (block-diagonal), which is reused as the
!  dual-of-UB lower bound matrix for napm>1 kinds in `iso_bb`.
!  `perm_out` stores the LAP-optimal permutation (local 1-indexed).
  subroutine iso_lip_ub(q, W, nkind, kind_off_arr, kind_nmol_arr, S_lam, &
                        q0c, diam, ub_out, perm_out, Fa_inf_out)
    integer(IK), intent(in)  :: q(*), nkind
    real(RK),    intent(in)  :: W(*)
    integer(IK), intent(in)  :: kind_off_arr(MAX_NMOL), kind_nmol_arr(MAX_NMOL)
    real(RK),    intent(in)  :: S_lam(MAX_NMOL, MAX_NMOL), q0c(4), diam
    real(RK),    intent(out) :: ub_out, Fa_inf_out(MAX_NMOL, MAX_NMOL)
    integer(IK), intent(out) :: perm_out(MAX_NMOL)
    real(RK), parameter :: ISO_PI = 3.14159265358979323846_RK
    real(RK)    :: gamma, xL_k
    real(RK)    :: q0c_cjg(4)
    integer(IK) :: k, ia, ib, off_k, nmol_k
    integer(IK) :: mols_k(MAX_NMOL), pos_k(MAX_NMOL), perm_k(MAX_NMOL)
    real(RK)    :: Fa_k(MAX_NMOL, MAX_NMOL)
    gamma = MIN(SQRT(3.0_RK) * diam / 2.0_RK, ISO_PI / 2.0_RK)
    gamma = 2.0_RK * SIN(gamma)
    q0c_cjg = q0c; q0c_cjg(2:4) = -q0c_cjg(2:4)
    Fa_inf_out = RZERO
    ub_out     = RZERO
    do k = 1, nkind
      off_k  = kind_off_arr(k)
      nmol_k = kind_nmol_arr(k)
      do ia = 1, nmol_k; mols_k(ia) = ia; pos_k(ia) = ia; end do
      call fa_eval_qc(q, k, W, nmol_k, mols_k(1:nmol_k), pos_k(1:nmol_k), q0c_cjg, Fa_k)
      do ib = 1, nmol_k
        do ia = 1, nmol_k
          Fa_k(ia, ib) = Fa_k(ia, ib) - 2.0_RK * gamma * S_lam(off_k + ia, off_k + ib)
          Fa_inf_out(off_k + ia, off_k + ib) = Fa_k(ia, ib)
        end do
      end do
      call lap_firstlex(nmol_k, Fa_k, perm_k)
      xL_k = RZERO
      do ia = 1, nmol_k; xL_k = xL_k + Fa_k(ia, perm_k(ia)); end do
      ub_out = ub_out - xL_k
      perm_out(off_k + 1:off_k + nmol_k) = perm_k(1:nmol_k)
    end do
  end subroutine iso_lip_ub

!| Convert a unit quaternion to its 3×3 rotation matrix.
!  Convention: q = [q0, q1, q2, q3] with q0 the scalar part.
  pure subroutine iso_quat_rot(q, R)
    real(RK), intent(in)  :: q(4)
    real(RK), intent(out) :: R(3, 3)
    real(RK) :: q0, q1, q2, q3
    q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4)
    R(1,1) = RONE - 2.0_RK*(q2*q2 + q3*q3)
    R(2,1) = 2.0_RK*(q1*q2 + q0*q3)
    R(3,1) = 2.0_RK*(q1*q3 - q0*q2)
    R(1,2) = 2.0_RK*(q1*q2 - q0*q3)
    R(2,2) = RONE - 2.0_RK*(q1*q1 + q3*q3)
    R(3,2) = 2.0_RK*(q2*q3 + q0*q1)
    R(1,3) = 2.0_RK*(q1*q3 + q0*q2)
    R(2,3) = 2.0_RK*(q2*q3 - q0*q1)
    R(3,3) = RONE - 2.0_RK*(q1*q1 + q2*q2)
  end subroutine iso_quat_rot

!| Find the K_lb cheapest permutations of [1..nm] under the cost matrix M_lb.
!
!  - For nm ≤ BRUTE_THRESHOLD (=7): enumerates all nm! permutations in
!    lexicographic order (Narayana Pandita algorithm) and keeps the K_lb cheapest.
!    Entries ≥ RHUGE/2 are treated as forbidden (cost set to RHUGE and skipped).
!  - For nm > BRUTE_THRESHOLD: Murty's K-best LAP frontier algorithm.
!    Starts from the optimal LAP (via `xL_root`), then iteratively excludes
!    individual assignment edges to generate the next-cheapest permutations.
!    Duplicate permutations are suppressed; overflow entries (≥ RHUGE/2) are skipped.
!
!  `lb_costs(1..n_found)` and `lb_perms(1..nm, 1..n_found)` are returned sorted
!  in ascending cost order.  n_found ≤ K_lb on exit.
!
!  **Factorial perturbation** (applied by the caller before invoking this routine):
!  M_lb[m,j] += 1e-6 · nm^m · j / (nm^nm−1) ensures all nm! costs are unique,
!  so the lexicographic tie-break in brute-force and duplicate suppression in
!  Murty both give consistent, reproducible K-best orderings.
  subroutine iso_kbest_perm(nm, M_lb, K_lb, lb_costs, lb_perms, n_found)
    !! M_lb(MAX_NMOL,MAX_NMOL): nm×nm lower-bound cost matrix (block-diagonal; cross-kind = RHUGE).
    !! K_lb: requested number of best permutations.
    !! lb_costs(*): output costs (ascending). lb_perms(MAX_NMOL,*): output permutations.
    integer(IK), intent(in)  :: nm, K_lb
    real(RK),    intent(in)  :: M_lb(MAX_NMOL, MAX_NMOL)
    real(RK),    intent(out) :: lb_costs(*)
    integer(IK), intent(out) :: lb_perms(MAX_NMOL, *)
    integer(IK), intent(out) :: n_found
    integer(IK) :: perm(MAX_NMOL), tmp, ii, jj, k
    real(RK)    :: cost, tmp_c
    integer(IK) :: tmp_p(MAX_NMOL)
    integer(IK), parameter :: BRUTE_THRESHOLD = 7_IK
    if (nm > BRUTE_THRESHOLD) then
      ! K-best LAP via Murty's frontier algorithm.
      ! Guarantees the K_lb cheapest distinct assignments by M_lb cost.
      block
        ! FRTMAX: upper bound on frontier size = K_lb * nm ≤ ISO_KMAX * MAX_NMOL
        integer(IK), parameter :: FRTMAX   = ISO_KMAX * MAX_NMOL
        integer(IK), parameter :: MAX_EXCL = ISO_KMAX  ! max exclusions per entry
        real(RK)    :: frt_cost(FRTMAX)
        integer(IK) :: frt_perm(MAX_NMOL, FRTMAX)
        integer(IK) :: frt_nexcl(FRTMAX)
        integer(IK) :: frt_excl_r(MAX_EXCL, FRTMAX), frt_excl_c(MAX_EXCL, FRTMAX)
        integer(IK) :: frt_sz, frt_min, ia, ie, ic, jp
        real(RK)    :: M_exc(MAX_NMOL, MAX_NMOL), xL_exc, cur_cost
        integer(IK) :: perm_exc(MAX_NMOL), cur_perm(MAX_NMOL)
        integer(IK) :: cur_nexcl, cur_excl_r(MAX_EXCL), cur_excl_c(MAX_EXCL)
        logical     :: dup, is_excl

        ! Initial LAP → first best perm
        call xL_root(nm, M_lb, cur_cost, cur_perm)
        n_found = 1
        lb_costs(1) = cur_cost; lb_perms(1:nm, 1) = cur_perm(1:nm)
        if (K_lb <= 1_IK) return

        ! Push nm exclusion sub-problems for cur_perm to frontier
        frt_sz = 0_IK; cur_nexcl = 0_IK
        do ia = 1, nm
          if (frt_sz >= FRTMAX) exit
          M_exc = M_lb; M_exc(ia, cur_perm(ia)) = RHUGE
          call xL_root(nm, M_exc, xL_exc, perm_exc)
          if (xL_exc >= 0.5_RK * RHUGE) cycle
          frt_sz = frt_sz + 1_IK
          frt_cost(frt_sz) = xL_exc
          frt_perm(1:nm, frt_sz) = perm_exc(1:nm)
          frt_nexcl(frt_sz) = 1_IK
          frt_excl_r(1, frt_sz) = ia; frt_excl_c(1, frt_sz) = cur_perm(ia)
        end do

        do while (n_found < K_lb .and. frt_sz > 0_IK)
          ! Pop min-cost frontier entry (linear scan – frontier small in practice)
          frt_min = 1_IK
          do ic = 2, frt_sz
            if (frt_cost(ic) < frt_cost(frt_min)) frt_min = ic
          end do
          cur_cost  = frt_cost(frt_min)
          cur_perm(1:nm) = frt_perm(1:nm, frt_min)
          cur_nexcl = frt_nexcl(frt_min)
          cur_excl_r(1:cur_nexcl) = frt_excl_r(1:cur_nexcl, frt_min)
          cur_excl_c(1:cur_nexcl) = frt_excl_c(1:cur_nexcl, frt_min)
          ! Remove by swapping with last
          frt_cost(frt_min) = frt_cost(frt_sz)
          frt_perm(1:nm, frt_min) = frt_perm(1:nm, frt_sz)
          frt_nexcl(frt_min) = frt_nexcl(frt_sz)
          frt_excl_r(1:MAX_EXCL, frt_min) = frt_excl_r(1:MAX_EXCL, frt_sz)
          frt_excl_c(1:MAX_EXCL, frt_min) = frt_excl_c(1:MAX_EXCL, frt_sz)
          frt_sz = frt_sz - 1_IK

          ! Skip duplicate perms already in K-best list
          dup = .false.
          do ic = 1, n_found
            if (all(cur_perm(1:nm) == lb_perms(1:nm, ic))) then; dup = .true.; exit; end if
          end do
          if (dup) cycle

          ! Insert into K-best (insertion sort, ascending by cost)
          n_found = n_found + 1_IK
          lb_costs(n_found) = cur_cost; lb_perms(1:nm, n_found) = cur_perm(1:nm)
          jp = n_found
          do while (jp > 1_IK)
            if (lb_costs(jp) < lb_costs(jp-1)) then
              tmp_c = lb_costs(jp); lb_costs(jp) = lb_costs(jp-1); lb_costs(jp-1) = tmp_c
              tmp_p(1:nm) = lb_perms(1:nm, jp)
              lb_perms(1:nm, jp) = lb_perms(1:nm, jp-1); lb_perms(1:nm, jp-1) = tmp_p(1:nm)
              jp = jp - 1_IK
            else; exit
            end if
          end do

          ! Push new sub-problems: exclude each unexcluded edge of cur_perm
          do ia = 1, nm
            is_excl = .false.
            do ie = 1, cur_nexcl
              if (cur_excl_r(ie) == ia .and. cur_excl_c(ie) == cur_perm(ia)) then
                is_excl = .true.; exit
              end if
            end do
            if (is_excl) cycle
            if (cur_nexcl >= MAX_EXCL) cycle
            if (frt_sz >= FRTMAX) exit
            M_exc = M_lb
            do ie = 1, cur_nexcl
              M_exc(cur_excl_r(ie), cur_excl_c(ie)) = RHUGE
            end do
            M_exc(ia, cur_perm(ia)) = RHUGE
            call xL_root(nm, M_exc, xL_exc, perm_exc)
            if (xL_exc >= 0.5_RK * RHUGE) cycle
            frt_sz = frt_sz + 1_IK
            frt_cost(frt_sz) = xL_exc
            frt_perm(1:nm, frt_sz) = perm_exc(1:nm)
            frt_nexcl(frt_sz) = cur_nexcl + 1_IK
            frt_excl_r(1:cur_nexcl, frt_sz) = cur_excl_r(1:cur_nexcl)
            frt_excl_c(1:cur_nexcl, frt_sz) = cur_excl_c(1:cur_nexcl)
            frt_excl_r(cur_nexcl + 1_IK, frt_sz) = ia
            frt_excl_c(cur_nexcl + 1_IK, frt_sz) = cur_perm(ia)
          end do
        end do
      end block
      return
    end if
    do ii = 1, nm; perm(ii) = ii; end do
    n_found = 0
    do
      cost = RZERO
      do ii = 1, nm
        if (M_lb(ii, perm(ii)) >= RHUGE * 0.5_RK) then; cost = RHUGE; exit; end if
        cost = cost + M_lb(ii, perm(ii))
      end do
      if (n_found < K_lb) then
        n_found = n_found + 1
        lb_costs(n_found) = cost
        lb_perms(1:nm, n_found) = perm(1:nm)
        k = n_found
        do while (k > 1)
          if (lb_costs(k) < lb_costs(k-1)) then
            tmp_c = lb_costs(k); lb_costs(k) = lb_costs(k-1); lb_costs(k-1) = tmp_c
            tmp_p(1:nm) = lb_perms(1:nm, k)
            lb_perms(1:nm, k) = lb_perms(1:nm, k-1)
            lb_perms(1:nm, k-1) = tmp_p(1:nm)
            k = k - 1
          else; exit
          end if
        end do
      else if (n_found > 0 .and. cost < lb_costs(n_found)) then
        lb_costs(n_found) = cost
        lb_perms(1:nm, n_found) = perm(1:nm)
        k = n_found
        do while (k > 1)
          if (lb_costs(k) < lb_costs(k-1)) then
            tmp_c = lb_costs(k); lb_costs(k) = lb_costs(k-1); lb_costs(k-1) = tmp_c
            tmp_p(1:nm) = lb_perms(1:nm, k)
            lb_perms(1:nm, k) = lb_perms(1:nm, k-1)
            lb_perms(1:nm, k-1) = tmp_p(1:nm)
            k = k - 1
          else; exit
          end if
        end do
      end if
      ! Next permutation in lex order
      ii = nm - 1
      do while (ii >= 1)
        if (perm(ii) < perm(ii+1)) exit; ii = ii - 1
      end do
      if (ii < 1) exit
      jj = nm
      do while (perm(jj) <= perm(ii)); jj = jj - 1; end do
      tmp = perm(ii); perm(ii) = perm(jj); perm(jj) = tmp
      ii = ii + 1; jj = nm
      do while (ii < jj)
        tmp = perm(ii); perm(ii) = perm(jj); perm(jj) = tmp
        ii = ii + 1; jj = jj - 1
      end do
    end do
  end subroutine iso_kbest_perm

!| Push a B&B node onto the binary min-heap.
!  Priority key is (lb, cnt) lexicographically; cnt is a monotone push counter
!  that breaks ties in LB by insertion order (FIFO), matching Python heapq behaviour.
!  Silently drops the push if the heap is full (ISO_HP_MAX entries).
  subroutine iso_push_lb(lb, ub, r3, d)
    real(RK), intent(in) :: lb, ub, r3(3), d
    integer(IK) :: i, par
    if (iso_hp_sz >= ISO_HP_MAX) return
    iso_hp_sz = iso_hp_sz + 1_IK
    iso_hp_push_count = iso_hp_push_count + 1_IK
    i = iso_hp_sz
    iso_hp_lb(i) = lb; iso_hp_ub(i) = ub
    iso_hp_r3(:, i) = r3; iso_hp_d(i) = d
    iso_hp_cnt(i) = iso_hp_push_count
    do while (i > 1_IK)
      par = i / 2_IK
      if (iso_hp_lb(par) > iso_hp_lb(i) .or. &
          (iso_hp_lb(par) == iso_hp_lb(i) .and. iso_hp_cnt(par) > iso_hp_cnt(i))) then
        call iso_swap_hp_lb(i, par); i = par
      else; exit
      end if
    end do
  end subroutine iso_push_lb

!| Pop the minimum-priority node from the min-heap and return its fields.
!  Restores the heap invariant with sift-down (O(log n)).
  subroutine iso_pop_lb(lb, ub, r3, d)
    real(RK), intent(out) :: lb, ub, r3(3), d
    integer(IK) :: i, left, right, smallest
    lb = iso_hp_lb(1); ub = iso_hp_ub(1)
    r3 = iso_hp_r3(:, 1); d = iso_hp_d(1)
    iso_hp_lb(1) = iso_hp_lb(iso_hp_sz)
    iso_hp_ub(1) = iso_hp_ub(iso_hp_sz)
    iso_hp_r3(:, 1) = iso_hp_r3(:, iso_hp_sz)
    iso_hp_d(1) = iso_hp_d(iso_hp_sz)
    iso_hp_cnt(1) = iso_hp_cnt(iso_hp_sz)
    iso_hp_sz = iso_hp_sz - 1_IK
    i = 1_IK
    do
      left = 2_IK * i; right = 2_IK * i + 1_IK; smallest = i
      if (left <= iso_hp_sz .and. &
          (iso_hp_lb(left) < iso_hp_lb(smallest) .or. &
           (iso_hp_lb(left) == iso_hp_lb(smallest) .and. &
            iso_hp_cnt(left) < iso_hp_cnt(smallest)))) smallest = left
      if (right <= iso_hp_sz .and. &
          (iso_hp_lb(right) < iso_hp_lb(smallest) .or. &
           (iso_hp_lb(right) == iso_hp_lb(smallest) .and. &
            iso_hp_cnt(right) < iso_hp_cnt(smallest)))) smallest = right
      if (smallest == i) exit
      call iso_swap_hp_lb(i, smallest); i = smallest
    end do
  end subroutine iso_pop_lb

!| Swap heap nodes at positions i and j (all five fields).
  subroutine iso_swap_hp_lb(i, j)
    integer(IK), intent(in) :: i, j
    real(RK)    :: tmp_lb, tmp_ub, tmp_r3(3), tmp_d
    integer(IK) :: tmp_cnt
    tmp_lb = iso_hp_lb(i); tmp_ub = iso_hp_ub(i)
    tmp_r3 = iso_hp_r3(:, i); tmp_d = iso_hp_d(i)
    tmp_cnt = iso_hp_cnt(i)
    iso_hp_lb(i) = iso_hp_lb(j); iso_hp_ub(i) = iso_hp_ub(j)
    iso_hp_r3(:, i) = iso_hp_r3(:, j); iso_hp_d(i) = iso_hp_d(j)
    iso_hp_cnt(i) = iso_hp_cnt(j)
    iso_hp_lb(j) = tmp_lb; iso_hp_ub(j) = tmp_ub
    iso_hp_r3(:, j) = tmp_r3; iso_hp_d(j) = tmp_d
    iso_hp_cnt(j) = tmp_cnt
  end subroutine iso_swap_hp_lb

!| Solve the assignment problem and return the lex-first optimal permutation.
!  For nm <= BF_THRESH=7: brute-force over all nm! permutations (Narayana Pandita order).
!  For nm > 7: delegates to xL_root (Hungarian / Murty LAP).
!  Fa(i,j) is the negated alignment cost -tr(R*C_ij); the routine minimises sum Fa(i,sigma(i)).
  subroutine lap_firstlex(nm, Fa, perm_out)
    integer(IK), intent(in)  :: nm
    real(RK),    intent(in)  :: Fa(MAX_NMOL, MAX_NMOL)
    integer(IK), intent(out) :: perm_out(MAX_NMOL)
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
      ! Narayana Pandita next-permutation in ascending lex order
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

!| Joint sigma-SO3 DFS B&B (matches mobbrmsd_so3_v2.py solve()).
!
!  Finds  max_{sigma, q in S^3}  sum_i q^T K[i,sigma(i)] q
!  by interleaving SO3 constraint-set splits and sigma (permutation) branching.
!
!  **Algorithm**:
!  1. Warmstart AO: alternating sigma-R optimisation from q=[1,0,0,0].
!  2. Build initial Fa for the hemisphere CS = {q : q_0 >= 0}.
!  3. DFS loop (LIFO stack):
!     - If so3_depth < d_init (=3) and rem_mols non-empty: octant SO3 split.
!     - Else if rem_mols non-empty: sigma branch on the max-spread molecule.
!     - Else (sigma leaf): refine SO3 until cu_pref converges or depth >= d_conv.
!
!  UB = cu_prefix + xL_rem  where
!    cu_prefix = constrained_ub(K_pref, CS)  (sigma_level>0)
!    xL_rem    = max-weight LAP on Fa(rem_mols x rem_pos, CS)
!
!  Fa is propagated by row/col deletion during sigma-DFS and rebuilt lazily after
!  each SO3 split (CS change).  Cross-kind Fa entries are zero; LAP naturally
!  assigns within-kind.
  subroutine dfs_so3_joint(q, W, S, X, Y)
    integer(IK), intent(in)    :: q(*)
    real(RK),    intent(inout) :: W(*)
    integer(IK), intent(inout) :: S(*)
    real(RK),    intent(in)    :: X(*), Y(*)

    integer(IK), parameter :: D_INIT   = 4_IK  ! 3 axis-aligned + 1 radial = 16 initial cells
    integer(IK), parameter :: D_CONV   = 60_IK
    integer(IK), parameter :: MAX_ITER = 1000000_IK
    integer(IK), parameter :: MAX_AO   = 50_IK
    real(RK),    parameter :: TOL      = 1.0E-10_RK
    real(RK),    parameter :: TCONV    = 1.0E-6_RK

    ! Multi-kind setup
    integer(IK) :: nkind, ntot
    integer(IK) :: kind_off_arr(MAX_NMOL), kind_nmol_arr(MAX_NMOL)
    integer(IK) :: kind_woff_arr(MAX_NMOL), kind_cb_arr(MAX_NMOL), kind_cl_arr(MAX_NMOL)
    integer(IK) :: kind_nsym_arr(MAX_NMOL)
    integer(IK) :: flat_kind_arr(MAX_NMOL), flat_local_arr(MAX_NMOL)

    ! Warmstart AO locals
    integer(IK) :: mols_k(MAX_NMOL), pos_k(MAX_NMOL), perm_k(MAX_NMOL)
    real(RK)    :: Fa_k(MAX_NMOL, MAX_NMOL)
    real(RK)    :: q_cur(4), q_new(4), lam4_ws(4), V4_ws(4, 4)
    real(RK)    :: K_tot(4, 4), val_new, val_best
    integer(IK) :: perm_tmp(MAX_NMOL), perm_best(MAX_NMOL), perm_prev(MAX_NMOL)
    real(RK)    :: q_cjg(4), Cij_ws(3, 3), Kij_ws(4, 4)

    ! DFS stack frame locals
    integer(IK) :: stkp
    real(RK)    :: fr_norm(4, DFS_MAX_CS)
    integer(IK) :: fr_ncs, fr_sd, fr_slvl, fr_nr
    real(RK)    :: fr_Kp(4, 4)
    integer(IK) :: fr_rm(MAX_NMOL), fr_rp(MAX_NMOL), fr_pm(MAX_NMOL)
    logical     :: fr_faok
    real(RK)    :: fr_Fa(MAX_NMOL, MAX_NMOL)

    ! Working variables
    real(RK)    :: cu_pref, xl_rem, ub, val_leaf, cu_leaf, sprd, max_sprd, nrm
    integer(IK) :: n_nodes, mol_idx, mol, pos, ia, ib, ia_l, ib_l, it, jj
    integer(IK) :: f_ax, nr_next
    real(RK)    :: nnrm(4), lam4(4), V4(4, 4)
    real(RK)    :: q_best(4)   ! best quaternion found so far (for radial split at fr_sd=3)
    integer(IK) :: rm_nx(MAX_NMOL), rp_nx(MAX_NMOL), pm_nx(MAX_NMOL)
    real(RK)    :: Fa_no_mol(MAX_NMOL, MAX_NMOL), Fa_ch(MAX_NMOL, MAX_NMOL)
    real(RK)    :: Fa_neg(MAX_NMOL, MAX_NMOL), Wh(2 * MAX_NMOL + 10)
    integer(IK) :: prm_rem(MAX_NMOL)
    real(RK)    :: Kadd(4, 4), Cij(3, 3), Kij(4, 4)
    integer(IK) :: ka, ia_loc, ib_loc, addr
    integer(IK) :: k, off_k, nmol_k, woff_k, cb_k, cl_k
    real(RK)    :: Fa_init(MAX_NMOL, MAX_NMOL)
    real(RK)    :: norm_hem(4, 1)

    ! --- 1. Setup per-kind lookup tables ---
    nkind = q(QI_NKIND)
    ntot  = q(QI_TNMOL)
    kind_off_arr(1) = 0_IK
    do k = 1, nkind
      kind_nmol_arr(k) = kind_nmol(q, k)
      kind_woff_arr(k) = xcov_woff(q, k)
      kind_cb_arr(k)   = xcov_cb(q, k)
      kind_cl_arr(k)   = xcov_cl(q, k)
      kind_nsym_arr(k) = kind_nsym(q, k)
      if (k < nkind) kind_off_arr(k + 1) = kind_off_arr(k) + kind_nmol_arr(k)
    end do
    do k = 1, nkind
      off_k  = kind_off_arr(k)
      nmol_k = kind_nmol_arr(k)
      do ia = 1, nmol_k
        flat_kind_arr(off_k + ia)  = k
        flat_local_arr(off_k + ia) = ia
      end do
    end do

    ! --- 2. Warmstart AO (identical to iso_bb warmstart) ---
    q_cur    = [RONE, RZERO, RZERO, RZERO]
    q_best   = [RONE, RZERO, RZERO, RZERO]
    val_best = -RHUGE
    iso_best_rot = reshape([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])
    do ia = 1, ntot; perm_best(ia) = ia; end do
    perm_prev(1:ntot) = -1_IK

    do it = 1, MAX_AO
      q_cjg = q_cur; q_cjg(2:4) = -q_cjg(2:4)
      K_tot = RZERO
      do k = 1, nkind
        off_k  = kind_off_arr(k)
        nmol_k = kind_nmol_arr(k)
        woff_k = kind_woff_arr(k)
        cb_k   = kind_cb_arr(k)
        cl_k   = kind_cl_arr(k)
        do ia = 1, nmol_k; mols_k(ia) = ia; pos_k(ia) = ia; end do
        call fa_eval_qc(q, k, W, nmol_k, mols_k(1:nmol_k), pos_k(1:nmol_k), q_cjg, Fa_k)
        call lap_firstlex(nmol_k, Fa_k, perm_k)
        do ia = 1, nmol_k
          ib   = perm_k(ia)
          addr = woff_k + cl_k * (ib - 1) + cb_k * (ia - 1) + 1
          Cij_ws = RESHAPE(W(addr:addr + 8), [3, 3])
          call build_K(Cij_ws, Kij_ws); K_tot = K_tot + Kij_ws
        end do
        perm_tmp(off_k + 1:off_k + nmol_k) = perm_k(1:nmol_k)
      end do
      call eigh4(K_tot, lam4_ws, V4_ws)
      q_new   = V4_ws(:, 4); if (q_new(1) < RZERO) q_new = -q_new
      val_new = lam4_ws(4)
      if (val_new > val_best) then
        val_best = val_new
        perm_best(1:ntot) = perm_tmp(1:ntot)
        call iso_quat_rot(q_new, iso_best_rot)
        q_best = q_new
      end if
      if (ALL(perm_tmp(1:ntot) == perm_prev(1:ntot))) exit
      perm_prev(1:ntot) = perm_tmp(1:ntot)
      q_cur = q_new
    end do
    W(W_UPPERBOUND) = -val_best
    S(1:ntot) = perm_best(1:ntot)

    ! --- 3. Build initial Fa for hemisphere CS ---
    norm_hem(:, 1) = [RONE, RZERO, RZERO, RZERO]
    call dfs_build_fa(ntot, [(ia, ia = 1, ntot)], [(ia, ia = 1, ntot)], norm_hem, 1_IK, Fa_init)

    ! --- 4. Push root frame ---
    stkp = 1_IK
    dfs_normals(:, 1, stkp) = [RONE, RZERO, RZERO, RZERO]
    dfs_n_cs(stkp)    = 1_IK
    dfs_so3dep(stkp)  = 0_IK
    dfs_K_pref(:, :, stkp) = RZERO
    do ia = 1, ntot
      dfs_rem_m(ia, stkp) = ia
      dfs_rem_p(ia, stkp) = ia
    end do
    dfs_n_rem(stkp) = ntot
    dfs_perm(:, stkp) = 0_IK
    dfs_slvl(stkp) = 0_IK
    dfs_fa_ok(stkp) = .true.
    dfs_Fa(1:ntot, 1:ntot, stkp) = Fa_init(1:ntot, 1:ntot)

    ! --- 5. Main DFS loop ---
    n_nodes = 0_IK
    do while (stkp > 0 .and. n_nodes < MAX_ITER)

      ! Pop frame
      fr_norm(:, 1:dfs_n_cs(stkp)) = dfs_normals(:, 1:dfs_n_cs(stkp), stkp)
      fr_ncs  = dfs_n_cs(stkp)
      fr_sd   = dfs_so3dep(stkp)
      fr_Kp   = dfs_K_pref(:, :, stkp)
      fr_nr   = dfs_n_rem(stkp)
      if (fr_nr > 0) then
        fr_rm(1:fr_nr) = dfs_rem_m(1:fr_nr, stkp)
        fr_rp(1:fr_nr) = dfs_rem_p(1:fr_nr, stkp)
      end if
      fr_pm   = dfs_perm(:, stkp)
      fr_slvl = dfs_slvl(stkp)
      fr_faok = dfs_fa_ok(stkp)
      if (fr_nr > 0) fr_Fa(1:fr_nr, 1:fr_nr) = dfs_Fa(1:fr_nr, 1:fr_nr, stkp)
      stkp = stkp - 1_IK
      n_nodes = n_nodes + 1_IK

      ! Lazy Fa rebuild after SO3 split
      if (.not. fr_faok .and. fr_nr > 0) then
        call dfs_build_fa(fr_nr, fr_rm(1:fr_nr), fr_rp(1:fr_nr), &
                          fr_norm, fr_ncs, fr_Fa)
      end if

      ! Compute upper bound: UB = cu_prefix + xL_rem
      if (fr_slvl > 0) then
        call eigh4(fr_Kp, lam4, V4)
        call constrained_upper_flat(fr_Kp, lam4, V4, fr_norm(1, 1), fr_ncs, TOL, cu_pref)
      else
        cu_pref = RZERO
      end if

      if (fr_nr > 0) then
        ! Use xL_root (which correctly handles LD=MAX_NMOL) on negated Fa to get max matching.
        Fa_neg(1:fr_nr, 1:fr_nr) = -fr_Fa(1:fr_nr, 1:fr_nr)
        call xL_root(fr_nr, Fa_neg, xl_rem, prm_rem)
        xl_rem = -xl_rem   ! negate back: xL_root gives min(-Fa) = -(max Fa)
        ub = cu_pref + xl_rem
      else
        ub = cu_pref
      end if

      val_best = -W(W_UPPERBOUND)
      if (ub <= val_best + TOL) cycle

      ! Branching decision
      if (fr_sd < D_INIT .and. fr_nr > 0) then
        ! Phase 1: 16-way halfplane+radial SO3 split
        !   fr_sd=0,1,2: axis-aligned halfplane splits (q_1, q_2, q_3)
        !   fr_sd=3    : radial SB split along q_best (warmstart optimal quaternion)
        if (fr_sd < 3) then
          ! Halfplane split on q_{fr_sd+1}
          f_ax = fr_sd + 2_IK   ! fr_sd=0→2=q_1, fr_sd=1→3=q_2, fr_sd=2→4=q_3
          if (stkp <= DFS_MAX_STK - 2) then
            ! Push R child: negative halfspace
            stkp = stkp + 1_IK
            dfs_normals(:, 1:fr_ncs, stkp) = fr_norm(:, 1:fr_ncs)
            dfs_normals(:, fr_ncs + 1, stkp) = RZERO
            dfs_normals(f_ax, fr_ncs + 1, stkp) = -RONE
            dfs_n_cs(stkp)   = fr_ncs + 1_IK
            dfs_so3dep(stkp) = fr_sd + 1_IK
            dfs_K_pref(:, :, stkp) = fr_Kp
            dfs_rem_m(1:fr_nr, stkp) = fr_rm(1:fr_nr)
            dfs_rem_p(1:fr_nr, stkp) = fr_rp(1:fr_nr)
            dfs_n_rem(stkp)  = fr_nr
            dfs_perm(:, stkp) = fr_pm
            dfs_slvl(stkp)   = fr_slvl
            dfs_fa_ok(stkp)  = .false.
            ! Push L child: positive halfspace (explored first, LIFO)
            stkp = stkp + 1_IK
            dfs_normals(:, 1:fr_ncs, stkp) = fr_norm(:, 1:fr_ncs)
            dfs_normals(:, fr_ncs + 1, stkp) = RZERO
            dfs_normals(f_ax, fr_ncs + 1, stkp) = RONE
            dfs_n_cs(stkp)   = fr_ncs + 1_IK
            dfs_so3dep(stkp) = fr_sd + 1_IK
            dfs_K_pref(:, :, stkp) = fr_Kp
            dfs_rem_m(1:fr_nr, stkp) = fr_rm(1:fr_nr)
            dfs_rem_p(1:fr_nr, stkp) = fr_rp(1:fr_nr)
            dfs_n_rem(stkp)  = fr_nr
            dfs_perm(:, stkp) = fr_pm
            dfs_slvl(stkp)   = fr_slvl
            dfs_fa_ok(stkp)  = .false.
          end if
        else
          ! Radial SB split along q_best (dynamic, toward warmstart optimal rotation)
          nnrm = q_best
          if (nnrm(1) < RZERO) nnrm = -nnrm
          nrm = SQRT(SUM(nnrm**2))
          if (nrm > 1.0E-14_RK) nnrm = nnrm / nrm
          if (stkp <= DFS_MAX_STK - 2) then
            ! Push R child: -nnrm halfspace
            stkp = stkp + 1_IK
            dfs_normals(:, 1:fr_ncs, stkp) = fr_norm(:, 1:fr_ncs)
            dfs_normals(:, fr_ncs + 1, stkp) = -nnrm
            dfs_n_cs(stkp)   = fr_ncs + 1_IK
            dfs_so3dep(stkp) = fr_sd + 1_IK
            dfs_K_pref(:, :, stkp) = fr_Kp
            dfs_rem_m(1:fr_nr, stkp) = fr_rm(1:fr_nr)
            dfs_rem_p(1:fr_nr, stkp) = fr_rp(1:fr_nr)
            dfs_n_rem(stkp)  = fr_nr
            dfs_perm(:, stkp) = fr_pm
            dfs_slvl(stkp)   = fr_slvl
            dfs_fa_ok(stkp)  = .false.
            ! Push L child: +nnrm halfspace (explored first, LIFO)
            stkp = stkp + 1_IK
            dfs_normals(:, 1:fr_ncs, stkp) = fr_norm(:, 1:fr_ncs)
            dfs_normals(:, fr_ncs + 1, stkp) = nnrm
            dfs_n_cs(stkp)   = fr_ncs + 1_IK
            dfs_so3dep(stkp) = fr_sd + 1_IK
            dfs_K_pref(:, :, stkp) = fr_Kp
            dfs_rem_m(1:fr_nr, stkp) = fr_rm(1:fr_nr)
            dfs_rem_p(1:fr_nr, stkp) = fr_rp(1:fr_nr)
            dfs_n_rem(stkp)  = fr_nr
            dfs_perm(:, stkp) = fr_pm
            dfs_slvl(stkp)   = fr_slvl
            dfs_fa_ok(stkp)  = .false.
          end if
        end if

      else if (fr_nr > 0) then
        ! Sigma branch: assign the molecule with max spread first
        mol_idx  = 1_IK
        max_sprd = -RHUGE
        do ia = 1, fr_nr
          sprd = MAXVAL(fr_Fa(ia, 1:fr_nr)) - MINVAL(fr_Fa(ia, 1:fr_nr))
          if (sprd > max_sprd) then; max_sprd = sprd; mol_idx = ia; end if
        end do
        mol = fr_rm(mol_idx)

        ! Fa_no_mol = fr_Fa with row mol_idx deleted
        ia_l = 0_IK
        do ia = 1, fr_nr
          if (ia == mol_idx) cycle
          ia_l = ia_l + 1_IK
          Fa_no_mol(ia_l, 1:fr_nr) = fr_Fa(ia, 1:fr_nr)
        end do

        ! rem_m_next = fr_rm without entry at mol_idx
        nr_next = fr_nr - 1_IK
        ia_l = 0_IK
        do ia = 1, fr_nr
          if (ia == mol_idx) cycle
          ia_l = ia_l + 1_IK; rm_nx(ia_l) = fr_rm(ia)
        end do

        ! Kind/local index for mol
        ka     = flat_kind_arr(mol)
        ia_loc = flat_local_arr(mol)
        woff_k = kind_woff_arr(ka)
        cb_k   = kind_cb_arr(ka)
        cl_k   = kind_cl_arr(ka)

        ! Push one child per remaining position (within same kind)
        do ib = 1, fr_nr
          pos = fr_rp(ib)
          if (flat_kind_arr(pos) /= ka) cycle   ! skip cross-kind assignments
          ib_loc = flat_local_arr(pos)

          ! K matrix for (mol_local, pos_local), sym_s=1
          addr = woff_k + cl_k * (ib_loc - 1) + cb_k * (ia_loc - 1) + 1
          Cij = RESHAPE(W(addr:addr + 8), [3, 3])
          call build_K(Cij, Kadd)

          ! Fa_ch = Fa_no_mol with column ib deleted
          ib_l = 0_IK
          do jj = 1, fr_nr
            if (jj == ib) cycle
            ib_l = ib_l + 1_IK
            Fa_ch(1:nr_next, ib_l) = Fa_no_mol(1:nr_next, jj)
          end do

          ! rem_p_next = fr_rp without entry at ib
          ib_l = 0_IK
          do jj = 1, fr_nr
            if (jj == ib) cycle
            ib_l = ib_l + 1_IK; rp_nx(ib_l) = fr_rp(jj)
          end do

          ! perm_next: local position assignment for mol at flat index mol
          pm_nx = fr_pm; pm_nx(mol) = ib_loc

          if (stkp >= DFS_MAX_STK) exit
          stkp = stkp + 1_IK
          dfs_normals(:, 1:fr_ncs, stkp) = fr_norm(:, 1:fr_ncs)
          dfs_n_cs(stkp)   = fr_ncs
          dfs_so3dep(stkp) = fr_sd
          dfs_K_pref(:, :, stkp) = fr_Kp + Kadd
          if (nr_next > 0) then
            dfs_rem_m(1:nr_next, stkp) = rm_nx(1:nr_next)
            dfs_rem_p(1:nr_next, stkp) = rp_nx(1:nr_next)
          end if
          dfs_n_rem(stkp)  = nr_next
          dfs_perm(:, stkp) = pm_nx
          dfs_slvl(stkp)   = fr_slvl + 1_IK
          dfs_fa_ok(stkp)  = .true.
          if (nr_next > 0) dfs_Fa(1:nr_next, 1:nr_next, stkp) = Fa_ch(1:nr_next, 1:nr_next)
        end do

      else
        ! Sigma leaf: all molecules assigned; refine SO3 until convergence.
        ! lam4/V4 were set by eigh4 in the UB block above (fr_slvl >= 1 here).
        val_leaf = lam4(4)
        val_best = -W(W_UPPERBOUND)
        if (val_leaf > val_best) then
          W(W_UPPERBOUND) = -val_leaf
          S(1:ntot) = fr_pm(1:ntot)
          call iso_quat_rot(V4(:, 4), iso_best_rot)
          q_best = V4(:, 4); if (q_best(1) < RZERO) q_best = -q_best
        end if

        ! constrained_ub of K_pref in this CS
        call constrained_upper_flat(fr_Kp, lam4, V4, fr_norm(1, 1), fr_ncs, TOL, cu_leaf)

        if (fr_sd >= D_CONV) cycle
        if (ABS(cu_leaf - val_leaf) < TCONV) cycle
        val_best = -W(W_UPPERBOUND)
        if (cu_leaf <= val_best + TOL) cycle

        ! SB split guided by max eigenvector of K_pref
        nnrm = V4(:, 4)
        if (nnrm(1) < RZERO) nnrm = -nnrm
        nrm = SQRT(SUM(nnrm**2))
        if (nrm > 1.0E-14_RK) nnrm = nnrm / nrm

        if (stkp <= DFS_MAX_STK - 2) then
          ! Push R child: -nnrm halfspace
          stkp = stkp + 1_IK
          dfs_normals(:, 1:fr_ncs, stkp) = fr_norm(:, 1:fr_ncs)
          dfs_normals(:, fr_ncs + 1, stkp) = -nnrm
          dfs_n_cs(stkp)   = fr_ncs + 1_IK
          dfs_so3dep(stkp) = fr_sd + 1_IK
          dfs_K_pref(:, :, stkp) = fr_Kp
          dfs_n_rem(stkp)  = 0_IK
          dfs_perm(:, stkp) = fr_pm
          dfs_slvl(stkp)   = fr_slvl
          dfs_fa_ok(stkp)  = .false.
          ! Push L child: +nnrm halfspace (explored first)
          stkp = stkp + 1_IK
          dfs_normals(:, 1:fr_ncs, stkp) = fr_norm(:, 1:fr_ncs)
          dfs_normals(:, fr_ncs + 1, stkp) = nnrm
          dfs_n_cs(stkp)   = fr_ncs + 1_IK
          dfs_so3dep(stkp) = fr_sd + 1_IK
          dfs_K_pref(:, :, stkp) = fr_Kp
          dfs_n_rem(stkp)  = 0_IK
          dfs_perm(:, stkp) = fr_pm
          dfs_slvl(stkp)   = fr_slvl
          dfs_fa_ok(stkp)  = .false.
        end if
      end if
    end do

    iso_debug_last_nodes = n_nodes

  contains

    ! Build Fa_out(ia,ib) = max_s constrained_upper_flat(K_s[rem_m(ia), rem_p(ib)], CS)
    ! Cross-kind entries are set to zero (never assigned by LAP).
    subroutine dfs_build_fa(n_rem, rem_m, rem_p, normals, n_cs, Fa_out)
      integer(IK), intent(in)  :: n_rem, rem_m(n_rem), rem_p(n_rem), n_cs
      real(RK),    intent(in)  :: normals(4, *)
      real(RK),    intent(out) :: Fa_out(MAX_NMOL, MAX_NMOL)
      integer(IK) :: ia2, ib2, ig_m, ig_p, ka2, kb2, ia_loc2, ib_loc2
      integer(IK) :: woff2, cb2, cl2, nsym2, s, addr2
      real(RK)    :: Cij2(3, 3), Kij2(4, 4), lam2(4), V2(4, 4), cu2, val_max2
      Fa_out(1:n_rem, 1:n_rem) = RZERO
      do ib2 = 1, n_rem
        ig_p  = rem_p(ib2)
        kb2   = flat_kind_arr(ig_p)
        ib_loc2 = flat_local_arr(ig_p)
        do ia2 = 1, n_rem
          ig_m = rem_m(ia2)
          ka2  = flat_kind_arr(ig_m)
          if (ka2 /= kb2) cycle           ! cross-kind: leave as zero
          ia_loc2 = flat_local_arr(ig_m)
          woff2 = kind_woff_arr(ka2)
          cb2   = kind_cb_arr(ka2)
          cl2   = kind_cl_arr(ka2)
          nsym2 = kind_nsym_arr(ka2)
          val_max2 = -RHUGE
          do s = 1, nsym2
            addr2 = woff2 + cl2 * (ib_loc2 - 1) + cb2 * (ia_loc2 - 1) + DD * (s - 1) + 1
            Cij2 = RESHAPE(W(addr2:addr2 + 8), [3, 3])
            call build_K(Cij2, Kij2)
            call eigh4(Kij2, lam2, V2)
            call constrained_upper_flat(Kij2, lam2, V2, normals(1, 1), n_cs, TOL, cu2)
            if (cu2 > val_max2) val_max2 = cu2
          end do
          Fa_out(ia2, ib2) = val_max2
        end do
      end do
    end subroutine dfs_build_fa

  end subroutine dfs_so3_joint

end module mod_bb_list_so3
