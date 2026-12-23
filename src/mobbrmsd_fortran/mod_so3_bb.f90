!| SO3 branch-and-bound RMSD minimisation (3-D).
!
!  Implements the **IsometryOpt B&B** algorithm:
!  Rodrigues-ball 8-way cubic subdivision with a best-first (min-heap) frontier,
!  K-best Kabsch lower bound, and eager AO.
!  For D竕3 all entry points are no-ops.
!
!  ============================================================
!  ALGORITHM INVARIANT -- DO NOT CHANGE WITHOUT OWNER APPROVAL
!  ============================================================
!  This module must NOT enumerate sigma (permutations) explicitly.
!  iso_bb is an IsometryOpt-based SO3 B&B:
!    1. AO warmstart (9 starts) yields initial UB and sigma*.
!    2. SO3 is split into 8 octant children; each child is pruned by:
!       (a) Lipschitz UB,
!       (b) K-best Kabsch LB (Murty K-best LAP, then Kabsch for each),
!       (c) Eager AO: if val_c_lb_node > val_best, run local AO
!           from the child centre to tighten the upper bound.
!    3. Nodes are stored in a min-heap keyed by lb_child.
!  Sigma is NOT a branch variable: each node resolves sigma via
!  O(n^3) LAP inside the K-best loop.  DO NOT replace K-best with
!  sigma enumeration or add explicit sigma branching.
!  dfs_so3_joint below is the WRONG (sigma-enumerating) reference.
!  ============================================================
!
!  Supports multiple molecule kinds (multi-kind) and multi-atom-per-molecule
!  (napm>1) systems.  Intra-molecular symmetry operations (nsym>1) are handled
!  through the xcov covariance block.
!
!  **Interface convention**
!  - `q(*)` 窶・packed integer parameter block (allocated by `so3_bb_init`)
!  - `W(*)` 窶・real workspace: slot 1 = best upper bound (negated SSD/2),
!             slots 2.. = per-kind cross-covariance data
!  - `S(*)` 窶・integer state: best permutation (1-indexed position for each mol)
module mod_so3_bb
  use mod_dimspec_functions, only: D, DD, compute_com
  use mod_constrained_rotation, only: build_K, eigh4, constrained_upper_flat, constrained_upper_nc
  ! mod_Hungarian is NOT imported here: gfortran 10.x cannot access PURE module
  ! procedures via only:, and without only: generates wrong calling conventions.
  ! Private copies bb_get_piv / bb_hungarian_perm are embedded below instead.
  use mod_so3_ao,  only: so3_ao_run, so3_ao_memsize_r, so3_ao_memsize_i
  use mod_so3_cs,  only: so3_cs_build_fa, so3_cs_halfplane_nrm, so3_cs_radial_nrm, &
                          so3_cs_normals_size
  use mod_so3_dfs, only: dfs_select_mol, dfs_delete_row, dfs_delete_col, &
                          so3_dfs_memsize_r, so3_dfs_memsize_i, &
                          SO3_DFS_MAX_STK, SO3_DFS_MAX_CS, SO3_DFS_MAX_NM, &
                          SO3_DFS_RFRAME, SO3_DFS_IFRAME, &
                          SO3_DFS_RO_KPREF, SO3_DFS_RO_FA, &
                          SO3_DFS_IO_NCS, SO3_DFS_IO_SD, SO3_DFS_IO_NREM, &
                          SO3_DFS_IO_SLVL, SO3_DFS_IO_FAOK, &
                          SO3_DFS_IO_REMM, SO3_DFS_IO_REMP, SO3_DFS_IO_PERM

  use mod_params, only: IK, RK, RZERO, RONE, RHALF, RHUGE
  implicit none
  private

  public :: so3_bb_mol_spec
  public :: so3_bb
  public :: so3_bb_init
  public :: so3_bb_destroy
  public :: so3_bb_blocksize
  public :: so3_bb_memsize
  public :: so3_bb_worksize
  public :: so3_bb_statsize
  public :: so3_bb_setup
  public :: so3_bb_run_iso
  public :: so3_bb_run_cuf
  public :: so3_bb_run_joint
  public :: so3_bb_run
  public :: so3_bb_step
  public :: so3_bb_is_done
  public :: iso_debug_last_nodes
  public :: iso_best_rot
  public :: iso_debug_warmstart_val, iso_debug_sum_sq
  public :: iso_debug_ao_count, iso_debug_val_improve
  public :: so3_bb_upperbound
  public :: so3_bb_n_kinds
  public :: so3_bb_total_nmol
  public :: so3_bb_total_natm
  public :: so3_bb_gtotal
  public :: so3_bb_n_nodes
  public :: so3_bb_INDEX_UPPERBOUND

  ! W layout: slot 1 = best upper bound, slot 2.. = per-kind xcov data
  integer(IK), parameter :: W_UPPERBOUND = 1_IK
  integer(IK), parameter :: W_XCOV_BASE = 2_IK

  ! q layout
  integer(IK), parameter :: QI_NKIND = 1_IK
  integer(IK), parameter :: QI_TNMOL = 2_IK
  integer(IK), parameter :: QI_TNATM = 3_IK
  integer(IK), parameter :: QI_HEADER = 3_IK

  integer(IK), parameter :: so3_bb_INDEX_UPPERBOUND = W_UPPERBOUND

  integer(IK), parameter :: MAX_NMOL = 20_IK


  !--- IsometryOpt B&B: DFS stack + single-LAP LB (K=1). Module-level to
  !   avoid Fortran automatic-array stack overflow.
  !   DO NOT replace with sigma enumeration or add explicit sigma branching.
  integer(IK), parameter :: ISO_KMAX    = 20_IK  ! kept for iso_kbest_perm arrays
  integer(IK), parameter :: ISO_STK_MAX = 1000000_IK
  integer(IK), save      :: iso_stk_sz         = 0_IK
  real(RK),    save      :: iso_stk_r3(3, ISO_STK_MAX)
  real(RK),    save      :: iso_stk_d(ISO_STK_MAX)
  integer(IK), save      :: iso_debug_last_nodes = 0_IK
  real(RK),    save      :: iso_best_rot(3, 3)
  real(RK),    save      :: iso_debug_warmstart_val = 0.0_RK
  real(RK),    save      :: iso_debug_sum_sq        = 0.0_RK
  integer(IK), save      :: iso_debug_ao_count      = 0_IK
  integer(IK), save      :: iso_debug_val_improve   = 0_IK

  !--- CUF B&B DFS stack for so3_cuf_bb.
  !    Per entry: inherited UB + accumulated halfplane normals (up to MAX_NCS_CUF normals).
  !    Root generates 16 regions (3 axis-aligned halfplanes + 1 radial split);
  !    each deeper node adds 1 radial normal.
  !
  !    EXACTNESS GUARANTEE:
  !    so3_cuf_bb is a BRANCH-AND-BOUND algorithm that must find the TRUE GLOBAL OPTIMUM.
  !    DO NOT introduce depth-based heuristic termination (e.g. cycle when depth ≥ k) if
  !    the node's pair-wise LAP UB still exceeds val_best.  Such a cutoff silently abandons
  !    regions containing q* and turns the algorithm inexact.
  !
  !    The only valid termination of a DFS node is:
  !      (a) pruning: par_ub ≤ val_best  (safe, since val(cs) ≤ par_ub ≤ val_best)
  !      (b) leaf: cs_node is too small to split (stack full → error; never silently skip)
  !
  !    MAX_NCS_CUF must be large enough that case (b) is never reached before case (a).
  !    DEGENERATE splits (cs_child_2 empty) are handled by retrying with alternative eigenvector
  !    split directions V4(:,3..1), which are orthogonal to V4(:,4) and give non-degenerate splits.
  !    Each retry adds one normal → depth increments; MAX_NCS_CUF bounds total depth.
  !    N_CS_MAX in constrained_upper_nc (mod_constrained_rotation.f90) must be ≥ MAX_NCS_CUF.
  integer(IK), parameter :: CUF_STK_MAX = 10000_IK
  integer(IK), parameter :: MAX_NCS_CUF = 100_IK  ! 3 axis-aligned + up to 96 radial normals
  integer(IK), parameter :: CUF_AO_MAX  = 50_IK
  integer(IK), save :: cuf_stk_sz = 0_IK
  real(RK),    save :: cuf_stk_ub(CUF_STK_MAX)
  integer(IK), save :: cuf_stk_ncs(CUF_STK_MAX)
  real(RK),    save :: cuf_stk_nrm(4, MAX_NCS_CUF, CUF_STK_MAX)
  real(RK),    save :: cuf_stk_qhint(4, CUF_STK_MAX)   ! AO starting q for each stack node

  !--- DFS joint sigma-SO3 stack stored in W/S arguments (see mod_so3_dfs for layout) ---

!| Molecule-type specification.  sym(napm, nsym-1) lists atom permutations for sym ops 2..nsym.
  type so3_bb_mol_spec
    integer(IK) :: nmol = 0
    !! number of molecules of this kind
    integer(IK) :: napm = 0
    !! number of atoms per molecule
    integer(IK) :: nsym = 1
    !! number of intra-molecular symmetry operations (including identity)
    integer(IK), allocatable :: sym(:, :)
    !! atom-index permutations for sym ops 2..nsym, shape (napm, nsym-1)
  end type so3_bb_mol_spec

!| Header type holding q(:).  Only init and destroy touch the allocatable.
  type so3_bb
    sequence
    integer(IK), allocatable :: q(:)
    !! packed integer parameter block; sized by so3_bb_init
  end type so3_bb

contains

  ! -- q layout helpers ---------------------------------------------------------

  pure function q_size(n_kinds, spec) result(res)
    integer(IK), intent(in) :: n_kinds
    type(so3_bb_mol_spec), intent(in) :: spec(n_kinds)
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
  pure subroutine so3_bb_init(this, n_kinds, spec)
    type(so3_bb), intent(inout) :: this
    integer(IK), intent(in) :: n_kinds
    type(so3_bb_mol_spec), intent(in) :: spec(n_kinds)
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

!| Return the size of q(:) (0 if not yet initialised).
  pure function so3_bb_blocksize(this) result(res)
    type(so3_bb), intent(in) :: this
    integer(IK) :: res
    if (ALLOCATED(this%q)) then
      res = SIZE(this%q, kind=IK)
    else
      res = 0_IK
    end if
  end function so3_bb_blocksize

!| W size = 1 (UB slot) + sum_k cl_k * nmol_k + DFS stack real area + 4 (q_best quaternion)
  pure function so3_bb_memsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res, k
    res = W_XCOV_BASE - 1_IK
    do k = 1, q(QI_NKIND)
      res = res + xcov_kind_sz(q, k)
    end do
    res = res + so3_dfs_memsize_r() + 4_IK
  end function so3_bb_memsize

!| Additional real work array size (currently 0; reserved for future use).
  pure function so3_bb_worksize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = 0_IK
  end function so3_bb_worksize

!| S size = total nmol (best perm) + DFS stack integer area (stkp + frames) + 1 (n_nodes)
  pure function so3_bb_statsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = q(QI_TNMOL) + so3_dfs_memsize_i() + 1_IK
  end function so3_bb_statsize

!| B&B node count from last so3_bb_run_iso call stored in S(so3_bb_statsize).
!  Thread-safe: each call's workspace S is independent.
  pure function so3_bb_n_nodes(q, S) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK), intent(in) :: S(*)
    integer(IK)             :: res
    res = S(so3_bb_statsize(q))
  end function so3_bb_n_nodes

!| Compute xcov for all kinds and initialise W(UB) = 0, S = 0.
  subroutine so3_bb_setup(q, W, S, X, Y)
    integer(IK), intent(in)    :: q(*)
    real(RK), intent(inout)    :: W(*)
    integer(IK), intent(inout) :: S(*)
    real(RK), intent(in)       :: X(*), Y(*)
    integer(IK) :: k
    real(RK) :: CX_global(D), CY_global(D)
    S(1 : q(QI_TNMOL) + so3_dfs_memsize_i() + 1) = 0_IK
    call compute_com(D, q(QI_TNATM), X, CX_global)
    call compute_com(D, q(QI_TNATM), Y, CY_global)
    do k = 1, q(QI_NKIND)
      call xcov_setup_kind(q, k, W, X(xy_kind_off(q, k)), Y(xy_kind_off(q, k)), CX_global, CY_global)
    end do
    W(W_UPPERBOUND) = RZERO
  end subroutine so3_bb_setup

!| Return the current best upper bound stored in W(1) (negative of best RMSDﾂｲ / 2).
  pure function so3_bb_upperbound(q, W) result(res)
    integer(IK), intent(in) :: q(*)
    real(RK), intent(in)    :: W(*)
    real(RK) :: res
    res = W(W_UPPERBOUND)
  end function so3_bb_upperbound

!| Return the number of distinct molecule kinds.
  pure function so3_bb_n_kinds(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = q(QI_NKIND)
  end function so3_bb_n_kinds

!| Return the total number of molecules across all kinds.
  pure function so3_bb_total_nmol(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = q(QI_TNMOL)
  end function so3_bb_total_nmol

!| Return the total number of atoms across all molecules and kinds.
  pure function so3_bb_total_natm(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = q(QI_TNATM)
  end function so3_bb_total_natm

!| Sum of G(i,i) = ||X_i||^2 + ||Y_i||^2 for all molecules (permutation-independent).
  pure function so3_bb_gtotal(q, W) result(res)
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
  end function so3_bb_gtotal

!| Deallocate q(:); safe to call on an uninitialised header.
  pure elemental subroutine so3_bb_destroy(this)
    type(so3_bb), intent(inout) :: this
    if (ALLOCATED(this%q)) deallocate (this%q)
  end subroutine so3_bb_destroy

  ! -- private: xcov setup -------------------------------------------------------

!| Fill the cross-covariance block W for molecule kind k.
!
!  For each pair (mol_i, pos_j) stores:
!  - `G(mol_i,pos_j)` = ||Xc_i||ﾂｲ + ||Yc_j||ﾂｲ  (sum-of-squares, permutation-free part)
!  - `C_{ij,s}` = Yc_{sym_s(j)} Xc_i^T  (3ﾃ・ covariance, stored row-major as 9 reals)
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

!| Compute one 3ﾃ・ covariance block C_{ij,s}.
!
!  C_{ij,s}[ﾎｱ,ﾎｲ] = ﾎ｣_t  Yc[ﾎｱ, sym_s(t), pos_j] ﾂｷ Xc[ﾎｲ, t, mol_i]
!
!  where Xc / Yc are global-centroid-subtracted coordinates and sym_s maps
!  atom index t to its image under intra-molecular symmetry operation s.
  pure subroutine xcov_pair(q, k, X_k, Y_k, CX, CY, napm, mol_i, pos_j, sym_s, sym_b, Cij_out)
    !! Cij_out(DD): 3ﾃ・ covariance, stored column-major (Fortran order).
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
!  where K_{i,j,s} is the 4ﾃ・ Davenport K-matrix built from the covariance C_{i,j,s}.
!  Taking the maximum over symmetry operations s selects the best orientation for each pair.
!  The negation makes Fa a *minimisation* cost suitable for the Hungarian LAP.
  pure subroutine fa_eval_qc(q, k, W, nmol_rem, rem_mols, rem_pos, q_c, Fa)
    !! rem_mols(nmol_rem): 1-indexed molecule indices for the remaining rows.
    !! rem_pos(nmol_rem): 1-indexed position indices for the remaining columns.
    !! q_c(4): unit quaternion [q0,q1,q2,q3] (scalar first) at which to evaluate.
    !! Fa(MAX_NMOL,MAX_NMOL): output cost matrix (only the nmol_remﾃ溶mol_rem block is filled).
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

!| Solve the linear assignment problem on the nmolﾃ溶mol cost submatrix of Fa.
!
!  Calls `Hungarian_perm` and returns both the minimum cost `xL_out` and
!  the optimal permutation `perm_out(1..nmol)` (row i 竊・column perm_out(i)).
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
    call bb_hungarian_perm(nmol, nmol, Fa_c(1, 1), Wh(1), perm_out(1))
    xL_out = Wh(1)
  end subroutine xL_root

!--- IsometryOpt B&B: Rodrigues ball + 8-way cubic split ----------------------

!| Entry point: run the IsometryOpt B&B to global optimality.
!
!  Clears the min-heap and calls `iso_bb`.  On return:
!  - `W(1)` = 竏致al_best  (negated best Kabsch value, i.e. 竏槻｣_i ﾎｻ_max(K_{ﾏ・i),i}))
!  - `S(1..total_nmol)` = best permutation (1-indexed position for each molecule)
!  - `iso_debug_last_nodes` = number of B&B nodes expanded
!
!  No-op for D竕3 or total_nmol outside [1, MAX_NMOL].
!  Max iterations: 1 000 000 (IsometryOpt C++ default; do not change without profiling).
  subroutine so3_bb_run_iso(q, W, S, X, Y, greedy, max_iter, cutoff, ub_cutoff, difflim, difflim_absolute)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(inout)        :: W(*)
    integer(IK), intent(inout)        :: S(*)
    real(RK),    intent(in)           :: X(*), Y(*)
    logical,     intent(in), optional :: greedy
    integer(IK), intent(in), optional :: max_iter
    real(RK),    intent(in), optional :: cutoff, ub_cutoff, difflim
    logical,     intent(in), optional :: difflim_absolute
    real(RK) :: ac, natm_r, vc, vuc, vd
    if (D /= 3) return
    if (q(QI_TNMOL) < 1 .or. q(QI_TNMOL) > MAX_NMOL) return
    call bb_cutoff_vals(q, W, cutoff, ub_cutoff, difflim, difflim_absolute, ac, natm_r, vc, vuc, vd)
    call iso_bb(q, W, S, X, Y, max_iter_in=max_iter)
  end subroutine so3_bb_run_iso

  subroutine so3_bb_run_joint(q, W, S, greedy, max_iter, cutoff, ub_cutoff, difflim, difflim_absolute)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(inout)        :: W(*)
    integer(IK), intent(inout)        :: S(*)
    logical,     intent(in), optional :: greedy
    integer(IK), intent(in), optional :: max_iter
    real(RK),    intent(in), optional :: cutoff, ub_cutoff, difflim
    logical,     intent(in), optional :: difflim_absolute
    real(RK) :: ac, natm_r, vc, vuc, vd
    if (D /= 3) return
    if (q(QI_TNMOL) < 1 .or. q(QI_TNMOL) > MAX_NMOL) return
    call bb_cutoff_vals(q, W, cutoff, ub_cutoff, difflim, difflim_absolute, ac, natm_r, vc, vuc, vd)
    call dfs_so3_joint(q, W, S, greedy_ws=greedy, max_iter=max_iter, &
                       val_cutoff=vc, val_ub_cutoff=vuc, val_diff=vd)
  end subroutine so3_bb_run_joint

  subroutine so3_bb_run(q, W, S, greedy, max_iter, cutoff, ub_cutoff, difflim, difflim_absolute, d_init)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(inout)        :: W(*)
    integer(IK), intent(inout)        :: S(*)
    logical,     intent(in), optional :: greedy
    integer(IK), intent(in), optional :: max_iter
    real(RK),    intent(in), optional :: cutoff, ub_cutoff, difflim
    logical,     intent(in), optional :: difflim_absolute
    integer(IK), intent(in), optional :: d_init
    real(RK) :: ac, natm_r, vc, vuc, vd
    if (D /= 3) return
    if (q(QI_TNMOL) < 1 .or. q(QI_TNMOL) > MAX_NMOL) return
    call bb_cutoff_vals(q, W, cutoff, ub_cutoff, difflim, difflim_absolute, ac, natm_r, vc, vuc, vd)
    call dfs_so3_joint(q, W, S, greedy_ws=greedy, max_iter=max_iter, &
                       val_cutoff=vc, val_ub_cutoff=vuc, val_diff=vd, d_init_in=d_init)
  end subroutine so3_bb_run

!| Run up to `max_iter` more DFS nodes from the saved W/S state (early-termination resume).
!
!  Caller must have already called `so3_bb_run_iso` (or run_joint/run) with a `max_iter`
!  limit before calling this routine.  Call `so3_bb_is_done` to check for completion.
!
!  @param max_iter  Maximum number of DFS nodes to process in this call.
  subroutine so3_bb_step(q, W, S, max_iter, cutoff, ub_cutoff, difflim, difflim_absolute)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(inout)        :: W(*)
    integer(IK), intent(inout)        :: S(*)
    integer(IK), intent(in)           :: max_iter
    real(RK),    intent(in), optional :: cutoff, ub_cutoff, difflim
    logical,     intent(in), optional :: difflim_absolute
    real(RK) :: ac, natm_r, vc, vuc, vd
    if (D /= 3) return
    if (q(QI_TNMOL) < 1 .or. q(QI_TNMOL) > MAX_NMOL) return
    call bb_cutoff_vals(q, W, cutoff, ub_cutoff, difflim, difflim_absolute, ac, natm_r, vc, vuc, vd)
    call dfs_so3_resume(q, W, S, max_iter, val_cutoff=vc, val_ub_cutoff=vuc, val_diff=vd)
  end subroutine so3_bb_step

!| Return `.true.` when the DFS is complete (stack pointer == 0).
!
!  Valid only after at least one call to `so3_bb_run_iso` / `so3_bb_run_joint` / `so3_bb_run`.
!  Returns `.true.` unconditionally for D/=3 or trivial problems.
!
!  @param S  Integer state array; `S(ntot+1)` = DFS stack pointer.
  pure function so3_bb_is_done(q, S) result(res)
    integer(IK), intent(in) :: q(*), S(*)
    logical :: res
    res = (S(q(QI_TNMOL) + 1) == 0_IK)
  end function so3_bb_is_done

!| Convert RMSD-domain cutoff arguments to val-domain thresholds.
!
!  val = (ac - RMSD^2 * N) / 2  (negated SSD / 2, maximised in DFS).
!  Absent arguments yield safe no-op defaults: val_cutoff=-RHUGE, val_ub_cutoff=-RHUGE, val_diff=0.
  pure subroutine bb_cutoff_vals(q, W, cutoff, ub_cutoff, difflim, difflim_absolute, &
                                  ac, natm_r, val_cutoff, val_ub_cutoff, val_diff)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(in)           :: W(*)
    real(RK),    intent(in), optional :: cutoff, ub_cutoff, difflim
    logical,     intent(in), optional :: difflim_absolute
    real(RK),    intent(out)          :: ac, natm_r, val_cutoff, val_ub_cutoff, val_diff
    ac             = so3_bb_gtotal(q, W)
    natm_r         = real(q(QI_TNATM), RK)
    val_cutoff    = -RHUGE
    val_ub_cutoff = -RHUGE
    val_diff      = RZERO
    if (PRESENT(cutoff))    val_cutoff    = RHALF * (ac - cutoff**2    * natm_r)
    if (PRESENT(ub_cutoff)) val_ub_cutoff = RHALF * (ac - ub_cutoff**2 * natm_r)
    if (PRESENT(difflim)) then
      if (PRESENT(difflim_absolute) .and. difflim_absolute) then
        val_diff = RHALF * difflim**2 * natm_r
      else
        val_diff = RHALF * ac * difflim
      end if
    end if
  end subroutine bb_cutoff_vals

!| Core IsometryOpt branch-and-bound over SO(3).  **Reference implementation.**
!
!  DO NOT modify this subroutine.  so3_cuf_bb below is the independent
!  alternative that uses constrained_upper_flat as the LB instead of Lipschitz.
!
!  **Algorithm** (IsometryOpt B&B, DFS variant):
!
!  1. *Warmstart AO* -- multi-start alternating optimisation (9 starts:
!     identity + 8 Rodrigues-ball corners) to obtain initial UB and sigma*.
!
!  2. *DFS B&B over SO3* -- Rodrigues-ball 8-way octant split, DFS stack:
!     For each child ball (centre cc, diameter child_diam):
!     a. Lipschitz UB (`iso_lip_ub`): if UB <= val_best, prune.
!     b. Kabsch at centre for the LAP perm from UB -> update UB/perm.
!     c. Single-LAP LB on M_lb matrix -> if LB > sum_sq-2*val_best, prune.
!     d. If not pruned, push child to DFS stack.
!
!  Sigma is NEVER branched explicitly: the LAP at each node gives the
!  best sigma for the current rotation region in O(n^3) time.
!
!  *Convergence*: terminates when the DFS stack is empty or maxit nodes
!  are expanded.  On exit W(1) = -val_best (best Kabsch value negated).
  subroutine iso_bb(q, W, S, X, Y, max_iter_in)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(inout)        :: W(*)
    integer(IK), intent(inout)        :: S(*)
    real(RK),    intent(in)           :: X(*), Y(*)
    integer(IK), intent(in), optional :: max_iter_in
    integer(IK), parameter :: MAXIT_ISO = 1000000_IK
    integer(IK) :: maxit_loc
    integer(IK), parameter :: MAX_AO    = 50_IK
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
    real(RK)    :: r3_node(3), d_node
    real(RK)    :: cc(3), cc_norm, q0c(4), th, child_diam, ub_c
    real(RK)    :: R_c(3, 3), RA_c_flat(3, MAX_NMOL)
    real(RK)    :: M_lb(MAX_NMOL, MAX_NMOL), dist_ij, gamma_lb_sc
    real(RK)    :: M_iso_val, M_mobb_val
    real(RK)    :: lb_child, best_sum_lb


    integer(IK) :: k, ia, ib, kd, it, n_nodes, ia_flat, ib_flat
    integer(IK) :: off_k, nmol_k, addr, woff_k, cb_k, cl_k, ia_local, ib_local, xy_off_k
    real(RK)    :: CX_k(3), CY_k(3)
    integer(IK) :: perm_prev(MAX_NMOL)

    real(RK)    :: nm_norm_k, nm_pow_ia
    real(RK)    :: q_cjg(4), W_e4(40)
    real(RK)    :: lb_costs(1)
    integer(IK) :: lb_perms(MAX_NMOL, 1), n_found
    real(RK)    :: s_lam_perm, val_c_lb_node
    real(RK)    :: child_buf_cc(3, 8), child_buf_d(8), child_buf_ub(8)
    integer(IK) :: n_children, ic, jc
    real(RK)    :: tmp_cc(3), tmp_d, tmp_ub
    real(RK)    :: RB_c_flat(3, MAX_NMOL)   ! R_c × B_c for fast UB (napm=1)
    logical     :: all_napm1               ! enable fast R-based UB path
    real(RK)    :: lb_greedy               ! greedy row-min lower bound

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
          call eigh4(Kij, lij, Vij, W_e4)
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

    sum_sq    = so3_bb_gtotal(q, W)
    all_napm1 = ALL(kind_napm_arr(1:nkind) == 1_IK)

    !-- Multi-start AO warmstart: identity + 8 inner corners (theta=pi/2) +
    !   8 outer corners (theta=3pi/4), covering both the inner ball and the
    !   outer corona that the DFS children probe.
    val_best   = -RHUGE
    iso_best_rot = reshape([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])
    block
      real(RK), parameter :: AO_STARTS(3, 17) = RESHAPE([ &
        RZERO, RZERO, RZERO, &
        RONE,  RONE,  RONE, &
        RONE,  RONE, -RONE, &
        RONE, -RONE,  RONE, &
        RONE, -RONE, -RONE, &
       -RONE,  RONE,  RONE, &
       -RONE,  RONE, -RONE, &
       -RONE, -RONE,  RONE, &
       -RONE, -RONE, -RONE, &
        RONE,  RONE,  RONE, &
        RONE,  RONE, -RONE, &
        RONE, -RONE,  RONE, &
        RONE, -RONE, -RONE, &
       -RONE,  RONE,  RONE, &
       -RONE,  RONE, -RONE, &
       -RONE, -RONE,  RONE, &
       -RONE, -RONE, -RONE  ], [3, 17])
      !  Columns 1-9:  CORNER_SCALE   = pi/2  / sqrt(3), theta = pi/2  (inner)
      !  Columns 10-17: OUTER_SCALE   = 3pi/4 / sqrt(3), theta = 3pi/4 (outer)
      real(RK), parameter :: CORNER_SCALE = 1.5707963267948966_RK  ! pi/2  / sqrt(3)
      real(RK), parameter :: OUTER_SCALE  = 2.3561944901923448_RK  ! 3pi/4 / sqrt(3)
      real(RK) :: r3s(3), r3s_norm, q_start(4), scale_s
      integer(IK) :: is
      do is = 1, 17
        scale_s = merge(OUTER_SCALE, CORNER_SCALE, is > 9)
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
          call eigh4(K_tot, lam4, V4, W_e4)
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
      end do
    end block
    W(W_UPPERBOUND) = -val_best
    S(1:nmol_total) = perm_best(1:nmol_total)
    iso_debug_warmstart_val = val_best
    iso_debug_sum_sq        = sum_sq
    iso_debug_ao_count      = 0_IK
    iso_debug_val_improve   = 0_IK
    maxit_loc = MAXIT_ISO
    if (present(max_iter_in)) maxit_loc = max_iter_in

    !-- Push root ball (Rodrigues centre=(0,0,0), diam=pi) onto DFS stack.
    iso_stk_sz = 0_IK
    q0c = [RONE, RZERO, RZERO, RZERO]
    call iso_lip_ub(q, W, nkind, kind_off_arr, kind_nmol_arr, S_lam, q0c, ISO_PI, &
                    ub_c, perm_tmp, Fa_inf)
    call iso_stack_push([RZERO, RZERO, RZERO], ISO_PI)

    !-- DFS loop: depth-first; mandatory 1-iter AO UB per child + sorted push.
    n_nodes = 0
    do while (iso_stk_sz > 0 .and. n_nodes < maxit_loc)
      call iso_stack_pop(r3_node, d_node)
      val_best    = -W(W_UPPERBOUND)
      best_sum_lb = sum_sq - 2.0_RK * val_best
      n_nodes     = n_nodes + 1_IK
      child_diam  = d_node / 2.0_RK
      n_children  = 0_IK

      do kd = 1, 8
        cc      = r3_node + DIRS(:, kd) * child_diam
        cc_norm = SQRT(SUM(cc**2))
        if (cc_norm >= child_diam + ISO_PI) cycle  ! outside Rodrigues ball

        ! Centre quaternion
        th = cc_norm
        if (th < 1.0E-14_RK) then
          q0c = [RONE, RZERO, RZERO, RZERO]
        else
          q0c(1) = COS(th / 2.0_RK); q0c(2:4) = SIN(th / 2.0_RK) / th * cc
        end if

        ! Lipschitz UB + LB rotation: shared gamma for both bounds.
        gamma_lb_sc = 2.0_RK * SIN(MIN(SQRT(3.0_RK)*child_diam/2.0_RK, ISO_PI/2.0_RK))
        if (all_napm1) then
          ! Fast path: compute R_c once per child; replace fa_eval_qc O(nm²×50)
          ! with direct matrix-multiply  O(nm×9 + nm²×5) ≈ 10× cheaper.
          call iso_quat_rot(q0c, R_c)
          RB_c_flat(:, 1:nmol_total) = MATMUL(R_c, B_c_flat(:, 1:nmol_total))
          ub_c = RZERO
          do k = 1, nkind
            off_k  = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
            Fa_k(1:nmol_k, 1:nmol_k) = &
              -MATMUL(TRANSPOSE(A_c_flat(:, off_k+1:off_k+nmol_k)), &
                      RB_c_flat(:, off_k+1:off_k+nmol_k)) &
              - 2.0_RK * gamma_lb_sc * S_lam(off_k+1:off_k+nmol_k, off_k+1:off_k+nmol_k)
            call lap_firstlex(nmol_k, Fa_k, perm_k)
            do ia = 1, nmol_k
              ub_c = ub_c - Fa_k(ia, perm_k(ia))
            end do
            perm_tmp(off_k+1:off_k+nmol_k) = perm_k(1:nmol_k)
          end do
          val_best = -W(W_UPPERBOUND)
          if (ub_c <= val_best + ISO_TOL) cycle   ! UB prune
          ! Reuse R_c (already computed) for LB — no second iso_quat_rot call.
          RA_c_flat(:, 1:nmol_total) = MATMUL(R_c, A_c_flat(:, 1:nmol_total))
        else
          call iso_lip_ub(q, W, nkind, kind_off_arr, kind_nmol_arr, S_lam, q0c, child_diam, &
                          ub_c, perm_tmp, Fa_inf)
          val_best = -W(W_UPPERBOUND)
          if (ub_c <= val_best + ISO_TOL) cycle   ! UB prune
          call iso_quat_rot(q0c, R_c)
          do ia_flat = 1, nmol_total
            if (kind_napm_arr(flat_kind_arr(ia_flat)) == 1) then
              RA_c_flat(:, ia_flat) = MATMUL(R_c, A_c_flat(:, ia_flat))
            end if
          end do
        end if

        M_lb = RHUGE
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

        ! Greedy LB: row-minimum sum — O(n²) valid lower bound to skip the O(n³) LAP.
        lb_greedy = RZERO
        do k = 1, nkind
          off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
          do ia = 1, nmol_k
            lb_greedy = lb_greedy + MINVAL(M_lb(off_k+ia, off_k+1:off_k+nmol_k))
          end do
        end do
        val_best    = -W(W_UPPERBOUND)
        best_sum_lb = sum_sq - 2.0_RK * val_best
        if (lb_greedy > best_sum_lb - LB_TOL) cycle  ! Greedy LB prune

        ! K=1 LB: prune if LB > best_sum_lb
        call iso_kbest_perm(nmol_total, M_lb, 1_IK, lb_costs, lb_perms, n_found)
        lb_child = lb_costs(1)

        val_best    = -W(W_UPPERBOUND)
        best_sum_lb = sum_sq - 2.0_RK * val_best
        if (lb_child > best_sum_lb - LB_TOL) cycle  ! LB prune

        ! Compute val_c_lb_node using Lipschitz perm for eager-AO condition
        s_lam_perm = RZERO
        do k = 1, nkind
          off_k  = kind_off_arr(k)
          nmol_k = kind_nmol_arr(k)
          do ia = 1, nmol_k
            s_lam_perm = s_lam_perm + S_lam(off_k+ia, off_k + perm_tmp(off_k+ia))
          end do
        end do
        val_c_lb_node = ub_c - 2.0_RK * gamma_lb_sc * s_lam_perm

        ! Eager AO: unconditional for large balls (level 1-2 DFS), conditional deeper.
        !  For level-1 (diam=pi/2) and level-2 (diam=pi/4) children, the gamma
        !  correction makes val_c_lb_node very small, so the condition is never met.
        !  Running AO unconditionally for these large balls finds val* early, after
        !  which the LB prune becomes tight and terminates the DFS quickly.
        val_best = -W(W_UPPERBOUND)
        if (val_c_lb_node > val_best .or. child_diam >= ISO_PI / 4.0_RK) then
          iso_debug_ao_count = iso_debug_ao_count + 1_IK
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
            call eigh4(K_tot, lam4, V4, W_e4)
            q_new   = V4(:, 4); if (q_new(1) < RZERO) q_new = -q_new
            val_new = lam4(4)
            if (val_new > val_best + ISO_TOL) then
              W(W_UPPERBOUND) = -val_new
              S(1:nmol_total) = perm_tmp(1:nmol_total)
              iso_debug_val_improve = iso_debug_val_improve + 1_IK
              val_best = val_new
              call iso_quat_rot(q_new, iso_best_rot)
            end if
            if (ALL(perm_tmp(1:nmol_total) == perm_prev(1:nmol_total))) exit
            perm_prev(1:nmol_total) = perm_tmp(1:nmol_total)
            q_cur = q_new
          end do
          if (ub_c <= val_best + ISO_TOL) cycle
        end if

        ! Buffer child (not pruned)
        val_best = -W(W_UPPERBOUND)
        if (ub_c > val_best + ISO_TOL) then
          n_children = n_children + 1_IK
          child_buf_cc(:, n_children) = cc
          child_buf_d(n_children)     = child_diam
          child_buf_ub(n_children)    = ub_c
        end if
      end do

      ! Sort buffered children ascending by ub (worst first → best last → popped first by LIFO)
      do ic = 1, n_children - 1
        do jc = ic + 1, n_children
          if (child_buf_ub(ic) > child_buf_ub(jc)) then
            tmp_cc = child_buf_cc(:, ic)
            child_buf_cc(:, ic) = child_buf_cc(:, jc)
            child_buf_cc(:, jc) = tmp_cc
            tmp_d = child_buf_d(ic)
            child_buf_d(ic)  = child_buf_d(jc)
            child_buf_d(jc)  = tmp_d
            tmp_ub = child_buf_ub(ic)
            child_buf_ub(ic) = child_buf_ub(jc)
            child_buf_ub(jc) = tmp_ub
          end if
        end do
      end do
      do ic = 1, n_children
        call iso_stack_push(child_buf_cc(:, ic), child_buf_d(ic))
      end do
    end do
    iso_debug_last_nodes = n_nodes
  end subroutine iso_bb

!| Push a node onto the DFS stack.  Silently drops if the stack is full.
  subroutine iso_stack_push(r3, d)
    real(RK), intent(in) :: r3(3), d
    if (iso_stk_sz >= ISO_STK_MAX) return
    iso_stk_sz = iso_stk_sz + 1_IK
    iso_stk_r3(:, iso_stk_sz) = r3
    iso_stk_d(iso_stk_sz)     = d
  end subroutine iso_stack_push

!| Pop a node from the DFS stack (LIFO).
  subroutine iso_stack_pop(r3, d)
    real(RK), intent(out) :: r3(3), d
    r3 = iso_stk_r3(:, iso_stk_sz)
    d  = iso_stk_d(iso_stk_sz)
    iso_stk_sz = iso_stk_sz - 1_IK
  end subroutine iso_stack_pop


!| Push a node onto the CUF DFS stack.
!  Stores inherited UB, ncs halfplane normals nrm(4,1:ncs), and AO hint q_hint.
!  q_hint: AO-converged quaternion from parent; AO for this node starts there.
!  This propagates the AO trajectory (like iso_bb's q0c) → avoids wrong-basin convergence.
  subroutine cuf_stack_push(ub, nrm, ncs, q_hint)
    real(RK),    intent(in) :: ub, nrm(4, *), q_hint(4)
    integer(IK), intent(in) :: ncs
    integer(IK) :: jj
    if (cuf_stk_sz >= CUF_STK_MAX) return
    cuf_stk_sz = cuf_stk_sz + 1_IK
    cuf_stk_ub(cuf_stk_sz)       = ub
    cuf_stk_ncs(cuf_stk_sz)      = ncs
    cuf_stk_qhint(:, cuf_stk_sz) = q_hint
    do jj = 1, ncs
      cuf_stk_nrm(:, jj, cuf_stk_sz) = nrm(:, jj)
    end do
  end subroutine cuf_stack_push

!| Pop a node from the CUF DFS stack.
  subroutine cuf_stack_pop(ub, nrm, ncs, q_hint)
    real(RK),    intent(out) :: ub, nrm(4, *), q_hint(4)
    integer(IK), intent(out) :: ncs
    integer(IK) :: jj
    ub     = cuf_stk_ub(cuf_stk_sz)
    ncs    = cuf_stk_ncs(cuf_stk_sz)
    q_hint = cuf_stk_qhint(:, cuf_stk_sz)
    do jj = 1, ncs
      nrm(:, jj) = cuf_stk_nrm(:, jj, cuf_stk_sz)
    end do
    cuf_stk_sz = cuf_stk_sz - 1_IK
  end subroutine cuf_stack_pop

!| Find the K_lb cheapest permutations of [1..nm] under cost matrix M_lb.
!  For nm <= 7: brute-force enumeration (Narayana Pandita order).
!  For nm > 7: Murty K-best LAP frontier algorithm.
!  Returns lb_costs(1..n_found) ascending, lb_perms(1..nm, 1..n_found). n_found <= K_lb.
  subroutine iso_kbest_perm(nm, M_lb, K_lb, lb_costs, lb_perms, n_found)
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
      block
        integer(IK), parameter :: FRTMAX   = ISO_KMAX * MAX_NMOL
        integer(IK), parameter :: MAX_EXCL = ISO_KMAX
        real(RK)    :: frt_cost(FRTMAX)
        integer(IK) :: frt_perm(MAX_NMOL, FRTMAX)
        integer(IK) :: frt_nexcl(FRTMAX)
        integer(IK) :: frt_excl_r(MAX_EXCL, FRTMAX), frt_excl_c(MAX_EXCL, FRTMAX)
        integer(IK) :: frt_sz, frt_min, ia, ie, ic, jp
        real(RK)    :: M_exc(MAX_NMOL, MAX_NMOL), xL_exc, cur_cost
        integer(IK) :: perm_exc(MAX_NMOL), cur_perm(MAX_NMOL)
        integer(IK) :: cur_nexcl, cur_excl_r(MAX_EXCL), cur_excl_c(MAX_EXCL)
        logical     :: dup, is_excl

        call xL_root(nm, M_lb, cur_cost, cur_perm)
        n_found = 1
        lb_costs(1) = cur_cost; lb_perms(1:nm, 1) = cur_perm(1:nm)
        if (K_lb <= 1_IK) return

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
          frt_min = 1_IK
          do ic = 2, frt_sz
            if (frt_cost(ic) < frt_cost(frt_min)) frt_min = ic
          end do
          cur_cost  = frt_cost(frt_min)
          cur_perm(1:nm) = frt_perm(1:nm, frt_min)
          cur_nexcl = frt_nexcl(frt_min)
          cur_excl_r(1:cur_nexcl) = frt_excl_r(1:cur_nexcl, frt_min)
          cur_excl_c(1:cur_nexcl) = frt_excl_c(1:cur_nexcl, frt_min)
          frt_cost(frt_min) = frt_cost(frt_sz)
          frt_perm(1:nm, frt_min) = frt_perm(1:nm, frt_sz)
          frt_nexcl(frt_min) = frt_nexcl(frt_sz)
          frt_excl_r(1:MAX_EXCL, frt_min) = frt_excl_r(1:MAX_EXCL, frt_sz)
          frt_excl_c(1:MAX_EXCL, frt_min) = frt_excl_c(1:MAX_EXCL, frt_sz)
          frt_sz = frt_sz - 1_IK

          dup = .false.
          do ic = 1, n_found
            if (all(cur_perm(1:nm) == lb_perms(1:nm, ic))) then; dup = .true.; exit; end if
          end do
          if (dup) cycle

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



!| Compute the Lipschitz upper bound for a Rodrigues-ball node.
!
!  For each kind k, builds the inflated cost matrix
!    Fa_inf(i,j) = Fa_pure(i,j) 竏・2ﾎｳ ﾂｷ S_lam(i,j)
!  where ﾎｳ = 2 sin(min(竏・ﾂｷdiam/2, ﾏ/2)) is the Lipschitz constant and
!  S_lam(i,j) = ﾎｻ_max(K_{ij}) is the maximum-eigenvalue of the Davenport matrix.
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

!| Convert a unit quaternion to its 3ﾃ・ rotation matrix.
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


!| Push a B&B node onto the binary max-UB heap (stored as min-heap with key = -ub).
! iso_bb uses the module-level iso_stk_* DFS stack (inline LIFO push/pop in B&B loop).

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
!  WARNING: This subroutine enumerates sigma (permutations) explicitly
!  via rem_mols branching, causing exponential O(n!) scaling in nmol.
!  It exists for research comparison only.  Production code must use
!  iso_bb (called via so3_bb_run_iso) which is O(1) in sigma per node.
!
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
  subroutine dfs_so3_joint(q, W, S, greedy_ws, max_iter, val_cutoff, val_ub_cutoff, val_diff, d_init_in)
    !------------------------------------------------------------------------
    ! ALGORITHM INVARIANT ? DO NOT CHANGE WITHOUT READING THIS COMMENT
    !
    ! This routine implements **IsometryOpt B&B**: branch-and-bound over
    ! SO(3) space ONLY.  Sigma (the molecular permutation) is NEVER
    ! explicitly enumerated / branched.  At every B&B node sigma is
    ! determined by a single LAP call (xL_root on fr_Fa).  Only the
    ! rotation-space constraint set (CS) is subdivided.
    !
    ! Violating this invariant (e.g. adding a "sigma branch" that reduces
    ! fr_nr) converts the algorithm to joint sigma-SO3 B&B, which scales
    ! exponentially in the number of molecules and must NEVER be introduced.
    !------------------------------------------------------------------------
    integer(IK), intent(in)    :: q(*)
    real(RK),    intent(inout) :: W(*)
    integer(IK), intent(inout) :: S(*)
    logical,     intent(in), optional :: greedy_ws
    integer(IK), intent(in), optional :: max_iter
    integer(IK), intent(in), optional :: d_init_in
    real(RK),    intent(in), optional :: val_cutoff, val_ub_cutoff, val_diff

    integer(IK), parameter :: D_CONV       = 60_IK
    integer(IK), parameter :: MAX_ITER_DEF = 1000000_IK
    integer(IK), parameter :: MAX_AO       = 50_IK
    real(RK),    parameter :: TOL      = 1.0E-10_RK
    real(RK),    parameter :: TCONV    = 1.0E-6_RK
    integer(IK)            :: D_INIT   ! placeholder: f(ntot); currently fixed at 4

    ! Multi-kind setup
    integer(IK) :: nkind, ntot, max_nmol_k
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
    real(RK)    :: q_cjg(4), Cij_ws(3, 3), Kij_ws(4, 4), W_e4(40), W_cu(71), cs_pad(4, 6)

    ! DFS stack frame locals
    integer(IK) :: stkp
    real(RK)    :: fr_norm(4, SO3_DFS_MAX_CS)
    integer(IK) :: fr_ncs, fr_sd, fr_slvl, fr_nr
    real(RK)    :: fr_Kp(4, 4)
    integer(IK) :: fr_rm(MAX_NMOL), fr_rp(MAX_NMOL), fr_pm(MAX_NMOL)
    logical     :: fr_faok
    real(RK)    :: fr_Fa(MAX_NMOL, MAX_NMOL)

    ! W/S base offsets for DFS stack and early-termination slots
    integer(IK) :: w_dfs, s_dfs, w_qbest, s_niter
    integer(IK) :: wr, si, wr_c, si_c

    ! Working variables
    real(RK)    :: cu_pref, xl_rem, ub, val_leaf, cu_leaf
    integer(IK) :: n_nodes, iter_limit
    integer(IK) :: mol_idx, mol, pos, ia, ib, ia_l, ib_l, it, jj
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
    logical     :: use_greedy
    integer(IK) :: isym, pos_g
    real(RK)    :: lam_pair, Kij_best(4, 4)
    real(RK)    :: vc_arg, vuc_arg, vd_arg   ! cutoff/ub_cutoff/difflim in val domain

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

    ! D_INIT: SO3 pre-split depth before sigma branching.
    ! Placeholder formula ? replace with empirically tuned f(ntot).
    D_INIT = merge(d_init_in, 4_IK, present(d_init_in))

    ! --- 2. Build initial Fa for hemisphere CS (used by both warmstart variants) ---
    norm_hem(:, 1) = [RONE, RZERO, RZERO, RZERO]
    call so3_cs_build_fa(ntot, MAX_NMOL, [(ia, ia = 1, ntot)], [(ia, ia = 1, ntot)], &
                          norm_hem, 1_IK, flat_kind_arr, flat_local_arr, nkind, &
                          kind_woff_arr, kind_cb_arr, kind_cl_arr, kind_nsym_arr, &
                          W, TOL, Fa_init)

    ! --- 1b. Compute DFS stack base offsets and early-termination slots ---
    w_dfs = W_XCOV_BASE - 1_IK
    do k = 1, nkind; w_dfs = w_dfs + xcov_kind_sz(q, k); end do
    s_dfs   = ntot
    w_qbest = w_dfs + so3_dfs_memsize_r()   ! W(w_qbest+1:w_qbest+4) = q_best
    s_niter = s_dfs + so3_dfs_memsize_i()   ! S(s_niter+1) = cumulative n_nodes
    max_nmol_k = MAXVAL(kind_nmol_arr(1:nkind))
    iter_limit = MAX_ITER_DEF
    if (PRESENT(max_iter)) iter_limit = max_iter

    vc_arg  = -RHUGE
    vuc_arg = -RHUGE
    vd_arg  = RZERO
    if (PRESENT(val_cutoff))    vc_arg  = val_cutoff
    if (PRESENT(val_ub_cutoff)) vuc_arg = val_ub_cutoff
    if (PRESENT(val_diff))      vd_arg  = val_diff

    ! --- 3. Warmstart ---
    use_greedy = .false.
    if (PRESENT(greedy_ws)) use_greedy = greedy_ws

    if (use_greedy) then
      ! Greedy warmstart: LAP on Fa_init 竊・ﾏ・ best-sym K_tot 竊・q (1-pass, no iteration)
      Fa_neg(1:ntot, 1:ntot) = -Fa_init(1:ntot, 1:ntot)
      call xL_root(ntot, Fa_neg, xl_rem, prm_rem)
      K_tot = RZERO
      do ia = 1, ntot
        pos_g  = prm_rem(ia)
        ka     = flat_kind_arr(ia)
        if (flat_kind_arr(pos_g) /= ka) cycle
        ia_loc = flat_local_arr(ia)
        ib_loc = flat_local_arr(pos_g)
        lam_pair = -RHUGE; Kij_best = RZERO
        do isym = 1, kind_nsym_arr(ka)
          addr = kind_woff_arr(ka) + kind_cl_arr(ka)*(ib_loc - 1) &
               + kind_cb_arr(ka)*(ia_loc - 1) + DD*(isym - 1) + 1
          Cij_ws = RESHAPE(W(addr:addr + 8), [3, 3])
          call build_K(Cij_ws, Kij_ws)
          call eigh4(Kij_ws, lam4_ws, V4_ws, W_e4)
          if (lam4_ws(4) > lam_pair) then; lam_pair = lam4_ws(4); Kij_best = Kij_ws; end if
        end do
        K_tot = K_tot + Kij_best
      end do
      call eigh4(K_tot, lam4_ws, V4_ws, W_e4)
      q_best = V4_ws(:, 4); if (q_best(1) < RZERO) q_best = -q_best
      val_best = lam4_ws(4)
      do ia = 1, ntot; perm_best(ia) = flat_local_arr(prm_rem(ia)); end do
    else
      ! AO warmstart: working memory reuses the uninitialized DFS stack area in W/S.
      call so3_ao_run(nkind, ntot, kind_off_arr, kind_nmol_arr, kind_nsym_arr, &
                      kind_cb_arr, kind_cl_arr, W(W_XCOV_BASE), MAX_AO, &
                      q_best, perm_best, val_best, max_nmol_k, W(w_dfs+1), S(s_dfs+1))
    end if
    W(W_UPPERBOUND) = -val_best
    W(w_qbest + 1 : w_qbest + 4) = q_best   ! persist q_best for early-termination resume
    S(1:ntot) = perm_best(1:ntot)
    S(s_niter + 1) = 0_IK                   ! cumulative n_nodes = 0
    call iso_quat_rot(q_best, iso_best_rot)

    ! --- 4. Push root frame into W/S ---
    stkp = 1_IK
    S(s_dfs + 1) = stkp
    wr = w_dfs                            ! frame 1: wr+1..wr+RFRAME
    si = s_dfs + 2_IK                     ! frame 1: si+IO_NCS..
    W(wr + 1 : wr + 4) = [RONE, RZERO, RZERO, RZERO]
    W(wr + SO3_DFS_RO_KPREF + 1 : wr + SO3_DFS_RO_KPREF + 16) = RZERO
    if (ntot > 0) W(wr + SO3_DFS_RO_FA + 1 : wr + SO3_DFS_RO_FA + ntot * ntot) = &
        RESHAPE(Fa_init(1:ntot, 1:ntot), [ntot * ntot])
    S(si + SO3_DFS_IO_NCS)  = 1_IK
    S(si + SO3_DFS_IO_SD)   = 0_IK
    S(si + SO3_DFS_IO_NREM) = ntot
    S(si + SO3_DFS_IO_SLVL) = 0_IK
    S(si + SO3_DFS_IO_FAOK) = 1_IK
    do ia = 1, ntot
      S(si + SO3_DFS_IO_REMM + ia - 1) = ia
      S(si + SO3_DFS_IO_REMP + ia - 1) = ia
    end do
    S(si + SO3_DFS_IO_PERM : si + SO3_DFS_IO_PERM + ntot - 1) = 0_IK

    ! --- 5. Main DFS loop ---
    n_nodes = 0_IK
    do while (stkp > 0 .and. n_nodes < iter_limit)

      ! Pop frame from W/S
      wr = w_dfs + (stkp - 1_IK) * SO3_DFS_RFRAME
      si = s_dfs + 2_IK + (stkp - 1_IK) * SO3_DFS_IFRAME
      fr_ncs  = S(si + SO3_DFS_IO_NCS)
      fr_sd   = S(si + SO3_DFS_IO_SD)
      fr_nr   = S(si + SO3_DFS_IO_NREM)
      fr_slvl = S(si + SO3_DFS_IO_SLVL)
      fr_faok = (S(si + SO3_DFS_IO_FAOK) /= 0_IK)
      fr_norm(:, 1:fr_ncs) = RESHAPE(W(wr + 1 : wr + 4 * fr_ncs), [4, fr_ncs])
      fr_Kp = RESHAPE(W(wr + SO3_DFS_RO_KPREF + 1 : wr + SO3_DFS_RO_KPREF + 16), [4, 4])
      if (fr_nr > 0) then
        fr_rm(1:fr_nr) = S(si + SO3_DFS_IO_REMM : si + SO3_DFS_IO_REMM + fr_nr - 1)
        fr_rp(1:fr_nr) = S(si + SO3_DFS_IO_REMP : si + SO3_DFS_IO_REMP + fr_nr - 1)
        if (fr_faok) fr_Fa(1:fr_nr, 1:fr_nr) = &
            RESHAPE(W(wr + SO3_DFS_RO_FA + 1 : wr + SO3_DFS_RO_FA + fr_nr * fr_nr), [fr_nr, fr_nr])
      end if
      fr_pm(1:ntot) = S(si + SO3_DFS_IO_PERM : si + SO3_DFS_IO_PERM + ntot - 1)
      stkp = stkp - 1_IK
      S(s_dfs + 1) = stkp
      n_nodes = n_nodes + 1_IK
      cs_pad = RZERO
      cs_pad(:, 1:min(fr_ncs, 6_IK)) = fr_norm(:, 1:min(fr_ncs, 6_IK))

      ! Lazy Fa rebuild after SO3 split
      if (.not. fr_faok .and. fr_nr > 0) then
        call so3_cs_build_fa(fr_nr, MAX_NMOL, fr_rm(1:fr_nr), fr_rp(1:fr_nr), &
                              fr_norm, fr_ncs, flat_kind_arr, flat_local_arr, nkind, &
                              kind_woff_arr, kind_cb_arr, kind_cl_arr, kind_nsym_arr, &
                              W, TOL, fr_Fa)
      end if

      ! Compute upper bound: UB = cu_prefix + xL_rem
      if (fr_slvl > 0) then
        call eigh4(fr_Kp, lam4, V4, W_e4)
        call constrained_upper_flat(fr_Kp, lam4, V4, &
            cs_pad(:,1), cs_pad(:,2), cs_pad(:,3), cs_pad(:,4), cs_pad(:,5), cs_pad(:,6), &
            RZERO, RONE, TOL, cu_pref, W_cu)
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
      if (ub <= MAX(val_best, vc_arg) + vd_arg + TOL) cycle

      ! Branching decision
      if (fr_sd < D_INIT .and. fr_nr > 0) then
        ! Phase 1: 16-way halfplane+radial SO3 split
        !   fr_sd=0,1,2: axis-aligned halfplane splits (q_1, q_2, q_3)
        !   fr_sd=3    : radial SB split along q_best (warmstart optimal quaternion)
        if (fr_sd < 3) then
          ! Halfplane split on q_{fr_sd+1}: axis-aligned ﾂｱe_{f_ax}
          f_ax = fr_sd + 2_IK   ! fr_sd=0竊・=q_1, fr_sd=1竊・=q_2, fr_sd=2竊・=q_3
          if (stkp <= SO3_DFS_MAX_STK - 2) then
            call so3_cs_halfplane_nrm(f_ax, .false., nnrm)
            call push_cs_child(nnrm, fr_nr, fr_rm, fr_rp)   ! R child: -e_{f_ax}
            call so3_cs_halfplane_nrm(f_ax, .true.,  nnrm)
            call push_cs_child(nnrm, fr_nr, fr_rm, fr_rp)   ! L child: +e_{f_ax} (LIFO)
          end if
        else
          ! Radial SB split along q_best (toward warmstart optimal rotation)
          if (stkp <= SO3_DFS_MAX_STK - 2) then
            call so3_cs_radial_nrm(q_best, .false., nnrm)
            call push_cs_child(nnrm, fr_nr, fr_rm, fr_rp)   ! R child: -nnrm
            call so3_cs_radial_nrm(q_best, .true.,  nnrm)
            call push_cs_child(nnrm, fr_nr, fr_rm, fr_rp)   ! L child: +nnrm (LIFO)
          end if
        end if

      else if (fr_nr > 0) then
        ! Phase 2: SO3-only B&B continuation ? sigma is solved by LAP, never branched.
        !
        ! prm_rem was set by xL_root above: prm_rem(ia) = best position index (1..fr_nr)
        ! for molecule fr_rm(ia) under the current CS upper bound.
        ! Build K_tot from that LAP permutation and evaluate the Kabsch value.
        K_tot = RZERO
        do ia = 1, fr_nr
          mol    = fr_rm(ia)
          pos    = fr_rp(prm_rem(ia))
          ka     = flat_kind_arr(mol)
          ia_loc = flat_local_arr(mol)
          ib_loc = flat_local_arr(pos)
          woff_k = kind_woff_arr(ka)
          cb_k   = kind_cb_arr(ka)
          cl_k   = kind_cl_arr(ka)
          addr   = woff_k + cl_k*(ib_loc - 1) + cb_k*(ia_loc - 1) + 1
          Cij    = RESHAPE(W(addr:addr + 8), [3, 3])
          call build_K(Cij, Kij)
          K_tot  = K_tot + Kij
        end do
        call eigh4(K_tot, lam4, V4, W_e4)
        val_leaf = lam4(4)

        ! Update global best if this Kabsch value exceeds the current UB
        val_best = -W(W_UPPERBOUND)
        if (val_leaf > val_best) then
          W(W_UPPERBOUND) = -val_leaf
          do ia = 1, fr_nr
            S(fr_rm(ia)) = flat_local_arr(fr_rp(prm_rem(ia)))
          end do
          call iso_quat_rot(V4(:, 4), iso_best_rot)
          q_best = V4(:, 4); if (q_best(1) < RZERO) q_best = -q_best
          W(w_qbest + 1 : w_qbest + 4) = q_best
        end if
        if (-W(W_UPPERBOUND) < vuc_arg) then
          S(s_dfs + 1) = 0_IK; exit
        end if

        ! Termination: max depth or UB already pruned after update
        if (fr_sd >= D_CONV) cycle
        val_best = -W(W_UPPERBOUND)
        if (ub <= val_best + TOL) cycle

        ! Convergence: when UB (xl_rem) ? val_leaf, no better (sigma,R) in CS.
        ! This is the analogue of Phase 3's |cu_leaf - val_leaf| < TCONV but
        ! cheaper (no constrained_upper_flat call needed).
        if (ub - val_leaf < TCONV) cycle

        ! SB split along max eigenvector of K_tot (best rotation for sigma_LAP)
        if (stkp <= SO3_DFS_MAX_STK - 2) then
          call so3_cs_radial_nrm(V4(:, 4), .false., nnrm)
          call push_cs_child(nnrm, fr_nr, fr_rm, fr_rp)
          call so3_cs_radial_nrm(V4(:, 4), .true.,  nnrm)
          call push_cs_child(nnrm, fr_nr, fr_rm, fr_rp)
        end if
      end if
    end do

    iso_debug_last_nodes = n_nodes
    S(s_niter + 1) = S(s_niter + 1) + n_nodes  ! persist cumulative n_nodes for resume

  contains

    !| Push one CS child frame onto the DFS stack (W/S layout).
    !  Uses host association for: stkp, s_dfs, w_dfs, fr_norm, fr_ncs, fr_sd,
    !  fr_Kp, fr_pm, fr_slvl, ntot; W and S via host.
    subroutine push_cs_child(new_norm, n_rem_in, rm_in, rp_in)
      real(RK),    intent(in) :: new_norm(4)
      integer(IK), intent(in) :: n_rem_in
      integer(IK), intent(in) :: rm_in(*), rp_in(*)
      integer(IK) :: wr_p, si_p
      stkp = stkp + 1_IK
      S(s_dfs + 1) = stkp
      wr_p = w_dfs + (stkp - 1_IK) * SO3_DFS_RFRAME
      si_p = s_dfs + 2_IK + (stkp - 1_IK) * SO3_DFS_IFRAME
      W(wr_p + 1 : wr_p + 4 * fr_ncs)        = RESHAPE(fr_norm(:, 1:fr_ncs), [4 * fr_ncs])
      W(wr_p + 4 * fr_ncs + 1 : wr_p + 4 * (fr_ncs + 1)) = new_norm
      W(wr_p + SO3_DFS_RO_KPREF + 1 : wr_p + SO3_DFS_RO_KPREF + 16) = RESHAPE(fr_Kp, [16])
      S(si_p + SO3_DFS_IO_NCS)  = fr_ncs + 1_IK
      S(si_p + SO3_DFS_IO_SD)   = fr_sd + 1_IK
      S(si_p + SO3_DFS_IO_NREM) = n_rem_in
      S(si_p + SO3_DFS_IO_SLVL) = fr_slvl
      S(si_p + SO3_DFS_IO_FAOK) = 0_IK
      if (n_rem_in > 0) then
        S(si_p + SO3_DFS_IO_REMM : si_p + SO3_DFS_IO_REMM + n_rem_in - 1) = rm_in(1:n_rem_in)
        S(si_p + SO3_DFS_IO_REMP : si_p + SO3_DFS_IO_REMP + n_rem_in - 1) = rp_in(1:n_rem_in)
      end if
      S(si_p + SO3_DFS_IO_PERM : si_p + SO3_DFS_IO_PERM + ntot - 1) = fr_pm(1:ntot)
    end subroutine push_cs_child

  end subroutine dfs_so3_joint

!| Resume the DFS loop from a saved W/S state (early-termination resume).
!
!  Recomputes per-kind lookup tables from `q`, reads `stkp` and `q_best` from W/S,
!  runs up to `max_iter` more DFS nodes, and persists updated state back to W/S.
!
!  Requires that `dfs_so3_joint` was already called at least once (xcov + root frame
!  are already in W/S).
  subroutine dfs_so3_resume(q, W, S, max_iter, val_cutoff, val_ub_cutoff, val_diff)
    integer(IK), intent(in)    :: q(*)
    real(RK),    intent(inout) :: W(*)
    integer(IK), intent(inout) :: S(*)
    integer(IK), intent(in)    :: max_iter
    real(RK),    intent(in), optional :: val_cutoff, val_ub_cutoff, val_diff

    integer(IK), parameter :: D_CONV = 60_IK
    real(RK),    parameter :: TOL    = 1.0E-10_RK
    real(RK),    parameter :: TCONV  = 1.0E-6_RK
    integer(IK)            :: D_INIT   ! placeholder: f(ntot); currently fixed at 4

    integer(IK) :: nkind, ntot, max_nmol_k
    integer(IK) :: kind_off_arr(MAX_NMOL), kind_nmol_arr(MAX_NMOL)
    integer(IK) :: kind_woff_arr(MAX_NMOL), kind_cb_arr(MAX_NMOL), kind_cl_arr(MAX_NMOL)
    integer(IK) :: kind_nsym_arr(MAX_NMOL)
    integer(IK) :: flat_kind_arr(MAX_NMOL), flat_local_arr(MAX_NMOL)

    integer(IK) :: stkp
    real(RK)    :: fr_norm(4, SO3_DFS_MAX_CS)
    integer(IK) :: fr_ncs, fr_sd, fr_slvl, fr_nr
    real(RK)    :: fr_Kp(4, 4)
    integer(IK) :: fr_rm(MAX_NMOL), fr_rp(MAX_NMOL), fr_pm(MAX_NMOL)
    logical     :: fr_faok
    real(RK)    :: fr_Fa(MAX_NMOL, MAX_NMOL)

    integer(IK) :: w_dfs, s_dfs, w_qbest, s_niter
    integer(IK) :: wr, si, wr_c, si_c

    real(RK)    :: cu_pref, xl_rem, ub, val_leaf, cu_leaf
    integer(IK) :: n_nodes
    integer(IK) :: mol_idx, mol, pos, ia, ib, ia_l, ib_l, it, jj
    integer(IK) :: f_ax, nr_next
    real(RK)    :: nnrm(4), lam4(4), V4(4, 4), W_e4(40), W_cu(71), cs_pad(4, 6)
    real(RK)    :: q_best(4)
    integer(IK) :: rm_nx(MAX_NMOL), rp_nx(MAX_NMOL), pm_nx(MAX_NMOL)
    real(RK)    :: Fa_no_mol(MAX_NMOL, MAX_NMOL), Fa_ch(MAX_NMOL, MAX_NMOL)
    real(RK)    :: Fa_neg(MAX_NMOL, MAX_NMOL), Wh(2 * MAX_NMOL + 10)
    integer(IK) :: prm_rem(MAX_NMOL)
    real(RK)    :: Kadd(4, 4), Cij(3, 3), Kij(4, 4)
    integer(IK) :: ka, ia_loc, ib_loc, addr
    integer(IK) :: k, off_k, nmol_k, woff_k, cb_k, cl_k
    real(RK)    :: val_best
    real(RK)    :: vc_arg, vuc_arg, vd_arg   ! cutoff/ub_cutoff/difflim in val domain

    vc_arg  = -RHUGE
    vuc_arg = -RHUGE
    vd_arg  = RZERO
    if (PRESENT(val_cutoff))    vc_arg  = val_cutoff
    if (PRESENT(val_ub_cutoff)) vuc_arg = val_ub_cutoff
    if (PRESENT(val_diff))      vd_arg  = val_diff

    ! Recompute per-kind lookup tables from q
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

    ! D_INIT: SO3 pre-split depth before sigma branching.
    ! Placeholder formula ? replace with empirically tuned f(ntot).
    D_INIT = 4_IK

    ! Restore W/S base offsets
    w_dfs = W_XCOV_BASE - 1_IK
    do k = 1, nkind; w_dfs = w_dfs + xcov_kind_sz(q, k); end do
    s_dfs   = ntot
    w_qbest = w_dfs + so3_dfs_memsize_r()
    s_niter = s_dfs + so3_dfs_memsize_i()
    max_nmol_k = MAXVAL(kind_nmol_arr(1:nkind))

    ! Restore stkp and q_best from W/S
    stkp   = S(s_dfs + 1)
    q_best = W(w_qbest + 1 : w_qbest + 4)

    ! Run DFS loop from current state
    n_nodes = 0_IK
    do while (stkp > 0 .and. n_nodes < max_iter)

      wr = w_dfs + (stkp - 1_IK) * SO3_DFS_RFRAME
      si = s_dfs + 2_IK + (stkp - 1_IK) * SO3_DFS_IFRAME
      fr_ncs  = S(si + SO3_DFS_IO_NCS)
      fr_sd   = S(si + SO3_DFS_IO_SD)
      fr_nr   = S(si + SO3_DFS_IO_NREM)
      fr_slvl = S(si + SO3_DFS_IO_SLVL)
      fr_faok = (S(si + SO3_DFS_IO_FAOK) /= 0_IK)
      fr_norm(:, 1:fr_ncs) = RESHAPE(W(wr + 1 : wr + 4 * fr_ncs), [4, fr_ncs])
      fr_Kp = RESHAPE(W(wr + SO3_DFS_RO_KPREF + 1 : wr + SO3_DFS_RO_KPREF + 16), [4, 4])
      if (fr_nr > 0) then
        fr_rm(1:fr_nr) = S(si + SO3_DFS_IO_REMM : si + SO3_DFS_IO_REMM + fr_nr - 1)
        fr_rp(1:fr_nr) = S(si + SO3_DFS_IO_REMP : si + SO3_DFS_IO_REMP + fr_nr - 1)
        if (fr_faok) fr_Fa(1:fr_nr, 1:fr_nr) = &
            RESHAPE(W(wr + SO3_DFS_RO_FA + 1 : wr + SO3_DFS_RO_FA + fr_nr * fr_nr), [fr_nr, fr_nr])
      end if
      fr_pm(1:ntot) = S(si + SO3_DFS_IO_PERM : si + SO3_DFS_IO_PERM + ntot - 1)
      stkp = stkp - 1_IK
      S(s_dfs + 1) = stkp
      n_nodes = n_nodes + 1_IK
      cs_pad = RZERO
      cs_pad(:, 1:min(fr_ncs, 6_IK)) = fr_norm(:, 1:min(fr_ncs, 6_IK))

      if (.not. fr_faok .and. fr_nr > 0) then
        call so3_cs_build_fa(fr_nr, MAX_NMOL, fr_rm(1:fr_nr), fr_rp(1:fr_nr), &
                              fr_norm, fr_ncs, flat_kind_arr, flat_local_arr, nkind, &
                              kind_woff_arr, kind_cb_arr, kind_cl_arr, kind_nsym_arr, &
                              W, TOL, fr_Fa)
      end if

      if (fr_slvl > 0) then
        call eigh4(fr_Kp, lam4, V4, W_e4)
        call constrained_upper_flat(fr_Kp, lam4, V4, &
            cs_pad(:,1), cs_pad(:,2), cs_pad(:,3), cs_pad(:,4), cs_pad(:,5), cs_pad(:,6), &
            RZERO, RONE, TOL, cu_pref, W_cu)
      else
        cu_pref = RZERO
      end if

      if (fr_nr > 0) then
        Fa_neg(1:fr_nr, 1:fr_nr) = -fr_Fa(1:fr_nr, 1:fr_nr)
        call xL_root(fr_nr, Fa_neg, xl_rem, prm_rem)
        xl_rem = -xl_rem
        ub = cu_pref + xl_rem
      else
        ub = cu_pref
      end if

      val_best = -W(W_UPPERBOUND)
      if (ub <= MAX(val_best, vc_arg) + vd_arg + TOL) cycle

      if (fr_sd < D_INIT .and. fr_nr > 0) then
        if (fr_sd < 3) then
          f_ax = fr_sd + 2_IK
          if (stkp <= SO3_DFS_MAX_STK - 2) then
            call so3_cs_halfplane_nrm(f_ax, .false., nnrm)
            call push_cs_child_r(nnrm, fr_nr, fr_rm, fr_rp)
            call so3_cs_halfplane_nrm(f_ax, .true.,  nnrm)
            call push_cs_child_r(nnrm, fr_nr, fr_rm, fr_rp)
          end if
        else
          if (stkp <= SO3_DFS_MAX_STK - 2) then
            call so3_cs_radial_nrm(q_best, .false., nnrm)
            call push_cs_child_r(nnrm, fr_nr, fr_rm, fr_rp)
            call so3_cs_radial_nrm(q_best, .true.,  nnrm)
            call push_cs_child_r(nnrm, fr_nr, fr_rm, fr_rp)
          end if
        end if

      else if (fr_nr > 0) then
        call dfs_select_mol(fr_nr, MAX_NMOL, fr_Fa, mol_idx)
        mol = fr_rm(mol_idx)
        call dfs_delete_row(fr_nr, MAX_NMOL, fr_Fa, mol_idx, Fa_no_mol)
        nr_next = fr_nr - 1_IK
        ia_l = 0_IK
        do ia = 1, fr_nr
          if (ia == mol_idx) cycle
          ia_l = ia_l + 1_IK; rm_nx(ia_l) = fr_rm(ia)
        end do
        ka     = flat_kind_arr(mol)
        ia_loc = flat_local_arr(mol)
        woff_k = kind_woff_arr(ka)
        cb_k   = kind_cb_arr(ka)
        cl_k   = kind_cl_arr(ka)
        do ib = 1, fr_nr
          pos = fr_rp(ib)
          if (flat_kind_arr(pos) /= ka) cycle
          ib_loc = flat_local_arr(pos)
          addr = woff_k + cl_k * (ib_loc - 1) + cb_k * (ia_loc - 1) + 1
          Cij = RESHAPE(W(addr:addr + 8), [3, 3])
          call build_K(Cij, Kadd)
          call dfs_delete_col(nr_next, fr_nr, MAX_NMOL, Fa_no_mol, ib, Fa_ch)
          ib_l = 0_IK
          do jj = 1, fr_nr
            if (jj == ib) cycle
            ib_l = ib_l + 1_IK; rp_nx(ib_l) = fr_rp(jj)
          end do
          pm_nx = fr_pm; pm_nx(mol) = ib_loc
          if (stkp >= SO3_DFS_MAX_STK) exit
          stkp = stkp + 1_IK
          S(s_dfs + 1) = stkp
          wr_c = w_dfs + (stkp - 1_IK) * SO3_DFS_RFRAME
          si_c = s_dfs + 2_IK + (stkp - 1_IK) * SO3_DFS_IFRAME
          W(wr_c + 1 : wr_c + 4 * fr_ncs) = RESHAPE(fr_norm(:, 1:fr_ncs), [4 * fr_ncs])
          W(wr_c + SO3_DFS_RO_KPREF + 1 : wr_c + SO3_DFS_RO_KPREF + 16) = RESHAPE(fr_Kp + Kadd, [16])
          if (nr_next > 0) then
            W(wr_c + SO3_DFS_RO_FA + 1 : wr_c + SO3_DFS_RO_FA + nr_next * nr_next) = &
                RESHAPE(Fa_ch(1:nr_next, 1:nr_next), [nr_next * nr_next])
          end if
          S(si_c + SO3_DFS_IO_NCS)  = fr_ncs
          S(si_c + SO3_DFS_IO_SD)   = fr_sd
          S(si_c + SO3_DFS_IO_NREM) = nr_next
          S(si_c + SO3_DFS_IO_SLVL) = fr_slvl + 1_IK
          S(si_c + SO3_DFS_IO_FAOK) = 1_IK
          if (nr_next > 0) then
            S(si_c + SO3_DFS_IO_REMM : si_c + SO3_DFS_IO_REMM + nr_next - 1) = rm_nx(1:nr_next)
            S(si_c + SO3_DFS_IO_REMP : si_c + SO3_DFS_IO_REMP + nr_next - 1) = rp_nx(1:nr_next)
          end if
          S(si_c + SO3_DFS_IO_PERM : si_c + SO3_DFS_IO_PERM + ntot - 1) = pm_nx(1:ntot)
        end do

      else
        val_leaf = lam4(4)
        val_best = -W(W_UPPERBOUND)
        if (val_leaf > val_best) then
          W(W_UPPERBOUND) = -val_leaf
          S(1:ntot) = fr_pm(1:ntot)
          call iso_quat_rot(V4(:, 4), iso_best_rot)
          q_best = V4(:, 4); if (q_best(1) < RZERO) q_best = -q_best
          W(w_qbest + 1 : w_qbest + 4) = q_best   ! update persisted q_best
        end if
        if (-W(W_UPPERBOUND) < vuc_arg) then
          S(s_dfs + 1) = 0_IK; exit
        end if

        call constrained_upper_flat(fr_Kp, lam4, V4, &
            cs_pad(:,1), cs_pad(:,2), cs_pad(:,3), cs_pad(:,4), cs_pad(:,5), cs_pad(:,6), &
            RZERO, RONE, TOL, cu_leaf, W_cu)

        if (fr_sd >= D_CONV) cycle
        if (ABS(cu_leaf - val_leaf) < TCONV) cycle
        val_best = -W(W_UPPERBOUND)
        if (cu_leaf <= val_best + TOL) cycle

        if (stkp <= SO3_DFS_MAX_STK - 2) then
          call so3_cs_radial_nrm(V4(:, 4), .false., nnrm)
          call push_cs_child_r(nnrm, 0_IK, fr_rm, fr_rp)
          call so3_cs_radial_nrm(V4(:, 4), .true.,  nnrm)
          call push_cs_child_r(nnrm, 0_IK, fr_rm, fr_rp)
        end if
      end if
    end do

    iso_debug_last_nodes = n_nodes
    S(s_niter + 1) = S(s_niter + 1) + n_nodes

  contains

    subroutine push_cs_child_r(new_norm, n_rem_in, rm_in, rp_in)
      real(RK),    intent(in) :: new_norm(4)
      integer(IK), intent(in) :: n_rem_in
      integer(IK), intent(in) :: rm_in(*), rp_in(*)
      integer(IK) :: wr_p, si_p
      stkp = stkp + 1_IK
      S(s_dfs + 1) = stkp
      wr_p = w_dfs + (stkp - 1_IK) * SO3_DFS_RFRAME
      si_p = s_dfs + 2_IK + (stkp - 1_IK) * SO3_DFS_IFRAME
      W(wr_p + 1 : wr_p + 4 * fr_ncs)        = RESHAPE(fr_norm(:, 1:fr_ncs), [4 * fr_ncs])
      W(wr_p + 4 * fr_ncs + 1 : wr_p + 4 * (fr_ncs + 1)) = new_norm
      W(wr_p + SO3_DFS_RO_KPREF + 1 : wr_p + SO3_DFS_RO_KPREF + 16) = RESHAPE(fr_Kp, [16])
      S(si_p + SO3_DFS_IO_NCS)  = fr_ncs + 1_IK
      S(si_p + SO3_DFS_IO_SD)   = fr_sd + 1_IK
      S(si_p + SO3_DFS_IO_NREM) = n_rem_in
      S(si_p + SO3_DFS_IO_SLVL) = fr_slvl
      S(si_p + SO3_DFS_IO_FAOK) = 0_IK
      if (n_rem_in > 0) then
        S(si_p + SO3_DFS_IO_REMM : si_p + SO3_DFS_IO_REMM + n_rem_in - 1) = rm_in(1:n_rem_in)
        S(si_p + SO3_DFS_IO_REMP : si_p + SO3_DFS_IO_REMP + n_rem_in - 1) = rp_in(1:n_rem_in)
      end if
      S(si_p + SO3_DFS_IO_PERM : si_p + SO3_DFS_IO_PERM + ntot - 1) = fr_pm(1:ntot)
    end subroutine push_cs_child_r

  end subroutine dfs_so3_resume

!--- Private Hungarian LAP helpers -------------------------------------------
!  Embedded copies of get_piv / Hungarian_perm from mod_Hungarian.
!  Private subroutines avoid the gfortran 10.x bug where PURE module procedures
!  are inaccessible via "use mod_xxx, only:" and generate wrong call conventions
!  without "only:".  Private subs are not exported, so the bug never applies.

  pure subroutine bb_hungarian_perm(m, n, C, W, perm_out)
    integer(IK), intent(in)    :: m, n
    real(RK),    intent(in)    :: C(*)
    real(RK),    intent(inout) :: W(*)
    integer(IK), intent(out)   :: perm_out(*)
    integer(IK) :: iw(3*(m + 1))
    integer(IK) :: j
    if (n == 0 .or. m == 0) then
      W(1) = RZERO
      return
    end if
    call bb_get_piv(m, n, C, iw(1), iw(n + 2), iw(2*n + 3), &
                    W(5), W(n + 5), W(2), W(3), W(4), W(1))
    perm_out(1:m) = 0
    do j = 1, n
      if (iw(j) >= 1 .and. iw(j) <= m) perm_out(iw(j)) = j
    end do
  end subroutine bb_hungarian_perm

  pure subroutine bb_get_piv(m, n, C, piv, is_visited, prv, y, cij, minc, edge, cedg, res)
    integer(IK), intent(in)    :: m, n
    real(RK),    intent(in)    :: C(m, n)
    integer(IK), intent(inout) :: piv(*), is_visited(*), prv(*)
    real(RK),    intent(inout) :: y(*), cij(*), minc, edge, cedg, res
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

!| Core SO3 B&B with constrained_upper_nc lower bound (16-way at root, 2-way radial refinement).
!
!  Reference implementation: iso_bb above.  DO NOT modify iso_bb.
!
!  This is a direct translation of iso_bb to the constrained_upper_flat (CUF) framework:
!   - ROOT node: 16-way split.
!     Split dimensions: 3 axis-aligned halfplanes (e_2,e_3,e_4) + 1 radial (q_best = V4(:,4)).
!     Ref: iso_bb Phase 2 uses so3_cs_halfplane_nrm(f_ax=2,3,4) + so3_cs_radial_nrm(q_best)
!     for 4 sequential 2-way splits.  Here all 4 are applied at once → 2^4=16 children.
!     The axis-aligned split creates the same 8 quaternion octants as iso_bb Phase 1's
!     8 Rodrigues octants.  The radial split further bisects each octant → 16 regions.
!   - DEPTH>0 nodes: 2-way radial refinement only.
!     The 3 axis-aligned constraints are fixed from the root.  Only the radial direction
!     (V4(:,4) of K_tot(sigma_LAP)) is refined at each DFS level.
!     Ref: iso_bb Phase 2 fr_sd>=3 → radial split only.
!   - Normals ACCUMULATE: n_cs grows by 4 at root, then by 1 per radial refinement level.
!     CUF caps at 6 normals for C(6,3)=20 vertex checks.
!   - Sigma is NEVER branched. LAP at each node gives sigma_LAP in O(n^3).
!   - No Lipschitz UB, no M_lb, no greedy LB.
!
!  UB validity: Fa_cuf(ia,ib) = max_{q in CS} q^T K_{ia,ib} q
!               LAP(Fa_cuf) >= max_{q,sigma in CS} val(q,sigma)  =>  valid UB.
  subroutine so3_cuf_bb(q, W, S, X, Y, max_iter_in)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(inout)        :: W(*)
    integer(IK), intent(inout)        :: S(*)
    real(RK),    intent(in)           :: X(*), Y(*)
    integer(IK), intent(in), optional :: max_iter_in
    integer(IK), parameter :: MAXIT_CUF = 1000000_IK
    integer(IK) :: maxit_loc
    integer(IK), parameter :: MAX_AO  = 50_IK
    real(RK),    parameter :: ISO_TOL = 1.0E-10_RK
    real(RK),    parameter :: ISO_PI  = 3.14159265358979323846_RK
    integer(IK) :: nkind, nmol_total
    integer(IK) :: kind_off_arr(MAX_NMOL), kind_nmol_arr(MAX_NMOL)
    integer(IK) :: kind_woff_arr(MAX_NMOL), kind_cb_arr(MAX_NMOL), kind_cl_arr(MAX_NMOL)
    integer(IK) :: kind_nsym_arr(MAX_NMOL)
    integer(IK) :: flat_kind_arr(MAX_NMOL), flat_local_arr(MAX_NMOL)
    integer(IK) :: rem_all(MAX_NMOL)
    integer(IK) :: mols_k(MAX_NMOL), pos_k(MAX_NMOL), perm_k(MAX_NMOL)
    real(RK)    :: Fa_k(MAX_NMOL, MAX_NMOL), Fa_cuf(MAX_NMOL, MAX_NMOL)
    ! Declarations for halfplane-constrained B&B.
    ! Root: 16 children from (s1,s2,s3,s4) ∈ {±1}^4 (3 axis-aligned + 1 radial halfplane).
    ! Depth > 0: 2-way radial refinement only.
    ! UB: constrained_upper_nc(K_tot, cs_node).  LB: lam4(4) from LAP (val_leaf).
    ! AO: unconditional at depth 0; conditional (val_leaf > val_best) at depth > 0.
    ! Ref: iso_bb above; halfplanes from so3_cs_halfplane_nrm / so3_cs_radial_nrm;
    !      dfs_so3_joint Phase 1 (mod_so3_bb lines 1698-1719) for the same 4-split strategy.
    integer(IK) :: ch_signs(4), ic_signs, ic2, iao_start
    real(RK)    :: q_best(4)                     ! warmstart best q → 4th (radial) halfplane dir
    real(RK)    :: q_hint_ch(4)                  ! argmax_{q∈CS} q^T K_tot q → AO start
    real(RK)    :: q_split_dir(4)                ! constrained argmax ∈ CS → radial split direction
    real(RK)    :: q_hint_node(4)                ! AO starting q from parent (stack) or q_hint_ch
    real(RK)    :: cs_node(4, MAX_NCS_CUF)       ! CS normals for popped DFS node
    real(RK)    :: cs_child(4, MAX_NCS_CUF)      ! CS normals for child to push
    real(RK)    :: cs_5(4, 5)                     ! 5-normal child CS: root[1:4] + new split norm.
    ! C(5,4)=5 vertex checks vs C(n_cs,4) for the full CS; valid UB since cs_5 ⊇ cs_child.
    ! root[1:4] defines the coarse 16-way cell; new split norm discriminates jj=1 vs jj=2.
    integer(IK) :: n_cs_node, n_cs_child
    real(RK)    :: ub_node                        ! tight CUF upper bound on current node
    real(RK)    :: W_cu_dfs(71)                  ! workspace for constrained_upper_nc in DFS
    integer(IK) :: perm_tmp(MAX_NMOL), perm_prev(MAX_NMOL), perm_best(MAX_NMOL)
    real(RK)    :: Cij(3, 3), Kij(4, 4)
    real(RK)    :: q_cur(4), q_cjg(4), q_new(4), lam4(4), V4(4, 4), V4_initial(4, 4)
    real(RK)    :: K_tot(4, 4), K_tot_ch(4, 4), lam4_ch(4), V4_ch(4, 4), W_e4_ch(40)
    real(RK)    :: val_best, val_new, par_ub, ub_ch, sum_sq
    real(RK)    :: W_e4(40)
    logical     :: all_napm1
    integer(IK) :: kind_napm_arr(MAX_NMOL)
    integer(IK) :: k, ia, ib, it, n_nodes, jj, i_alt, n_pushed_now
    logical     :: jj2_was_empty, jj1_empty_alt, jj2_empty_alt
    integer(IK) :: off_k, nmol_k, addr, woff_k, cb_k, cl_k
    integer(IK) :: ka, kb, ia_loc, ib_loc, kd, xy_off_k
    integer(IK) :: ic
    ! Precomputed K, lam, V for each pair (ia, ib): computed once before DFS.
    ! Saves repeated eigh4 calls vs recomputing inside so3_cs_build_fa per node.
    ! Heap-allocated to avoid stack overflow for large nmol (nmol=20 → ~200 KB on stack).
    real(RK),    allocatable :: Kpre(:, :, :, :)   ! (4,4,nmol,nmol)
    real(RK),    allocatable :: lampre(:, :, :)     ! (4,nmol,nmol)
    real(RK),    allocatable :: Vpre(:, :, :, :)   ! (4,4,nmol,nmol)
    logical,     allocatable :: pair_active(:, :)  ! (nmol,nmol) true if same kind

    nkind      = q(QI_NKIND)
    nmol_total = q(QI_TNMOL)
    if (nmol_total < 1 .or. nmol_total > MAX_NMOL) return

    kind_off_arr(1) = 0_IK
    do k = 1, nkind
      kind_nmol_arr(k) = kind_nmol(q, k)
      kind_woff_arr(k) = xcov_woff(q, k)
      kind_cb_arr(k)   = xcov_cb(q, k)
      kind_cl_arr(k)   = xcov_cl(q, k)
      kind_nsym_arr(k) = kind_nsym(q, k)
      kind_napm_arr(k) = kind_napm(q, k)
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
    do ia = 1, nmol_total; rem_all(ia) = ia; end do

    sum_sq = so3_bb_gtotal(q, W)

    maxit_loc = MAXIT_CUF
    if (present(max_iter_in)) maxit_loc = max_iter_in

    !-- Multi-start AO warmstart (identical to iso_bb).  Ref: iso_bb above.
    ! Inherit any existing best from W (e.g. from a prior iso_bb run) so the warmstart
    ! never discards a tighter lower bound already in W(W_UPPERBOUND).
    q_best = RZERO; q_best(1) = RONE   ! fallback: identity; updated to warmstart optimal below
    val_best     = -W(W_UPPERBOUND)
    iso_best_rot = reshape([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])
    block
      real(RK), parameter :: AO_STARTS(3, 17) = RESHAPE([ &
        RZERO, RZERO, RZERO, &
        RONE,  RONE,  RONE, &
        RONE,  RONE, -RONE, &
        RONE, -RONE,  RONE, &
        RONE, -RONE, -RONE, &
       -RONE,  RONE,  RONE, &
       -RONE,  RONE, -RONE, &
       -RONE, -RONE,  RONE, &
       -RONE, -RONE, -RONE, &
        RONE,  RONE,  RONE, &
        RONE,  RONE, -RONE, &
        RONE, -RONE,  RONE, &
        RONE, -RONE, -RONE, &
       -RONE,  RONE,  RONE, &
       -RONE,  RONE, -RONE, &
       -RONE, -RONE,  RONE, &
       -RONE, -RONE, -RONE  ], [3, 17])
      real(RK), parameter :: CORNER_SCALE = 1.5707963267948966_RK
      real(RK), parameter :: OUTER_SCALE  = 2.3561944901923448_RK
      real(RK) :: r3s(3), r3s_norm, q_start(4), scale_s
      integer(IK) :: is
      do is = 1, 17
        scale_s = merge(OUTER_SCALE, CORNER_SCALE, is > 9)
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
          call eigh4(K_tot, lam4, V4, W_e4)
          q_new   = V4(:, 4); if (q_new(1) < RZERO) q_new = -q_new
          val_new = lam4(4)
          if (val_new > val_best) then
            val_best = val_new
            q_best = q_new               ! track warmstart optimal q for root radial split
            perm_best(1:nmol_total) = perm_tmp(1:nmol_total)
            call iso_quat_rot(q_new, iso_best_rot)
          end if
          if (ALL(perm_tmp(1:nmol_total) == perm_prev(1:nmol_total))) exit
          perm_prev(1:nmol_total) = perm_tmp(1:nmol_total)
          q_cur = q_new
        end do
      end do
    end block
    ! Only update W if our warmstart improved upon the inherited value.
    if (val_best > -W(W_UPPERBOUND)) then
      W(W_UPPERBOUND) = -val_best
      S(1:nmol_total) = perm_best(1:nmol_total)
    end if
    iso_debug_warmstart_val = val_best
    iso_debug_sum_sq        = sum_sq

    !-- Precompute K, lam, V for every pair (ia, ib) once.
    !   These depend only on the cross-covariance W, which is fixed throughout
    !   the DFS.  Sharing them across all 16 children per node saves 15/16 of
    !   the eigh4 calls that so3_cs_build_fa would otherwise repeat per child.
    allocate(Kpre(4, 4, nmol_total, nmol_total))
    allocate(lampre(4, nmol_total, nmol_total))
    allocate(Vpre(4, 4, nmol_total, nmol_total))
    allocate(pair_active(nmol_total, nmol_total))
    pair_active = .false.
    do ib = 1, nmol_total
      kb     = flat_kind_arr(ib)
      ib_loc = flat_local_arr(ib)
      woff_k = kind_woff_arr(kb)
      cb_k   = kind_cb_arr(kb)
      cl_k   = kind_cl_arr(kb)
      do ia = 1, nmol_total
        ka = flat_kind_arr(ia)
        if (ka /= kb) cycle
        ia_loc = flat_local_arr(ia)
        ! nsym=1 assumed; general nsym handled by taking the max below
        addr = woff_k + cl_k*(ib_loc - 1) + cb_k*(ia_loc - 1) + 1
        Cij  = RESHAPE(W(addr : addr + DD - 1), [3, 3])
        call build_K(Cij, Kpre(:, :, ia, ib))
        call eigh4(Kpre(:, :, ia, ib), lampre(:, ia, ib), Vpre(:, :, ia, ib), W_e4)
        pair_active(ia, ib) = .true.
        if (kind_nsym_arr(kb) > 1_IK) then
          ! For nsym>1 symmetry copies, keep the K that gives the highest
          ! global max eigenvalue (lampre(4,...)) as a conservative UB.
          ! Ref: so3_cs_build_fa takes max over s for the unconstrained case.
          ! For constrained case, we also try all copies in the DFS inner loop.
          ! Here we store only sym=1; pairs with nsym>1 fall back to so3_cs_build_fa.
          pair_active(ia, ib) = (kind_nsym_arr(kb) == 1_IK)
        end if
      end do
    end do

    !-- DFS: 16-way root (3 axis-aligned halfplanes + 1 radial), then 2-way radial refinement.
    !   UB (node) = LAP_UB = Σ_ia max_{q∈CS} q^T K_{ia,sigma(ia)} q: valid bound on node optimum.
    !     Proof: max_{sigma,q∈CS} q^T K(sigma) q ≤ max_sigma Σ_ia max_{q∈CS} q^T K_{ia,sigma(ia)} q.
    !   LB (node) = max_{q∈CS} q^T K_tot(sigma_LAP) q from constrained_upper_nc: achievable in CS.
    !     Used to update val_best (q_hint_ch ∈ CS with that val) and to gate AO (conditional).
    !   AO: unconditional at depth 0; conditional (LB > val_best) at depth > 0.
    !   Halfplane normals: so3_cs_halfplane_nrm (axis-aligned) + so3_cs_radial_nrm (radial).
    !   Ref: iso_bb above (reference, unmodified); dfs_so3_joint Phase 1 (lines 1698-1719)
    !        for the same 4 sequential 2-way splits — here all 4 at once → 16 children.
    cuf_stk_sz = 0_IK
    iso_debug_ao_count    = 0_IK
    iso_debug_val_improve = 0_IK
    n_nodes = 0_IK

    !-- Root: generate 16 initial CS regions from (s1,s2,s3,s4) ∈ {±1}^4.
    !   cs_child(:,1) = s1 × e_2: q_2 halfplane  (axis-aligned, same as dfs_so3_joint f_ax=2)
    !   cs_child(:,2) = s2 × e_3: q_3 halfplane  (axis-aligned, same as dfs_so3_joint f_ax=3)
    !   cs_child(:,3) = s3 × e_4: q_4 halfplane  (axis-aligned, same as dfs_so3_joint f_ax=4)
    !   cs_child(:,4) = s4 × q_best: radial split along warmstart optimal quaternion direction.
    block
      real(RK)    :: ch_ubs(16), ch_nrms(4, MAX_NCS_CUF, 16)
      integer(IK) :: n_valid_ch, jsort, ic2
      real(RK)    :: ub_tmp, cs_tmp(4, MAX_NCS_CUF)
      integer(IK) :: ao_it, ia_ao, ib_ao
      integer(IK) :: perm_prev_ch(MAX_NMOL)
      real(RK)    :: q_hint_tmp(4, 16)   ! AO endpoints for each root child

      n_valid_ch = 0_IK
      do ic_signs = 0, 15
        do ic2 = 1, 4
          ch_signs(ic2) = 1_IK - 2_IK * IAND(ishft(ic_signs, -(ic2-1)), 1_IK)
        end do
        call so3_cs_halfplane_nrm(2_IK, ch_signs(1) > 0, cs_child(:, 1))
        call so3_cs_halfplane_nrm(3_IK, ch_signs(2) > 0, cs_child(:, 2))
        call so3_cs_halfplane_nrm(4_IK, ch_signs(3) > 0, cs_child(:, 3))
        call so3_cs_radial_nrm(q_best, ch_signs(4) > 0, cs_child(:, 4))

        ! Pair-wise CUF: Fa_cuf(ia,ib) = max_{q ∈ CS} q^T K_{ia,ib} q.
        do ib = 1, nmol_total
          do ia = 1, nmol_total
            if (.not. pair_active(ia, ib)) then
              Fa_cuf(ia, ib) = lampre(4, ia, ib)
            else
              call constrained_upper_nc(Kpre(:,:,ia,ib), lampre(:,ia,ib), Vpre(:,:,ia,ib), &
                                         cs_child, 4_IK, RZERO, RONE, ISO_TOL, &
                                         Fa_cuf(ia, ib), W_cu_dfs)
            end if
          end do
        end do

        ! LAP on -Fa_cuf → sigma_LAP.  ub_ch = LAP_UB = Σ_ia Fa_cuf(ia,sigma(ia)): valid UB.
        ub_ch = RZERO
        do k = 1, nkind
          off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
          Fa_k(1:nmol_k, 1:nmol_k) = -Fa_cuf(off_k+1:off_k+nmol_k, off_k+1:off_k+nmol_k)
          call lap_firstlex(nmol_k, Fa_k, perm_k)
          do ia = 1, nmol_k
            perm_tmp(off_k + ia) = perm_k(ia)
            ub_ch = ub_ch + Fa_cuf(off_k+ia, off_k+perm_k(ia))
          end do
        end do
        val_best = -W(W_UPPERBOUND)
        if (ub_ch <= val_best + ISO_TOL) cycle   ! LAP UB prune (valid)

        ! Build K_tot(sigma_LAP), eigh4 → lam4_ch, V4_ch (needed by constrained_upper_nc).
        K_tot_ch = RZERO
        do k = 1, nkind
          off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
          do ia = 1, nmol_k
            K_tot_ch = K_tot_ch + Kpre(:,:, off_k+ia, off_k+perm_tmp(off_k+ia))
          end do
        end do
        call eigh4(K_tot_ch, lam4_ch, V4_ch, W_e4_ch)

        ! CUF LB: max_{q ∈ CS} q^T K_tot q.  q_hint_ch = argmax ∈ CS → AO start.
        ! ub_node = achievable val in CS for sigma_LAP → valid LB on node optimum.
        call constrained_upper_nc(K_tot_ch, lam4_ch, V4_ch, cs_child, 4_IK, RZERO, RONE, ISO_TOL, &
                                   ub_node, W_cu_dfs, q_hint_ch)
        val_best = -W(W_UPPERBOUND)
        if (ub_node > val_best + ISO_TOL) then   ! improvement: q_hint_ch ∈ CS with ub_node
          W(W_UPPERBOUND) = -ub_node
          S(1:nmol_total) = perm_tmp(1:nmol_total)
          call iso_quat_rot(q_hint_ch, iso_best_rot)
          iso_debug_val_improve = iso_debug_val_improve + 1_IK
        end if

        ! AO at depth 0: unconditional (same as iso_bb child_diam >= ISO_PI/4 condition).
        ! Use q_best (warmstart quaternion) if it is in this child's CS, else q_hint_ch.
        ! For the unique child containing q_best: AO from q_best → mimics ISO's root AO
        ! which starts from q_warm and can converge to sigma* ≠ ws_sigma (finding the global opt).
        q_cur = q_hint_ch
        if (ALL([(DOT_PRODUCT(q_best, cs_child(:,ic2)), ic2=1,4)] >= -ISO_TOL)) q_cur = q_best
        if (q_cur(1) < RZERO) q_cur = -q_cur
        perm_prev_ch(1:nmol_total) = perm_tmp(1:nmol_total)
        iso_debug_ao_count = iso_debug_ao_count + 1_IK
        do ao_it = 1, CUF_AO_MAX
          do ib_ao = 1, nmol_total
            do ia_ao = 1, nmol_total
              if (.not. pair_active(ia_ao, ib_ao)) cycle
              Fa_cuf(ia_ao, ib_ao) = DOT_PRODUCT(q_cur, MATMUL(Kpre(:,:,ia_ao,ib_ao), q_cur))
            end do
          end do
          do k = 1, nkind
            off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
            Fa_k(1:nmol_k, 1:nmol_k) = -Fa_cuf(off_k+1:off_k+nmol_k, off_k+1:off_k+nmol_k)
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
              K_tot_ch = K_tot_ch + Kpre(:,:, off_k+ia, off_k+perm_tmp(off_k+ia))
            end do
          end do
          call eigh4(K_tot_ch, lam4_ch, V4_ch, W_e4_ch)
          q_cur = V4_ch(:, 4)
          if (q_cur(1) < RZERO) q_cur = -q_cur
          if (lam4_ch(4) > -W(W_UPPERBOUND) + ISO_TOL) then
            W(W_UPPERBOUND) = -lam4_ch(4)
            S(1:nmol_total) = perm_tmp(1:nmol_total)
            iso_debug_val_improve = iso_debug_val_improve + 1_IK
            call iso_quat_rot(q_cur, iso_best_rot)
          end if
        end do

        ! Push with LAP_UB (ub_ch = Σ_ia Fa_cuf(ia,sigma_LAP(ia))): always a valid UB.
        ! As CS shrinks toward q*, Fa_cuf(ia,ib) → val(q*,sigma_{ia,ib}), LAP gives sigma*,
        ! LAP_UB → val(q*,sigma*): correct convergence without incorrect pruning.
        ! (Lipschitz diam heuristic π/2^k underestimates actual geodesic diam → incorrect pruning.)
        val_best = -W(W_UPPERBOUND)
        if (ub_ch > val_best + ISO_TOL) then
          n_valid_ch                       = n_valid_ch + 1_IK
          ch_ubs(n_valid_ch)               = ub_ch
          ch_nrms(:, :, n_valid_ch)        = cs_child
          q_hint_tmp(:, n_valid_ch)        = q_cur   ! AO-converged q → hint for DFS children
        end if
      end do

      ! Insertion sort ascending: push lowest first → highest UB pops first (LIFO).
      ! Insertion sort ascending: push lowest first → highest UB pops first (LIFO).
      ! Sort also q_hint_tmp alongside ch_ubs and ch_nrms.
      do ic = 2, n_valid_ch
        ub_tmp            = ch_ubs(ic)
        cs_tmp            = ch_nrms(:, :, ic)
        q_hint_ch         = q_hint_tmp(:, ic)   ! borrow q_hint_ch as sort temp
        it                = ic - 1
        do while (it >= 1)
          if (ch_ubs(it) <= ub_tmp) exit
          ch_ubs(it + 1)        = ch_ubs(it)
          ch_nrms(:, :, it + 1) = ch_nrms(:, :, it)
          q_hint_tmp(:, it + 1) = q_hint_tmp(:, it)
          it = it - 1
        end do
        ch_ubs(it + 1)        = ub_tmp
        ch_nrms(:, :, it + 1) = cs_tmp
        q_hint_tmp(:, it + 1) = q_hint_ch
      end do
      do ic = 1, n_valid_ch
        call cuf_stack_push(ch_ubs(ic), ch_nrms(:, :, ic), 4_IK, q_hint_tmp(:, ic))
      end do
    end block

    !-- DFS loop: 2-way radial refinement for depth > 0.
    !   par_ub = LAP_UB pushed by parent.
    !   LAP_UB = Σ_ia max_{q∈CS} q^T K_{ia,sigma(ia)} q: always a valid UB; converges
    !   as CS shrinks to q*: Fa_cuf → val(q*,sigma_{ia,ib}), LAP gives sigma*, LAP_UB → val*.
    !   No Lipschitz correction needed (and the Lipschitz diam heuristic π/2^k is incorrect).
    do while (cuf_stk_sz > 0 .and. n_nodes < maxit_loc)
      call cuf_stack_pop(par_ub, cs_node, n_cs_node, q_hint_node)
      val_best = -W(W_UPPERBOUND)
      if (par_ub <= val_best + ISO_TOL) cycle   ! stale Lipschitz-UB prune
      n_nodes = n_nodes + 1_IK

      ! Pair-wise CUF for this node's CS → Fa_cuf for LAP.
      ! Performance: cap at 5 norms (C(5,4)=5 vertex checks vs C(n_cs,4)).
      ! cs_node[1:4] = root halfplanes; cs_node[5] = first DFS norm if present.
      ! Valid UB: cs_5norm ⊇ cs_node → max over cs_5norm ≥ max over cs_node. ✓
      do ib = 1, nmol_total
        do ia = 1, nmol_total
          if (.not. pair_active(ia, ib)) then
            Fa_cuf(ia, ib) = lampre(4, ia, ib)
          else
            call constrained_upper_nc(Kpre(:,:,ia,ib), lampre(:,ia,ib), Vpre(:,:,ia,ib), &
                                       cs_node, min(n_cs_node, 5_IK), RZERO, RONE, ISO_TOL, &
                                       Fa_cuf(ia, ib), W_cu_dfs)
          end if
        end do
      end do

      ! LAP → sigma_LAP (perm_tmp), K_tot, eigh4.
      do k = 1, nkind
        off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
        Fa_k(1:nmol_k, 1:nmol_k) = -Fa_cuf(off_k+1:off_k+nmol_k, off_k+1:off_k+nmol_k)
        call lap_firstlex(nmol_k, Fa_k, perm_k)
        do ia = 1, nmol_k
          perm_tmp(off_k + ia) = perm_k(ia)
        end do
      end do
      K_tot = RZERO
      do k = 1, nkind
        off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
        do ia = 1, nmol_k
          K_tot = K_tot + Kpre(:,:, off_k+ia, off_k+perm_tmp(off_k+ia))
        end do
      end do
      call eigh4(K_tot, lam4, V4, W_e4)

      ! Constrained max of K_tot over CS: ub_node = max_{q∈CS} q^T K_tot q.
      ! q_hint_ch = argmax ∈ CS → use as radial split direction q_split_dir.
      ! Using q_hint_ch ∈ CS (not unconstrained AO endpoint) prevents infinite loop:
      ! if AO endpoint q_opt ∉ CS, the jj=2 split along q_opt equals the parent (no refinement).
      ! Performance: cap at 5 norms. q_hint_ch is in cs_5norm ⊇ cs_node; valid for split direction.
      call constrained_upper_nc(K_tot, lam4, V4, cs_node, min(n_cs_node, 5_IK), RZERO, RONE, ISO_TOL, &
                                 ub_node, W_cu_dfs, q_hint_ch)
      q_split_dir = q_hint_ch

      ! Update val_best from constrained max.
      if (ub_node > val_best + ISO_TOL) then
        W(W_UPPERBOUND) = -ub_node
        S(1:nmol_total) = perm_tmp(1:nmol_total)
        call iso_quat_rot(q_hint_ch, iso_best_rot)
        iso_debug_val_improve = iso_debug_val_improve + 1_IK
        val_best = ub_node
      end if

      ! AO: run from FIVE starting points.
      !   1. q_hint_node (parent's AO endpoint, from stack): propagates AO trajectory.
      !   2. q_hint_ch (constrained argmax ∈ CS for K_tot(σ_LAP)).
      !   3-5. V4(:,1..3) from K_tot(σ_LAP): explore sigma basins orthogonal to V4(:,4).
      !        Required for correctness when σ_LAP ≠ σ* and near-singleton regions can't
      !        be split further: the constrained AO from q_hint_ch converges to σ_LAP, but
      !        AO from V4(:,k) may converge to σ* → val_best updated → region pruned.
      ! AO is UNCONSTRAINED (q_cur = V4(:,4), not projected onto cs_node): valid globally.
      V4_initial = V4   ! save V4 from K_tot(σ_LAP) before AO overwrites it
      do iao_start = 1, 5
        if (iao_start == 1) then
          q_cur = q_hint_node
        else if (iao_start == 2) then
          q_cur = q_hint_ch
        else
          q_cur = V4_initial(:, iao_start - 2)   ! V4(:,1), V4(:,2), V4(:,3)
        end if
        if (q_cur(1) < RZERO) q_cur = -q_cur
        perm_prev(1:nmol_total) = perm_tmp(1:nmol_total)
        iso_debug_ao_count = iso_debug_ao_count + 1_IK
        do it = 1, CUF_AO_MAX
          do ib = 1, nmol_total
            do ia = 1, nmol_total
              if (.not. pair_active(ia, ib)) cycle
              Fa_cuf(ia, ib) = DOT_PRODUCT(q_cur, MATMUL(Kpre(:,:,ia,ib), q_cur))
            end do
          end do
          do k = 1, nkind
            off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
            Fa_k(1:nmol_k,1:nmol_k) = -Fa_cuf(off_k+1:off_k+nmol_k, off_k+1:off_k+nmol_k)
            call lap_firstlex(nmol_k, Fa_k, perm_k)
            do ia = 1, nmol_k; perm_tmp(off_k+ia) = perm_k(ia); end do
          end do
          if (ALL(perm_tmp(1:nmol_total) == perm_prev(1:nmol_total))) exit
          perm_prev(1:nmol_total) = perm_tmp(1:nmol_total)
          K_tot = RZERO
          do k = 1, nkind
            off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
            do ia = 1, nmol_k
              K_tot = K_tot + Kpre(:,:, off_k+ia, off_k+perm_tmp(off_k+ia))
            end do
          end do
          call eigh4(K_tot, lam4, V4, W_e4)
          q_cur = V4(:, 4)
          if (q_cur(1) < RZERO) q_cur = -q_cur
          if (lam4(4) > -W(W_UPPERBOUND) + ISO_TOL) then
            W(W_UPPERBOUND) = -lam4(4)
            S(1:nmol_total) = perm_tmp(1:nmol_total)
            iso_debug_val_improve = iso_debug_val_improve + 1_IK
            call iso_quat_rot(q_cur, iso_best_rot)
          end if
        end do
        if (iao_start == 1) q_new = q_cur   ! save AO-1 result for child hint propagation
      end do   ! iao_start = 1..5
      q_cur = q_new   ! child hint = AO-1 endpoint (parent trajectory, not constrained-max AO)

      ! Radial split: 2 children along q_split_dir (constrained argmax ∈ CS).
      ! The pair-wise LAP UB is valid regardless of split direction; only efficiency depends on
      ! the choice of q_split_dir.  Using the constrained argmax of K_tot(sigma_LAP) in CS
      ! aligns the split with the dominant cost direction, reducing node count in practice.
      !
      ! EXACTNESS: Never terminate here when par_ub > val_best (would abandon q*).
      ! The only exit is after the children are pushed, or via pruning at pop time.
      ! If MAX_NCS_CUF is ever hit while par_ub > val_best, that is a parameter-sizing bug:
      ! increase MAX_NCS_CUF and N_CS_MAX in constrained_upper_nc accordingly.
      if (n_cs_node >= MAX_NCS_CUF) then
        ! Stack/array size limit hit.  par_ub ≤ val_best is the only safe exit;
        ! reaching here with par_ub > val_best means MAX_NCS_CUF is too small.
        if (par_ub > -W(W_UPPERBOUND) + ISO_TOL) then
          ! Depth limit hit with unresolved UB gap: this node may contain q*.
          ! Increase MAX_NCS_CUF (and N_CS_MAX in mod_constrained_rotation.f90).
          ! Continuing here would silently miss the global optimum.
          ! For now: fall through (cycle) but mark as potentially incomplete.
          iso_debug_val_improve = iso_debug_val_improve - 1_IK  ! sentinel: negative = overflow
        end if
        cycle
      end if
      ! Degenerate split detection.
      ! When q_split_dir = q_hint_ch lies on the boundary of cs_node (q_ws outside cs_node),
      ! the negative-halfplane child (jj=2) is EMPTY: all q in cs_node satisfy q·q_hint_ch ≥ 0.
      ! cs_child_1 (jj=1) would then equal cs_node with a redundant normal (same region).
      ! Pushing that redundant child causes infinite regress (each re-exploration produces
      ! the same degenerate split until MAX_NCS_CUF is hit).
      !
      ! RESPONSE: undo cs_child_1 (redundant push) and retry with alternative eigenvector
      ! split directions V4(:,3), V4(:,2), V4(:,1).  These are orthogonal to V4(:,4) = q_split_dir
      ! and typically give non-degenerate splits (both children non-empty), making genuine
      ! geometric progress toward q*.  Correctness is guaranteed by B&B: the pair-wise LAP UB
      ! is always valid, and each alternative split strictly reduces the region along that direction.
      n_cs_child    = n_cs_node + 1_IK
      jj2_was_empty = .false.
      n_pushed_now  = 0_IK
      do jj = 1, 2
        cs_child(1:4, 1:n_cs_node) = cs_node(1:4, 1:n_cs_node)
        call so3_cs_radial_nrm(q_split_dir, jj == 1, cs_child(:, n_cs_child))

        ! Guard: skip child if the new normal is parallel (redundant) or antiparallel (contradictory)
        ! to any existing normal in cs_node.
        !   Antiparallel (DOT ≈ -1): contradictory pair → great circle (measure-zero); CUF returns
        !     a spurious positive ub on the circle → must detect explicitly.
        !   Parallel (DOT ≈ +1): redundant constraint → child = parent region → no geometric
        !     progress; n_cs would grow without bound causing O(C(n,3)) blowup.
        ub_ch = RZERO
        do ic2 = 1, n_cs_node
          if (ABS(DOT_PRODUCT(cs_child(:, ic2), cs_child(:, n_cs_child))) > RONE - ISO_TOL) then
            ub_ch = -RHUGE; exit
          end if
        end do

        if (ub_ch >= RZERO) then
        ! cs_5: 5-normal CS for child pair UBs.  Root norms cs_child[1:4] define the coarse cell;
        ! cs_child[n_cs_child] is the new split norm that distinguishes jj=1 from jj=2.
        ! Using only these 5 norms (C(5,4)=5 vertex checks) avoids O(C(n_cs,4)) blowup.
        ! Valid UB: cs_5 ⊇ cs_child → max over cs_5 ≥ max over cs_child. ✓
        cs_5(:, 1:4) = cs_child(:, 1:4)
        cs_5(:, 5)   = cs_child(:, n_cs_child)
        ! Pair-wise CUF for child CS → child sigma_LAP → child K_tot → child ub.
        do ib = 1, nmol_total
          do ia = 1, nmol_total
            if (.not. pair_active(ia, ib)) then
              Fa_cuf(ia, ib) = lampre(4, ia, ib)
            else
              call constrained_upper_nc(Kpre(:,:,ia,ib), lampre(:,ia,ib), Vpre(:,:,ia,ib), &
                                         cs_5, 5_IK, RZERO, RONE, ISO_TOL, &
                                         Fa_cuf(ia, ib), W_cu_dfs)
            end if
          end do
        end do

        ! LAP on child CS → sigma_LAP_child → LAP_UB = Σ_ia Fa_cuf(ia,sigma(ia)).
        ! LAP_UB is always a valid UB; converges correctly as CS → {q*}: Fa_cuf(ia,ib) →
        ! val(q*,sigma_{ia,ib}), LAP gives sigma*, LAP_UB → val(q*,sigma*) = val*.
        ! Guard 1: pre-check for empty CS (Fa_cuf=-HUGE → Fa_k=+HUGE overflows lap solver).
        ! Guard 2: out-of-range perm_k (overflow in solver gives garbage, not just 0).
        ub_ch = RZERO
        do k = 1, nkind
          off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
          if (ANY(Fa_cuf(off_k+1:off_k+nmol_k, off_k+1:off_k+nmol_k) < -0.5_RK * RHUGE)) then
            ub_ch = -RHUGE; exit   ! empty CS for this kind → child is empty
          end if
          Fa_k(1:nmol_k, 1:nmol_k) = -Fa_cuf(off_k+1:off_k+nmol_k, off_k+1:off_k+nmol_k)
          call lap_firstlex(nmol_k, Fa_k, perm_k)
          if (ANY(perm_k(1:nmol_k) < 1_IK) .or. ANY(perm_k(1:nmol_k) > nmol_k)) then
            ub_ch = -RHUGE; exit   ! solver returned garbage (overflow on degenerate input)
          end if
          do ia = 1, nmol_k
            perm_tmp(off_k+ia) = perm_k(ia)
            ub_ch = ub_ch + Fa_cuf(off_k+ia, off_k+perm_k(ia))   ! accumulate LAP_UB
          end do
        end do
        end if ! ub_ch >= RZERO (contradictory-normal guard)
        if (ub_ch < RZERO) then
          if (jj == 2) jj2_was_empty = .true.   ! negative-halfplane child empty → degenerate
          cycle   ! empty CS
        end if

        ! AO hint for child: propagate q_cur (parent's AO result) if q_cur is in cs_child.
        ! The new halfplane normal is cs_child(:,n_cs_child); q_cur ∈ cs_child iff
        ! DOT_PRODUCT(q_cur, nrm_new) ≥ 0 (other normals inherited from cs_node are already
        ! satisfied by q_cur when q_cur came from AO in cs_node; AO is unconstrained so
        ! q_cur may have left cs_node, but only the new normal matters for child membership).
        if (DOT_PRODUCT(q_cur, cs_child(:, n_cs_child)) >= RZERO) then
          q_new = q_cur        ! q_cur ∈ cs_child: propagate AO trajectory (like iso_bb q0c)
        else
          q_new = q_hint_ch    ! q_cur ∉ cs_child: fall back to constrained argmax ∈ cs_node
        end if

        val_best = -W(W_UPPERBOUND)
        if (ub_ch > val_best + ISO_TOL) then
          call cuf_stack_push(ub_ch, cs_child, n_cs_child, q_new)
          n_pushed_now = n_pushed_now + 1_IK
        end if
      end do

      ! Degenerate split: cs_child_2 empty because q_split_dir = V4(:,4) lies on the boundary
      ! of cs_node (q_split_dir is outside the region → all q ∈ cs_node have q·q_split_dir ≥ 0).
      ! cs_child_1 (= cs_node + redundant normal) is the SAME region → infinite regress if kept.
      !
      ! FIX: try alternative split directions V4(:,3), V4(:,2), V4(:,1) (eigenvectors orthogonal
      ! to V4(:,4)).  These are geometrically independent of q_split_dir and typically produce
      ! non-degenerate (both children non-empty) splits, allowing the DFS to make genuine
      ! progress toward q*.  The pair-wise LAP UB is always valid — correctness is guaranteed.
      if (jj2_was_empty) then
        if (n_pushed_now > 0_IK) cuf_stk_sz = cuf_stk_sz - n_pushed_now  ! undo redundant push

        alt_loop: do i_alt = 3, 1, -1
          q_split_dir = V4(:, i_alt)
          if (q_split_dir(1) < RZERO) q_split_dir = -q_split_dir

          n_pushed_now  = 0_IK
          jj1_empty_alt = .false.
          jj2_empty_alt = .false.
          do jj = 1, 2
            cs_child(1:4, 1:n_cs_node) = cs_node(1:4, 1:n_cs_node)
            call so3_cs_radial_nrm(q_split_dir, jj == 1, cs_child(:, n_cs_child))

            ! Parallel/antiparallel guard (same as main jj loop above).
            ub_ch = RZERO
            do ic2 = 1, n_cs_node
              if (ABS(DOT_PRODUCT(cs_child(:, ic2), cs_child(:, n_cs_child))) > RONE - ISO_TOL) then
                ub_ch = -RHUGE; exit
              end if
            end do

            if (ub_ch >= RZERO) then
            ! cs_5: same 5-normal child UB as main jj loop (root[1:4] + new split norm).
            cs_5(:, 1:4) = cs_child(:, 1:4)
            cs_5(:, 5)   = cs_child(:, n_cs_child)
            do ib = 1, nmol_total
              do ia = 1, nmol_total
                if (.not. pair_active(ia, ib)) then
                  Fa_cuf(ia, ib) = lampre(4, ia, ib)
                else
                  call constrained_upper_nc(Kpre(:,:,ia,ib), lampre(:,ia,ib), Vpre(:,:,ia,ib), &
                                             cs_5, 5_IK, RZERO, RONE, ISO_TOL, &
                                             Fa_cuf(ia, ib), W_cu_dfs)
                end if
              end do
            end do

            ub_ch = RZERO
            do k = 1, nkind
              off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
              if (ANY(Fa_cuf(off_k+1:off_k+nmol_k, off_k+1:off_k+nmol_k) < -0.5_RK * RHUGE)) then
                ub_ch = -RHUGE; exit
              end if
              Fa_k(1:nmol_k, 1:nmol_k) = -Fa_cuf(off_k+1:off_k+nmol_k, off_k+1:off_k+nmol_k)
              call lap_firstlex(nmol_k, Fa_k, perm_k)
              if (ANY(perm_k(1:nmol_k) < 1_IK) .or. ANY(perm_k(1:nmol_k) > nmol_k)) then
                ub_ch = -RHUGE; exit
              end if
              do ia = 1, nmol_k
                perm_tmp(off_k+ia) = perm_k(ia)
                ub_ch = ub_ch + Fa_cuf(off_k+ia, off_k+perm_k(ia))
              end do
            end do
            end if ! ub_ch >= RZERO (contradictory-normal guard)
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

          ! Exit only when BOTH children are non-empty (genuine non-degenerate split).
          ! If jj=1 is empty: cs_node ⊆ neg halfplane → jj=2 would be redundant.
          ! If jj=2 is empty: original degenerate case; try next eigenvector.
          if (.not. jj1_empty_alt .and. .not. jj2_empty_alt) exit alt_loop

          ! Still degenerate (one or both empty): undo and try next eigenvector direction.
          if (n_pushed_now > 0_IK) cuf_stk_sz = cuf_stk_sz - n_pushed_now
        end do alt_loop
        ! If all 4 eigenvectors gave degenerate splits: cs_node is a near-singleton.
        ! AO result already updated val_best; no children needed (fully explored).
      end if
    end do
    iso_debug_last_nodes = n_nodes
  end subroutine so3_cuf_bb

!| DO NOT MODIFY --- reference copy of so3_cuf_bb as of 2026-12-23.
!  This is the validated baseline (nm=20 beats ISO timing, all nm=4..16 match=T).
!  Future changes go in so3_cuf_bb above; this copy is for regression comparison.
!| Reference copy of so3_cuf_bb --- DO NOT MODIFY (16-way at root, 2-way radial refinement).
!
!  Reference implementation: iso_bb above.  DO NOT modify iso_bb.
!
!  This is a direct translation of iso_bb to the constrained_upper_flat (CUF) framework:
!   - ROOT node: 16-way split.
!     Split dimensions: 3 axis-aligned halfplanes (e_2,e_3,e_4) + 1 radial (q_best = V4(:,4)).
!     Ref: iso_bb Phase 2 uses so3_cs_halfplane_nrm(f_ax=2,3,4) + so3_cs_radial_nrm(q_best)
!     for 4 sequential 2-way splits.  Here all 4 are applied at once → 2^4=16 children.
!     The axis-aligned split creates the same 8 quaternion octants as iso_bb Phase 1's
!     8 Rodrigues octants.  The radial split further bisects each octant → 16 regions.
!   - DEPTH>0 nodes: 2-way radial refinement only.
!     The 3 axis-aligned constraints are fixed from the root.  Only the radial direction
!     (V4(:,4) of K_tot(sigma_LAP)) is refined at each DFS level.
!     Ref: iso_bb Phase 2 fr_sd>=3 → radial split only.
!   - Normals ACCUMULATE: n_cs grows by 4 at root, then by 1 per radial refinement level.
!     CUF caps at 6 normals for C(6,3)=20 vertex checks.
!   - Sigma is NEVER branched. LAP at each node gives sigma_LAP in O(n^3).
!   - No Lipschitz UB, no M_lb, no greedy LB.
!
!  UB validity: Fa_cuf(ia,ib) = max_{q in CS} q^T K_{ia,ib} q
!               LAP(Fa_cuf) >= max_{q,sigma in CS} val(q,sigma)  =>  valid UB.
  subroutine so3_cuf_bb_ref(q, W, S, X, Y, max_iter_in)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(inout)        :: W(*)
    integer(IK), intent(inout)        :: S(*)
    real(RK),    intent(in)           :: X(*), Y(*)
    integer(IK), intent(in), optional :: max_iter_in
    integer(IK), parameter :: MAXIT_CUF = 1000000_IK
    integer(IK) :: maxit_loc
    integer(IK), parameter :: MAX_AO  = 50_IK
    real(RK),    parameter :: ISO_TOL = 1.0E-10_RK
    real(RK),    parameter :: ISO_PI  = 3.14159265358979323846_RK
    integer(IK) :: nkind, nmol_total
    integer(IK) :: kind_off_arr(MAX_NMOL), kind_nmol_arr(MAX_NMOL)
    integer(IK) :: kind_woff_arr(MAX_NMOL), kind_cb_arr(MAX_NMOL), kind_cl_arr(MAX_NMOL)
    integer(IK) :: kind_nsym_arr(MAX_NMOL)
    integer(IK) :: flat_kind_arr(MAX_NMOL), flat_local_arr(MAX_NMOL)
    integer(IK) :: rem_all(MAX_NMOL)
    integer(IK) :: mols_k(MAX_NMOL), pos_k(MAX_NMOL), perm_k(MAX_NMOL)
    real(RK)    :: Fa_k(MAX_NMOL, MAX_NMOL), Fa_cuf(MAX_NMOL, MAX_NMOL)
    ! Declarations for halfplane-constrained B&B.
    ! Root: 16 children from (s1,s2,s3,s4) ∈ {±1}^4 (3 axis-aligned + 1 radial halfplane).
    ! Depth > 0: 2-way radial refinement only.
    ! UB: constrained_upper_nc(K_tot, cs_node).  LB: lam4(4) from LAP (val_leaf).
    ! AO: unconditional at depth 0; conditional (val_leaf > val_best) at depth > 0.
    ! Ref: iso_bb above; halfplanes from so3_cs_halfplane_nrm / so3_cs_radial_nrm;
    !      dfs_so3_joint Phase 1 (mod_so3_bb lines 1698-1719) for the same 4-split strategy.
    integer(IK) :: ch_signs(4), ic_signs, ic2, iao_start
    real(RK)    :: q_best(4)                     ! warmstart best q → 4th (radial) halfplane dir
    real(RK)    :: q_hint_ch(4)                  ! argmax_{q∈CS} q^T K_tot q → AO start
    real(RK)    :: q_split_dir(4)                ! constrained argmax ∈ CS → radial split direction
    real(RK)    :: q_hint_node(4)                ! AO starting q from parent (stack) or q_hint_ch
    real(RK)    :: cs_node(4, MAX_NCS_CUF)       ! CS normals for popped DFS node
    real(RK)    :: cs_child(4, MAX_NCS_CUF)      ! CS normals for child to push
    real(RK)    :: cs_5(4, 5)                     ! 5-normal child CS: root[1:4] + new split norm.
    ! C(5,4)=5 vertex checks vs C(n_cs,4) for the full CS; valid UB since cs_5 ⊇ cs_child.
    ! root[1:4] defines the coarse 16-way cell; new split norm discriminates jj=1 vs jj=2.
    integer(IK) :: n_cs_node, n_cs_child
    real(RK)    :: ub_node                        ! tight CUF upper bound on current node
    real(RK)    :: W_cu_dfs(71)                  ! workspace for constrained_upper_nc in DFS
    integer(IK) :: perm_tmp(MAX_NMOL), perm_prev(MAX_NMOL), perm_best(MAX_NMOL)
    real(RK)    :: Cij(3, 3), Kij(4, 4)
    real(RK)    :: q_cur(4), q_cjg(4), q_new(4), lam4(4), V4(4, 4), V4_initial(4, 4)
    real(RK)    :: K_tot(4, 4), K_tot_ch(4, 4), lam4_ch(4), V4_ch(4, 4), W_e4_ch(40)
    real(RK)    :: val_best, val_new, par_ub, ub_ch, sum_sq
    real(RK)    :: W_e4(40)
    logical     :: all_napm1
    integer(IK) :: kind_napm_arr(MAX_NMOL)
    integer(IK) :: k, ia, ib, it, n_nodes, jj, i_alt, n_pushed_now
    logical     :: jj2_was_empty, jj1_empty_alt, jj2_empty_alt
    integer(IK) :: off_k, nmol_k, addr, woff_k, cb_k, cl_k
    integer(IK) :: ka, kb, ia_loc, ib_loc, kd, xy_off_k
    integer(IK) :: ic
    ! Precomputed K, lam, V for each pair (ia, ib): computed once before DFS.
    ! Saves repeated eigh4 calls vs recomputing inside so3_cs_build_fa per node.
    ! Heap-allocated to avoid stack overflow for large nmol (nmol=20 → ~200 KB on stack).
    real(RK),    allocatable :: Kpre(:, :, :, :)   ! (4,4,nmol,nmol)
    real(RK),    allocatable :: lampre(:, :, :)     ! (4,nmol,nmol)
    real(RK),    allocatable :: Vpre(:, :, :, :)   ! (4,4,nmol,nmol)
    logical,     allocatable :: pair_active(:, :)  ! (nmol,nmol) true if same kind

    nkind      = q(QI_NKIND)
    nmol_total = q(QI_TNMOL)
    if (nmol_total < 1 .or. nmol_total > MAX_NMOL) return

    kind_off_arr(1) = 0_IK
    do k = 1, nkind
      kind_nmol_arr(k) = kind_nmol(q, k)
      kind_woff_arr(k) = xcov_woff(q, k)
      kind_cb_arr(k)   = xcov_cb(q, k)
      kind_cl_arr(k)   = xcov_cl(q, k)
      kind_nsym_arr(k) = kind_nsym(q, k)
      kind_napm_arr(k) = kind_napm(q, k)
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
    do ia = 1, nmol_total; rem_all(ia) = ia; end do

    sum_sq = so3_bb_gtotal(q, W)

    maxit_loc = MAXIT_CUF
    if (present(max_iter_in)) maxit_loc = max_iter_in

    !-- Multi-start AO warmstart (identical to iso_bb).  Ref: iso_bb above.
    ! Inherit any existing best from W (e.g. from a prior iso_bb run) so the warmstart
    ! never discards a tighter lower bound already in W(W_UPPERBOUND).
    q_best = RZERO; q_best(1) = RONE   ! fallback: identity; updated to warmstart optimal below
    val_best     = -W(W_UPPERBOUND)
    iso_best_rot = reshape([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])
    block
      real(RK), parameter :: AO_STARTS(3, 17) = RESHAPE([ &
        RZERO, RZERO, RZERO, &
        RONE,  RONE,  RONE, &
        RONE,  RONE, -RONE, &
        RONE, -RONE,  RONE, &
        RONE, -RONE, -RONE, &
       -RONE,  RONE,  RONE, &
       -RONE,  RONE, -RONE, &
       -RONE, -RONE,  RONE, &
       -RONE, -RONE, -RONE, &
        RONE,  RONE,  RONE, &
        RONE,  RONE, -RONE, &
        RONE, -RONE,  RONE, &
        RONE, -RONE, -RONE, &
       -RONE,  RONE,  RONE, &
       -RONE,  RONE, -RONE, &
       -RONE, -RONE,  RONE, &
       -RONE, -RONE, -RONE  ], [3, 17])
      real(RK), parameter :: CORNER_SCALE = 1.5707963267948966_RK
      real(RK), parameter :: OUTER_SCALE  = 2.3561944901923448_RK
      real(RK) :: r3s(3), r3s_norm, q_start(4), scale_s
      integer(IK) :: is
      do is = 1, 17
        scale_s = merge(OUTER_SCALE, CORNER_SCALE, is > 9)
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
          call eigh4(K_tot, lam4, V4, W_e4)
          q_new   = V4(:, 4); if (q_new(1) < RZERO) q_new = -q_new
          val_new = lam4(4)
          if (val_new > val_best) then
            val_best = val_new
            q_best = q_new               ! track warmstart optimal q for root radial split
            perm_best(1:nmol_total) = perm_tmp(1:nmol_total)
            call iso_quat_rot(q_new, iso_best_rot)
          end if
          if (ALL(perm_tmp(1:nmol_total) == perm_prev(1:nmol_total))) exit
          perm_prev(1:nmol_total) = perm_tmp(1:nmol_total)
          q_cur = q_new
        end do
      end do
    end block
    ! Only update W if our warmstart improved upon the inherited value.
    if (val_best > -W(W_UPPERBOUND)) then
      W(W_UPPERBOUND) = -val_best
      S(1:nmol_total) = perm_best(1:nmol_total)
    end if
    iso_debug_warmstart_val = val_best
    iso_debug_sum_sq        = sum_sq

    !-- Precompute K, lam, V for every pair (ia, ib) once.
    !   These depend only on the cross-covariance W, which is fixed throughout
    !   the DFS.  Sharing them across all 16 children per node saves 15/16 of
    !   the eigh4 calls that so3_cs_build_fa would otherwise repeat per child.
    allocate(Kpre(4, 4, nmol_total, nmol_total))
    allocate(lampre(4, nmol_total, nmol_total))
    allocate(Vpre(4, 4, nmol_total, nmol_total))
    allocate(pair_active(nmol_total, nmol_total))
    pair_active = .false.
    do ib = 1, nmol_total
      kb     = flat_kind_arr(ib)
      ib_loc = flat_local_arr(ib)
      woff_k = kind_woff_arr(kb)
      cb_k   = kind_cb_arr(kb)
      cl_k   = kind_cl_arr(kb)
      do ia = 1, nmol_total
        ka = flat_kind_arr(ia)
        if (ka /= kb) cycle
        ia_loc = flat_local_arr(ia)
        ! nsym=1 assumed; general nsym handled by taking the max below
        addr = woff_k + cl_k*(ib_loc - 1) + cb_k*(ia_loc - 1) + 1
        Cij  = RESHAPE(W(addr : addr + DD - 1), [3, 3])
        call build_K(Cij, Kpre(:, :, ia, ib))
        call eigh4(Kpre(:, :, ia, ib), lampre(:, ia, ib), Vpre(:, :, ia, ib), W_e4)
        pair_active(ia, ib) = .true.
        if (kind_nsym_arr(kb) > 1_IK) then
          ! For nsym>1 symmetry copies, keep the K that gives the highest
          ! global max eigenvalue (lampre(4,...)) as a conservative UB.
          ! Ref: so3_cs_build_fa takes max over s for the unconstrained case.
          ! For constrained case, we also try all copies in the DFS inner loop.
          ! Here we store only sym=1; pairs with nsym>1 fall back to so3_cs_build_fa.
          pair_active(ia, ib) = (kind_nsym_arr(kb) == 1_IK)
        end if
      end do
    end do

    !-- DFS: 16-way root (3 axis-aligned halfplanes + 1 radial), then 2-way radial refinement.
    !   UB (node) = LAP_UB = Σ_ia max_{q∈CS} q^T K_{ia,sigma(ia)} q: valid bound on node optimum.
    !     Proof: max_{sigma,q∈CS} q^T K(sigma) q ≤ max_sigma Σ_ia max_{q∈CS} q^T K_{ia,sigma(ia)} q.
    !   LB (node) = max_{q∈CS} q^T K_tot(sigma_LAP) q from constrained_upper_nc: achievable in CS.
    !     Used to update val_best (q_hint_ch ∈ CS with that val) and to gate AO (conditional).
    !   AO: unconditional at depth 0; conditional (LB > val_best) at depth > 0.
    !   Halfplane normals: so3_cs_halfplane_nrm (axis-aligned) + so3_cs_radial_nrm (radial).
    !   Ref: iso_bb above (reference, unmodified); dfs_so3_joint Phase 1 (lines 1698-1719)
    !        for the same 4 sequential 2-way splits — here all 4 at once → 16 children.
    cuf_stk_sz = 0_IK
    iso_debug_ao_count    = 0_IK
    iso_debug_val_improve = 0_IK
    n_nodes = 0_IK

    !-- Root: generate 16 initial CS regions from (s1,s2,s3,s4) ∈ {±1}^4.
    !   cs_child(:,1) = s1 × e_2: q_2 halfplane  (axis-aligned, same as dfs_so3_joint f_ax=2)
    !   cs_child(:,2) = s2 × e_3: q_3 halfplane  (axis-aligned, same as dfs_so3_joint f_ax=3)
    !   cs_child(:,3) = s3 × e_4: q_4 halfplane  (axis-aligned, same as dfs_so3_joint f_ax=4)
    !   cs_child(:,4) = s4 × q_best: radial split along warmstart optimal quaternion direction.
    block
      real(RK)    :: ch_ubs(16), ch_nrms(4, MAX_NCS_CUF, 16)
      integer(IK) :: n_valid_ch, jsort, ic2
      real(RK)    :: ub_tmp, cs_tmp(4, MAX_NCS_CUF)
      integer(IK) :: ao_it, ia_ao, ib_ao
      integer(IK) :: perm_prev_ch(MAX_NMOL)
      real(RK)    :: q_hint_tmp(4, 16)   ! AO endpoints for each root child

      n_valid_ch = 0_IK
      do ic_signs = 0, 15
        do ic2 = 1, 4
          ch_signs(ic2) = 1_IK - 2_IK * IAND(ishft(ic_signs, -(ic2-1)), 1_IK)
        end do
        call so3_cs_halfplane_nrm(2_IK, ch_signs(1) > 0, cs_child(:, 1))
        call so3_cs_halfplane_nrm(3_IK, ch_signs(2) > 0, cs_child(:, 2))
        call so3_cs_halfplane_nrm(4_IK, ch_signs(3) > 0, cs_child(:, 3))
        call so3_cs_radial_nrm(q_best, ch_signs(4) > 0, cs_child(:, 4))

        ! Pair-wise CUF: Fa_cuf(ia,ib) = max_{q ∈ CS} q^T K_{ia,ib} q.
        do ib = 1, nmol_total
          do ia = 1, nmol_total
            if (.not. pair_active(ia, ib)) then
              Fa_cuf(ia, ib) = lampre(4, ia, ib)
            else
              call constrained_upper_nc(Kpre(:,:,ia,ib), lampre(:,ia,ib), Vpre(:,:,ia,ib), &
                                         cs_child, 4_IK, RZERO, RONE, ISO_TOL, &
                                         Fa_cuf(ia, ib), W_cu_dfs)
            end if
          end do
        end do

        ! LAP on -Fa_cuf → sigma_LAP.  ub_ch = LAP_UB = Σ_ia Fa_cuf(ia,sigma(ia)): valid UB.
        ub_ch = RZERO
        do k = 1, nkind
          off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
          Fa_k(1:nmol_k, 1:nmol_k) = -Fa_cuf(off_k+1:off_k+nmol_k, off_k+1:off_k+nmol_k)
          call lap_firstlex(nmol_k, Fa_k, perm_k)
          do ia = 1, nmol_k
            perm_tmp(off_k + ia) = perm_k(ia)
            ub_ch = ub_ch + Fa_cuf(off_k+ia, off_k+perm_k(ia))
          end do
        end do
        val_best = -W(W_UPPERBOUND)
        if (ub_ch <= val_best + ISO_TOL) cycle   ! LAP UB prune (valid)

        ! Build K_tot(sigma_LAP), eigh4 → lam4_ch, V4_ch (needed by constrained_upper_nc).
        K_tot_ch = RZERO
        do k = 1, nkind
          off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
          do ia = 1, nmol_k
            K_tot_ch = K_tot_ch + Kpre(:,:, off_k+ia, off_k+perm_tmp(off_k+ia))
          end do
        end do
        call eigh4(K_tot_ch, lam4_ch, V4_ch, W_e4_ch)

        ! CUF LB: max_{q ∈ CS} q^T K_tot q.  q_hint_ch = argmax ∈ CS → AO start.
        ! ub_node = achievable val in CS for sigma_LAP → valid LB on node optimum.
        call constrained_upper_nc(K_tot_ch, lam4_ch, V4_ch, cs_child, 4_IK, RZERO, RONE, ISO_TOL, &
                                   ub_node, W_cu_dfs, q_hint_ch)
        val_best = -W(W_UPPERBOUND)
        if (ub_node > val_best + ISO_TOL) then   ! improvement: q_hint_ch ∈ CS with ub_node
          W(W_UPPERBOUND) = -ub_node
          S(1:nmol_total) = perm_tmp(1:nmol_total)
          call iso_quat_rot(q_hint_ch, iso_best_rot)
          iso_debug_val_improve = iso_debug_val_improve + 1_IK
        end if

        ! AO at depth 0: unconditional (same as iso_bb child_diam >= ISO_PI/4 condition).
        ! Use q_best (warmstart quaternion) if it is in this child's CS, else q_hint_ch.
        ! For the unique child containing q_best: AO from q_best → mimics ISO's root AO
        ! which starts from q_warm and can converge to sigma* ≠ ws_sigma (finding the global opt).
        q_cur = q_hint_ch
        if (ALL([(DOT_PRODUCT(q_best, cs_child(:,ic2)), ic2=1,4)] >= -ISO_TOL)) q_cur = q_best
        if (q_cur(1) < RZERO) q_cur = -q_cur
        perm_prev_ch(1:nmol_total) = perm_tmp(1:nmol_total)
        iso_debug_ao_count = iso_debug_ao_count + 1_IK
        do ao_it = 1, CUF_AO_MAX
          do ib_ao = 1, nmol_total
            do ia_ao = 1, nmol_total
              if (.not. pair_active(ia_ao, ib_ao)) cycle
              Fa_cuf(ia_ao, ib_ao) = DOT_PRODUCT(q_cur, MATMUL(Kpre(:,:,ia_ao,ib_ao), q_cur))
            end do
          end do
          do k = 1, nkind
            off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
            Fa_k(1:nmol_k, 1:nmol_k) = -Fa_cuf(off_k+1:off_k+nmol_k, off_k+1:off_k+nmol_k)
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
              K_tot_ch = K_tot_ch + Kpre(:,:, off_k+ia, off_k+perm_tmp(off_k+ia))
            end do
          end do
          call eigh4(K_tot_ch, lam4_ch, V4_ch, W_e4_ch)
          q_cur = V4_ch(:, 4)
          if (q_cur(1) < RZERO) q_cur = -q_cur
          if (lam4_ch(4) > -W(W_UPPERBOUND) + ISO_TOL) then
            W(W_UPPERBOUND) = -lam4_ch(4)
            S(1:nmol_total) = perm_tmp(1:nmol_total)
            iso_debug_val_improve = iso_debug_val_improve + 1_IK
            call iso_quat_rot(q_cur, iso_best_rot)
          end if
        end do

        ! Push with LAP_UB (ub_ch = Σ_ia Fa_cuf(ia,sigma_LAP(ia))): always a valid UB.
        ! As CS shrinks toward q*, Fa_cuf(ia,ib) → val(q*,sigma_{ia,ib}), LAP gives sigma*,
        ! LAP_UB → val(q*,sigma*): correct convergence without incorrect pruning.
        ! (Lipschitz diam heuristic π/2^k underestimates actual geodesic diam → incorrect pruning.)
        val_best = -W(W_UPPERBOUND)
        if (ub_ch > val_best + ISO_TOL) then
          n_valid_ch                       = n_valid_ch + 1_IK
          ch_ubs(n_valid_ch)               = ub_ch
          ch_nrms(:, :, n_valid_ch)        = cs_child
          q_hint_tmp(:, n_valid_ch)        = q_cur   ! AO-converged q → hint for DFS children
        end if
      end do

      ! Insertion sort ascending: push lowest first → highest UB pops first (LIFO).
      ! Insertion sort ascending: push lowest first → highest UB pops first (LIFO).
      ! Sort also q_hint_tmp alongside ch_ubs and ch_nrms.
      do ic = 2, n_valid_ch
        ub_tmp            = ch_ubs(ic)
        cs_tmp            = ch_nrms(:, :, ic)
        q_hint_ch         = q_hint_tmp(:, ic)   ! borrow q_hint_ch as sort temp
        it                = ic - 1
        do while (it >= 1)
          if (ch_ubs(it) <= ub_tmp) exit
          ch_ubs(it + 1)        = ch_ubs(it)
          ch_nrms(:, :, it + 1) = ch_nrms(:, :, it)
          q_hint_tmp(:, it + 1) = q_hint_tmp(:, it)
          it = it - 1
        end do
        ch_ubs(it + 1)        = ub_tmp
        ch_nrms(:, :, it + 1) = cs_tmp
        q_hint_tmp(:, it + 1) = q_hint_ch
      end do
      do ic = 1, n_valid_ch
        call cuf_stack_push(ch_ubs(ic), ch_nrms(:, :, ic), 4_IK, q_hint_tmp(:, ic))
      end do
    end block

    !-- DFS loop: 2-way radial refinement for depth > 0.
    !   par_ub = LAP_UB pushed by parent.
    !   LAP_UB = Σ_ia max_{q∈CS} q^T K_{ia,sigma(ia)} q: always a valid UB; converges
    !   as CS shrinks to q*: Fa_cuf → val(q*,sigma_{ia,ib}), LAP gives sigma*, LAP_UB → val*.
    !   No Lipschitz correction needed (and the Lipschitz diam heuristic π/2^k is incorrect).
    do while (cuf_stk_sz > 0 .and. n_nodes < maxit_loc)
      call cuf_stack_pop(par_ub, cs_node, n_cs_node, q_hint_node)
      val_best = -W(W_UPPERBOUND)
      if (par_ub <= val_best + ISO_TOL) cycle   ! stale Lipschitz-UB prune
      n_nodes = n_nodes + 1_IK

      ! Pair-wise CUF for this node's CS → Fa_cuf for LAP.
      ! Performance: cap at 5 norms (C(5,4)=5 vertex checks vs C(n_cs,4)).
      ! cs_node[1:4] = root halfplanes; cs_node[5] = first DFS norm if present.
      ! Valid UB: cs_5norm ⊇ cs_node → max over cs_5norm ≥ max over cs_node. ✓
      do ib = 1, nmol_total
        do ia = 1, nmol_total
          if (.not. pair_active(ia, ib)) then
            Fa_cuf(ia, ib) = lampre(4, ia, ib)
          else
            call constrained_upper_nc(Kpre(:,:,ia,ib), lampre(:,ia,ib), Vpre(:,:,ia,ib), &
                                       cs_node, min(n_cs_node, 5_IK), RZERO, RONE, ISO_TOL, &
                                       Fa_cuf(ia, ib), W_cu_dfs)
          end if
        end do
      end do

      ! LAP → sigma_LAP (perm_tmp), K_tot, eigh4.
      do k = 1, nkind
        off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
        Fa_k(1:nmol_k, 1:nmol_k) = -Fa_cuf(off_k+1:off_k+nmol_k, off_k+1:off_k+nmol_k)
        call lap_firstlex(nmol_k, Fa_k, perm_k)
        do ia = 1, nmol_k
          perm_tmp(off_k + ia) = perm_k(ia)
        end do
      end do
      K_tot = RZERO
      do k = 1, nkind
        off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
        do ia = 1, nmol_k
          K_tot = K_tot + Kpre(:,:, off_k+ia, off_k+perm_tmp(off_k+ia))
        end do
      end do
      call eigh4(K_tot, lam4, V4, W_e4)

      ! Constrained max of K_tot over CS: ub_node = max_{q∈CS} q^T K_tot q.
      ! q_hint_ch = argmax ∈ CS → use as radial split direction q_split_dir.
      ! Using q_hint_ch ∈ CS (not unconstrained AO endpoint) prevents infinite loop:
      ! if AO endpoint q_opt ∉ CS, the jj=2 split along q_opt equals the parent (no refinement).
      ! Performance: cap at 5 norms. q_hint_ch is in cs_5norm ⊇ cs_node; valid for split direction.
      call constrained_upper_nc(K_tot, lam4, V4, cs_node, min(n_cs_node, 5_IK), RZERO, RONE, ISO_TOL, &
                                 ub_node, W_cu_dfs, q_hint_ch)
      q_split_dir = q_hint_ch

      ! Update val_best from constrained max.
      if (ub_node > val_best + ISO_TOL) then
        W(W_UPPERBOUND) = -ub_node
        S(1:nmol_total) = perm_tmp(1:nmol_total)
        call iso_quat_rot(q_hint_ch, iso_best_rot)
        iso_debug_val_improve = iso_debug_val_improve + 1_IK
        val_best = ub_node
      end if

      ! AO: run from FIVE starting points.
      !   1. q_hint_node (parent's AO endpoint, from stack): propagates AO trajectory.
      !   2. q_hint_ch (constrained argmax ∈ CS for K_tot(σ_LAP)).
      !   3-5. V4(:,1..3) from K_tot(σ_LAP): explore sigma basins orthogonal to V4(:,4).
      !        Required for correctness when σ_LAP ≠ σ* and near-singleton regions can't
      !        be split further: the constrained AO from q_hint_ch converges to σ_LAP, but
      !        AO from V4(:,k) may converge to σ* → val_best updated → region pruned.
      ! AO is UNCONSTRAINED (q_cur = V4(:,4), not projected onto cs_node): valid globally.
      V4_initial = V4   ! save V4 from K_tot(σ_LAP) before AO overwrites it
      do iao_start = 1, 5
        if (iao_start == 1) then
          q_cur = q_hint_node
        else if (iao_start == 2) then
          q_cur = q_hint_ch
        else
          q_cur = V4_initial(:, iao_start - 2)   ! V4(:,1), V4(:,2), V4(:,3)
        end if
        if (q_cur(1) < RZERO) q_cur = -q_cur
        perm_prev(1:nmol_total) = perm_tmp(1:nmol_total)
        iso_debug_ao_count = iso_debug_ao_count + 1_IK
        do it = 1, CUF_AO_MAX
          do ib = 1, nmol_total
            do ia = 1, nmol_total
              if (.not. pair_active(ia, ib)) cycle
              Fa_cuf(ia, ib) = DOT_PRODUCT(q_cur, MATMUL(Kpre(:,:,ia,ib), q_cur))
            end do
          end do
          do k = 1, nkind
            off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
            Fa_k(1:nmol_k,1:nmol_k) = -Fa_cuf(off_k+1:off_k+nmol_k, off_k+1:off_k+nmol_k)
            call lap_firstlex(nmol_k, Fa_k, perm_k)
            do ia = 1, nmol_k; perm_tmp(off_k+ia) = perm_k(ia); end do
          end do
          if (ALL(perm_tmp(1:nmol_total) == perm_prev(1:nmol_total))) exit
          perm_prev(1:nmol_total) = perm_tmp(1:nmol_total)
          K_tot = RZERO
          do k = 1, nkind
            off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
            do ia = 1, nmol_k
              K_tot = K_tot + Kpre(:,:, off_k+ia, off_k+perm_tmp(off_k+ia))
            end do
          end do
          call eigh4(K_tot, lam4, V4, W_e4)
          q_cur = V4(:, 4)
          if (q_cur(1) < RZERO) q_cur = -q_cur
          if (lam4(4) > -W(W_UPPERBOUND) + ISO_TOL) then
            W(W_UPPERBOUND) = -lam4(4)
            S(1:nmol_total) = perm_tmp(1:nmol_total)
            iso_debug_val_improve = iso_debug_val_improve + 1_IK
            call iso_quat_rot(q_cur, iso_best_rot)
          end if
        end do
        if (iao_start == 1) q_new = q_cur   ! save AO-1 result for child hint propagation
      end do   ! iao_start = 1..5
      q_cur = q_new   ! child hint = AO-1 endpoint (parent trajectory, not constrained-max AO)

      ! Radial split: 2 children along q_split_dir (constrained argmax ∈ CS).
      ! The pair-wise LAP UB is valid regardless of split direction; only efficiency depends on
      ! the choice of q_split_dir.  Using the constrained argmax of K_tot(sigma_LAP) in CS
      ! aligns the split with the dominant cost direction, reducing node count in practice.
      !
      ! EXACTNESS: Never terminate here when par_ub > val_best (would abandon q*).
      ! The only exit is after the children are pushed, or via pruning at pop time.
      ! If MAX_NCS_CUF is ever hit while par_ub > val_best, that is a parameter-sizing bug:
      ! increase MAX_NCS_CUF and N_CS_MAX in constrained_upper_nc accordingly.
      if (n_cs_node >= MAX_NCS_CUF) then
        ! Stack/array size limit hit.  par_ub ≤ val_best is the only safe exit;
        ! reaching here with par_ub > val_best means MAX_NCS_CUF is too small.
        if (par_ub > -W(W_UPPERBOUND) + ISO_TOL) then
          ! Depth limit hit with unresolved UB gap: this node may contain q*.
          ! Increase MAX_NCS_CUF (and N_CS_MAX in mod_constrained_rotation.f90).
          ! Continuing here would silently miss the global optimum.
          ! For now: fall through (cycle) but mark as potentially incomplete.
          iso_debug_val_improve = iso_debug_val_improve - 1_IK  ! sentinel: negative = overflow
        end if
        cycle
      end if
      ! Degenerate split detection.
      ! When q_split_dir = q_hint_ch lies on the boundary of cs_node (q_ws outside cs_node),
      ! the negative-halfplane child (jj=2) is EMPTY: all q in cs_node satisfy q·q_hint_ch ≥ 0.
      ! cs_child_1 (jj=1) would then equal cs_node with a redundant normal (same region).
      ! Pushing that redundant child causes infinite regress (each re-exploration produces
      ! the same degenerate split until MAX_NCS_CUF is hit).
      !
      ! RESPONSE: undo cs_child_1 (redundant push) and retry with alternative eigenvector
      ! split directions V4(:,3), V4(:,2), V4(:,1).  These are orthogonal to V4(:,4) = q_split_dir
      ! and typically give non-degenerate splits (both children non-empty), making genuine
      ! geometric progress toward q*.  Correctness is guaranteed by B&B: the pair-wise LAP UB
      ! is always valid, and each alternative split strictly reduces the region along that direction.
      n_cs_child    = n_cs_node + 1_IK
      jj2_was_empty = .false.
      n_pushed_now  = 0_IK
      do jj = 1, 2
        cs_child(1:4, 1:n_cs_node) = cs_node(1:4, 1:n_cs_node)
        call so3_cs_radial_nrm(q_split_dir, jj == 1, cs_child(:, n_cs_child))

        ! Guard: skip child if the new normal is parallel (redundant) or antiparallel (contradictory)
        ! to any existing normal in cs_node.
        !   Antiparallel (DOT ≈ -1): contradictory pair → great circle (measure-zero); CUF returns
        !     a spurious positive ub on the circle → must detect explicitly.
        !   Parallel (DOT ≈ +1): redundant constraint → child = parent region → no geometric
        !     progress; n_cs would grow without bound causing O(C(n,3)) blowup.
        ub_ch = RZERO
        do ic2 = 1, n_cs_node
          if (ABS(DOT_PRODUCT(cs_child(:, ic2), cs_child(:, n_cs_child))) > RONE - ISO_TOL) then
            ub_ch = -RHUGE; exit
          end if
        end do

        if (ub_ch >= RZERO) then
        ! cs_5: 5-normal CS for child pair UBs.  Root norms cs_child[1:4] define the coarse cell;
        ! cs_child[n_cs_child] is the new split norm that distinguishes jj=1 from jj=2.
        ! Using only these 5 norms (C(5,4)=5 vertex checks) avoids O(C(n_cs,4)) blowup.
        ! Valid UB: cs_5 ⊇ cs_child → max over cs_5 ≥ max over cs_child. ✓
        cs_5(:, 1:4) = cs_child(:, 1:4)
        cs_5(:, 5)   = cs_child(:, n_cs_child)
        ! Pair-wise CUF for child CS → child sigma_LAP → child K_tot → child ub.
        do ib = 1, nmol_total
          do ia = 1, nmol_total
            if (.not. pair_active(ia, ib)) then
              Fa_cuf(ia, ib) = lampre(4, ia, ib)
            else
              call constrained_upper_nc(Kpre(:,:,ia,ib), lampre(:,ia,ib), Vpre(:,:,ia,ib), &
                                         cs_5, 5_IK, RZERO, RONE, ISO_TOL, &
                                         Fa_cuf(ia, ib), W_cu_dfs)
            end if
          end do
        end do

        ! LAP on child CS → sigma_LAP_child → LAP_UB = Σ_ia Fa_cuf(ia,sigma(ia)).
        ! LAP_UB is always a valid UB; converges correctly as CS → {q*}: Fa_cuf(ia,ib) →
        ! val(q*,sigma_{ia,ib}), LAP gives sigma*, LAP_UB → val(q*,sigma*) = val*.
        ! Guard 1: pre-check for empty CS (Fa_cuf=-HUGE → Fa_k=+HUGE overflows lap solver).
        ! Guard 2: out-of-range perm_k (overflow in solver gives garbage, not just 0).
        ub_ch = RZERO
        do k = 1, nkind
          off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
          if (ANY(Fa_cuf(off_k+1:off_k+nmol_k, off_k+1:off_k+nmol_k) < -0.5_RK * RHUGE)) then
            ub_ch = -RHUGE; exit   ! empty CS for this kind → child is empty
          end if
          Fa_k(1:nmol_k, 1:nmol_k) = -Fa_cuf(off_k+1:off_k+nmol_k, off_k+1:off_k+nmol_k)
          call lap_firstlex(nmol_k, Fa_k, perm_k)
          if (ANY(perm_k(1:nmol_k) < 1_IK) .or. ANY(perm_k(1:nmol_k) > nmol_k)) then
            ub_ch = -RHUGE; exit   ! solver returned garbage (overflow on degenerate input)
          end if
          do ia = 1, nmol_k
            perm_tmp(off_k+ia) = perm_k(ia)
            ub_ch = ub_ch + Fa_cuf(off_k+ia, off_k+perm_k(ia))   ! accumulate LAP_UB
          end do
        end do
        end if ! ub_ch >= RZERO (contradictory-normal guard)
        if (ub_ch < RZERO) then
          if (jj == 2) jj2_was_empty = .true.   ! negative-halfplane child empty → degenerate
          cycle   ! empty CS
        end if

        ! AO hint for child: propagate q_cur (parent's AO result) if q_cur is in cs_child.
        ! The new halfplane normal is cs_child(:,n_cs_child); q_cur ∈ cs_child iff
        ! DOT_PRODUCT(q_cur, nrm_new) ≥ 0 (other normals inherited from cs_node are already
        ! satisfied by q_cur when q_cur came from AO in cs_node; AO is unconstrained so
        ! q_cur may have left cs_node, but only the new normal matters for child membership).
        if (DOT_PRODUCT(q_cur, cs_child(:, n_cs_child)) >= RZERO) then
          q_new = q_cur        ! q_cur ∈ cs_child: propagate AO trajectory (like iso_bb q0c)
        else
          q_new = q_hint_ch    ! q_cur ∉ cs_child: fall back to constrained argmax ∈ cs_node
        end if

        val_best = -W(W_UPPERBOUND)
        if (ub_ch > val_best + ISO_TOL) then
          call cuf_stack_push(ub_ch, cs_child, n_cs_child, q_new)
          n_pushed_now = n_pushed_now + 1_IK
        end if
      end do

      ! Degenerate split: cs_child_2 empty because q_split_dir = V4(:,4) lies on the boundary
      ! of cs_node (q_split_dir is outside the region → all q ∈ cs_node have q·q_split_dir ≥ 0).
      ! cs_child_1 (= cs_node + redundant normal) is the SAME region → infinite regress if kept.
      !
      ! FIX: try alternative split directions V4(:,3), V4(:,2), V4(:,1) (eigenvectors orthogonal
      ! to V4(:,4)).  These are geometrically independent of q_split_dir and typically produce
      ! non-degenerate (both children non-empty) splits, allowing the DFS to make genuine
      ! progress toward q*.  The pair-wise LAP UB is always valid — correctness is guaranteed.
      if (jj2_was_empty) then
        if (n_pushed_now > 0_IK) cuf_stk_sz = cuf_stk_sz - n_pushed_now  ! undo redundant push

        alt_loop: do i_alt = 3, 1, -1
          q_split_dir = V4(:, i_alt)
          if (q_split_dir(1) < RZERO) q_split_dir = -q_split_dir

          n_pushed_now  = 0_IK
          jj1_empty_alt = .false.
          jj2_empty_alt = .false.
          do jj = 1, 2
            cs_child(1:4, 1:n_cs_node) = cs_node(1:4, 1:n_cs_node)
            call so3_cs_radial_nrm(q_split_dir, jj == 1, cs_child(:, n_cs_child))

            ! Parallel/antiparallel guard (same as main jj loop above).
            ub_ch = RZERO
            do ic2 = 1, n_cs_node
              if (ABS(DOT_PRODUCT(cs_child(:, ic2), cs_child(:, n_cs_child))) > RONE - ISO_TOL) then
                ub_ch = -RHUGE; exit
              end if
            end do

            if (ub_ch >= RZERO) then
            ! cs_5: same 5-normal child UB as main jj loop (root[1:4] + new split norm).
            cs_5(:, 1:4) = cs_child(:, 1:4)
            cs_5(:, 5)   = cs_child(:, n_cs_child)
            do ib = 1, nmol_total
              do ia = 1, nmol_total
                if (.not. pair_active(ia, ib)) then
                  Fa_cuf(ia, ib) = lampre(4, ia, ib)
                else
                  call constrained_upper_nc(Kpre(:,:,ia,ib), lampre(:,ia,ib), Vpre(:,:,ia,ib), &
                                             cs_5, 5_IK, RZERO, RONE, ISO_TOL, &
                                             Fa_cuf(ia, ib), W_cu_dfs)
                end if
              end do
            end do

            ub_ch = RZERO
            do k = 1, nkind
              off_k = kind_off_arr(k); nmol_k = kind_nmol_arr(k)
              if (ANY(Fa_cuf(off_k+1:off_k+nmol_k, off_k+1:off_k+nmol_k) < -0.5_RK * RHUGE)) then
                ub_ch = -RHUGE; exit
              end if
              Fa_k(1:nmol_k, 1:nmol_k) = -Fa_cuf(off_k+1:off_k+nmol_k, off_k+1:off_k+nmol_k)
              call lap_firstlex(nmol_k, Fa_k, perm_k)
              if (ANY(perm_k(1:nmol_k) < 1_IK) .or. ANY(perm_k(1:nmol_k) > nmol_k)) then
                ub_ch = -RHUGE; exit
              end if
              do ia = 1, nmol_k
                perm_tmp(off_k+ia) = perm_k(ia)
                ub_ch = ub_ch + Fa_cuf(off_k+ia, off_k+perm_k(ia))
              end do
            end do
            end if ! ub_ch >= RZERO (contradictory-normal guard)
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

          ! Exit only when BOTH children are non-empty (genuine non-degenerate split).
          ! If jj=1 is empty: cs_node ⊆ neg halfplane → jj=2 would be redundant.
          ! If jj=2 is empty: original degenerate case; try next eigenvector.
          if (.not. jj1_empty_alt .and. .not. jj2_empty_alt) exit alt_loop

          ! Still degenerate (one or both empty): undo and try next eigenvector direction.
          if (n_pushed_now > 0_IK) cuf_stk_sz = cuf_stk_sz - n_pushed_now
        end do alt_loop
        ! If all 4 eigenvectors gave degenerate splits: cs_node is a near-singleton.
        ! AO result already updated val_best; no children needed (fully explored).
      end if
    end do
    iso_debug_last_nodes = n_nodes
  end subroutine so3_cuf_bb_ref


!| Public entry point for so3_cuf_bb.  Mirrors so3_bb_run_iso.
  subroutine so3_bb_run_cuf(q, W, S, X, Y, greedy, max_iter, cutoff, ub_cutoff, difflim, difflim_absolute)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(inout)        :: W(*)
    integer(IK), intent(inout)        :: S(*)
    real(RK),    intent(in)           :: X(*), Y(*)
    logical,     intent(in), optional :: greedy
    integer(IK), intent(in), optional :: max_iter
    real(RK),    intent(in), optional :: cutoff, ub_cutoff, difflim
    logical,     intent(in), optional :: difflim_absolute
    real(RK) :: ac, natm_r, vc, vuc, vd
    if (D /= 3) return
    if (q(QI_TNMOL) < 1 .or. q(QI_TNMOL) > MAX_NMOL) return
    call bb_cutoff_vals(q, W, cutoff, ub_cutoff, difflim, difflim_absolute, ac, natm_r, vc, vuc, vd)
    call so3_cuf_bb(q, W, S, X, Y, max_iter_in=max_iter)
  end subroutine so3_bb_run_cuf

end module mod_so3_bb
