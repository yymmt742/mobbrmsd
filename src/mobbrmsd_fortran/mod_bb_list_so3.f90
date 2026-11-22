!| SO3 Branch-and-Bound for RMSD minimisation (XD version).
!  For D=3: runs the full quaternion SO3 DFS.  For D/=3: setup fills xcov, run is a no-op.
!  Interface: q(*) static params, W(*) real workspace (xcov + UB), S(*) integer state (best perm).
module mod_bb_list_so3
  use mod_dimspec_functions, only: D, DD, compute_com
  use mod_constrained_rotation, only: build_K, eigh4, constrained_upper, &
                                      constrained_upper_flat, constrained_upper_rad, &
                                      constrained_upper_rad_full
  use mod_Hungarian, only: Hungarian
  use mod_so3_axis, only: so3_axis, sb_init, sb_axis, sb_update, sb_split_pair, &
                          rad_init, rad_decode, rad_midpoint_r, rad_update
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_bb_block, only: bb_block, bb_block_init, bb_block_destroy
  use mod_bb_list, only: vanilla_bb_list => bb_list, &
                          vanilla_bb_list_init => bb_list_init, &
                          vanilla_bb_list_destroy => bb_list_destroy, &
                          bb_list_memsize, bb_list_setup, bb_list_run, &
                          bb_list_INDEX_TO_UPPERBOUND, &
                          bb_list_collect_sigma_classes, &
                          bb_list_collect_sigma_star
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
  public :: bb_list_so3_run
  public :: bb_list_so3_run_joint
  public :: bb_list_so3_run_iso
  public :: iso_debug_last_nodes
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

  ! SO3 DFS parameters
  ! D_CONV_E: depth-based fallback leaf threshold (matches bac201e semantics for the 4-cycle DFS).
  ! 4-cycle: phases 0-2 add a halfplane constraint each, phase 3 is a radial split (no new constraint).
  ! D_CONV_E=20 → ~17 halfplane constraints at leaf ≈ bac201e's 10 constraints with adaptive splitting.
  integer(IK), parameter :: D_CONV_E = 20_IK
  integer(IK), parameter :: MAX_NCS_E = 60_IK
  integer(IK), parameter :: STK_SIZE_E = 80_IK
  real(RK), parameter :: SO3_TOL = 1.0E-8_RK
  ! Convergence: leaf when CU(K_perm, CS) ≥ LAP_UB - CU_CONV_TOL (gap ≈ 0 → perm is CS-optimal)
  real(RK), parameter :: CU_CONV_TOL = 1.0E-6_RK
  integer(IK), parameter :: MAX_NMOL = 20_IK
  integer(IK), parameter :: ISO_KMAX = 20_IK

  !| Debug: when > 0, DFS exits early after this many nodes (for distribution studies).
  integer(IK) :: so3_debug_max_nodes  = 0_IK
  !| Debug: node count after last DFS run (read by caller for distribution studies).
  integer(IK) :: so3_debug_last_nodes = 0_IK
  !| Debug: when > 0, write per-node trace to stderr (unit 0) for DFS visualization.
  !  Format: N,{id},{depth},{ncs},{c0..cncs-1 each w x y z},{LB},{UB},{status},{qrep 4 values}
  !  status: P=pruned(CU), R=pruned(radial), L=leaf, E=expanded
  integer(IK) :: so3_debug_trace = 0_IK
  !| Depth histogram: so3_debug_depth_hist(d) = total nodes visited at depth d across all runs.
  !  Reset by the caller before a run series. Size = DEPTH_HIST_SZ.
  integer(IK), parameter :: DEPTH_HIST_SZ = 128_IK
  integer(IK) :: so3_debug_depth_hist(0:DEPTH_HIST_SZ - 1) = 0_IK
  !| Forced leaf counter: incremented when a leaf is created solely by D_CONV_E (not gap/delta).
  !  Reset at the start of each dfs_so3 call.
  integer(IK) :: so3_debug_forced_leaves = 0_IK
  !| Tight B&B prune counter: nodes pruned by tight bound (max_σ cu(K_σ,CS) < val_best).
  !  Reset at the start of each dfs_so3 call.
  integer(IK) :: so3_debug_tight_prunes = 0_IK
  ! σ-class data for combined SO3 bound (single-kind, D=3 only).
  ! Populated in bb_list_so3_setup after vanilla greedy descent.
  integer(IK), parameter :: MAX_SIGMA_K = 50_IK
  integer(IK)            :: n_sigma_classes = 0_IK
  real(RK)               :: sigma_class_K4(4, 4, MAX_SIGMA_K)
  real(RK)               :: sigma_class_lam(4, MAX_SIGMA_K)
  real(RK)               :: sigma_class_V(4, 4, MAX_SIGMA_K)
  real(RK)               :: sigma_class_lap_rem(MAX_SIGMA_K)
  ! Precomputed max full-sphere potential = max_k(lam(4,k)+lap_rem(k)) and sigma_star's lam(4).
  ! Used for a cheap O(1) check in DFS: if max_potential < val_best → prune without CU calls.
  real(RK)               :: sigma_class_max_potential = -RHUGE
  ! σ* (greedy-selected path): full C matrix, K4/lam/V; LAP_rem = 0.
  logical                :: have_sigma_star = .false.
  real(RK)               :: sigma_star_K4(4, 4)
  real(RK)               :: sigma_star_lam(4)
  real(RK)               :: sigma_star_V(4, 4)
  integer(IK)            :: sigma_star_perm(MAX_NMOL)
  !| Leaf q_star trace: records the DFS leaf's cost-optimal quaternion for each leaf.
  integer(IK), parameter :: MAX_LEAF_TRACE = 5000_IK
  integer(IK) :: so3_debug_leaf_count = 0_IK
  real(RK)    :: so3_debug_leaf_q(4, MAX_LEAF_TRACE) = RZERO
  integer(IK) :: so3_debug_leaf_forced(MAX_LEAF_TRACE) = 0_IK
  !| Streaming grid-point classifier: load query points before a DFS run; each leaf checks them.
  !  After the run, so3_debug_grid_result(i) = 0 (natural) or 1 (forced).
  !  -1 means q_pt is outside every leaf CS (can happen for points outside the DFS hemisphere).
  integer(IK), parameter :: MAX_GRID_PTS = 4096_IK
  integer(IK) :: so3_debug_grid_ngrid = 0_IK
  real(RK)    :: so3_debug_grid_pts(4, MAX_GRID_PTS) = RZERO
  integer(IK) :: so3_debug_grid_result(MAX_GRID_PTS) = -1_IK
  public :: so3_debug_max_nodes, so3_debug_last_nodes, so3_debug_trace
  public :: so3_debug_depth_hist, DEPTH_HIST_SZ
  public :: so3_debug_forced_leaves, so3_debug_tight_prunes
  public :: MAX_LEAF_TRACE, so3_debug_leaf_count, so3_debug_leaf_q, so3_debug_leaf_forced
  public :: MAX_GRID_PTS, so3_debug_grid_ngrid, so3_debug_grid_pts, so3_debug_grid_result

  !--- IsometryOpt B&B heap (Rodrigues ball, 8-way cubic split) ---
  integer(IK), parameter :: ISO_HP_MAX = 100000_IK
  integer(IK), save      :: iso_hp_sz = 0_IK
  real(RK),    save      :: iso_hp_lb(ISO_HP_MAX)   ! min-heap key (LB_SSD)
  real(RK),    save      :: iso_hp_ub(ISO_HP_MAX)   ! UB (stale check)
  real(RK),    save      :: iso_hp_r3(3, ISO_HP_MAX)
  real(RK),    save      :: iso_hp_d(ISO_HP_MAX)
  integer(IK), save      :: iso_debug_last_nodes = 0_IK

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
    S(1:q(QI_TNMOL)) = 0_IK
    do k = 1, q(QI_NKIND)
      call xcov_setup_kind(q, k, W, X(xy_kind_off(q, k)), Y(xy_kind_off(q, k)))
    end do
    ! Initialise W(W_UPPERBOUND) with vanilla bb_list greedy solution (maxeval=0)
    if (D == 3 .and. q(QI_NKIND) == 1) then
      block
        type(vanilla_bb_list) :: bblst
        type(bb_block)        :: blk
        real(RK), allocatable :: bb_W(:)
        integer(IK) :: napm_k, nmol_k, nsym_k, sym_b
        napm_k = kind_napm(q, 1); nmol_k = kind_nmol(q, 1); nsym_k = kind_nsym(q, 1)
        if (nsym_k > 1) then
          sym_b = kind_sym_base(q, 1)
          call bb_block_init(blk, napm_k, nmol_k, &
            sym=RESHAPE(q(sym_b:sym_b + napm_k*(nsym_k - 1) - 1), [napm_k, nsym_k - 1]))
        else
          call bb_block_init(blk, napm_k, nmol_k)
        end if
        call vanilla_bb_list_init(bblst, 1, [blk])
        allocate(bb_W(bb_list_memsize(bblst%q)))
        call bb_list_setup(bblst%q, bblst%s, X, Y, bb_W)
        call bb_list_run(bblst%q, bblst%s, bb_W, maxeval=0_IK)
        W(W_UPPERBOUND) = RZERO  ! DFS starts from 0; vanilla greedy provides σ-class data only
        ! Collect open σ-classes and precompute K4/eigh4 for combined SO3 bound
        block
          real(RK)    :: Cmat_k(DD, MAX_SIGMA_K), lbound_k(MAX_SIGMA_K)
          real(RK)    :: Cmat_star(DD), lbound_star
          real(RK)    :: K4_k(4, 4), lam_k(4), V_k(4, 4)
          integer(IK) :: ik
          call bb_list_collect_sigma_classes(bblst%q, bblst%s, bb_W, &
                                             MAX_SIGMA_K, n_sigma_classes, &
                                             Cmat_k, lbound_k)
          do ik = 1, n_sigma_classes
            call build_K(RESHAPE(Cmat_k(1:DD, ik), [3, 3]), K4_k)
            call eigh4(K4_k, lam_k, V_k)
            sigma_class_K4(:, :, ik) = K4_k
            sigma_class_lam(:, ik)   = lam_k
            sigma_class_V(:, :, ik)  = V_k
            ! lbound_k = -(max_eig + LAP_rem)  →  LAP_rem = -lbound - max_eig
            sigma_class_lap_rem(ik) = -lbound_k(ik) - lam_k(4)
          end do
          ! σ* (greedy's selected full assignment): LAP_rem = 0, C_star accumulated at bottom.
          call bb_list_collect_sigma_star(bblst%q, bblst%s, bb_W, Cmat_star, lbound_star, &
            sigma_star_perm)
          if (lbound_star < RZERO) then
            call build_K(RESHAPE(Cmat_star, [3, 3]), K4_k)
            call eigh4(K4_k, lam_k, V_k)
            sigma_star_K4 = K4_k
            sigma_star_lam = lam_k
            sigma_star_V   = V_k
            have_sigma_star = .true.
          else
            have_sigma_star = .false.
            sigma_star_perm(1:nmol_k) = [(ik, ik=1,nmol_k)]
          end if
          ! Precompute max potential over all classes (and σ*) for the cheap DFS check.
          sigma_class_max_potential = -RHUGE
          do ik = 1, n_sigma_classes
            sigma_class_max_potential = max(sigma_class_max_potential, &
              sigma_class_lam(4, ik) + sigma_class_lap_rem(ik))
          end do
          if (have_sigma_star) then
            sigma_class_max_potential = max(sigma_class_max_potential, sigma_star_lam(4))
          end if
        end block
        call bb_block_destroy(blk)
        call vanilla_bb_list_destroy(bblst)
        deallocate(bb_W)
      end block
    else
      n_sigma_classes = 0_IK
      have_sigma_star = .false.
      sigma_class_max_potential = -RHUGE
      W(W_UPPERBOUND) = RZERO
    end if
  end subroutine bb_list_so3_setup

!| Run SO3 DFS (single-kind, D=3 only).
  subroutine bb_list_so3_run(q, W, S)
    integer(IK), intent(in)    :: q(*)
    real(RK), intent(inout)    :: W(*)
    integer(IK), intent(inout) :: S(*)
    if (D /= 3) return
    if (q(QI_NKIND) /= 1) return
    call dfs_so3(q, W, S)
  end subroutine bb_list_so3_run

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

  pure subroutine xcov_setup_kind(q, k, W, X_k, Y_k)
    ! Fill xcov for kind k.  X_k(D, napm, nmol), Y_k(D, napm, nmol).
    integer(IK), intent(in) :: q(*), k
    real(RK), intent(inout) :: W(*)
    real(RK), intent(in)    :: X_k(*), Y_k(*)
    integer(IK) :: nmol, napm, nsym, cb_k, cl_k, woff, nat_k, sym_b
    integer(IK) :: mol_i, pos_j, sym_s, atom_t, atom_s, alpha
    real(RK)    :: CX(D), CY(D), GX_i, GY_j, val
    integer(IK) :: g_addr, c_addr

    nmol = kind_nmol(q, k)
    napm = kind_napm(q, k)
    nsym = kind_nsym(q, k)
    cb_k = xcov_cb(q, k)
    cl_k = xcov_cl(q, k)
    woff = xcov_woff(q, k)
    nat_k = nmol * napm
    sym_b = kind_sym_base(q, k)

    call compute_com(D, nat_k, X_k, CX)
    call compute_com(D, nat_k, Y_k, CY)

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

  pure subroutine xcov_pair(q, k, X_k, Y_k, CX, CY, napm, mol_i, pos_j, sym_s, sym_b, Cij_out)
    ! Cij_s[alpha,beta] = sum_t Yc[alpha, sym_s(t), pos_j] * Xc[beta, t, mol_i]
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

  ! -- private: SO3 DFS (D=3) ---------------------------------------------------

!| Ported from bb_list_run_exact_so3bb_for_sigma with l=0 (no fixed prefix), single kind.
!  All remaining molecules start unassigned; S(1:nmol) = best perm sigma on return.
  subroutine dfs_so3(q, W, S)
    integer(IK), intent(in)    :: q(*)
    real(RK), intent(inout)    :: W(*)
    integer(IK), intent(inout) :: S(*)

    real(RK)    :: stk_CS(4, MAX_NCS_E, STK_SIZE_E)
    integer(IK) :: stk_ncs(STK_SIZE_E), stk_depth(STK_SIZE_E), stk_oct(3, STK_SIZE_E)
    integer(IK) :: stk_sb(4, 3, STK_SIZE_E)
    integer(IK) :: stk_rad(2, STK_SIZE_E)
    integer(IK) :: stk_pid(STK_SIZE_E)   ! parent node ID for trace
    integer(IK) :: cur_pid                ! parent ID of current node
    integer(IK) :: sp, d_cur, ncs_cur, oct_cur(3), oct_child(3)
    integer(IK) :: sb_cur(4, 3), sb_child(4, 3)
    integer(IK) :: rad_cur(2)
    integer(IK) :: pair_cur
    real(RK)    :: r1_cur, r2_cur, r_mid_cur, r_star
    logical      :: is_leaf, gap_leaf
    real(RK)    :: CS_cur(4, MAX_NCS_E), axis(4)
    integer(IK) :: nmol, nmol_rem, ia, ib
    integer(IK) :: n_nodes, max_ncs_seen
    integer(IK) :: rem_mols(MAX_NMOL), rem_pos(MAX_NMOL)
    integer(IK) :: perm_full(MAX_NMOL), perm_rem(MAX_NMOL)
    real(RK)    :: G_rem_val, xL_rem, delta_lb_dummy
    real(RK)    :: Fa_rem(MAX_NMOL, MAX_NMOL)
    real(RK)    :: q_star(4), Cmat_star(9)
    real(RK)    :: q_rep(4), q_rep_nrm  ! representative quaternion for trace output
    integer(IK) :: perm_star(MAX_NMOL), perm_delta(MAX_NMOL)
    real(RK)    :: Fa_delta_rem(MAX_NMOL, MAX_NMOL)
    logical      :: have_delta

    nmol = kind_nmol(q, 1)
    if (nmol < 1 .or. nmol > MAX_NMOL) return
    nmol_rem = nmol
    do ia = 1, nmol
      rem_mols(ia) = ia; rem_pos(ia) = ia
    end do

    ! Precompute G_rem_val (constant throughout tree)
    G_rem_val = RZERO
    block
      integer(IK) :: perm_tmp(MAX_NMOL)
      real(RK)    :: Cmat_tmp(9)
      Cmat_tmp = RZERO
      perm_tmp(1:nmol_rem) = rem_pos(1:nmol_rem)
      call cmat_add_perm(q, 1, W, nmol, perm_tmp, G_rem_val, Cmat_tmp)
    end block

    n_nodes = 0; max_ncs_seen = 0
    so3_debug_forced_leaves = 0_IK
    so3_debug_tight_prunes = 0_IK
    so3_debug_leaf_count = 0_IK
    ! DFS root: CS = {(1,0,0,0)}, depth = 0, radial interval [0,1]
    sp = 1
    stk_ncs(sp) = 1
    stk_CS(:, 1, sp) = RZERO
    stk_CS(1, 1, sp) = RONE
    stk_depth(sp) = 0
    stk_oct(:, sp) = 0
    call sb_init(stk_sb(:, :, sp))
    call rad_init(stk_rad(:, sp))
    stk_pid(sp) = 0_IK  ! root has no parent

    do while (sp > 0)
      if (so3_debug_max_nodes > 0_IK .and. n_nodes >= so3_debug_max_nodes) exit
      d_cur = stk_depth(sp)
      ncs_cur = stk_ncs(sp)
      CS_cur(:, 1:ncs_cur) = stk_CS(:, 1:ncs_cur, sp)
      oct_cur = stk_oct(:, sp)
      sb_cur  = stk_sb(:, :, sp)
      rad_cur = stk_rad(:, sp)
      cur_pid = stk_pid(sp)
      call rad_decode(rad_cur, r1_cur, r2_cur)
      sp = sp - 1
      n_nodes = n_nodes + 1
      if (ncs_cur > max_ncs_seen) max_ncs_seen = ncs_cur
      if (d_cur < DEPTH_HIST_SZ) so3_debug_depth_hist(d_cur) = so3_debug_depth_hist(d_cur) + 1_IK
      if (so3_debug_trace > 0_IK .and. MOD(n_nodes, 1000_IK) == 0_IK) &
        write(*, '(A,I0,A,I0,A,I0,A,F12.8)') &
          "  [dfs] n=", n_nodes, " ncs=", ncs_cur, &
          " sp=", sp, " bestUB=", -W(W_UPPERBOUND)

      ! Compute CS centroid as representative quaternion for trace output
      if (so3_debug_trace > 0_IK) then
        q_rep = RZERO
        do ia = 1, ncs_cur
          q_rep = q_rep + CS_cur(:, ia)
        end do
        if (ncs_cur == 0) q_rep(1) = RONE
        q_rep_nrm = sqrt(sum(q_rep**2))
        if (q_rep_nrm > 1.0E-12_RK) q_rep = q_rep / q_rep_nrm
      end if

      call fa_eval_cs(q, 1, W, nmol_rem, rem_mols, rem_pos, ncs_cur, CS_cur(:, 1:ncs_cur), Fa_rem)
      if (nmol_rem > 1) then
        call xL_root_gap(nmol_rem, Fa_rem, xL_rem, perm_rem, delta_lb_dummy)
      else
        call xL_root(nmol_rem, Fa_rem, xL_rem, perm_rem)
      end if

      ! Standard B&B pruning: CU-LAP upper bound cannot beat current best → skip subtree
      if (xL_rem > W(W_UPPERBOUND)) then
        if (so3_debug_trace > 0_IK) then
          write(0, '(a,i0,3(",",i0),3(",",es25.12))') &
            'N,', n_nodes, cur_pid, d_cur, ncs_cur, xL_rem, -W(W_UPPERBOUND), -9.0_RK
          do ia = 1, ncs_cur
            write(0, '(a,i0,4(",",f17.12))') 'C,', n_nodes, CS_cur(:, ia)
          end do
          write(0, '(a,i0,4(",",f17.12))') 'Q,', n_nodes, q_rep
          flush(0)
        end if
        cycle
      end if

      ! Evaluate exact UB for LAP-suggested perm(s); declare leaf when perm is CS-optimal.
      block
        integer(IK) :: perm_try(MAX_NMOL), perm_full_rem(MAX_NMOL)
        real(RK)    :: Cmat_rem(9), G_dummy, K_tot(4, 4), lam_tot(4), V_tot(4, 4), ub_tot
        integer(IK) :: n_try, itry
        real(RK)    :: ub_best

        n_try = MERGE(2, 1, nmol_rem == 2)
        ub_best = -RHUGE
        do itry = 1, n_try
          if (itry == 1) then
            perm_try(1:nmol_rem) = perm_rem(1:nmol_rem)
          else
            perm_try(1) = perm_rem(2); perm_try(2) = perm_rem(1)
          end if
          perm_full_rem(1:nmol) = 0_IK
          do ia = 1, nmol_rem
            ib = perm_try(ia)
            if (ib >= 1 .and. ib <= nmol_rem) perm_full_rem(rem_mols(ia)) = rem_pos(ib)
          end do
          G_dummy = RZERO; Cmat_rem = RZERO
          call cmat_add_perm(q, 1, W, nmol, perm_full_rem, G_dummy, Cmat_rem)
          call build_K(RESHAPE(Cmat_rem, [3, 3]), K_tot)
          call eigh4(K_tot, lam_tot, V_tot)
          call constrained_upper_flat(K_tot, lam_tot, V_tot, CS_cur(:, 1:ncs_cur), &
                                      ncs_cur, SO3_TOL, ub_tot)
          if (ub_tot > ub_best) then
            ub_best = ub_tot
            q_star = V_tot(:, 4)
            Cmat_star = Cmat_rem
            perm_star(1:nmol_rem) = perm_try(1:nmol_rem)
          end if
          if (-ub_tot < W(W_UPPERBOUND)) then
            W(W_UPPERBOUND) = -ub_tot
            perm_full(1:nmol) = 0_IK
            do ia = 1, nmol_rem
              ib = perm_try(ia)
              if (ib >= 1 .and. ib <= nmol_rem) perm_full(rem_mols(ia)) = rem_pos(ib)
            end do
            S(1:nmol) = perm_full(1:nmol)
          end if
          ! At every node: constrained_upper may underestimate max_eig when q* is at a
          ! halfplane boundary (gap fires early, before D_CONV_E depth). Use unconstrained
          ! max_eig (already from eigh4) to track the true best perm across all CS regions.
          ! Sound: max_eig ≥ constrained_upper; subtrees with higher LAP UB still survive.
          if (-lam_tot(4) < W(W_UPPERBOUND)) then
            W(W_UPPERBOUND) = -lam_tot(4)
            perm_full(1:nmol) = 0_IK
            do ia = 1, nmol_rem
              ib = perm_try(ia)
              if (ib >= 1 .and. ib <= nmol_rem) perm_full(rem_mols(ia)) = rem_pos(ib)
            end do
            S(1:nmol) = perm_full(1:nmol)
          end if
        end do

        ! Leaf when perm_rem is globally optimal for CS: standard CU gap ≈ 0.
        is_leaf = (ub_best >= -xL_rem - CU_CONV_TOL)
        gap_leaf = is_leaf
      end block

      ! r_star: vector-part norm of global CS argmax q_star (for radial S-procedure)
      r_star = RONE - q_star(1)**2

      ! LAP_delta leaf condition (nsym=1 only):
      ! min-assignment on Fa_delta ≥ 0 → no σ≠σ* beats σ* over all of CS → σ* globally optimal.
      ! Uses constrained_upper_rad for tighter bounds via radial S-procedure.
      have_delta = .false.
      if (.not. is_leaf .and. nmol_rem >= 2 .and. kind_nsym(q, 1) == 1) then
        block
          real(RK) :: xL_delta_val
          call fa_eval_cs_delta_rad(q, 1, W, nmol_rem, rem_mols, rem_pos, ncs_cur, &
                                    CS_cur(:, 1:ncs_cur), perm_star, r_star, Fa_delta_rem)
          call xL_root(nmol_rem, Fa_delta_rem, xL_delta_val, perm_delta)
          ! Conservative: if Hungarian guard fired (returned RHUGE), skip leaf marking.
          if (xL_delta_val < 0.5_RK * RHUGE) then
            is_leaf = (xL_delta_val >= -CU_CONV_TOL)
          end if
          have_delta = .true.
        end block
      end if

      ! Clearance pruning: σ* dominates all competitors throughout CS ⟹ confirmed optimal.
      ! Condition: ∀σ_i≠σ* : max_{q∈CS∩S³} q^T(K_{σ_i}−K_{σ*})q ≤ 0
      !   ⟺ constrained_upper_flat(K_{σ_i}−K_{σ*}, CS, ncs) ≤ 0
      ! Rigorous for nmol_rem=2 (perm_delta is the only competitor).
      ! For nmol_rem=3: all 5 competitors enumerated explicitly.
      ! For nmol_rem≥4: not applied — only perm_delta is checked but n!-2 other
      !   competitors are not, so the clearance claim would be unsound.
      if (.not. is_leaf .and. have_delta .and. nmol_rem <= 3_IK) then
        block
          integer(IK) :: ia2, perm_cl(MAX_NMOL), i1, i2
          integer(IK) :: cb_kd, cl_kd, woffd, addr_ib, addr_sig
          real(RK)    :: dC_cl(3, 3), Cij_cl(3, 3), Csig_cl(3, 3)
          real(RK)    :: dK_cl(4, 4), ldK_cl(4), VdK_cl(4, 4), ubK_cl
          logical     :: all_cleared
          cb_kd = xcov_cb(q, 1); cl_kd = xcov_cl(q, 1); woffd = xcov_woff(q, 1)
          all_cleared = .true.
          ! Check perm_delta (the best competitor from LAP_delta; sole competitor if nmol_rem=2)
          dC_cl = RZERO
          do ia2 = 1, nmol_rem
            if (perm_delta(ia2) /= perm_star(ia2)) then
              addr_ib = woffd + cl_kd * (rem_pos(perm_delta(ia2)) - 1) &
                       + cb_kd * (rem_mols(ia2) - 1) + 1
              Cij_cl = RESHAPE(W(addr_ib:addr_ib + 8), [3, 3])
              addr_sig = woffd + cl_kd * (rem_pos(perm_star(ia2)) - 1) &
                        + cb_kd * (rem_mols(ia2) - 1) + 1
              Csig_cl = RESHAPE(W(addr_sig:addr_sig + 8), [3, 3])
              dC_cl = dC_cl + Cij_cl - Csig_cl
            end if
          end do
          call build_K(dC_cl, dK_cl)
          call eigh4(dK_cl, ldK_cl, VdK_cl)
          call constrained_upper_flat(dK_cl, ldK_cl, VdK_cl, CS_cur(:, 1:ncs_cur), &
                                      ncs_cur, SO3_TOL, ubK_cl)
          if (ubK_cl > RZERO) all_cleared = .false.
          ! For nmol_rem=3: enumerate remaining 4 competitors (all 6 perms minus perm_star, perm_delta)
          if (all_cleared .and. nmol_rem == 3_IK) then
            do i1 = 1_IK, 3_IK
              do i2 = 1_IK, 3_IK
                if (i2 == i1) cycle
                perm_cl(1) = i1; perm_cl(2) = i2; perm_cl(3) = 6_IK - i1 - i2
                if (all(perm_cl(1:3) == perm_star(1:3))) cycle
                if (all(perm_cl(1:3) == perm_delta(1:3))) cycle
                dC_cl = RZERO
                do ia2 = 1_IK, 3_IK
                  if (perm_cl(ia2) /= perm_star(ia2)) then
                    addr_ib = woffd + cl_kd * (rem_pos(perm_cl(ia2)) - 1) &
                             + cb_kd * (rem_mols(ia2) - 1) + 1
                    Cij_cl = RESHAPE(W(addr_ib:addr_ib + 8), [3, 3])
                    addr_sig = woffd + cl_kd * (rem_pos(perm_star(ia2)) - 1) &
                              + cb_kd * (rem_mols(ia2) - 1) + 1
                    Csig_cl = RESHAPE(W(addr_sig:addr_sig + 8), [3, 3])
                    dC_cl = dC_cl + Cij_cl - Csig_cl
                  end if
                end do
                call build_K(dC_cl, dK_cl)
                call eigh4(dK_cl, ldK_cl, VdK_cl)
                call constrained_upper_flat(dK_cl, ldK_cl, VdK_cl, CS_cur(:, 1:ncs_cur), &
                                            ncs_cur, SO3_TOL, ubK_cl)
                if (ubK_cl > RZERO) then
                  all_cleared = .false.; exit
                end if
              end do
              if (.not. all_cleared) exit
            end do
          end if
          if (all_cleared) then
            is_leaf = .true.
            gap_leaf = .true.
          end if
        end block
      end if

      ! Depth-based fallback: at d_cur >= D_CONV_E treat as leaf regardless of gap.
      ! Guarantees finite termination (like bac201e). Gap condition above is early termination only.
      if (d_cur >= D_CONV_E .and. .not. is_leaf) &
        so3_debug_forced_leaves = so3_debug_forced_leaves + 1_IK
      is_leaf = is_leaf .or. (d_cur >= D_CONV_E)

      ! [DISABLED for speed testing] Radial-tighter LAP via [r1_cur, r2_cur] S-procedure.

      ! Record leaf q_star and type (capped at MAX_LEAF_TRACE).
      if (is_leaf .and. so3_debug_leaf_count < MAX_LEAF_TRACE) then
        so3_debug_leaf_count = so3_debug_leaf_count + 1_IK
        so3_debug_leaf_q(:, so3_debug_leaf_count) = q_star
        so3_debug_leaf_forced(so3_debug_leaf_count) = &
          merge(1_IK, 0_IK, (d_cur >= D_CONV_E) .and. .not. gap_leaf)
      end if
      ! Streaming grid-point classification: at each leaf, check unclassified grid points
      ! against the CURRENT CS (CS_cur(1:ncs_cur)) and assign result in-place.
      ! Checks both q and -q (antipodal), since q ≡ -q in SO(3) but DFS covers only q(1)>=0.
      if (is_leaf .and. so3_debug_grid_ngrid > 0_IK) then
        block
          integer(IK) :: igp, ic2
          integer(IK) :: leaf_type
          logical :: in_cs2
          real(RK) :: q_try(4)
          leaf_type = merge(1_IK, 0_IK, (d_cur >= D_CONV_E) .and. .not. gap_leaf)
          do igp = 1, so3_debug_grid_ngrid
            if (so3_debug_grid_result(igp) >= 0_IK) cycle   ! already classified
            q_try = so3_debug_grid_pts(:, igp)
            in_cs2 = .true.
            do ic2 = 1, ncs_cur
              if (dot_product(q_try, CS_cur(:, ic2)) < -1.0e-6_RK) then
                in_cs2 = .false.;  exit
              end if
            end do
            ! Try antipodal if not matched
            if (.not. in_cs2) then
              q_try = -so3_debug_grid_pts(:, igp)
              in_cs2 = .true.
              do ic2 = 1, ncs_cur
                if (dot_product(q_try, CS_cur(:, ic2)) < -1.0e-6_RK) then
                  in_cs2 = .false.;  exit
                end if
              end do
            end if
            if (in_cs2) so3_debug_grid_result(igp) = leaf_type
          end do
        end block
      end if

      if (is_leaf .and. so3_debug_trace > 0_IK) then
        write(0, '(a,i0,3(",",i0),3(",",es25.12))') &
          'N,', n_nodes, cur_pid, d_cur, ncs_cur, xL_rem, -W(W_UPPERBOUND), -1.0_RK
        do ia = 1, ncs_cur
          write(0, '(a,i0,4(",",f17.12))') 'C,', n_nodes, CS_cur(:, ia)
        end do
        write(0, '(a,i0,4(",",f17.12))') 'Q,', n_nodes, q_star  ! q_star for leaf
        flush(0)
      end if

      if (.not. is_leaf .and. so3_debug_trace > 0_IK) then
        write(0, '(a,i0,3(",",i0),3(",",es25.12))') &
          'N,', n_nodes, cur_pid, d_cur, ncs_cur, xL_rem, -W(W_UPPERBOUND), 0.0_RK
        do ia = 1, ncs_cur
          write(0, '(a,i0,4(",",f17.12))') 'C,', n_nodes, CS_cur(:, ia)
        end do
        write(0, '(a,i0,4(",",f17.12))') 'Q,', n_nodes, q_star  ! q_star for expanded
        flush(0)
      end if

      ! Combined σ-R bound: covers ALL σ via open classes (σ ≠ σ*) + σ* + pruned subtrees.
      ! Open classes: B_k = constrained_upper(K_k_partial, CS) + LAP_rem_k.
      ! σ* and pruned subtrees: use lam_max(K_star_full) = sigma_star_lam(4) [unconstrained].
      !   Pruned subtrees have unconstrained value ≤ lam_max(K_star_full) by σ-B&B pruning rule,
      !   so their constrained value ≤ lam_max(K_star_full) = sigma_star_lam(4).
      !   This is always ≥ constrained_upper(K_star, CS) = B_star, so it covers σ* too.
      if (.not. is_leaf .and. (n_sigma_classes > 0 .or. have_sigma_star)) then
        block
          real(RK)    :: combined_ub, B_k, cu_k, val_best_local
          integer(IK) :: ik
          ! val_best_local = -W(W_UPPERBOUND) >= 0: current best value.
          ! Prune this CS when combined_ub < val_best_local.
          val_best_local = -W(W_UPPERBOUND)
          combined_ub = -RHUGE
          do ik = 1, n_sigma_classes
            call constrained_upper_flat(sigma_class_K4(:, :, ik), sigma_class_lam(:, ik), &
                                        sigma_class_V(:, :, ik), CS_cur(:, 1:ncs_cur), &
                                        ncs_cur, SO3_TOL, cu_k)
            B_k = cu_k + sigma_class_lap_rem(ik)
            if (B_k > combined_ub) combined_ub = B_k
            ! Early exit: once combined_ub >= val_best, no pruning is possible.
            if (combined_ub >= val_best_local) exit
          end do
          ! Cover σ* and all pruned sigma subtrees via unconstrained lam_max(K_star_full).
          if (combined_ub < val_best_local .and. have_sigma_star) then
            if (sigma_star_lam(4) > combined_ub) combined_ub = sigma_star_lam(4)
          end if
          if (combined_ub < val_best_local) then
            so3_debug_tight_prunes = so3_debug_tight_prunes + 1
            cycle
          end if
        end block
      end if

      if (.not. is_leaf .and. sp + 2 <= STK_SIZE_E) then
        if (d_cur < 3_IK) then
          ! Axis-aligned split; oct records the sign choice; SB state unchanged.
          if (ncs_cur + 1 > MAX_NCS_E) goto 100
          call so3_axis(d_cur, oct_cur, axis)
          ! RIGHT child (-axis)
          sp = sp + 1
          stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur + 1
          stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
          stk_CS(:, ncs_cur + 1, sp) = -axis
          oct_child = oct_cur; oct_child(d_cur + 1) = -1_IK
          stk_oct(:, sp) = oct_child
          stk_sb(:, :, sp) = sb_cur
          stk_rad(:, sp) = rad_cur
          stk_pid(sp) = n_nodes
          ! LEFT child (+axis)
          sp = sp + 1
          stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur + 1
          stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
          stk_CS(:, ncs_cur + 1, sp) = axis
          oct_child = oct_cur; oct_child(d_cur + 1) = +1_IK
          stk_oct(:, sp) = oct_child
          stk_sb(:, :, sp) = sb_cur
          stk_rad(:, sp) = rad_cur
          stk_pid(sp) = n_nodes
        else if (MOD(d_cur - 3_IK, 4_IK) == 3_IK) then
          ! Phase 3 in 4-cycle: radial split (no new halfplane constraint).
          call rad_decode(rad_cur, r1_cur, r2_cur)
          call rad_midpoint_r(r1_cur, r2_cur, r_mid_cur)
          ! RIGHT child [r_mid_cur, r2_cur]
          sp = sp + 1
          stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur
          stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
          stk_oct(:, sp) = oct_cur
          stk_sb(:, :, sp) = sb_cur
          call rad_update(rad_cur, .false., stk_rad(:, sp))
          stk_pid(sp) = n_nodes
          ! LEFT child [r1_cur, r_mid_cur]
          sp = sp + 1
          stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur
          stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
          stk_oct(:, sp) = oct_cur
          stk_sb(:, :, sp) = sb_cur
          call rad_update(rad_cur, .true., stk_rad(:, sp))
          stk_pid(sp) = n_nodes
        else if (MOD(d_cur - 3_IK, 4_IK) == 0_IK) then
          ! Phase 0 in 4-cycle: adaptive σ-boundary split (V1 halfplane).
          if (ncs_cur + 1 > MAX_NCS_E) goto 100
          ! Adaptive σ-boundary split: align halfplane with σ₁/σ₂ boundary at q_star.
          ! Challenger σ₂ comes from perm_delta (LAP_delta) when available; else fa_eval_qc.
          block
            integer(IK) :: perm2(MAX_NMOL), perm2_full(MAX_NMOL), ia2, ib2
            real(RK)    :: G_tmp, Cmat2(9), dC(3, 3), dK(4, 4)
            real(RK)    :: ax(4), ax_nrm
            if (have_delta) then
              ! Full ΔC = Σ_ia (C_{ia,perm_delta(ia)} - C_{ia,perm_star(ia)}) for K_σ₂ - K_σ₁.
              block
                integer(IK) :: ia2
                integer(IK) :: cb_kd, cl_kd, woffd, addr_ib, addr_sig
                real(RK)    :: Cij_d(3, 3), Csig_d(3, 3)
                cb_kd = xcov_cb(q, 1); cl_kd = xcov_cl(q, 1); woffd = xcov_woff(q, 1)
                dC = RZERO
                do ia2 = 1, nmol_rem
                  if (perm_delta(ia2) /= perm_star(ia2)) then
                    addr_ib = woffd + cl_kd * (rem_pos(perm_delta(ia2)) - 1) &
                             + cb_kd * (rem_mols(ia2) - 1) + 1
                    Cij_d = RESHAPE(W(addr_ib:addr_ib + 8), [3, 3])
                    addr_sig = woffd + cl_kd * (rem_pos(perm_star(ia2)) - 1) &
                              + cb_kd * (rem_mols(ia2) - 1) + 1
                    Csig_d = RESHAPE(W(addr_sig:addr_sig + 8), [3, 3])
                    dC = dC + Cij_d - Csig_d
                  end if
                end do
              end block
            else
              block
                real(RK) :: Fa_qc(MAX_NMOL, MAX_NMOL), xL_qc_d
                call fa_eval_qc(q, 1, W, nmol_rem, rem_mols, rem_pos, q_star, Fa_qc)
                call xL_root(nmol_rem, Fa_qc, xL_qc_d, perm2)
              end block
              ! Build Cmat for challenger σ₂ via full permutation
              perm2_full(1:nmol) = 0_IK
              do ia2 = 1, nmol_rem
                ib2 = perm2(ia2)
                if (ib2 >= 1 .and. ib2 <= nmol_rem) &
                  perm2_full(rem_mols(ia2)) = rem_pos(ib2)
              end do
              G_tmp = RZERO; Cmat2 = RZERO
              call cmat_add_perm(q, 1, W, nmol, perm2_full, G_tmp, Cmat2)
              dC = RESHAPE(Cmat2 - Cmat_star, [3, 3])
            end if
            ! ΔK = K(ΔC); axis = normalize(ΔK q₂*) where q₂* = argmax_{q∈CS} q^T ΔK q
            call build_K(dC, dK)
            if (have_delta) then
              ! q₂* is where σ₂ beats σ₁ the most in CS → best σ-boundary direction
              block
                real(RK) :: ldK(4), VdK(4, 4), q2star(4), ubK
                call eigh4(dK, ldK, VdK)
                call constrained_upper_flat(dK, ldK, VdK, CS_cur(:, 1:ncs_cur), ncs_cur, SO3_TOL, ubK, q2star)
                if (ubK > -SO3_TOL) then
                  ax = MATMUL(dK, q2star)
                else
                  ax = MATMUL(dK, q_star)
                end if
              end block
            else
              ax = MATMUL(dK, q_star)
            end if
            ax_nrm = SQRT(DOT_PRODUCT(ax, ax))
            if (ax_nrm > SO3_TOL) then
              axis = ax / ax_nrm
            else
              axis = RZERO
              axis(MOD(d_cur, 4_IK) + 1_IK) = RONE
            end if
          end block
          ! Inline Stage-1 on each child of σ-boundary split.
          ! Sound: each child is a subset of CS; Stage-1 (LAP UB) for the child
          ! is a valid upper bound on max_{q∈child,σ} val(σ,q). If < val_best → prune child.
          ! Polynomial: 2 × [fa_eval_cs + xL_root] = O(n³) extra per Phase-0 node.
          block
            real(RK)    :: CS_ch(4, MAX_NCS_E)
            real(RK)    :: Fa_ch(MAX_NMOL, MAX_NMOL), xL_ch, delta_ch
            integer(IK) :: perm_ch(MAX_NMOL), ncs_ch
            ncs_ch = ncs_cur + 1
            CS_ch(:, 1:ncs_cur) = CS_cur(:, 1:ncs_cur)
            ! RIGHT child (−axis): CS₋ (σ_L side)
            CS_ch(:, ncs_ch) = -axis
            call fa_eval_cs(q, 1, W, nmol_rem, rem_mols, rem_pos, ncs_ch, CS_ch(:, 1:ncs_ch), Fa_ch)
            if (nmol_rem > 1) then
              call xL_root_gap(nmol_rem, Fa_ch, xL_ch, perm_ch, delta_ch)
            else
              call xL_root(nmol_rem, Fa_ch, xL_ch, perm_ch)
            end if
            if (xL_ch > W(W_UPPERBOUND)) then
              so3_debug_tight_prunes = so3_debug_tight_prunes + 1_IK
            else
              sp = sp + 1
              stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_ch
              stk_CS(:, 1:ncs_ch, sp) = CS_ch(:, 1:ncs_ch)
              stk_oct(:, sp) = oct_cur
              stk_sb(:, :, sp) = sb_cur
              stk_rad(:, sp) = rad_cur
              stk_pid(sp) = n_nodes
            end if
            ! LEFT child (+axis): CS₊ (σ* side)
            CS_ch(:, ncs_ch) = axis
            call fa_eval_cs(q, 1, W, nmol_rem, rem_mols, rem_pos, ncs_ch, CS_ch(:, 1:ncs_ch), Fa_ch)
            if (nmol_rem > 1) then
              call xL_root_gap(nmol_rem, Fa_ch, xL_ch, perm_ch, delta_ch)
            else
              call xL_root(nmol_rem, Fa_ch, xL_ch, perm_ch)
            end if
            if (xL_ch > W(W_UPPERBOUND)) then
              so3_debug_tight_prunes = so3_debug_tight_prunes + 1_IK
            else
              sp = sp + 1
              stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_ch
              stk_CS(:, 1:ncs_ch, sp) = CS_ch(:, 1:ncs_ch)
              stk_oct(:, sp) = oct_cur
              stk_sb(:, :, sp) = sb_cur
              stk_rad(:, sp) = rad_cur
              stk_pid(sp) = n_nodes
            end if
          end block
        else
          ! Phase 1 or 2 in 4-cycle: Stern-Brocot axis split (V2/V3 halfplane).
          if (ncs_cur + 1 > MAX_NCS_E) goto 100
          pair_cur = sb_split_pair(d_cur)
          call sb_axis(sb_cur, pair_cur, oct_cur, axis)
          block
            real(RK) :: ax_nrm2
            ax_nrm2 = SQRT(DOT_PRODUCT(axis, axis))
            if (ax_nrm2 > SO3_TOL) then
              axis = axis / ax_nrm2
            else
              axis = RZERO
              axis(MOD(d_cur, 4_IK) + 1_IK) = RONE
            end if
          end block
          ! RIGHT child (−axis): hi = mediant
          sp = sp + 1
          stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur + 1
          stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
          stk_CS(:, ncs_cur + 1, sp) = -axis
          stk_oct(:, sp) = oct_cur
          call sb_update(sb_cur, pair_cur, .false., stk_sb(:, :, sp))
          stk_rad(:, sp) = rad_cur
          stk_pid(sp) = n_nodes
          ! LEFT child (+axis): lo = mediant
          sp = sp + 1
          stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur + 1
          stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
          stk_CS(:, ncs_cur + 1, sp) = axis
          stk_oct(:, sp) = oct_cur
          call sb_update(sb_cur, pair_cur, .true., stk_sb(:, :, sp))
          stk_rad(:, sp) = rad_cur
          stk_pid(sp) = n_nodes
        end if
100     continue
      end if
    end do
    so3_debug_last_nodes = n_nodes
  end subroutine dfs_so3

  ! fa_eval_cs_delta_rad: Fa_delta(ia,ib) = -CU_rad(K_{ia,ib} - K_{ia,perm_star(ia)}, CS, r_star)
  ! Tighter bound than fa_eval_cs_delta via radial S-procedure with Δ_r = P - r_star*I.
  pure subroutine fa_eval_cs_delta_rad(q, k, W, nmol_rem, rem_mols, rem_pos, ncs, CS, perm_star, r_star, Fa_delta)
    integer(IK), intent(in) :: q(*), k, nmol_rem, rem_mols(nmol_rem), rem_pos(nmol_rem), ncs
    real(RK), intent(in)    :: W(*), CS(4, ncs), r_star
    integer(IK), intent(in) :: perm_star(nmol_rem)
    real(RK), intent(out)   :: Fa_delta(MAX_NMOL, MAX_NMOL)
    integer(IK) :: cb_k, cl_k, woff, ia, ib, addr, addr_star
    real(RK)    :: Kij(4, 4), Kstar(4, 4), Kdelta(4, 4), ldelta(4), Vdelta(4, 4)
    real(RK)    :: Cij(3, 3), Cstar(3, 3), ub_d
    cb_k = xcov_cb(q, k)
    cl_k = xcov_cl(q, k)
    woff = xcov_woff(q, k)
    do ib = 1, nmol_rem
      do ia = 1, nmol_rem
        addr = woff + cl_k * (rem_pos(ib) - 1) + cb_k * (rem_mols(ia) - 1) + 1
        Cij = RESHAPE(W(addr:addr + 8), [3, 3])
        call build_K(Cij, Kij)
        addr_star = woff + cl_k * (rem_pos(perm_star(ia)) - 1) + cb_k * (rem_mols(ia) - 1) + 1
        Cstar = RESHAPE(W(addr_star:addr_star + 8), [3, 3])
        call build_K(Cstar, Kstar)
        Kdelta = Kij - Kstar
        call eigh4(Kdelta, ldelta, Vdelta)
        call constrained_upper_rad(Kdelta, ldelta, Vdelta, CS, ncs, SO3_TOL, r_star, ub_d)
        Fa_delta(ia, ib) = -ub_d
      end do
    end do
  end subroutine fa_eval_cs_delta_rad

  ! fa_eval_cs_delta: Fa_delta(ia,ib) = -CU(K_{ia,ib} - K_{ia,perm_star(ia)}, CS)
  ! Only valid for nsym=1. Gives the constrained CU of the difference matrix:
  ! positive Fa_delta(ia,ib) means K_{ia,ib} is WORSE than K_{ia,σ*(ia)} in CS.
  ! LAP on Fa_delta: if optimal value ≥ 0, no σ can beat σ* → leaf.
  pure subroutine fa_eval_cs_delta(q, k, W, nmol_rem, rem_mols, rem_pos, ncs, CS, perm_star, Fa_delta)
    integer(IK), intent(in) :: q(*), k, nmol_rem, rem_mols(nmol_rem), rem_pos(nmol_rem), ncs
    real(RK), intent(in)    :: W(*), CS(4, ncs)
    integer(IK), intent(in) :: perm_star(nmol_rem)
    real(RK), intent(out)   :: Fa_delta(MAX_NMOL, MAX_NMOL)
    integer(IK) :: cb_k, cl_k, woff, ia, ib, addr, addr_star
    real(RK)    :: Kij(4, 4), Kstar(4, 4), Kdelta(4, 4), ldelta(4), Vdelta(4, 4)
    real(RK)    :: Cij(3, 3), Cstar(3, 3), ub_d
    cb_k = xcov_cb(q, k)
    cl_k = xcov_cl(q, k)
    woff = xcov_woff(q, k)
    do ib = 1, nmol_rem
      do ia = 1, nmol_rem
        addr = woff + cl_k * (rem_pos(ib) - 1) + cb_k * (rem_mols(ia) - 1) + 1
        Cij = RESHAPE(W(addr:addr + 8), [3, 3])
        call build_K(Cij, Kij)
        addr_star = woff + cl_k * (rem_pos(perm_star(ia)) - 1) + cb_k * (rem_mols(ia) - 1) + 1
        Cstar = RESHAPE(W(addr_star:addr_star + 8), [3, 3])
        call build_K(Cstar, Kstar)
        Kdelta = Kij - Kstar
        call eigh4(Kdelta, ldelta, Vdelta)
        call constrained_upper_flat(Kdelta, ldelta, Vdelta, CS, ncs, SO3_TOL, ub_d)
        Fa_delta(ia, ib) = -ub_d
      end do
    end do
  end subroutine fa_eval_cs_delta

  ! fa_eval_cs: Fa(ia, ib) = -max_s CU(K_{rem_mols(ia), rem_pos(ib), s}, CS)  [halfplane only]
  ! Used for primary LAP bound and is_leaf criterion.
  pure subroutine fa_eval_cs(q, k, W, nmol_rem, rem_mols, rem_pos, ncs, CS, Fa)
    integer(IK), intent(in) :: q(*), k, nmol_rem, rem_mols(nmol_rem), rem_pos(nmol_rem), ncs
    real(RK), intent(in)    :: W(*), CS(4, ncs)
    real(RK), intent(out)   :: Fa(MAX_NMOL, MAX_NMOL)
    integer(IK) :: nsym, cb_k, cl_k, woff, ia, ib, s, addr
    real(RK)    :: Kij(4, 4), lij(4), Vij(4, 4), Cij(3, 3), ub_s, ub_max
    nsym = kind_nsym(q, k)
    cb_k = xcov_cb(q, k)
    cl_k = xcov_cl(q, k)
    woff = xcov_woff(q, k)
    do ib = 1, nmol_rem
      do ia = 1, nmol_rem
        ub_max = -RHUGE
        do s = 1, nsym
          addr = woff + cl_k * (rem_pos(ib) - 1) + cb_k * (rem_mols(ia) - 1) + 9 * (s - 1) + 1
          Cij = RESHAPE(W(addr:addr + 8), [3, 3])
          call build_K(Cij, Kij)
          call eigh4(Kij, lij, Vij)
          call constrained_upper_flat(Kij, lij, Vij, CS, ncs, SO3_TOL, ub_s)
          if (ub_s > ub_max) ub_max = ub_s
        end do
        Fa(ia, ib) = -ub_max
      end do
    end do
  end subroutine fa_eval_cs

  ! fa_eval_cs_rad_full: radial-interval LAP using combined [r1, r2] S-procedure.
  ! Used only for additional pruning (NOT for is_leaf, which uses fa_eval_cs).
  pure subroutine fa_eval_cs_rad_full(q, k, W, nmol_rem, rem_mols, rem_pos, ncs, CS, r1, r2, Fa)
    integer(IK), intent(in) :: q(*), k, nmol_rem, rem_mols(nmol_rem), rem_pos(nmol_rem), ncs
    real(RK), intent(in)    :: W(*), CS(4, ncs), r1, r2
    real(RK), intent(out)   :: Fa(MAX_NMOL, MAX_NMOL)
    integer(IK) :: nsym, cb_k, cl_k, woff, ia, ib, s, addr
    real(RK)    :: Kij(4, 4), lij(4), Vij(4, 4), Cij(3, 3), ub_s, ub_max
    nsym = kind_nsym(q, k)
    cb_k = xcov_cb(q, k)
    cl_k = xcov_cl(q, k)
    woff = xcov_woff(q, k)
    do ib = 1, nmol_rem
      do ia = 1, nmol_rem
        ub_max = -RHUGE
        do s = 1, nsym
          addr = woff + cl_k * (rem_pos(ib) - 1) + cb_k * (rem_mols(ia) - 1) + 9 * (s - 1) + 1
          Cij = RESHAPE(W(addr:addr + 8), [3, 3])
          call build_K(Cij, Kij)
          call eigh4(Kij, lij, Vij)
          call constrained_upper_rad_full(Kij, lij, Vij, CS, ncs, SO3_TOL, r1, r2, ub_s)
          if (ub_s > ub_max) ub_max = ub_s
        end do
        Fa(ia, ib) = -ub_max
      end do
    end do
  end subroutine fa_eval_cs_rad_full


  ! fa_eval_qc: Fa(ia,ib) = -max_s q_c^T K_{rem_mols(ia),rem_pos(ib),s} q_c  (exact at q_c)
  pure subroutine fa_eval_qc(q, k, W, nmol_rem, rem_mols, rem_pos, q_c, Fa)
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

  ! xL_root: Hungarian LAP, extract assignment from reduced-cost zeros
  pure subroutine xL_root(nmol, Fa, xL_out, perm_out)
    integer(IK), intent(in)  :: nmol
    real(RK), intent(in)     :: Fa(MAX_NMOL, MAX_NMOL)
    real(RK), intent(out)    :: xL_out
    integer(IK), intent(out) :: perm_out(MAX_NMOL)
    real(RK)    :: Fa_c(nmol, nmol), Wh(MAX(6, 2 * nmol + 6))
    real(RK)    :: rc_min, rc_ij
    logical     :: col_used(nmol)
    integer(IK) :: i, j, j_free
    do j = 1, nmol
      do i = 1, nmol; Fa_c(i, j) = Fa(i, j); end do
    end do
    call Hungarian(nmol, nmol, Fa_c(1, 1), Wh(1))
    xL_out = Wh(1)
    perm_out(1:nmol) = 0_IK
    col_used(1:nmol) = .false.
    do i = 1, nmol
      rc_min = RHUGE
      do j = 1, nmol
        rc_ij = Fa_c(i, j) - Wh(4 + j)
        if (rc_ij < rc_min) rc_min = rc_ij
      end do
      do j = 1, nmol
        if (.not. col_used(j)) then
          if (Fa_c(i, j) - Wh(4 + j) - rc_min < 1.0E-8_RK) then
            perm_out(i) = j; col_used(j) = .true.; exit
          end if
        end if
      end do
    end do
    j_free = 1
    do i = 1, nmol
      if (perm_out(i) == 0) then
        do while (j_free <= nmol)
          if (.not. col_used(j_free)) exit
          j_free = j_free + 1
        end do
        if (j_free <= nmol) then
          perm_out(i) = j_free; col_used(j_free) = .true.
        end if
      end if
    end do
  end subroutine xL_root

  ! xL_root_gap: same as xL_root plus LAP gap delta_lb = 2 * min non-matched reduced cost
  pure subroutine xL_root_gap(nmol, Fa, xL_out, perm_out, delta_lb)
    integer(IK), intent(in)  :: nmol
    real(RK), intent(in)     :: Fa(MAX_NMOL, MAX_NMOL)
    real(RK), intent(out)    :: xL_out, delta_lb
    integer(IK), intent(out) :: perm_out(MAX_NMOL)
    real(RK)    :: Fa_c(nmol, nmol), Wh(MAX(6, 2 * nmol + 6))
    real(RK)    :: u_row(nmol), rc_min, rc_ij, rc_nms
    logical     :: col_used(nmol)
    integer(IK) :: i, j, j_free
    do j = 1, nmol
      do i = 1, nmol; Fa_c(i, j) = Fa(i, j); end do
    end do
    call Hungarian(nmol, nmol, Fa_c(1, 1), Wh(1))
    xL_out = Wh(1)
    do i = 1, nmol
      rc_min = RHUGE
      do j = 1, nmol
        rc_ij = Fa_c(i, j) - Wh(4 + j)
        if (rc_ij < rc_min) rc_min = rc_ij
      end do
      u_row(i) = rc_min
    end do
    perm_out(1:nmol) = 0_IK
    col_used(1:nmol) = .false.
    do i = 1, nmol
      do j = 1, nmol
        if (.not. col_used(j)) then
          if (Fa_c(i, j) - Wh(4 + j) - u_row(i) < 1.0E-8_RK) then
            perm_out(i) = j; col_used(j) = .true.; exit
          end if
        end if
      end do
    end do
    j_free = 1
    do i = 1, nmol
      if (perm_out(i) == 0) then
        do while (j_free <= nmol)
          if (.not. col_used(j_free)) exit
          j_free = j_free + 1
        end do
        if (j_free <= nmol) then
          perm_out(i) = j_free; col_used(j_free) = .true.
        end if
      end if
    end do
    rc_nms = RHUGE
    do i = 1, nmol
      do j = 1, nmol
        if (j /= perm_out(i)) then
          rc_ij = MAX(RZERO, Fa_c(i, j) - Wh(4 + j) - u_row(i))
          if (rc_ij < rc_nms) rc_nms = rc_ij
        end if
      end do
    end do
    delta_lb = MERGE(RZERO, 2.0_RK * rc_nms, rc_nms >= 0.5_RK * RHUGE)
  end subroutine xL_root_gap

  ! intra_sym_gap: min_ia (CU_best - CU_second) over sym ops for LAP-assigned pairs
  pure subroutine intra_sym_gap(q, k, W, nmol_rem, rem_mols, rem_pos, perm, ncs, CS, delta_intra)
    integer(IK), intent(in)  :: q(*), k, nmol_rem, rem_mols(nmol_rem), rem_pos(nmol_rem)
    integer(IK), intent(in)  :: perm(MAX_NMOL), ncs
    real(RK), intent(in)     :: W(*), CS(4, ncs)
    real(RK), intent(out)    :: delta_intra
    integer(IK) :: nsym, cb_k, cl_k, woff, ia, ib, s, addr
    real(RK)    :: Kij(4, 4), lij(4), Vij(4, 4), Cij(3, 3)
    real(RK)    :: ub_s, ub_best, ub_second
    nsym = kind_nsym(q, k)
    if (nsym <= 1) then
      delta_intra = RHUGE; return
    end if
    cb_k = xcov_cb(q, k)
    cl_k = xcov_cl(q, k)
    woff = xcov_woff(q, k)
    delta_intra = RHUGE
    do ia = 1, nmol_rem
      ib = perm(ia)
      if (ib < 1 .or. ib > nmol_rem) cycle
      ub_best = -RHUGE; ub_second = -RHUGE
      do s = 1, nsym
        addr = woff + cl_k * (rem_pos(ib) - 1) + cb_k * (rem_mols(ia) - 1) + 9 * (s - 1) + 1
        Cij = RESHAPE(W(addr:addr + 8), [3, 3])
        call build_K(Cij, Kij)
        call eigh4(Kij, lij, Vij)
        call constrained_upper_flat(Kij, lij, Vij, CS, ncs, SO3_TOL, ub_s)
        if (ub_s > ub_best) then
          ub_second = ub_best; ub_best = ub_s
        else if (ub_s > ub_second) then
          ub_second = ub_s
        end if
      end do
      if (ub_best - ub_second < delta_intra) delta_intra = ub_best - ub_second
    end do
  end subroutine intra_sym_gap

  ! cmat_add_perm: accumulate G and Cmat for a full permutation (mol_i -> perm(mol_i))
  pure subroutine cmat_add_perm(q, k, W, nmol, perm, G_inout, Cmat_inout)
    integer(IK), intent(in)  :: q(*), k, nmol, perm(MAX_NMOL)
    real(RK), intent(in)     :: W(*)
    real(RK), intent(inout)  :: G_inout, Cmat_inout(9)
    integer(IK) :: nsym, cb_k, cl_k, woff, mol_i, pos_j, s, addr, best_s
    real(RK)    :: Kij(4, 4), lij(4), Vij(4, 4), Cij(3, 3), lam_best
    nsym = kind_nsym(q, k)
    cb_k = xcov_cb(q, k)
    cl_k = xcov_cl(q, k)
    woff = xcov_woff(q, k)
    do mol_i = 1, nmol
      pos_j = perm(mol_i)
      if (pos_j < 1 .or. pos_j > nmol) cycle
      G_inout = G_inout + W(woff + cl_k * (pos_j - 1) + cb_k * (mol_i - 1))
      best_s = 1
      if (nsym > 1) then
        lam_best = -RHUGE
        do s = 1, nsym
          addr = woff + cl_k * (pos_j - 1) + cb_k * (mol_i - 1) + 9 * (s - 1) + 1
          Cij = RESHAPE(W(addr:addr + 8), [3, 3])
          call build_K(Cij, Kij)
          call eigh4(Kij, lij, Vij)
          if (lij(4) > lam_best) then; lam_best = lij(4); best_s = s; end if
        end do
      end if
      addr = woff + cl_k * (pos_j - 1) + cb_k * (mol_i - 1) + 9 * (best_s - 1) + 1
      Cmat_inout(1:9) = Cmat_inout(1:9) + W(addr:addr + 8)
    end do
  end subroutine cmat_add_perm


!| Public entry: joint σ-SO3 B&B (single-kind, D=3, nsym=1 only).
  subroutine bb_list_so3_run_joint(q, W, S)
    integer(IK), intent(in)    :: q(*)
    real(RK), intent(inout)    :: W(*)
    integer(IK), intent(inout) :: S(*)
    if (D /= 3 .or. q(QI_NKIND) /= 1 .or. kind_nsym(q, 1) /= 1) return
    call dfs_so3_joint(q, W, S)
  end subroutine bb_list_so3_run_joint

!| Joint σ-SO3 DFS: σ-branch when nmol_rem>0; SO3-branch at σ-leaves (nmol_rem=0).
!  Stack carries per-frame σ state (K_prefix, rem_mols, rem_pos, perm_full)
!  plus the standard SO3 state (CS, ncs, depth, oct, sb, rad).
  subroutine dfs_so3_joint(q, W, S)
    integer(IK), intent(in)    :: q(*)
    real(RK), intent(inout)    :: W(*)
    integer(IK), intent(inout) :: S(*)

    integer(IK), parameter :: STK_SIZE_J = 5000_IK
    integer(IK), parameter :: D_INIT_J = 3_IK          ! octant pre-split before sigma
    integer(IK), parameter :: SO3_BUDGET_J = 0_IK    ! extra SO3 splits per sigma-level (0=octant-only)
    integer(IK), parameter :: D_CONV_E_J = 60_IK     ! joint DFS leaf depth threshold

    ! SO3 state arrays (same layout as dfs_so3); SAVE avoids 1.4 MB stack allocation.
    ! Subroutine is not re-entrant, so SAVE is safe.
    real(RK),    save :: stk_CS(4, MAX_NCS_E, STK_SIZE_J)
    integer(IK), save :: stk_ncs(STK_SIZE_J), stk_depth(STK_SIZE_J)
    integer(IK), save :: stk_oct(3, STK_SIZE_J), stk_sb(4, 3, STK_SIZE_J)
    integer(IK), save :: stk_rad(2, STK_SIZE_J)

    ! σ state arrays (new for joint B&B)
    real(RK),    save :: stk_K_pref(4, 4, STK_SIZE_J)
    real(RK),    save :: stk_lam_pref(4, STK_SIZE_J)
    real(RK),    save :: stk_V_pref(4, 4, STK_SIZE_J)
    integer(IK), save :: stk_nmol_rem(STK_SIZE_J)
    integer(IK), save :: stk_rem_mols(MAX_NMOL, STK_SIZE_J)
    integer(IK), save :: stk_rem_pos(MAX_NMOL, STK_SIZE_J)
    integer(IK), save :: stk_perm_full(MAX_NMOL, STK_SIZE_J)

    ! Current frame locals
    integer(IK) :: sp, d_cur, ncs_cur, nmol, nmol_rem_cur
    integer(IK) :: oct_cur(3), sb_cur(4, 3), rad_cur(2), pair_cur
    real(RK)    :: CS_cur(4, MAX_NCS_E), axis(4)
    real(RK)    :: K_pref_cur(4, 4), lam_pref_cur(4), V_pref_cur(4, 4)
    integer(IK) :: rem_mols_cur(MAX_NMOL), rem_pos_cur(MAX_NMOL)
    integer(IK) :: perm_full_cur(MAX_NMOL)
    real(RK)    :: cu_prefix, xL_rem
    real(RK)    :: Fa_rem(MAX_NMOL, MAX_NMOL)
    integer(IK) :: perm_rem(MAX_NMOL)
    logical      :: is_leaf
    integer(IK) :: n_nodes, ia, ib, ic
    integer(IK) :: cb_k, cl_k, woff, addr
    real(RK)    :: r1_cur, r2_cur, r_mid_cur, ax_nrm

    nmol = kind_nmol(q, 1)
    if (nmol < 1 .or. nmol > MAX_NMOL) return

    cb_k = xcov_cb(q, 1); cl_k = xcov_cl(q, 1); woff = xcov_woff(q, 1)
    n_nodes = 0

    ! Push root: l=0, nmol_rem=nmol, K_prefix=0, CS=full hemisphere
    sp = 1
    stk_K_pref(:, :, sp) = RZERO
    stk_lam_pref(:, sp)  = RZERO
    stk_V_pref(:, :, sp) = RZERO
    stk_nmol_rem(sp) = nmol
    do ia = 1, nmol
      stk_rem_mols(ia, sp) = ia; stk_rem_pos(ia, sp) = ia
    end do
    stk_perm_full(:, sp) = 0_IK
    stk_ncs(sp) = 1
    stk_CS(:, 1, sp) = RZERO; stk_CS(1, 1, sp) = RONE
    stk_depth(sp) = 0_IK; stk_oct(:, sp) = 0_IK
    call sb_init(stk_sb(:, :, sp))
    call rad_init(stk_rad(:, sp))

    ! === WARMSTART: greedy LAP (hemisphere) + alternating σ-R optimization ===
    ! Establishes val_best ≈ val_optimal before DFS, enabling pruning at sigma_level=1.
    block
      integer(IK) :: all_mols_w(MAX_NMOL), all_pos_w(MAX_NMOL)
      real(RK)    :: Fa_warm(MAX_NMOL, MAX_NMOL)
      integer(IK) :: perm_warm(MAX_NMOL)
      real(RK)    :: xL_warm
      real(RK)    :: K_warm(4, 4), lam_warm(4), V_warm(4, 4)
      real(RK)    :: hem_cs_w(4, 1)
      integer(IK) :: iw, pos_jw, addr_w
      real(RK)    :: Cij_w(3, 3), K_ij_w(4, 4)
      real(RK)    :: q_ao(4), Fa_ao(MAX_NMOL, MAX_NMOL)
      integer(IK) :: perm_ao(MAX_NMOL)
      real(RK)    :: xL_ao, val_ao_prev
      integer(IK) :: iter_ao
      integer(IK), parameter :: MAX_ITER_AO = 20

      do iw = 1, nmol
        all_mols_w(iw) = iw
        all_pos_w(iw)  = iw
      end do
      hem_cs_w(:, 1) = [RONE, RZERO, RZERO, RZERO]

      ! Initial greedy LAP with hemisphere CU bound
      call fa_eval_cs(q, 1, W, nmol, all_mols_w(1:nmol), all_pos_w(1:nmol), &
                      1_IK, hem_cs_w, Fa_warm)
      call xL_root(nmol, Fa_warm, xL_warm, perm_warm)

      K_warm = RZERO
      do iw = 1, nmol
        pos_jw = perm_warm(iw)
        addr_w = woff + cl_k * (pos_jw - 1) + cb_k * (iw - 1) + 1
        Cij_w  = RESHAPE(W(addr_w:addr_w + 8), [3, 3])
        call build_K(Cij_w, K_ij_w)
        K_warm = K_warm + K_ij_w
      end do
      call eigh4(K_warm, lam_warm, V_warm)

      if (-lam_warm(4) < W(W_UPPERBOUND)) then
        W(W_UPPERBOUND) = -lam_warm(4)
        S(1:nmol) = perm_warm(1:nmol)
      end if

      ! Alternating σ-R optimization: iterate (σ-step, R-step) to local optimum.
      ! σ-step: fix q, solve LAP with scalar costs f(i,j)=q^T K_{i,j} q.
      ! R-step: fix σ, find optimal R via lam_max(K_full(σ)) → eigh4.
      ! Converges to local optimum typically in 3-10 iterations; each O(n³).
      q_ao = V_warm(:, 4)
      val_ao_prev = lam_warm(4)

      do iter_ao = 1, MAX_ITER_AO
        ! σ-step: Fa_ao(i,j) = -max_s q_ao^T K_{i,j,s} q_ao
        call fa_eval_qc(q, 1, W, nmol, all_mols_w(1:nmol), all_pos_w(1:nmol), q_ao, Fa_ao)
        call xL_root(nmol, Fa_ao, xL_ao, perm_ao)

        ! R-step: build K_full(σ_ao), find lam_max via eigh4
        K_warm = RZERO
        do iw = 1, nmol
          pos_jw = perm_ao(iw)
          addr_w = woff + cl_k * (pos_jw - 1) + cb_k * (iw - 1) + 1
          Cij_w  = RESHAPE(W(addr_w:addr_w + 8), [3, 3])
          call build_K(Cij_w, K_ij_w)
          K_warm = K_warm + K_ij_w
        end do
        call eigh4(K_warm, lam_warm, V_warm)
        q_ao = V_warm(:, 4)

        if (-lam_warm(4) < W(W_UPPERBOUND)) then
          W(W_UPPERBOUND) = -lam_warm(4)
          S(1:nmol) = perm_ao(1:nmol)
        end if

        if (lam_warm(4) - val_ao_prev < 1.0E-10_RK) exit
        val_ao_prev = lam_warm(4)
      end do
    end block

    do while (sp > 0)
      ! Pop current frame
      nmol_rem_cur = stk_nmol_rem(sp)
      K_pref_cur   = stk_K_pref(:, :, sp)
      lam_pref_cur = stk_lam_pref(:, sp)
      V_pref_cur   = stk_V_pref(:, :, sp)
      if (nmol_rem_cur > 0) then
        rem_mols_cur(1:nmol_rem_cur) = stk_rem_mols(1:nmol_rem_cur, sp)
        rem_pos_cur(1:nmol_rem_cur)  = stk_rem_pos(1:nmol_rem_cur, sp)
      end if
      perm_full_cur = stk_perm_full(:, sp)
      ncs_cur = stk_ncs(sp)
      CS_cur(:, 1:ncs_cur) = stk_CS(:, 1:ncs_cur, sp)
      d_cur   = stk_depth(sp)
      oct_cur = stk_oct(:, sp)
      sb_cur  = stk_sb(:, :, sp)
      rad_cur = stk_rad(:, sp)
      call rad_decode(rad_cur, r1_cur, r2_cur)
      sp = sp - 1
      n_nodes = n_nodes + 1

      if (nmol_rem_cur > 0) then
        ! === σ-branch node ===
        ! Combined UB = cu(K_prefix, CS) + LAP(rem, CS)
        call fa_eval_cs(q, 1, W, nmol_rem_cur, rem_mols_cur(1:nmol_rem_cur), &
                        rem_pos_cur(1:nmol_rem_cur), ncs_cur, CS_cur(:, 1:ncs_cur), Fa_rem)
        call xL_root(nmol_rem_cur, Fa_rem, xL_rem, perm_rem)
        ! cu(K_prefix, CS): 0 when K_prefix = 0 (l = 0)
        if (nmol_rem_cur == nmol) then
          cu_prefix = RZERO
        else
          call constrained_upper_flat(K_pref_cur, lam_pref_cur, V_pref_cur, &
                                       CS_cur(:, 1:ncs_cur), ncs_cur, SO3_TOL, cu_prefix)
        end if
        ! Prune: cu_prefix + LAP < val_best ↔ (xL_rem - cu_prefix) > W(W_UPPERBOUND)
        if (xL_rem - cu_prefix > W(W_UPPERBOUND)) cycle

        ! Phase 1 (d<D_INIT_J): octant pre-split; then 1 SO3/sigma-level before branching
        block
          integer(IK) :: sigma_level
          logical      :: did_so3_split
          sigma_level = nmol - nmol_rem_cur
          did_so3_split = .false.

          if (d_cur < D_INIT_J + SO3_BUDGET_J * sigma_level .and. d_cur < D_CONV_E_J) then
            ! Attempt SO3-split at σ-node: narrow CS before continuing σ-assignment
            if (d_cur < 3_IK) then
              if (ncs_cur + 1 <= MAX_NCS_E .and. sp + 2 <= STK_SIZE_J) then
                block
                  integer(IK) :: oct_child(3)
                  call so3_axis(d_cur, oct_cur, axis)
                  ! RIGHT child (−axis): same σ-state, deeper d
                  sp = sp + 1
                  stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur + 1
                  stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
                  stk_CS(:, ncs_cur + 1, sp) = -axis
                  oct_child = oct_cur; oct_child(d_cur + 1) = -1_IK
                  stk_oct(:, sp) = oct_child
                  stk_sb(:, :, sp) = sb_cur; stk_rad(:, sp) = rad_cur
                  stk_K_pref(:, :, sp) = K_pref_cur
                  stk_lam_pref(:, sp) = lam_pref_cur; stk_V_pref(:, :, sp) = V_pref_cur
                  stk_nmol_rem(sp) = nmol_rem_cur
                  stk_rem_mols(1:nmol_rem_cur, sp) = rem_mols_cur(1:nmol_rem_cur)
                  stk_rem_pos(1:nmol_rem_cur, sp)  = rem_pos_cur(1:nmol_rem_cur)
                  stk_perm_full(:, sp) = perm_full_cur
                  ! LEFT child (+axis)
                  sp = sp + 1
                  stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur + 1
                  stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
                  stk_CS(:, ncs_cur + 1, sp) = axis
                  oct_child = oct_cur; oct_child(d_cur + 1) = +1_IK
                  stk_oct(:, sp) = oct_child
                  stk_sb(:, :, sp) = sb_cur; stk_rad(:, sp) = rad_cur
                  stk_K_pref(:, :, sp) = K_pref_cur
                  stk_lam_pref(:, sp) = lam_pref_cur; stk_V_pref(:, :, sp) = V_pref_cur
                  stk_nmol_rem(sp) = nmol_rem_cur
                  stk_rem_mols(1:nmol_rem_cur, sp) = rem_mols_cur(1:nmol_rem_cur)
                  stk_rem_pos(1:nmol_rem_cur, sp)  = rem_pos_cur(1:nmol_rem_cur)
                  stk_perm_full(:, sp) = perm_full_cur
                end block
                did_so3_split = .true.
              end if
            else if (MOD(d_cur - 3_IK, 4_IK) == 3_IK) then
              if (sp + 2 <= STK_SIZE_J) then
                call rad_midpoint_r(r1_cur, r2_cur, r_mid_cur)
                ! RIGHT child
                sp = sp + 1
                stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur
                stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
                stk_oct(:, sp) = oct_cur; stk_sb(:, :, sp) = sb_cur
                call rad_update(rad_cur, .false., stk_rad(:, sp))
                stk_K_pref(:, :, sp) = K_pref_cur
                stk_lam_pref(:, sp) = lam_pref_cur; stk_V_pref(:, :, sp) = V_pref_cur
                stk_nmol_rem(sp) = nmol_rem_cur
                stk_rem_mols(1:nmol_rem_cur, sp) = rem_mols_cur(1:nmol_rem_cur)
                stk_rem_pos(1:nmol_rem_cur, sp)  = rem_pos_cur(1:nmol_rem_cur)
                stk_perm_full(:, sp) = perm_full_cur
                ! LEFT child
                sp = sp + 1
                stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur
                stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
                stk_oct(:, sp) = oct_cur; stk_sb(:, :, sp) = sb_cur
                call rad_update(rad_cur, .true., stk_rad(:, sp))
                stk_K_pref(:, :, sp) = K_pref_cur
                stk_lam_pref(:, sp) = lam_pref_cur; stk_V_pref(:, :, sp) = V_pref_cur
                stk_nmol_rem(sp) = nmol_rem_cur
                stk_rem_mols(1:nmol_rem_cur, sp) = rem_mols_cur(1:nmol_rem_cur)
                stk_rem_pos(1:nmol_rem_cur, sp)  = rem_pos_cur(1:nmol_rem_cur)
                stk_perm_full(:, sp) = perm_full_cur
                did_so3_split = .true.
              end if
            else
              if (ncs_cur + 1 <= MAX_NCS_E .and. sp + 2 <= STK_SIZE_J) then
                ! V1 (phase=0): σ-boundary split not applicable; use adjacent SB pair
                if (MOD(d_cur - 3_IK, 4_IK) == 0_IK) then
                  pair_cur = MOD((d_cur - 3_IK) / 4_IK, 3_IK)
                else
                  pair_cur = sb_split_pair(d_cur)
                end if
                call sb_axis(sb_cur, pair_cur, oct_cur, axis)
                ax_nrm = SQRT(DOT_PRODUCT(axis, axis))
                if (ax_nrm > SO3_TOL) then
                  axis = axis / ax_nrm
                else
                  axis = RZERO; axis(MOD(d_cur, 4_IK) + 1_IK) = RONE
                end if
                ! RIGHT child (−axis)
                sp = sp + 1
                stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur + 1
                stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
                stk_CS(:, ncs_cur + 1, sp) = -axis
                stk_oct(:, sp) = oct_cur
                call sb_update(sb_cur, pair_cur, .false., stk_sb(:, :, sp))
                stk_rad(:, sp) = rad_cur
                stk_K_pref(:, :, sp) = K_pref_cur
                stk_lam_pref(:, sp) = lam_pref_cur; stk_V_pref(:, :, sp) = V_pref_cur
                stk_nmol_rem(sp) = nmol_rem_cur
                stk_rem_mols(1:nmol_rem_cur, sp) = rem_mols_cur(1:nmol_rem_cur)
                stk_rem_pos(1:nmol_rem_cur, sp)  = rem_pos_cur(1:nmol_rem_cur)
                stk_perm_full(:, sp) = perm_full_cur
                ! LEFT child (+axis)
                sp = sp + 1
                stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur + 1
                stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
                stk_CS(:, ncs_cur + 1, sp) = axis
                stk_oct(:, sp) = oct_cur
                call sb_update(sb_cur, pair_cur, .true., stk_sb(:, :, sp))
                stk_rad(:, sp) = rad_cur
                stk_K_pref(:, :, sp) = K_pref_cur
                stk_lam_pref(:, sp) = lam_pref_cur; stk_V_pref(:, :, sp) = V_pref_cur
                stk_nmol_rem(sp) = nmol_rem_cur
                stk_rem_mols(1:nmol_rem_cur, sp) = rem_mols_cur(1:nmol_rem_cur)
                stk_rem_pos(1:nmol_rem_cur, sp)  = rem_pos_cur(1:nmol_rem_cur)
                stk_perm_full(:, sp) = perm_full_cur
                did_so3_split = .true.
              end if
            end if
          end if

          if (.not. did_so3_split) then
            ! σ-branch: enumerate all assignments for rem_mols_cur(1) = ia
            ia = rem_mols_cur(1)
            do ib = 1, nmol_rem_cur
              block
                integer(IK) :: pos_j, new_nmol_rem, new_perm(MAX_NMOL)
                integer(IK) :: new_rem_mols(MAX_NMOL), new_rem_pos(MAX_NMOL)
                real(RK)    :: Cij(3, 3), K_ij(4, 4), K_child(4, 4)
                real(RK)    :: lam_child(4), V_child(4, 4)

                pos_j = rem_pos_cur(ib)
                addr  = woff + cl_k * (pos_j - 1) + cb_k * (ia - 1) + 1
                Cij   = RESHAPE(W(addr:addr + 8), [3, 3])
                call build_K(Cij, K_ij)
                K_child = K_pref_cur + K_ij
                call eigh4(K_child, lam_child, V_child)

                ! Build new rem: drop rem_mols(1) from mols, rem_pos(ib) from pos
                new_nmol_rem = nmol_rem_cur - 1
                new_rem_mols(1:new_nmol_rem) = rem_mols_cur(2:nmol_rem_cur)
                do ic = 1, ib - 1
                  new_rem_pos(ic) = rem_pos_cur(ic)
                end do
                do ic = ib, new_nmol_rem
                  new_rem_pos(ic) = rem_pos_cur(ic + 1)
                end do
                new_perm = perm_full_cur
                new_perm(ia) = pos_j

                if (sp + 1 > STK_SIZE_J) cycle  ! stack full: skip child
                sp = sp + 1
                stk_K_pref(:, :, sp)   = K_child
                stk_lam_pref(:, sp)    = lam_child
                stk_V_pref(:, :, sp)   = V_child
                stk_nmol_rem(sp)       = new_nmol_rem
                if (new_nmol_rem > 0) then
                  stk_rem_mols(1:new_nmol_rem, sp) = new_rem_mols(1:new_nmol_rem)
                  stk_rem_pos(1:new_nmol_rem, sp)  = new_rem_pos(1:new_nmol_rem)
                end if
                stk_perm_full(:, sp)   = new_perm
                ! Inherit SO3 state unchanged
                stk_ncs(sp) = ncs_cur
                stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
                stk_depth(sp) = d_cur
                stk_oct(:, sp) = oct_cur
                stk_sb(:, :, sp) = sb_cur
                stk_rad(:, sp) = rad_cur
              end block
            end do
          end if
        end block

      else
        ! === SO3-branch node (nmol_rem_cur == 0): K_pref_cur = K_full ===
        call constrained_upper_flat(K_pref_cur, lam_pref_cur, V_pref_cur, &
                                     CS_cur(:, 1:ncs_cur), ncs_cur, SO3_TOL, cu_prefix)
        ! Prune: cu_prefix < val_best ↔ -cu_prefix > W(W_UPPERBOUND)
        if (-cu_prefix > W(W_UPPERBOUND)) cycle
        ! Update best: cu_prefix >= val_best (strict >: improvement; =: same value, record perm)
        W(W_UPPERBOUND) = -cu_prefix
        S(1:nmol) = perm_full_cur(1:nmol)
        ! Also update with max_eig(K_full) which is tighter at any CS region
        if (-lam_pref_cur(4) < W(W_UPPERBOUND)) then
          W(W_UPPERBOUND) = -lam_pref_cur(4)
          S(1:nmol) = perm_full_cur(1:nmol)
        end if

        ! is_leaf: gap closed or depth limit (use D_CONV_E_J for joint DFS)
        is_leaf = (d_cur >= D_CONV_E_J) .or. &
                  (cu_prefix >= lam_pref_cur(4) - CU_CONV_TOL)
        if (.not. is_leaf .and. sp + 2 <= STK_SIZE_J) then
          if (d_cur < 3_IK) then
            ! Axis-aligned octant split
            if (ncs_cur + 1 <= MAX_NCS_E) then
              block
                integer(IK) :: oct_child(3)
                call so3_axis(d_cur, oct_cur, axis)
                ! RIGHT child (−axis)
                sp = sp + 1
                stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur + 1
                stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
                stk_CS(:, ncs_cur + 1, sp) = -axis
                oct_child = oct_cur; oct_child(d_cur + 1) = -1_IK
                stk_oct(:, sp) = oct_child
                stk_sb(:, :, sp) = sb_cur; stk_rad(:, sp) = rad_cur
                stk_K_pref(:, :, sp) = K_pref_cur
                stk_lam_pref(:, sp) = lam_pref_cur; stk_V_pref(:, :, sp) = V_pref_cur
                stk_nmol_rem(sp) = 0_IK; stk_perm_full(:, sp) = perm_full_cur
                ! LEFT child (+axis)
                sp = sp + 1
                stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur + 1
                stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
                stk_CS(:, ncs_cur + 1, sp) = axis
                oct_child = oct_cur; oct_child(d_cur + 1) = +1_IK
                stk_oct(:, sp) = oct_child
                stk_sb(:, :, sp) = sb_cur; stk_rad(:, sp) = rad_cur
                stk_K_pref(:, :, sp) = K_pref_cur
                stk_lam_pref(:, sp) = lam_pref_cur; stk_V_pref(:, :, sp) = V_pref_cur
                stk_nmol_rem(sp) = 0_IK; stk_perm_full(:, sp) = perm_full_cur
              end block
            end if
          else if (MOD(d_cur - 3_IK, 4_IK) == 3_IK) then
            ! Radial split (no new halfplane)
            call rad_midpoint_r(r1_cur, r2_cur, r_mid_cur)
            ! RIGHT child
            sp = sp + 1
            stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur
            stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
            stk_oct(:, sp) = oct_cur; stk_sb(:, :, sp) = sb_cur
            call rad_update(rad_cur, .false., stk_rad(:, sp))
            stk_K_pref(:, :, sp) = K_pref_cur
            stk_lam_pref(:, sp) = lam_pref_cur; stk_V_pref(:, :, sp) = V_pref_cur
            stk_nmol_rem(sp) = 0_IK; stk_perm_full(:, sp) = perm_full_cur
            ! LEFT child
            sp = sp + 1
            stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur
            stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
            stk_oct(:, sp) = oct_cur; stk_sb(:, :, sp) = sb_cur
            call rad_update(rad_cur, .true., stk_rad(:, sp))
            stk_K_pref(:, :, sp) = K_pref_cur
            stk_lam_pref(:, sp) = lam_pref_cur; stk_V_pref(:, :, sp) = V_pref_cur
            stk_nmol_rem(sp) = 0_IK; stk_perm_full(:, sp) = perm_full_cur
          else
            ! Stern-Brocot axis split (V1 phase=0 fallback: use adjacent SB pair)
            if (ncs_cur + 1 <= MAX_NCS_E) then
              if (MOD(d_cur - 3_IK, 4_IK) == 0_IK) then
                pair_cur = MOD((d_cur - 3_IK) / 4_IK, 3_IK)
              else
                pair_cur = sb_split_pair(d_cur)
              end if
              call sb_axis(sb_cur, pair_cur, oct_cur, axis)
              ax_nrm = SQRT(DOT_PRODUCT(axis, axis))
              if (ax_nrm > SO3_TOL) then
                axis = axis / ax_nrm
              else
                axis = RZERO; axis(MOD(d_cur, 4_IK) + 1_IK) = RONE
              end if
              ! RIGHT child (−axis)
              sp = sp + 1
              stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur + 1
              stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
              stk_CS(:, ncs_cur + 1, sp) = -axis
              stk_oct(:, sp) = oct_cur
              call sb_update(sb_cur, pair_cur, .false., stk_sb(:, :, sp))
              stk_rad(:, sp) = rad_cur
              stk_K_pref(:, :, sp) = K_pref_cur
              stk_lam_pref(:, sp) = lam_pref_cur; stk_V_pref(:, :, sp) = V_pref_cur
              stk_nmol_rem(sp) = 0_IK; stk_perm_full(:, sp) = perm_full_cur
              ! LEFT child (+axis)
              sp = sp + 1
              stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur + 1
              stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
              stk_CS(:, ncs_cur + 1, sp) = axis
              stk_oct(:, sp) = oct_cur
              call sb_update(sb_cur, pair_cur, .true., stk_sb(:, :, sp))
              stk_rad(:, sp) = rad_cur
              stk_K_pref(:, :, sp) = K_pref_cur
              stk_lam_pref(:, sp) = lam_pref_cur; stk_V_pref(:, :, sp) = V_pref_cur
              stk_nmol_rem(sp) = 0_IK; stk_perm_full(:, sp) = perm_full_cur
            end if
          end if
        end if
      end if
    end do
    so3_debug_last_nodes = n_nodes
  end subroutine dfs_so3_joint

!--- IsometryOpt B&B: Rodrigues ball + 8-way cubic split ----------------------
! eps_diam=0.1, max_iter=1_000_000  (IsometryOpt C++ defaults, DO NOT CHANGE).

!| Run IsometryOpt B&B (Rodrigues ball + 8-way cubic split, eps_diam=0.1 C++ default).
  subroutine bb_list_so3_run_iso(q, W, S, X, Y)
    integer(IK), intent(in)    :: q(*)
    real(RK),    intent(inout) :: W(*)
    integer(IK), intent(inout) :: S(*)
    real(RK),    intent(in)    :: X(*), Y(*)
    if (D /= 3 .or. q(QI_NKIND) /= 1) return
    iso_hp_sz = 0_IK
    call iso_bb(q, W, S, X, Y)
  end subroutine bb_list_so3_run_iso

  subroutine iso_bb(q, W, S, X, Y)
    integer(IK), intent(in)    :: q(*)
    real(RK),    intent(inout) :: W(*)
    integer(IK), intent(inout) :: S(*)
    real(RK),    intent(in)    :: X(*), Y(*)
    ! --- IsometryOpt C++ defaults: DO NOT CHANGE ---
    real(RK),    parameter :: EPS_DIAM  = 0.1_RK
    integer(IK), parameter :: MAXIT_ISO = 1000000_IK
    ! -----------------------------------------------
    integer(IK), parameter :: MAX_AO    = 50_IK
    integer(IK), parameter :: ISO_KMAX  = 20_IK
    real(RK),    parameter :: ISO_PI    = 3.14159265358979323846_RK
    real(RK),    parameter :: ISO_TOL   = 1.0E-10_RK
    real(RK),    parameter :: AO_TOL    = 1.0E-10_RK
    real(RK),    parameter :: LB_TOL    = 1.0E-10_RK
    real(RK), parameter :: DIRS(3, 8) = RESHAPE([ &
       RONE, RONE, RONE,  RONE, RONE,-RONE, &
       RONE,-RONE, RONE,  RONE,-RONE,-RONE, &
      -RONE, RONE, RONE, -RONE, RONE,-RONE, &
      -RONE,-RONE, RONE, -RONE,-RONE,-RONE  ], [3, 8])

    integer(IK) :: nmol, ia, ib, kd, it, n_nodes
    integer(IK) :: all_mols(MAX_NMOL), all_pos(MAX_NMOL)
    integer(IK) :: cb_ki, cl_ki, woffi, addr
    real(RK)    :: S_lam(MAX_NMOL, MAX_NMOL)
    real(RK)    :: Cij(3, 3), Kij(4, 4), lij(4), Vij(4, 4)
    real(RK)    :: Fa_tmp(MAX_NMOL, MAX_NMOL), Fa_pure(MAX_NMOL, MAX_NMOL), xL_tmp
    integer(IK) :: perm_tmp(MAX_NMOL), perm_best(MAX_NMOL), perm_leaf(MAX_NMOL)
    real(RK)    :: q_cur(4), q_new(4), lam4(4), V4(4, 4)
    real(RK)    :: K_tot(4, 4), val_new, val_best, val_leaf
    real(RK)    :: ub_node, lb_node, r3_node(3), d_node
    real(RK)    :: cc(3), cc_norm, q0c(4), th, child_diam, ub_c
    ! Step 2: LB data
    real(RK)    :: A_c(3, MAX_NMOL), B_c(3, MAX_NMOL), A_norms(MAX_NMOL)
    real(RK)    :: sum_sq, CX(3), CY(3)
    real(RK)    :: R_c(3, 3), RA_c(3, MAX_NMOL)
    real(RK)    :: M_lb(MAX_NMOL, MAX_NMOL), dist_ij, gamma_lb_sc
    real(RK)    :: lb_costs(ISO_KMAX), lb_child, val_c_lb, best_sum_lb
    integer(IK) :: lb_perms(MAX_NMOL, ISO_KMAX), n_found, K_lb, s_idx
    logical     :: pruned

    nmol = kind_nmol(q, 1)
    if (nmol < 1 .or. nmol > MAX_NMOL) return
    cb_ki = xcov_cb(q, 1); cl_ki = xcov_cl(q, 1); woffi = xcov_woff(q, 1)
    do ia = 1, nmol; all_mols(ia) = ia; all_pos(ia) = ia; end do

    !-- Precompute A_c, B_c, A_norms, sum_sq from X, Y (layout: X(D*(ia-1)+kd) = coord kd of mol ia)
    CX = RZERO; CY = RZERO
    do ia = 1, nmol
      do kd = 1, D
        CX(kd) = CX(kd) + X(D*(ia-1) + kd)
        CY(kd) = CY(kd) + Y(D*(ia-1) + kd)
      end do
    end do
    CX = CX / REAL(nmol, RK); CY = CY / REAL(nmol, RK)
    sum_sq = RZERO
    do ia = 1, nmol
      do kd = 1, D
        A_c(kd, ia) = X(D*(ia-1) + kd) - CX(kd)
        B_c(kd, ia) = Y(D*(ia-1) + kd) - CY(kd)
      end do
      A_norms(ia) = SQRT(SUM(A_c(:, ia)**2))
      sum_sq = sum_sq + SUM(A_c(:, ia)**2) + SUM(B_c(:, ia)**2)
    end do

    !-- Precompute spectral norms S_lam(ia,ib) = max eigenvalue of K[ia,ib]
    do ib = 1, nmol
      do ia = 1, nmol
        addr = woffi + cl_ki*(ib - 1) + cb_ki*(ia - 1) + 1
        Cij = RESHAPE(W(addr:addr + 8), [3, 3])
        call build_K(Cij, Kij)
        call eigh4(Kij, lij, Vij)
        S_lam(ia, ib) = lij(4)
      end do
    end do

    !-- Warmstart: AO from q0 = [1,0,0,0] (R=I)
    q_cur = [RONE, RZERO, RZERO, RZERO]
    val_best = -RHUGE
    do it = 1, MAX_AO
      call fa_eval_qc(q, 1, W, nmol, all_mols(1:nmol), all_pos(1:nmol), q_cur, Fa_tmp)
      call xL_root(nmol, Fa_tmp, xL_tmp, perm_tmp)
      K_tot = RZERO
      do ia = 1, nmol
        ib = perm_tmp(ia)
        addr = woffi + cl_ki*(ib - 1) + cb_ki*(ia - 1) + 1
        Cij = RESHAPE(W(addr:addr + 8), [3, 3])
        call build_K(Cij, Kij); K_tot = K_tot + Kij
      end do
      call eigh4(K_tot, lam4, V4)
      q_new = V4(:, 4); if (q_new(1) < RZERO) q_new = -q_new
      val_new = lam4(4)
      if (val_new > val_best) then
        val_best = val_new; perm_best(1:nmol) = perm_tmp(1:nmol)
      end if
      if (MAXVAL(ABS(q_new - q_cur)) < AO_TOL) exit
      q_cur = q_new
    end do
    W(W_UPPERBOUND) = -val_best; S(1:nmol) = perm_best(1:nmol)

    !-- Push root (center=(0,0,0), diam=pi) to min-heap with lb=0
    q0c = [RONE, RZERO, RZERO, RZERO]
    call iso_lip_ub(q, W, nmol, all_mols, all_pos, S_lam, q0c, ISO_PI, ub_c, perm_tmp, Fa_tmp)
    call iso_push_lb(RZERO, ub_c, [RZERO, RZERO, RZERO], ISO_PI)

    !-- Main B&B loop
    n_nodes = 0
    do while (iso_hp_sz > 0 .and. n_nodes < MAXIT_ISO)
      call iso_pop_lb(lb_node, ub_node, r3_node, d_node)
      val_best = -W(W_UPPERBOUND)
      if (ub_node <= val_best + ISO_TOL) cycle   ! stale UB
      best_sum_lb = sum_sq - 2.0_RK * val_best
      if (lb_node > best_sum_lb - LB_TOL) cycle  ! stale LB

      n_nodes = n_nodes + 1
      child_diam = d_node / 2.0_RK

      do kd = 1, 8
        cc = r3_node + DIRS(:, kd) * child_diam

        ! Out-of-ball check
        cc_norm = SQRT(SUM(cc**2))
        if (cc_norm >= child_diam + ISO_PI) cycle

        ! Rodrigues center → quaternion
        th = cc_norm
        if (th < 1.0E-14_RK) then
          q0c = [RONE, RZERO, RZERO, RZERO]
        else
          q0c(1) = COS(th); q0c(2:4) = SIN(th) / th * cc
        end if

        ! Lipschitz UB for child
        call iso_lip_ub(q, W, nmol, all_mols, all_pos, S_lam, q0c, child_diam, ub_c, perm_tmp, Fa_tmp)
        val_best = -W(W_UPPERBOUND)
        if (ub_c <= val_best + ISO_TOL) cycle   ! UB prune

        !-- K-best Kabsch LB
        K_lb = MIN(ISO_KMAX, MAX(1_IK, INT(NINT(LOG(ISO_PI / child_diam) / LOG(2.0_RK)), IK)))
        call iso_quat_rot(q0c, R_c)
        do ia = 1, nmol; RA_c(:, ia) = MATMUL(R_c, A_c(:, ia)); end do
        gamma_lb_sc = 2.0_RK * SIN(MIN(SQRT(3.0_RK)*child_diam/2.0_RK, ISO_PI/2.0_RK))
        do ib = 1, nmol
          do ia = 1, nmol
            dist_ij = SQRT(SUM((B_c(:, ib) - RA_c(:, ia))**2))
            M_lb(ia, ib) = MAX(RZERO, dist_ij - gamma_lb_sc * A_norms(ia))**2
          end do
        end do
        call iso_kbest_perm(nmol, M_lb, K_lb, lb_costs, lb_perms, n_found)

        pruned = .false.
        lb_child = RZERO
        do s_idx = 1, n_found
          val_best = -W(W_UPPERBOUND)
          best_sum_lb = sum_sq - 2.0_RK * val_best
          if (lb_costs(s_idx) > best_sum_lb - LB_TOL) then
            pruned = .true.; exit
          end if
          lb_child = lb_costs(s_idx)
          ! Kabsch for this perm
          K_tot = RZERO
          do ia = 1, nmol
            ib = lb_perms(ia, s_idx)
            addr = woffi + cl_ki*(ib - 1) + cb_ki*(ia - 1) + 1
            Cij = RESHAPE(W(addr:addr + 8), [3, 3])
            call build_K(Cij, Kij); K_tot = K_tot + Kij
          end do
          call eigh4(K_tot, lam4, V4); val_new = lam4(4)
          if (val_new > -W(W_UPPERBOUND) + ISO_TOL) then
            W(W_UPPERBOUND) = -val_new; S(1:nmol) = lb_perms(1:nmol, s_idx)
            if (ub_c <= val_new + ISO_TOL) then
              pruned = .true.; exit
            end if
          end if
        end do
        if (pruned) cycle

        !-- AO trigger: if val_c_lb > val_best, run local AO from q0c
        call fa_eval_qc(q, 1, W, nmol, all_mols(1:nmol), all_pos(1:nmol), q0c, Fa_pure)
        val_c_lb = RZERO
        do ia = 1, nmol
          ib = perm_tmp(ia)
          val_c_lb = val_c_lb - Fa_pure(ia, ib)
        end do
        val_best = -W(W_UPPERBOUND)
        if (val_c_lb > val_best + ISO_TOL) then
          q_cur = q0c; val_leaf = -RHUGE
          perm_leaf(1:nmol) = perm_tmp(1:nmol)
          do it = 1, MAX_AO
            call fa_eval_qc(q, 1, W, nmol, all_mols(1:nmol), all_pos(1:nmol), q_cur, Fa_tmp)
            call xL_root(nmol, Fa_tmp, xL_tmp, perm_tmp)
            K_tot = RZERO
            do ia = 1, nmol
              ib = perm_tmp(ia)
              addr = woffi + cl_ki*(ib - 1) + cb_ki*(ia - 1) + 1
              Cij = RESHAPE(W(addr:addr + 8), [3, 3])
              call build_K(Cij, Kij); K_tot = K_tot + Kij
            end do
            call eigh4(K_tot, lam4, V4)
            q_new = V4(:, 4); if (q_new(1) < RZERO) q_new = -q_new
            val_new = lam4(4)
            if (val_new > val_leaf) then
              val_leaf = val_new; perm_leaf(1:nmol) = perm_tmp(1:nmol)
            end if
            if (MAXVAL(ABS(q_new - q_cur)) < AO_TOL) exit
            q_cur = q_new
          end do
          if (val_leaf > -W(W_UPPERBOUND) + ISO_TOL) then
            W(W_UPPERBOUND) = -val_leaf; S(1:nmol) = perm_leaf(1:nmol)
          end if
        end if

        !-- Push child to min-heap with lb_child
        val_best = -W(W_UPPERBOUND)
        if (ub_c > val_best + ISO_TOL) call iso_push_lb(lb_child, ub_c, cc, child_diam)
      end do
    end do
    iso_debug_last_nodes = n_nodes
  end subroutine iso_bb

  ! Lipschitz UB LAP for a Rodrigues-ball node.
  ! Fa_out(ia,ib) = -(q0c^T K[ia,ib] q0c + 2*gamma*S_lam(ia,ib)); returns ub=-LAP(Fa_out).
  subroutine iso_lip_ub(q, W, nmol, all_mols, all_pos, S_lam, q0c, diam, ub_out, perm_out, Fa_out)
    integer(IK), intent(in)  :: q(*), nmol, all_mols(MAX_NMOL), all_pos(MAX_NMOL)
    real(RK),    intent(in)  :: W(*), S_lam(MAX_NMOL, MAX_NMOL), q0c(4), diam
    real(RK),    intent(out) :: ub_out, Fa_out(MAX_NMOL, MAX_NMOL)
    integer(IK), intent(out) :: perm_out(MAX_NMOL)
    real(RK), parameter :: ISO_PI = 3.14159265358979323846_RK
    real(RK)    :: gamma, xL_out
    integer(IK) :: ia, ib
    gamma = MIN(SQRT(3.0_RK) * diam / 2.0_RK, ISO_PI / 2.0_RK)
    gamma = 2.0_RK * SIN(gamma)
    call fa_eval_qc(q, 1, W, nmol, all_mols(1:nmol), all_pos(1:nmol), q0c, Fa_out)
    do ib = 1, nmol
      do ia = 1, nmol
        Fa_out(ia, ib) = Fa_out(ia, ib) - 2.0_RK * gamma * S_lam(ia, ib)
      end do
    end do
    call xL_root(nmol, Fa_out, xL_out, perm_out)
    ub_out = -xL_out
  end subroutine iso_lip_ub

  ! Quaternion → 3×3 rotation matrix. q = [q0, q1, q2, q3] (scalar first).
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

  ! Enumerate all nm! permutations, keep K_lb cheapest by M_lb cost (ascending).
  ! For nm > BRUTE_THRESHOLD, uses Murty's K-best LAP algorithm (frontier approach).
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
          M_exc = M_lb; M_exc(ia, cur_perm(ia)) = 2.0_RK * RHUGE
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
              M_exc(cur_excl_r(ie), cur_excl_c(ie)) = 2.0_RK * RHUGE
            end do
            M_exc(ia, cur_perm(ia)) = 2.0_RK * RHUGE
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
      do ii = 1, nm; cost = cost + M_lb(ii, perm(ii)); end do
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

  ! Min-heap push (priority = lb, smallest first).
  subroutine iso_push_lb(lb, ub, r3, d)
    real(RK), intent(in) :: lb, ub, r3(3), d
    integer(IK) :: i, par
    if (iso_hp_sz >= ISO_HP_MAX) return
    iso_hp_sz = iso_hp_sz + 1_IK
    i = iso_hp_sz
    iso_hp_lb(i) = lb; iso_hp_ub(i) = ub
    iso_hp_r3(:, i) = r3; iso_hp_d(i) = d
    do while (i > 1_IK)
      par = i / 2_IK
      if (iso_hp_lb(par) > iso_hp_lb(i)) then
        call iso_swap_hp_lb(i, par); i = par
      else; exit
      end if
    end do
  end subroutine iso_push_lb

  ! Min-heap pop (returns node with smallest lb).
  subroutine iso_pop_lb(lb, ub, r3, d)
    real(RK), intent(out) :: lb, ub, r3(3), d
    integer(IK) :: i, left, right, smallest
    lb = iso_hp_lb(1); ub = iso_hp_ub(1)
    r3 = iso_hp_r3(:, 1); d = iso_hp_d(1)
    iso_hp_lb(1) = iso_hp_lb(iso_hp_sz)
    iso_hp_ub(1) = iso_hp_ub(iso_hp_sz)
    iso_hp_r3(:, 1) = iso_hp_r3(:, iso_hp_sz)
    iso_hp_d(1) = iso_hp_d(iso_hp_sz)
    iso_hp_sz = iso_hp_sz - 1_IK
    i = 1_IK
    do
      left = 2_IK * i; right = 2_IK * i + 1_IK; smallest = i
      if (left <= iso_hp_sz .and. iso_hp_lb(left) < iso_hp_lb(smallest)) smallest = left
      if (right <= iso_hp_sz .and. iso_hp_lb(right) < iso_hp_lb(smallest)) smallest = right
      if (smallest == i) exit
      call iso_swap_hp_lb(i, smallest); i = smallest
    end do
  end subroutine iso_pop_lb

  subroutine iso_swap_hp_lb(i, j)
    integer(IK), intent(in) :: i, j
    real(RK) :: tmp_lb, tmp_ub, tmp_r3(3), tmp_d
    tmp_lb = iso_hp_lb(i); tmp_ub = iso_hp_ub(i)
    tmp_r3 = iso_hp_r3(:, i); tmp_d = iso_hp_d(i)
    iso_hp_lb(i) = iso_hp_lb(j); iso_hp_ub(i) = iso_hp_ub(j)
    iso_hp_r3(:, i) = iso_hp_r3(:, j); iso_hp_d(i) = iso_hp_d(j)
    iso_hp_lb(j) = tmp_lb; iso_hp_ub(j) = tmp_ub
    iso_hp_r3(:, j) = tmp_r3; iso_hp_d(j) = tmp_d
  end subroutine iso_swap_hp_lb

end module mod_bb_list_so3
