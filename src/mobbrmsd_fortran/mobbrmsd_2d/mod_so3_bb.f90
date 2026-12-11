!| SO2 Branch-and-Bound for 2D molecular superimposition.
!
!  In 2D, the rotation group SO(2) is parameterised by a single angle θ ∈ [0, 2π):
!
!    R(θ) = | cosθ  -sinθ |
!            | sinθ   cosθ |
!
!  For cross-covariance C (2×2), setting A = C₁₁+C₂₂ and B = C₂₁-C₁₂:
!
!    tr[R(θ)C] = A cosθ + B sinθ
!
!  **Interval upper bound** – used as the per-pair element in the LAP cost matrix:
!
!    max_{θ ∈ [θ₁, θ₂]} tr[R(θ)C]
!      = √(A²+B²)                              if atan2(B,A) ∈ [θ₁, θ₂]
!        max(A cosθ₁ + B sinθ₁, A cosθ₂ + B sinθ₂)  otherwise
!
!  The B&B performs a σ-DFS with LAP (Hungarian) pruning using the **global** per-pair
!  maximum F[i,j] = √(A²+B²) as the cost-matrix element.  At each leaf (complete σ),
!  the exact val = √((ΣA)²+(ΣB)²) is evaluated in O(n).
!
!  Public API is identical to the 3D mod_so3_bb so callers (python_driver_so3.f90,
!  mod_mobbrmsd_batch_run.f90, mod_mobbrmsd_mst.f90) are reused unchanged.
module mod_so3_bb
  use mod_dimspec_functions, only: D, DD, compute_com
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_rotation, only: estimate_rotation, rotation_worksize
  use mod_Hungarian, only: Hungarian, Hungarian_perm, Hungarian_worksize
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
  public :: so3_bb_run
  public :: so3_bb_run_iso
  public :: so3_bb_run_dfs
  public :: so3_bb_run_joint
  public :: so3_bb_step
  public :: so3_bb_is_done
  public :: so3_bb_upperbound
  public :: so3_bb_n_kinds
  public :: so3_bb_total_nmol
  public :: so3_bb_total_natm
  public :: so3_bb_gtotal
  public :: so3_bb_n_nodes
  public :: so3_bb_INDEX_UPPERBOUND
  public :: iso_debug_last_nodes
  public :: iso_best_rot
  public :: so2_interval_max
  public :: so3_bb_constrained_ub

  ! DFS stack bounds (σ-DFS stored in W/S arrays)
  integer(IK), parameter :: SO2_MAX_STK = 512_IK
  integer(IK), parameter :: SO2_MAX_NM  = 20_IK
  integer(IK), parameter :: SO2_RFRAME  = 1_IK
  integer(IK), parameter :: SO2_IFRAME  = 4_IK + 3_IK * SO2_MAX_NM

  ! Integer frame offsets (0-based within a frame)
  integer(IK), parameter :: SO2_IO_NREM = 0_IK
  integer(IK), parameter :: SO2_IO_REMM = 4_IK
  integer(IK), parameter :: SO2_IO_REMP = 4_IK + SO2_MAX_NM
  integer(IK), parameter :: SO2_IO_PERM = 4_IK + 2_IK * SO2_MAX_NM

  ! W layout constants
  integer(IK), parameter :: W_UPPERBOUND = 1_IK
  integer(IK), parameter :: W_XCOV_BASE  = 2_IK
  integer(IK), parameter :: so3_bb_INDEX_UPPERBOUND = W_UPPERBOUND
  integer(IK), parameter :: MAX_NMOL = 20_IK

  ! σ-DFS stack layout (used by so3_bb_run_dfs with LOCAL stack arrays).
  ! Frame: n_rem(1) | padding(3) | rem_m(MAX_NMOL) | rem_p(MAX_NMOL) | perm(MAX_NMOL)
  integer(IK), parameter :: SO2_DFS_MAX_STK = 256_IK
  integer(IK), parameter :: SO2_DFS_IFRAME  = 4_IK + 3_IK * MAX_NMOL  ! = 64
  integer(IK), parameter :: SO2_DFS_IO_NREM = 0_IK
  integer(IK), parameter :: SO2_DFS_IO_REMM = 4_IK
  integer(IK), parameter :: SO2_DFS_IO_REMP = 4_IK + MAX_NMOL          ! = 24
  integer(IK), parameter :: SO2_DFS_IO_PERM = 4_IK + 2_IK * MAX_NMOL  ! = 44

  ! Q header layout
  integer(IK), parameter :: QI_NKIND  = 1_IK
  integer(IK), parameter :: QI_TNMOL  = 2_IK
  integer(IK), parameter :: QI_TNATM  = 3_IK
  integer(IK), parameter :: QI_HEADER = 3_IK

  ! Module-level SAVE: best rotation (2×2) and node counter
  integer(IK), save :: iso_debug_last_nodes = 0_IK
  real(RK),    save :: iso_best_rot(2, 2) = &
      RESHAPE([RONE, RZERO, RZERO, RONE], [2, 2])

  !| Molecule-kind specification.  sym(napm, nsym-1) stores atom permutations for sym ops 2..nsym.
  type so3_bb_mol_spec
    integer(IK) :: nmol = 0
    integer(IK) :: napm = 0
    integer(IK) :: nsym = 1
    integer(IK), allocatable :: sym(:, :)
  end type so3_bb_mol_spec

  !| Header holding the packed integer parameter block.
  type so3_bb
    sequence
    integer(IK), allocatable :: q(:)
  end type so3_bb

contains

  ! ===========================================================================
  !  Q (parameter block) helpers
  ! ===========================================================================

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
    integer(IK), intent(in) :: q(*), k; integer(IK) :: res
    res = q(QI_HEADER + 3 * (k - 1) + 1)
  end function kind_nmol

  pure function kind_napm(q, k) result(res)
    integer(IK), intent(in) :: q(*), k; integer(IK) :: res
    res = q(QI_HEADER + 3 * (k - 1) + 2)
  end function kind_napm

  pure function kind_nsym(q, k) result(res)
    integer(IK), intent(in) :: q(*), k; integer(IK) :: res
    res = q(QI_HEADER + 3 * (k - 1) + 3)
  end function kind_nsym

  pure function kind_sym_base(q, k) result(res)
    integer(IK), intent(in) :: q(*), k; integer(IK) :: res, j
    res = QI_HEADER + 3 * q(QI_NKIND) + 1
    do j = 1, k - 1
      res = res + kind_napm(q, j) * MAX(0_IK, kind_nsym(q, j) - 1_IK)
    end do
  end function kind_sym_base

  ! ===========================================================================
  !  xcov (cross-covariance) layout helpers
  ! ===========================================================================

  pure function xcov_cb(q, k) result(res)
    integer(IK), intent(in) :: q(*), k; integer(IK) :: res
    res = 1_IK + DD * kind_nsym(q, k)
  end function xcov_cb

  pure function xcov_cl(q, k) result(res)
    integer(IK), intent(in) :: q(*), k; integer(IK) :: res
    res = xcov_cb(q, k) * kind_nmol(q, k)
  end function xcov_cl

  pure function xcov_kind_sz(q, k) result(res)
    integer(IK), intent(in) :: q(*), k; integer(IK) :: res
    res = xcov_cl(q, k) * kind_nmol(q, k)
  end function xcov_kind_sz

  pure function xcov_woff(q, k) result(res)
    integer(IK), intent(in) :: q(*), k; integer(IK) :: res, j
    res = W_XCOV_BASE
    do j = 1, k - 1
      res = res + xcov_kind_sz(q, j)
    end do
  end function xcov_woff

  pure function xcov_total_sz(q) result(res)
    integer(IK), intent(in) :: q(*); integer(IK) :: res, k
    res = 0_IK
    do k = 1, q(QI_NKIND)
      res = res + xcov_kind_sz(q, k)
    end do
  end function xcov_total_sz

  pure function xy_kind_off(q, k) result(res)
    integer(IK), intent(in) :: q(*), k; integer(IK) :: res, j
    res = 1_IK
    do j = 1, k - 1
      res = res + D * kind_nmol(q, j) * kind_napm(q, j)
    end do
  end function xy_kind_off

  ! 1-indexed W position of the DFS real stack base
  pure function w_dfs_base(q) result(res)
    integer(IK), intent(in) :: q(*); integer(IK) :: res
    res = W_XCOV_BASE + xcov_total_sz(q)
  end function w_dfs_base

  ! 1-indexed S position of the stack pointer
  pure function s_stkp(q) result(res)
    integer(IK), intent(in) :: q(*); integer(IK) :: res
    res = q(QI_TNMOL) + 1_IK
  end function s_stkp

  ! 1-indexed S position of the DFS int stack base (first frame starts here)
  pure function s_dfs_base(q) result(res)
    integer(IK), intent(in) :: q(*); integer(IK) :: res
    res = q(QI_TNMOL) + 2_IK
  end function s_dfs_base

  ! ===========================================================================
  !  Public API: init / destroy / sizes
  ! ===========================================================================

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

  pure elemental subroutine so3_bb_destroy(this)
    type(so3_bb), intent(inout) :: this
    if (ALLOCATED(this%q)) deallocate (this%q)
  end subroutine so3_bb_destroy

  pure function so3_bb_blocksize(this) result(res)
    type(so3_bb), intent(in) :: this; integer(IK) :: res
    if (ALLOCATED(this%q)) then; res = SIZE(this%q, kind=IK); else; res = 0_IK; end if
  end function so3_bb_blocksize

  !| W size: UB slot + xcov data + DFS real stack + 4 (best rotation 2×2)
  pure function so3_bb_memsize(q) result(res)
    integer(IK), intent(in) :: q(*); integer(IK) :: res
    res = (W_XCOV_BASE - 1_IK) + xcov_total_sz(q) + SO2_MAX_STK * SO2_RFRAME + 4_IK
  end function so3_bb_memsize

  pure function so3_bb_worksize(q) result(res)
    integer(IK), intent(in) :: q(*); integer(IK) :: res
    res = 0_IK
  end function so3_bb_worksize

  !| S size: best-perm + stack-ptr + DFS int stack + n_nodes counter
  pure function so3_bb_statsize(q) result(res)
    integer(IK), intent(in) :: q(*); integer(IK) :: res
    res = q(QI_TNMOL) + 1_IK + SO2_MAX_STK * SO2_IFRAME + 1_IK
  end function so3_bb_statsize

  pure function so3_bb_n_nodes(q, S) result(res)
    integer(IK), intent(in) :: q(*), S(*); integer(IK) :: res
    res = S(so3_bb_statsize(q))
  end function so3_bb_n_nodes

  ! ===========================================================================
  !  Setup: compute cross-covariance xcov in W
  ! ===========================================================================

  subroutine so3_bb_setup(q, W, S, X, Y)
    integer(IK), intent(in)    :: q(*)
    real(RK),    intent(inout) :: W(*)
    integer(IK), intent(inout) :: S(*)
    real(RK),    intent(in)    :: X(*), Y(*)
    integer(IK) :: k
    real(RK)    :: CX_global(D), CY_global(D)
    S(1 : so3_bb_statsize(q)) = 0_IK
    call compute_com(D, q(QI_TNATM), X, CX_global)
    call compute_com(D, q(QI_TNATM), Y, CY_global)
    do k = 1, q(QI_NKIND)
      call xcov_setup_kind(q, k, W, X(xy_kind_off(q, k)), Y(xy_kind_off(q, k)), &
                           CX_global, CY_global)
    end do
    W(W_UPPERBOUND) = RZERO
  end subroutine so3_bb_setup

  !| Compute G[i,j] and C[i,j,s] blocks for kind k into W.
  pure subroutine xcov_setup_kind(q, k, W, X_k, Y_k, CX_in, CY_in)
    integer(IK), intent(in)    :: q(*), k
    real(RK),    intent(inout) :: W(*)
    real(RK),    intent(in)    :: X_k(*), Y_k(*), CX_in(D), CY_in(D)
    integer(IK) :: nmol, napm, nsym, cb_k, cl_k, woff, sym_b
    integer(IK) :: mol_i, pos_j, sym_s, atom_t, alpha
    real(RK)    :: CX(D), CY(D), GX_i, GY_j, val
    integer(IK) :: g_addr, c_addr
    nmol = kind_nmol(q, k); napm = kind_napm(q, k); nsym = kind_nsym(q, k)
    cb_k = xcov_cb(q, k);   cl_k = xcov_cl(q, k)
    woff = xcov_woff(q, k); sym_b = kind_sym_base(q, k)
    CX = CX_in; CY = CY_in
    do mol_i = 1, nmol
      GX_i = RZERO
      do atom_t = 1, napm
        do alpha = 1, D
          val = X_k(alpha + D*(atom_t-1) + D*napm*(mol_i-1)) - CX(alpha)
          GX_i = GX_i + val*val
        end do
      end do
      do pos_j = 1, nmol
        GY_j = RZERO
        do atom_t = 1, napm
          do alpha = 1, D
            val = Y_k(alpha + D*(atom_t-1) + D*napm*(pos_j-1)) - CY(alpha)
            GY_j = GY_j + val*val
          end do
        end do
        g_addr = woff + cl_k*(pos_j-1) + cb_k*(mol_i-1)
        W(g_addr) = GX_i + GY_j
        do sym_s = 1, nsym
          c_addr = g_addr + DD*(sym_s-1) + 1
          call xcov_pair(q, k, X_k, Y_k, CX, CY, napm, mol_i, pos_j, sym_s, sym_b, W(c_addr))
        end do
      end do
    end do
  end subroutine xcov_setup_kind

  !| Compute one D×D cross-covariance block C_{ij,s}[α,β] = Σ_t Ycs_t(α)·Xc_t(β).
  pure subroutine xcov_pair(q, k, X_k, Y_k, CX, CY, napm, mol_i, pos_j, sym_s, sym_b, Cij_out)
    integer(IK), intent(in)  :: q(*), k, napm, mol_i, pos_j, sym_s, sym_b
    real(RK),    intent(in)  :: X_k(*), Y_k(*), CX(D), CY(D)
    real(RK),    intent(out) :: Cij_out(DD)
    integer(IK) :: atom_t, atom_s, alpha, beta
    real(RK)    :: Xc_t(D), Ycs_t(D), Cij(D, D)
    Cij = RZERO
    do atom_t = 1, napm
      do alpha = 1, D
        Xc_t(alpha) = X_k(alpha + D*(atom_t-1) + D*napm*(mol_i-1)) - CX(alpha)
      end do
      if (sym_s == 1) then
        atom_s = atom_t
      else
        atom_s = q(sym_b + napm*(sym_s-2) + atom_t - 1)
      end if
      do alpha = 1, D
        Ycs_t(alpha) = Y_k(alpha + D*(atom_s-1) + D*napm*(pos_j-1)) - CY(alpha)
      end do
      do beta = 1, D
        do alpha = 1, D
          Cij(alpha, beta) = Cij(alpha, beta) + Ycs_t(alpha)*Xc_t(beta)
        end do
      end do
    end do
    Cij_out(1:DD) = RESHAPE(Cij, [DD])
  end subroutine xcov_pair

  ! ===========================================================================
  !  Accessors
  ! ===========================================================================

  pure function so3_bb_upperbound(q, W) result(res)
    integer(IK), intent(in) :: q(*); real(RK), intent(in) :: W(*); real(RK) :: res
    res = W(W_UPPERBOUND)
  end function so3_bb_upperbound

  pure function so3_bb_n_kinds(q) result(res)
    integer(IK), intent(in) :: q(*); integer(IK) :: res; res = q(QI_NKIND)
  end function so3_bb_n_kinds

  pure function so3_bb_total_nmol(q) result(res)
    integer(IK), intent(in) :: q(*); integer(IK) :: res; res = q(QI_TNMOL)
  end function so3_bb_total_nmol

  pure function so3_bb_total_natm(q) result(res)
    integer(IK), intent(in) :: q(*); integer(IK) :: res; res = q(QI_TNATM)
  end function so3_bb_total_natm

  !| Sum of G[i,i] = ||X_i||² + ||Y_i||² over all molecules (permutation-independent).
  pure function so3_bb_gtotal(q, W) result(res)
    integer(IK), intent(in) :: q(*); real(RK), intent(in) :: W(*); real(RK) :: res
    integer(IK) :: k, i, nmol, woff, cb_k, cl_k, g_addr
    res = RZERO
    do k = 1, q(QI_NKIND)
      woff = xcov_woff(q, k); nmol = kind_nmol(q, k)
      cb_k = xcov_cb(q, k); cl_k = xcov_cl(q, k)
      do i = 1, nmol
        g_addr = woff + cl_k*(i-1) + cb_k*(i-1)
        res = res + W(g_addr)
      end do
    end do
  end function so3_bb_gtotal

  pure function so3_bb_is_done(q, S) result(res)
    integer(IK), intent(in) :: q(*), S(*); logical :: res
    res = (S(s_stkp(q)) == 0_IK)
  end function so3_bb_is_done

  ! ===========================================================================
  !  Interval upper bound (exposed for testing / future θ-bisection extension)
  !
  !  max_{θ ∈ [θ₁, θ₂]} (A cosθ + B sinθ)
  !    = √(A²+B²)                              if φ := atan2(B,A) ∈ [θ₁, θ₂] (mod 2π)
  !      max(A cosθ₁ + B sinθ₁, A cosθ₂ + B sinθ₂)  otherwise
  ! ===========================================================================

  pure function so2_interval_max(theta1, theta2, A, B) result(res)
    real(RK), intent(in) :: theta1, theta2, A, B
    real(RK) :: res, R, phi, phi_n, f1, f2
    real(RK), parameter :: TWO_PI = 6.283185307179586476925286766559_RK
    R = SQRT(A*A + B*B)
    if (R < TINY(R)) then; res = RZERO; return; end if
    phi = ATAN2(B, A)
    phi_n = phi
    if (phi_n < theta1) phi_n = phi_n + TWO_PI
    if (phi_n <= theta2) then
      res = R
    else
      f1 = A*COS(theta1) + B*SIN(theta1)
      f2 = A*COS(theta2) + B*SIN(theta2)
      res = MAX(f1, f2)
    end if
  end function so2_interval_max

  ! ===========================================================================
  !  Build the n×n F-matrix (global θ-max) for a set of (mol, pos) pairs.
  !  F_out(i,j) = max_θ,s tr[R(θ) C_{rem_m(i), rem_p(j), s}]
  !  F_neg_out  = -F_out (for Hungarian minimisation)
  ! ===========================================================================

  pure subroutine build_fa(q, W, n_rem, rem_m, rem_p, F_neg_out)
    integer(IK), intent(in) :: q(*), n_rem
    integer(IK), intent(in) :: rem_m(n_rem), rem_p(n_rem)
    real(RK),    intent(in) :: W(*)
    real(RK),    intent(out) :: F_neg_out(n_rem, n_rem)
    integer(IK) :: i_loc, j_loc, mol_g, pos_g, k, k_off, kn
    real(RK)    :: F_ij, A_ij, B_ij
    do i_loc = 1, n_rem
      mol_g = rem_m(i_loc)
      ! Determine which kind mol_g belongs to and its local index
      k_off = 0_IK
      do k = 1, q(QI_NKIND)
        kn = kind_nmol(q, k)
        if (mol_g <= k_off + kn) then
          ! mol_g is local index (mol_g - k_off) in kind k
          ! but rem_p(j_loc) gives a GLOBAL position index
          ! We need to find which kind pos_j belongs to as well.
          ! For now assume single-kind (all mols are kind 1).
          ! Multi-kind: handled via the xcov layout (xcov_woff already accounts for it).
          exit
        end if
        k_off = k_off + kn
      end do
      do j_loc = 1, n_rem
        pos_g = rem_p(j_loc)
        ! For multi-kind we need local mol and pos indices.
        ! Here we use a global-index-based approach via xcov_woff + direct address:
        call pair_fab_global(q, W, mol_g, pos_g, F_ij, A_ij, B_ij)
        F_neg_out(i_loc, j_loc) = -F_ij
      end do
    end do
  end subroutine build_fa

  !| Compute F, A, B for GLOBAL (mol_g, pos_g) indices across all kinds.
  pure subroutine pair_fab_global(q, W, mol_g, pos_g, F_out, A_out, B_out)
    integer(IK), intent(in)  :: q(*), mol_g, pos_g
    real(RK),    intent(in)  :: W(*)
    real(RK),    intent(out) :: F_out, A_out, B_out
    integer(IK) :: k, mk, pk, mol_loc, pos_loc, cb_k, cl_k, woff, g_addr, c_addr
    integer(IK) :: nsym, sym_s
    real(RK)    :: A_s, B_s, F_s
    integer(IK) :: mol_off, pos_off
    mol_off = 0_IK; pos_off = 0_IK; F_out = RZERO; A_out = RZERO; B_out = RZERO
    do k = 1, q(QI_NKIND)
      mk = kind_nmol(q, k); pk = mk  ! square (same nmol for mol and pos in same kind)
      if (mol_g > mol_off + mk .or. pos_g > pos_off + pk) then
        mol_off = mol_off + mk; pos_off = pos_off + pk; cycle
      end if
      mol_loc = mol_g - mol_off; pos_loc = pos_g - pos_off
      nsym = kind_nsym(q, k); cb_k = xcov_cb(q, k); cl_k = xcov_cl(q, k)
      woff = xcov_woff(q, k)
      g_addr = woff + cl_k*(pos_loc-1) + cb_k*(mol_loc-1)
      F_out = -RHUGE
      do sym_s = 1, nsym
        c_addr = g_addr + DD*(sym_s-1) + 1
        A_s = W(c_addr) + W(c_addr+3)
        B_s = W(c_addr+1) - W(c_addr+2)
        F_s = SQRT(A_s*A_s + B_s*B_s)
        if (F_s > F_out) then; F_out = F_s; A_out = A_s; B_out = B_s; end if
      end do
      if (F_out < RZERO) F_out = RZERO
      return
    end do
  end subroutine pair_fab_global

  !| Build the n×n interval-max F-matrix for all (mol, pos) pairs.
  !  F_neg_out(i,j) = -max_{θ ∈ [θ1,θ2]} (A_ij cosθ + B_ij sinθ).
  pure subroutine build_fa_interval(q, W, nmol, theta_L, theta_R, F_neg_out)
    integer(IK), intent(in) :: q(*), nmol
    real(RK),    intent(in) :: W(*), theta_L, theta_R
    real(RK),    intent(out) :: F_neg_out(nmol, nmol)
    integer(IK) :: i, j
    real(RK)    :: F_ij, A_ij, B_ij
    do i = 1, nmol
      do j = 1, nmol
        call pair_fab_global(q, W, i, j, F_ij, A_ij, B_ij)
        F_neg_out(i, j) = -so2_interval_max(theta_L, theta_R, A_ij, B_ij)
      end do
    end do
  end subroutine build_fa_interval

  !| Upper bound on max_{θ ∈ [θ1,θ2], σ} Σ_i (A cosθ + B sinθ) via LAP on F_interval.
  subroutine so3_bb_constrained_ub(q, W, nmol, theta1, theta2, ub_out)
    integer(IK), intent(in)  :: q(*), nmol
    real(RK),    intent(in)  :: W(*)
    real(RK),    intent(in)  :: theta1, theta2
    real(RK),    intent(out) :: ub_out
    real(RK) :: F_neg(MAX_NMOL, MAX_NMOL)
    real(RK) :: H_work(MAX_NMOL * 2 + 5)
    if (nmol < 1 .or. nmol > MAX_NMOL) then; ub_out = RZERO; return; end if
    call build_fa_interval(q, W, nmol, theta1, theta2, F_neg(1:nmol, 1:nmol))
    call Hungarian(nmol, nmol, F_neg(1:nmol, 1:nmol), H_work)
    ub_out = -H_work(1)
  end subroutine so3_bb_constrained_ub

  !| Choose the row (molecule) in the remaining cost matrix with max (max-min) spread.
  !  Accepts the NEGATED cost matrix fa_neg[i,j] = -F[i,j]; spread is sign-invariant.
  !  Ties broken by lowest row index.
  pure subroutine dfs_select_mol(n, n_ld, fa_neg, mol_idx)
    integer(IK), intent(in)  :: n, n_ld
    real(RK),    intent(in)  :: fa_neg(n_ld, *)
    integer(IK), intent(out) :: mol_idx
    integer(IK) :: ia
    real(RK)    :: sprd, max_sprd
    mol_idx  = 1_IK
    max_sprd = -RHUGE
    do ia = 1, n
      sprd = MAXVAL(fa_neg(ia, 1:n)) - MINVAL(fa_neg(ia, 1:n))
      if (sprd > max_sprd) then
        max_sprd = sprd; mol_idx = ia
      end if
    end do
  end subroutine dfs_select_mol

  ! ===========================================================================
  !  Main B&B: so3_bb_run_iso
  !
  !  Algorithm:
  !  1. Greedy init: Hungarian on full F-matrix → perm_greedy and val_greedy.
  !  2. Push root DFS frame (all mols/pos remaining, partial_F_sum=0).
  !  3. DFS loop:
  !     a. Pop frame (n_rem, rem_m, rem_p, perm, partial_F_sum).
  !     b. If n_rem == 0: evaluate exact val = √(ΣA²+ΣB²); update best if better.
  !     c. Else: compute LAP UB = partial_F_sum + Hungarian_max(remaining F).
  !        Prune if UB ≤ best_val.  Otherwise branch on rem_m(1).
  !  Branching: for each pos_j in rem_p, push child with rem_m(2..) and rem_p-{j}.
  ! ===========================================================================

  subroutine so3_bb_run_iso(q, W, S, X, Y, greedy, max_iter, cutoff, ub_cutoff, difflim, difflim_absolute)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(inout)        :: W(*)
    integer(IK), intent(inout)        :: S(*)
    real(RK),    intent(in)           :: X(*), Y(*)
    logical,     intent(in), optional :: greedy
    integer(IK), intent(in), optional :: max_iter
    real(RK),    intent(in), optional :: cutoff, ub_cutoff, difflim
    logical,     intent(in), optional :: difflim_absolute
    integer(IK) :: nmol, n_kinds, k, i, j
    integer(IK) :: n_rem, mol_i, pos_j, j_idx
    integer(IK) :: stkp, s_stkp_pos, s_dfs_pos, w_dfs_pos
    integer(IK) :: frame_i_base, frame_r_base
    real(RK)    :: best_val, val, partial_F_sum, lap_ub
    real(RK)    :: total_A, total_B, A_ij, B_ij, F_ij
    integer(IK) :: perm(SO2_MAX_NM), rem_m(SO2_MAX_NM), rem_p(SO2_MAX_NM)
    integer(IK) :: perm_wk(SO2_MAX_NM)
    integer(IK) :: n_nodes
    ! Local work arrays for Hungarian
    real(RK)    :: F_neg(SO2_MAX_NM, SO2_MAX_NM)
    real(RK)    :: H_work(SO2_MAX_NM * 2 + 5)

    nmol    = q(QI_TNMOL)
    n_kinds = q(QI_NKIND)
    if (nmol < 1 .or. nmol > MAX_NMOL) return

    s_stkp_pos = s_stkp(q)
    s_dfs_pos  = s_dfs_base(q)
    w_dfs_pos  = w_dfs_base(q)

    n_nodes = 0_IK

    ! ---- Step 1: Greedy initialization via Hungarian on full F ----
    call build_fa(q, W, nmol, [(i, i=1,nmol)], [(i, i=1,nmol)], F_neg)
    call Hungarian_perm(nmol, nmol, F_neg, H_work, perm_wk)
    total_A = RZERO; total_B = RZERO
    do i = 1, nmol
      j = perm_wk(i)
      call pair_fab_global(q, W, i, j, F_ij, A_ij, B_ij)
      total_A = total_A + A_ij; total_B = total_B + B_ij
    end do
    best_val = SQRT(total_A*total_A + total_B*total_B)
    W(W_UPPERBOUND) = -best_val
    S(1:nmol) = perm_wk(1:nmol)
    call store_best_rot(total_A, total_B)

    ! ---- Step 2: Push root frame ----
    stkp = 1_IK
    S(s_stkp_pos) = stkp
    frame_i_base = s_dfs_pos + (stkp-1)*SO2_IFRAME
    frame_r_base = w_dfs_pos + (stkp-1)*SO2_RFRAME

    S(frame_i_base + SO2_IO_NREM) = nmol
    do i = 1, nmol
      S(frame_i_base + SO2_IO_REMM + i - 1) = i
      S(frame_i_base + SO2_IO_REMP + i - 1) = i
      S(frame_i_base + SO2_IO_PERM + i - 1) = perm_wk(i)
    end do
    W(frame_r_base) = RZERO  ! partial_F_sum

    ! ---- Step 3: DFS loop ----
    do while (stkp > 0 .and. stkp <= SO2_MAX_STK)
      ! Pop top frame
      frame_i_base = s_dfs_pos + (stkp-1)*SO2_IFRAME
      frame_r_base = w_dfs_pos + (stkp-1)*SO2_RFRAME
      n_rem         = S(frame_i_base + SO2_IO_NREM)
      partial_F_sum = W(frame_r_base)
      do i = 1, nmol
        perm(i)  = S(frame_i_base + SO2_IO_PERM + i - 1)
      end do
      do i = 1, n_rem
        rem_m(i) = S(frame_i_base + SO2_IO_REMM + i - 1)
        rem_p(i) = S(frame_i_base + SO2_IO_REMP + i - 1)
      end do
      stkp = stkp - 1_IK
      S(s_stkp_pos) = stkp

      n_nodes = n_nodes + 1_IK
      best_val = -W(W_UPPERBOUND)

      if (n_rem == 0_IK) then
        ! Leaf: compute exact val from complete perm
        total_A = RZERO; total_B = RZERO
        do i = 1, nmol
          call pair_fab_global(q, W, i, perm(i), F_ij, A_ij, B_ij)
          total_A = total_A + A_ij; total_B = total_B + B_ij
        end do
        val = SQRT(total_A*total_A + total_B*total_B)
        if (val > best_val) then
          W(W_UPPERBOUND) = -val
          S(1:nmol) = perm(1:nmol)
          call store_best_rot(total_A, total_B)
        end if
      else
        ! Internal node: compute LAP UB on remaining pairs
        call build_fa(q, W, n_rem, rem_m(1:n_rem), rem_p(1:n_rem), F_neg(1:n_rem, 1:n_rem))
        call Hungarian(n_rem, n_rem, F_neg(1:n_rem, 1:n_rem), H_work)
        lap_ub = -H_work(1)  ! H_work(1) = minimum of -F = -max_assignment
        if (partial_F_sum + lap_ub <= best_val) cycle  ! prune

        ! Branch on rem_m(1) → each pos in rem_p
        mol_i = rem_m(1)
        do j_idx = 1, n_rem
          pos_j = rem_p(j_idx)
          call pair_fab_global(q, W, mol_i, pos_j, F_ij, A_ij, B_ij)
          ! Quick check: even if remaining assignments are perfect, can we beat best?
          if (partial_F_sum + F_ij + lap_ub - F_neg(1, j_idx) <= best_val) cycle

          if (stkp >= SO2_MAX_STK) cycle  ! stack overflow guard
          stkp = stkp + 1_IK
          S(s_stkp_pos) = stkp
          frame_i_base = s_dfs_pos + (stkp-1)*SO2_IFRAME
          frame_r_base = w_dfs_pos + (stkp-1)*SO2_RFRAME

          ! Build child rem_p (remove j_idx from rem_p)
          S(frame_i_base + SO2_IO_NREM) = n_rem - 1_IK
          do i = 1, n_rem - 1
            S(frame_i_base + SO2_IO_REMM + i - 1) = rem_m(i + 1)
          end do
          i = 0_IK
          do k = 1, n_rem
            if (k == j_idx) cycle
            i = i + 1_IK
            S(frame_i_base + SO2_IO_REMP + i - 1) = rem_p(k)
          end do
          ! Copy perm, update with new assignment
          do i = 1, nmol
            S(frame_i_base + SO2_IO_PERM + i - 1) = perm(i)
          end do
          S(frame_i_base + SO2_IO_PERM + mol_i - 1) = pos_j
          W(frame_r_base) = partial_F_sum + F_ij
        end do
      end if
    end do

    iso_debug_last_nodes = n_nodes
    S(so3_bb_statsize(q)) = n_nodes

  end subroutine so3_bb_run_iso

  !| Store the best 2×2 rotation matrix for A cosθ + B sinθ, θ* = atan2(B,A).
  subroutine store_best_rot(A, B)
    real(RK), intent(in) :: A, B
    real(RK) :: R, c, s
    R = SQRT(A*A + B*B)
    if (R < TINY(R)) then
      iso_best_rot = RESHAPE([RONE, RZERO, RZERO, RONE], [2, 2])
      return
    end if
    c = A / R; s = B / R
    iso_best_rot(1, 1) =  c;  iso_best_rot(1, 2) = -s
    iso_best_rot(2, 1) =  s;  iso_best_rot(2, 2) =  c
  end subroutine store_best_rot

  ! ===========================================================================
  !  so3_bb_run_dfs: σ-DFS B&B with LOCAL stack arrays (2D analog of mod_so3_dfs)
  !
  !  Unlike so3_bb_run_iso, the DFS stack is allocated on the local stack
  !  (dfs_S / dfs_W arrays), so W/S memory layout is unchanged.
  !
  !  Algorithm:
  !  1. Greedy init: Hungarian on global-max F → perm0, val0 = √(ΣA²+ΣB²).
  !  2. Push root DFS frame (all mols/pos remaining, partial_F_sum=0).
  !  3. DFS loop:
  !     a. Pop frame (n_rem, rem_m, rem_p, perm, partial_F_sum).
  !     b. If n_rem == 0: exact val = √(ΣA²+ΣB²); update best if better.
  !     c. Else: LAP UB = partial_F_sum + LAP(-F_max_rem). Prune if ≤ best_val.
  !        Branch: pick mol with max row-spread; push one child per pos.
  !
  !  Stack is allocated locally (SO2_DFS_MAX_STK frames × SO2_DFS_IFRAME ints
  !  + 1 real per frame), so no changes to W/S memory layout are required.
  !
  !  UB validity: by triangle inequality √(ΣA)²+(ΣB)² ≤ Σ√(A²+B²) = Σ F_max.
  ! ===========================================================================

  subroutine so3_bb_run_dfs(q, W, S, greedy, max_iter, cutoff, ub_cutoff, difflim, difflim_absolute)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(inout)        :: W(*)
    integer(IK), intent(inout)        :: S(*)
    logical,     intent(in), optional :: greedy
    integer(IK), intent(in), optional :: max_iter
    real(RK),    intent(in), optional :: cutoff, ub_cutoff, difflim
    logical,     intent(in), optional :: difflim_absolute

    integer(IK) :: nmol, i, k
    integer(IK) :: n_rem, mol_i, pos_j, j_idx, dfs_stkp, fib, mol_local
    real(RK)    :: best_val, val, partial_F_sum, lap_ub
    real(RK)    :: total_A, total_B, A_ij, B_ij, F_ij
    integer(IK) :: perm(MAX_NMOL), rem_m(MAX_NMOL), rem_p(MAX_NMOL), perm_wk(MAX_NMOL)
    integer(IK) :: n_nodes
    real(RK)    :: F_neg(MAX_NMOL, MAX_NMOL), H_work(MAX_NMOL * 2 + 5)
    integer(IK) :: dfs_S(SO2_DFS_MAX_STK * SO2_DFS_IFRAME)
    real(RK)    :: dfs_W(SO2_DFS_MAX_STK)

    nmol = q(QI_TNMOL)
    if (nmol < 1 .or. nmol > MAX_NMOL) return
    n_nodes = 0_IK

    ! Step 1: Greedy init via LAP on global-max F
    call build_fa(q, W, nmol, [(i, i=1,nmol)], [(i, i=1,nmol)], F_neg(1:nmol, 1:nmol))
    call Hungarian_perm(nmol, nmol, F_neg(1:nmol, 1:nmol), H_work, perm_wk(1:nmol))
    total_A = RZERO; total_B = RZERO
    do i = 1, nmol
      call pair_fab_global(q, W, i, perm_wk(i), F_ij, A_ij, B_ij)
      total_A = total_A + A_ij; total_B = total_B + B_ij
    end do
    best_val = SQRT(total_A*total_A + total_B*total_B)
    W(W_UPPERBOUND) = -best_val
    S(1:nmol) = perm_wk(1:nmol)
    call store_best_rot(total_A, total_B)

    ! Step 2: Push root frame
    dfs_stkp = 1_IK
    fib = (dfs_stkp - 1_IK) * SO2_DFS_IFRAME + 1_IK
    dfs_S(fib + SO2_DFS_IO_NREM) = nmol
    do i = 1, nmol
      dfs_S(fib + SO2_DFS_IO_REMM + i - 1) = i
      dfs_S(fib + SO2_DFS_IO_REMP + i - 1) = i
      dfs_S(fib + SO2_DFS_IO_PERM + i - 1) = perm_wk(i)
    end do
    dfs_W(dfs_stkp) = RZERO

    ! Step 3: DFS loop
    do while (dfs_stkp > 0 .and. dfs_stkp <= SO2_DFS_MAX_STK)
      fib           = (dfs_stkp - 1_IK) * SO2_DFS_IFRAME + 1_IK
      n_rem         = dfs_S(fib + SO2_DFS_IO_NREM)
      partial_F_sum = dfs_W(dfs_stkp)
      do i = 1, nmol; perm(i) = dfs_S(fib + SO2_DFS_IO_PERM + i - 1); end do
      do i = 1, n_rem
        rem_m(i) = dfs_S(fib + SO2_DFS_IO_REMM + i - 1)
        rem_p(i) = dfs_S(fib + SO2_DFS_IO_REMP + i - 1)
      end do
      dfs_stkp = dfs_stkp - 1_IK
      n_nodes  = n_nodes  + 1_IK
      best_val = -W(W_UPPERBOUND)

      if (n_rem == 0_IK) then
        ! Leaf: compute exact val = √((ΣA)²+(ΣB)²) for complete permutation
        total_A = RZERO; total_B = RZERO
        do i = 1, nmol
          call pair_fab_global(q, W, i, perm(i), F_ij, A_ij, B_ij)
          total_A = total_A + A_ij; total_B = total_B + B_ij
        end do
        val = SQRT(total_A*total_A + total_B*total_B)
        if (val > best_val) then
          W(W_UPPERBOUND) = -val
          S(1:nmol) = perm(1:nmol)
          call store_best_rot(total_A, total_B)
        end if
      else
        ! Internal node: LAP UB on remaining pairs, prune if not promising
        call build_fa(q, W, n_rem, rem_m(1:n_rem), rem_p(1:n_rem), F_neg(1:n_rem, 1:n_rem))
        call Hungarian(n_rem, n_rem, F_neg(1:n_rem, 1:n_rem), H_work)
        lap_ub = -H_work(1)
        if (partial_F_sum + lap_ub <= best_val) cycle  ! prune

        ! Select molecule with max row-spread for most informative branching
        call dfs_select_mol(n_rem, MAX_NMOL, F_neg, mol_local)
        mol_i = rem_m(mol_local)

        ! Push one child per unassigned position
        do j_idx = 1, n_rem
          pos_j = rem_p(j_idx)
          call pair_fab_global(q, W, mol_i, pos_j, F_ij, A_ij, B_ij)
          if (dfs_stkp >= SO2_DFS_MAX_STK) cycle
          dfs_stkp = dfs_stkp + 1_IK
          fib = (dfs_stkp - 1_IK) * SO2_DFS_IFRAME + 1_IK
          dfs_S(fib + SO2_DFS_IO_NREM) = n_rem - 1_IK
          k = 0_IK
          do i = 1, n_rem
            if (i == mol_local) cycle
            k = k + 1_IK; dfs_S(fib + SO2_DFS_IO_REMM + k - 1) = rem_m(i)
          end do
          k = 0_IK
          do i = 1, n_rem
            if (i == j_idx) cycle
            k = k + 1_IK; dfs_S(fib + SO2_DFS_IO_REMP + k - 1) = rem_p(i)
          end do
          do i = 1, nmol; dfs_S(fib + SO2_DFS_IO_PERM + i - 1) = perm(i); end do
          dfs_S(fib + SO2_DFS_IO_PERM + mol_i - 1) = pos_j
          dfs_W(dfs_stkp) = partial_F_sum + F_ij
        end do
      end if
    end do

    iso_debug_last_nodes = n_nodes
    S(so3_bb_statsize(q)) = n_nodes
  end subroutine so3_bb_run_dfs

  ! ===========================================================================
  !  Stubs for the joint/step variants (σ-DFS covers all use cases for 2D)
  ! ===========================================================================

  subroutine so3_bb_run_joint(q, W, S, greedy, max_iter, cutoff, ub_cutoff, difflim, difflim_absolute)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(inout)        :: W(*)
    integer(IK), intent(inout)        :: S(*)
    logical,     intent(in), optional :: greedy
    integer(IK), intent(in), optional :: max_iter
    real(RK),    intent(in), optional :: cutoff, ub_cutoff, difflim
    logical,     intent(in), optional :: difflim_absolute
    real(RK) :: dummy_X(1), dummy_Y(1)
    call so3_bb_run_iso(q, W, S, dummy_X, dummy_Y, greedy=greedy, max_iter=max_iter, &
                        cutoff=cutoff, ub_cutoff=ub_cutoff)
  end subroutine so3_bb_run_joint

  subroutine so3_bb_run(q, W, S, greedy, max_iter, cutoff, ub_cutoff, difflim, difflim_absolute)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(inout)        :: W(*)
    integer(IK), intent(inout)        :: S(*)
    logical,     intent(in), optional :: greedy
    integer(IK), intent(in), optional :: max_iter
    real(RK),    intent(in), optional :: cutoff, ub_cutoff, difflim
    logical,     intent(in), optional :: difflim_absolute
    real(RK) :: dummy_X(1), dummy_Y(1)
    call so3_bb_run_iso(q, W, S, dummy_X, dummy_Y, greedy=greedy, max_iter=max_iter, &
                        cutoff=cutoff, ub_cutoff=ub_cutoff)
  end subroutine so3_bb_run

  subroutine so3_bb_step(q, W, S, max_iter, cutoff, ub_cutoff, difflim, difflim_absolute)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(inout)        :: W(*)
    integer(IK), intent(inout)        :: S(*)
    integer(IK), intent(in)           :: max_iter
    real(RK),    intent(in), optional :: cutoff, ub_cutoff, difflim
    logical,     intent(in), optional :: difflim_absolute
    ! step not implemented for 2D (run_iso is non-incremental)
  end subroutine so3_bb_step

end module mod_so3_bb
