!| SO3 Branch-and-Bound for RMSD minimisation (XD version).
!  For D=3: runs the full quaternion SO3 DFS.  For D/=3: setup fills xcov, run is a no-op.
!  Interface: q(*) static params, W(*) real workspace (xcov + UB), S(*) integer state (best perm).
module mod_bb_list_so3
  use mod_dimspec_functions, only: D, DD, compute_com
  use mod_constrained_rotation, only: build_K, eigh4, constrained_upper
  use mod_Hungarian, only: Hungarian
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
  public :: bb_list_so3_run
  public :: bb_list_so3_upperbound
  public :: bb_list_so3_n_kinds
  public :: bb_list_so3_total_nmol
  public :: bb_list_so3_total_natm
  public :: bb_list_so3_gtotal
  public :: bb_list_so3_INDEX_UPPERBOUND

  ! W layout: slot 1 = best upper bound, slot 2.. = per-kind xcov data
  integer(IK), parameter :: W_UPPERBOUND = 1_IK
  integer(IK), parameter :: W_XCOV_BASE  = 2_IK

  ! q layout
  integer(IK), parameter :: QI_NKIND  = 1_IK
  integer(IK), parameter :: QI_TNMOL  = 2_IK
  integer(IK), parameter :: QI_TNATM  = 3_IK
  integer(IK), parameter :: QI_HEADER = 3_IK

  integer(IK), parameter :: bb_list_so3_INDEX_UPPERBOUND = W_UPPERBOUND

  ! SO3 DFS parameters
  integer(IK), parameter :: D_CONV_E   = 9_IK
  integer(IK), parameter :: MAX_NCS_E  = D_CONV_E + 2_IK
  integer(IK), parameter :: STK_SIZE_E = D_CONV_E + 3_IK
  real(RK),    parameter :: SO3_TOL    = 1.0E-8_RK
  integer(IK), parameter :: MAX_NMOL   = 20_IK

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

  ! ── q layout helpers ─────────────────────────────────────────────────────────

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
      res = res + kind_napm(q, j) * max(0_IK, kind_nsym(q, j) - 1_IK)
    end do
  end function kind_sym_base

  ! ── xcov layout helpers ───────────────────────────────────────────────────────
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

  ! ── public API ────────────────────────────────────────────────────────────────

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
    if (allocated(this%q)) deallocate (this%q)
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
      if (allocated(spec(k)%sym)) then
        this%q(j:j + sym_size - 1) = reshape(spec(k)%sym, [sym_size])
      end if
      j = j + sym_size
    end do
  end subroutine bb_list_so3_init

!| Return the size of q(:) (0 if not yet initialised).
  pure function bb_list_so3_blocksize(this) result(res)
    type(bb_list_so3), intent(in) :: this
    integer(IK) :: res
    if (allocated(this%q)) then
      res = size(this%q, kind=IK)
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
  pure subroutine bb_list_so3_setup(q, W, S, X, Y)
    integer(IK), intent(in)    :: q(*)
    real(RK), intent(inout)    :: W(*)
    integer(IK), intent(inout) :: S(*)
    real(RK), intent(in)       :: X(*), Y(*)
    integer(IK) :: k
    W(W_UPPERBOUND) = RZERO
    S(1:q(QI_TNMOL)) = 0_IK
    do k = 1, q(QI_NKIND)
      call xcov_setup_kind(q, k, W, X(xy_kind_off(q, k)), Y(xy_kind_off(q, k)))
    end do
  end subroutine bb_list_so3_setup

!| Run SO3 DFS (single-kind, D=3 only).
  pure subroutine bb_list_so3_run(q, W, S)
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
      nmol  = kind_nmol(q, k)
      woff  = xcov_woff(q, k)
      cb_k  = xcov_cb(q, k)
      cl_k  = xcov_cl(q, k)
      do i = 1, nmol
        res = res + W(woff + (cl_k + cb_k) * (i - 1_IK))
      end do
    end do
  end function bb_list_so3_gtotal

!| Deallocate q(:); safe to call on an uninitialised header.
  pure elemental subroutine bb_list_so3_destroy(this)
    type(bb_list_so3), intent(inout) :: this
    if (allocated(this%q)) deallocate (this%q)
  end subroutine bb_list_so3_destroy

  ! ── private: xcov setup ───────────────────────────────────────────────────────

  pure subroutine xcov_setup_kind(q, k, W, X_k, Y_k)
    ! Fill xcov for kind k.  X_k(D, napm, nmol), Y_k(D, napm, nmol).
    integer(IK), intent(in) :: q(*), k
    real(RK), intent(inout) :: W(*)
    real(RK), intent(in)    :: X_k(*), Y_k(*)
    integer(IK) :: nmol, napm, nsym, cb_k, cl_k, woff, nat_k, sym_b
    integer(IK) :: mol_i, pos_j, sym_s, atom_t, atom_s, alpha
    real(RK)    :: CX(D), CY(D), GX_i, GY_j, val
    integer(IK) :: g_addr, c_addr

    nmol  = kind_nmol(q, k)
    napm  = kind_napm(q, k)
    nsym  = kind_nsym(q, k)
    cb_k  = xcov_cb(q, k)
    cl_k  = xcov_cl(q, k)
    woff  = xcov_woff(q, k)
    nat_k = nmol * napm
    sym_b = kind_sym_base(q, k)

    call compute_com(D, nat_k, X_k, CX)
    call compute_com(D, nat_k, Y_k, CY)

    do mol_i = 1, nmol
      GX_i = RZERO
      do atom_t = 1, napm
        do alpha = 1, D
          val = X_k(alpha + D*(atom_t - 1) + D*napm*(mol_i - 1)) - CX(alpha)
          GX_i = GX_i + val * val
        end do
      end do

      do pos_j = 1, nmol
        GY_j = RZERO
        do atom_t = 1, napm
          do alpha = 1, D
            val = Y_k(alpha + D*(atom_t - 1) + D*napm*(pos_j - 1)) - CY(alpha)
            GY_j = GY_j + val * val
          end do
        end do

        g_addr = woff + cl_k*(pos_j - 1) + cb_k*(mol_i - 1)
        W(g_addr) = GX_i + GY_j

        do sym_s = 1, nsym
          c_addr = g_addr + DD*(sym_s - 1) + 1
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
        Xc_t(alpha) = X_k(alpha + D*(atom_t - 1) + D*napm*(mol_i - 1)) - CX(alpha)
      end do
      if (sym_s == 1) then
        atom_s = atom_t
      else
        atom_s = q(sym_b + napm*(sym_s - 2) + atom_t - 1)
      end if
      do alpha = 1, D
        Ycs_t(alpha) = Y_k(alpha + D*(atom_s - 1) + D*napm*(pos_j - 1)) - CY(alpha)
      end do
      do beta = 1, D
        do alpha = 1, D
          Cij(alpha, beta) = Cij(alpha, beta) + Ycs_t(alpha) * Xc_t(beta)
        end do
      end do
    end do
    Cij_out(1:DD) = reshape(Cij, [DD])
  end subroutine xcov_pair

  ! ── private: SO3 DFS (D=3) ───────────────────────────────────────────────────

!| Ported from bb_list_run_exact_so3bb_for_sigma with l=0 (no fixed prefix), single kind.
!  All remaining molecules start unassigned; S(1:nmol) = best perm sigma on return.
  pure subroutine dfs_so3(q, W, S)
    integer(IK), intent(in)    :: q(*)
    real(RK), intent(inout)    :: W(*)
    integer(IK), intent(inout) :: S(*)

    real(RK)    :: stk_CS(4, MAX_NCS_E, STK_SIZE_E)
    integer(IK) :: stk_ncs(STK_SIZE_E), stk_depth(STK_SIZE_E), stk_oct(3, STK_SIZE_E)
    integer(IK) :: sp, d_cur, ncs_cur, oct_cur(3), oct_child(3)
    real(RK)    :: CS_cur(4, MAX_NCS_E), axis(4)
    integer(IK) :: nmol, nmol_rem, ia, ib
    integer(IK) :: rem_mols(MAX_NMOL), rem_pos(MAX_NMOL)
    integer(IK) :: perm_full(MAX_NMOL), perm_rem(MAX_NMOL)
    real(RK)    :: G_rem_val, xL_rem, delta_lb_dummy
    real(RK)    :: Fa_rem(MAX_NMOL, MAX_NMOL)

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

    ! DFS root: CS = {(1,0,0,0)}, depth = 0
    sp               = 1
    stk_ncs(sp)      = 1
    stk_CS(:, 1, sp) = RZERO
    stk_CS(1, 1, sp) = RONE
    stk_depth(sp)    = 0
    stk_oct(:, sp)   = 0

    do while (sp > 0)
      d_cur                = stk_depth(sp)
      ncs_cur              = stk_ncs(sp)
      CS_cur(:, 1:ncs_cur) = stk_CS(:, 1:ncs_cur, sp)
      oct_cur              = stk_oct(:, sp)
      sp = sp - 1

      call fa_eval_cs(q, 1, W, nmol_rem, rem_mols, rem_pos, ncs_cur, CS_cur(:, 1:ncs_cur), Fa_rem)
      if (nmol_rem > 1) then
        call xL_root_gap(nmol_rem, Fa_rem, xL_rem, perm_rem, delta_lb_dummy)
      else
        call xL_root(nmol_rem, Fa_rem, xL_rem, perm_rem)
      end if

      ! Standard B&B pruning: CU-LAP upper bound cannot beat current best → skip subtree
      if (xL_rem > W(W_UPPERBOUND)) cycle

      if (d_cur >= D_CONV_E) then
        block
          integer(IK) :: perm_try(MAX_NMOL), perm_full_rem(MAX_NMOL)
          real(RK)    :: Cmat_rem(9), G_dummy, K_tot(4, 4), lam_tot(4), V_tot(4, 4), ub_tot
          integer(IK) :: n_try, itry

          n_try = merge(2, 1, nmol_rem == 2)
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
            call build_K(reshape(Cmat_rem, [3, 3]), K_tot)
            call eigh4(K_tot, lam_tot, V_tot)
            call constrained_upper(K_tot, lam_tot, V_tot, CS_cur(:, 1:ncs_cur), &
                                   ncs_cur, SO3_TOL, ub_tot)
            if (-ub_tot < W(W_UPPERBOUND)) then
              W(W_UPPERBOUND) = -ub_tot
              perm_full(1:nmol) = 0_IK
              do ia = 1, nmol_rem
                ib = perm_try(ia)
                if (ib >= 1 .and. ib <= nmol_rem) perm_full(rem_mols(ia)) = rem_pos(ib)
              end do
              S(1:nmol) = perm_full(1:nmol)
            end if
          end do
        end block
      else
        if (sp + 2 <= STK_SIZE_E) then
          call so3_next_axis(d_cur, oct_cur, axis)
          sp = sp + 1
          stk_depth(sp)              = d_cur + 1
          stk_ncs(sp)                = ncs_cur + 1
          stk_CS(:, 1:ncs_cur, sp)   = CS_cur(:, 1:ncs_cur)
          stk_CS(:, ncs_cur + 1, sp) = -axis
          oct_child = oct_cur
          if (d_cur < 3) oct_child(d_cur + 1) = -1_IK
          stk_oct(:, sp) = oct_child
          sp = sp + 1
          stk_depth(sp)              = d_cur + 1
          stk_ncs(sp)                = ncs_cur + 1
          stk_CS(:, 1:ncs_cur, sp)   = CS_cur(:, 1:ncs_cur)
          stk_CS(:, ncs_cur + 1, sp) = axis
          oct_child = oct_cur
          if (d_cur < 3) oct_child(d_cur + 1) = +1_IK
          stk_oct(:, sp) = oct_child
        end if
      end if
    end do
  end subroutine dfs_so3

  ! fa_eval_cs: Fa(ia, ib) = -max_s CU(K_{rem_mols(ia), rem_pos(ib), s}, CS)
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
          addr = woff + cl_k*(rem_pos(ib) - 1) + cb_k*(rem_mols(ia) - 1) + 9*(s - 1) + 1
          Cij = reshape(W(addr:addr + 8), [3, 3])
          call build_K(Cij, Kij)
          call eigh4(Kij, lij, Vij)
          call constrained_upper(Kij, lij, Vij, CS, ncs, SO3_TOL, ub_s)
          if (ub_s > ub_max) ub_max = ub_s
        end do
        Fa(ia, ib) = -ub_max
      end do
    end do
  end subroutine fa_eval_cs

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
          addr = woff + cl_k*(rem_pos(ib) - 1) + cb_k*(rem_mols(ia) - 1) + 9*(s - 1) + 1
          Cij = reshape(W(addr:addr + 8), [3, 3])
          call build_K(Cij, Kij)
          val_s = dot_product(q_c, matmul(Kij, q_c))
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
    real(RK)    :: Fa_c(nmol, nmol), Wh(max(6, 2*nmol + 6))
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
          if (Fa_c(i, j) - Wh(4 + j) - rc_min < 1.0e-8_RK) then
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
    real(RK)    :: Fa_c(nmol, nmol), Wh(max(6, 2*nmol + 6))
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
          if (Fa_c(i, j) - Wh(4 + j) - u_row(i) < 1.0e-8_RK) then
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
          rc_ij = max(RZERO, Fa_c(i, j) - Wh(4 + j) - u_row(i))
          if (rc_ij < rc_nms) rc_nms = rc_ij
        end if
      end do
    end do
    delta_lb = merge(RZERO, 2.0_RK * rc_nms, rc_nms >= 0.5_RK * RHUGE)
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
        addr = woff + cl_k*(rem_pos(ib) - 1) + cb_k*(rem_mols(ia) - 1) + 9*(s - 1) + 1
        Cij = reshape(W(addr:addr + 8), [3, 3])
        call build_K(Cij, Kij)
        call eigh4(Kij, lij, Vij)
        call constrained_upper(Kij, lij, Vij, CS, ncs, SO3_TOL, ub_s)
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
      G_inout = G_inout + W(woff + cl_k*(pos_j - 1) + cb_k*(mol_i - 1))
      best_s = 1
      if (nsym > 1) then
        lam_best = -RHUGE
        do s = 1, nsym
          addr = woff + cl_k*(pos_j - 1) + cb_k*(mol_i - 1) + 9*(s - 1) + 1
          Cij = reshape(W(addr:addr + 8), [3, 3])
          call build_K(Cij, Kij)
          call eigh4(Kij, lij, Vij)
          if (lij(4) > lam_best) then; lam_best = lij(4); best_s = s; end if
        end do
      end if
      addr = woff + cl_k*(pos_j - 1) + cb_k*(mol_i - 1) + 9*(best_s - 1) + 1
      Cmat_inout(1:9) = Cmat_inout(1:9) + W(addr:addr + 8)
    end do
  end subroutine cmat_add_perm

  ! so3_next_axis: copied from mod_bb_list.f90 (private there)
  pure subroutine so3_next_axis(depth, oct, axis)
    integer(IK), intent(in) :: depth, oct(3)
    real(RK), intent(out)   :: axis(4)
    integer(IK) :: sd
    axis = RZERO
    if (depth < 3) then
      axis(depth + 2) = RONE
    else
      sd = mod(depth - 3_IK, 6_IK)
      select case (sd)
      case (0); axis(2) =  real(oct(1), RK); axis(3) = -real(oct(2), RK)
      case (1); axis(2) =  real(oct(1), RK); axis(4) = -real(oct(3), RK)
      case (2); axis(3) =  real(oct(2), RK); axis(4) = -real(oct(3), RK)
      case (3); axis(2) =  real(oct(1), RK); axis(3) =  real(oct(2), RK); axis(4) = -real(oct(3), RK)
      case (4); axis(2) =  real(oct(1), RK); axis(3) = -real(oct(2), RK); axis(4) =  real(oct(3), RK)
      case (5); axis(2) = -real(oct(1), RK); axis(3) =  real(oct(2), RK); axis(4) =  real(oct(3), RK)
      end select
    end if
  end subroutine so3_next_axis

end module mod_bb_list_so3
