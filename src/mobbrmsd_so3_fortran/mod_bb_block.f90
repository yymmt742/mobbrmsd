!| SO3-extended branch-and-bound block.
!
!  Replaces the standard rotation upper bound with a SO3 branch-and-bound
!  that subdivides SO(3) into 2^D_SO3 leaf regions and computes the tight
!  upper bound over all leaves via constrained_upper().  All leaves are
!  evaluated at every sigma B&B node, guaranteeing an exact result.
!
module mod_bb_block
  use mod_params,            only: IK, RK, ONE => RONE, ZERO => RZERO, RHUGE
  use mod_dimspec_functions, only: D, DD, ND
  use mod_mol_block
  use mod_c_matrix
  use mod_f_matrix
  use mod_rotation
  use mod_Hungarian
  use mod_tree
  implicit none
  private
  public :: bb_block
  public :: bb_block_init
  public :: bb_block_nmol
  public :: bb_block_natm
  public :: bb_block_molsize
  public :: bb_block_statesize
  public :: bb_block_memsize
  public :: bb_block_worksize
  public :: bb_block_setup
  public :: bb_block_inheritance
  public :: bb_block_descend
  public :: bb_block_ascend
  public :: bb_block_is_left
  public :: bb_block_tree_is_empty
  public :: bb_block_tree_is_finished
  public :: bb_block_is_bottom
  public :: bb_block_current_level
  public :: bb_block_current_value
  public :: bb_block_lowest_value
  public :: bb_block_lowerbound
  public :: bb_block_set_ub_offset
  public :: bb_block_autocorr
  public :: bb_block_log_ncomb
  public :: bb_block_evaluation_count
  public :: bb_block_save_state
  public :: bb_block_swap_indices
  public :: bb_block_swap_y
  public :: bb_block_covmat_add
  public :: bb_block_destroy
!
  integer(IK), parameter :: mmap_L = 1
  integer(IK), parameter :: mmap_G = 2
  integer(IK), parameter :: mmap_C = 3
!
  integer(IK), parameter :: INDEX_TO_Q_COV      = 1
  integer(IK), parameter :: INDEX_TO_Q_FRE      = 2
  integer(IK), parameter :: INDEX_TO_Q_TREE     = 3
  integer(IK), parameter :: INDEX_TO_X_FRE      = 4
  integer(IK), parameter :: INDEX_TO_X_TREE     = 5
  integer(IK), parameter :: INDEX_TO_W_COV      = 6
  integer(IK), parameter :: INDEX_TO_W_FRE      = 7
  integer(IK), parameter :: INDEX_TO_S_COV      = 8
  integer(IK), parameter :: INDEX_TO_Q_D_SO3    = 9
  integer(IK), parameter :: INDEX_TO_X_SO3      = 10  ! pointer to precomputed SO3 F^a matrices
  integer(IK), parameter :: bb_block_HEADER_FIXED_SIZE &
   & = SIZE([INDEX_TO_Q_COV,   INDEX_TO_Q_FRE,   INDEX_TO_Q_TREE, &
   &         INDEX_TO_X_FRE,   INDEX_TO_X_TREE,  INDEX_TO_W_COV, &
   &         INDEX_TO_W_FRE,   INDEX_TO_S_COV,   INDEX_TO_Q_D_SO3, &
   &         INDEX_TO_X_SO3])
!
  integer(IK), parameter :: q_POINTER_TO_Q_MOL  = bb_block_HEADER_FIXED_SIZE + 1
  integer(IK), parameter :: s_POINTER_TO_S_TREE = 1
!
  integer(IK), parameter :: INDEX_TO_N_EVAL     = 1
  integer(IK), parameter :: INDEX_TO_LBOUND     = 2
  integer(IK), parameter :: INDEX_TO_OFFSET     = 3
  integer(IK), parameter :: bb_block_MEM_FIXED_SIZE &
   & = SIZE([INDEX_TO_N_EVAL, INDEX_TO_LBOUND, INDEX_TO_OFFSET])
  integer(IK), parameter :: w_POINTER_TO_X_COV  = bb_block_MEM_FIXED_SIZE + 1
!
  real(RK), parameter :: SO3_TOL = 1.0E-8_RK
!
  type bb_block
    sequence
    integer(IK), allocatable :: q(:)
    integer(IK), allocatable :: s(:)
  end type bb_block
!
  interface bb_block
    module procedure bb_block_new
  end interface bb_block
!
contains
!
  pure function bb_block_new(n_apm, n_mol, sym, d_so3) result(res)
    integer(IK), intent(in)           :: n_apm, n_mol
    integer(IK), intent(in), optional :: sym(:, :)
    integer(IK), intent(in), optional :: d_so3
    type(bb_block)                    :: res
    call bb_block_init(res, n_apm, n_mol, sym, d_so3)
  end function bb_block_new
!
  pure subroutine bb_block_init(this, n_apm, n_mol, sym, d_so3)
    type(bb_block), intent(inout)     :: this
    integer(IK), intent(in)           :: n_apm, n_mol
    integer(IK), intent(in), optional :: sym(:, :)
    integer(IK), intent(in), optional :: d_so3
    type(mol_block)                   :: b
    type(c_matrix)                    :: c
    type(f_matrix)                    :: f
    type(tree)                        :: t
    integer(IK)                       :: q(bb_block_HEADER_FIXED_SIZE)
    integer(IK)                       :: nmol_val, dso3_val
    associate ( &
   &  qmol   => q_POINTER_TO_Q_MOL, &
   &  qcov   => q(INDEX_TO_Q_COV), &
   &  qfre   => q(INDEX_TO_Q_FRE), &
   &  qtree  => q(INDEX_TO_Q_TREE), &
   &  xfre   => q(INDEX_TO_X_FRE), &
   &  xso3   => q(INDEX_TO_X_SO3), &
   &  xtree  => q(INDEX_TO_X_TREE), &
   &  wcov   => q(INDEX_TO_W_COV), &
   &  wfre   => q(INDEX_TO_W_FRE), &
   &  scov   => q(INDEX_TO_S_COV), &
   &  dso3   => q(INDEX_TO_Q_D_SO3), &
   &  stree  => s_POINTER_TO_S_TREE &
   &  )
      b    = mol_block(n_apm, n_mol, sym)
      call c_matrix_init(c, b%q)
      call f_matrix_init(f, b%q)
      t    = tree(mol_block_nmol(b%q), mol_block_nsym(b%q))
      dso3   = 0_IK
      if (PRESENT(d_so3)) dso3 = MAX(0_IK, MIN(30_IK, d_so3))
      nmol_val = mol_block_nmol(b%q)
      dso3_val = dso3
      qcov   = qmol + SIZE(b%q)
      qfre   = qcov + SIZE(c%q)
      qtree  = qfre + SIZE(f%q)
      scov   = stree + SIZE(t%s)
      wcov   = w_POINTER_TO_X_COV + c_matrix_memsize(c%q)
      xfre   = wcov
      ! SO3 F^a: n_leaves × nmol² reals, stored after global F, before tree
      xso3   = xfre + f_matrix_memsize(f%q)
      wfre   = xso3 + ishft(1_IK, dso3_val) * nmol_val * nmol_val
      xtree  = wfre
      allocate (this%q, source=[q, b%q, c%q, f%q, t%q])
      allocate (this%s, source=[t%s, c%s])
    end associate
  end subroutine bb_block_init
!
  pure function bb_block_memsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK)             :: res
    associate ( &
   &  qmol  => q_POINTER_TO_Q_MOL, &
   &  qcov  => q(INDEX_TO_Q_COV), &
   &  qfre  => q(INDEX_TO_Q_FRE), &
   &  qtree => q(INDEX_TO_Q_TREE) &
   &  )
      res = bb_block_MEM_FIXED_SIZE &
     &    + c_matrix_memsize(q(qcov)) &
     &    + f_matrix_memsize(q(qfre)) &
     &    + ishft(1_IK, q(INDEX_TO_Q_D_SO3)) * mol_block_nmol(q(qmol)) ** 2 &
     &    + tree_nnodes(q(qtree)) * ND
    end associate
  end function bb_block_memsize
!
  pure function bb_block_worksize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK)             :: p, nmol, nsym, buf, tmp, swrk, hwrk, fwrk, cwrk
    integer(IK)             :: res
    associate ( &
   &  qmol  => q_POINTER_TO_Q_MOL, &
   &  qcov  => q(INDEX_TO_Q_COV), &
   &  qfre  => q(INDEX_TO_Q_FRE), &
   &  qtree => q(INDEX_TO_Q_TREE) &
   &  )
      nmol = mol_block_nmol(q(qmol))
      nsym = mol_block_nsym(q(qmol))
      swrk = sdmin_worksize()
      fwrk = f_matrix_worksize(q(qfre))
      cwrk = c_matrix_worksize(q(qcov))
      buf  = bb_block_memsize(q)
      res  = 0
      do p = 1, nmol
        hwrk = Hungarian_worksize(p, p)
        tmp  = MAX(p**2 + hwrk, swrk * nsym + 1)
        res  = MAX(res, buf + tmp)
        buf  = buf - p * nsym * ND
      end do
      hwrk = Hungarian_worksize(nmol, nmol)
      res  = MAX(res, buf + MAX(hwrk, fwrk))
      res  = MAX(res, c_matrix_memsize(q(qcov)) + cwrk)
    end associate
  end function bb_block_worksize
!
  pure function bb_block_nmol(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK)             :: res
    res = mol_block_nmol(q(q_POINTER_TO_Q_MOL))
  end function bb_block_nmol
!
  pure function bb_block_natm(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK)             :: res
    res = mol_block_natm(q(q_POINTER_TO_Q_MOL))
  end function bb_block_natm
!
  pure function bb_block_molsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK)             :: res
    res = mol_block_total_size(q(q_POINTER_TO_Q_MOL))
  end function bb_block_molsize
!
  pure function bb_block_statesize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK)             :: res
    res = mol_block_nmol(q(q_POINTER_TO_Q_MOL))
  end function bb_block_statesize
!
  pure subroutine bb_block_setup(q, X, Y, CX, CY, s, W, zfill, sort_by_g)
    integer(IK), intent(in)       :: q(*)
    real(RK), intent(in)          :: X(*), Y(*), CX(*), CY(*)
    integer(IK), intent(inout)    :: s(*)
    real(RK), intent(inout)       :: W(*)
    logical, intent(in)           :: zfill
    logical, intent(in), optional :: sort_by_g
    integer(IK)                   :: nmol
    associate ( &
   &  qmol  => q_POINTER_TO_Q_MOL, &
   &  neval => W(INDEX_TO_N_EVAL), &
   &  lboud => W(INDEX_TO_LBOUND), &
   &  ubofs => W(INDEX_TO_OFFSET), &
   &  scov  => q(INDEX_TO_S_COV), &
   &  stree => s_POINTER_TO_S_TREE, &
   &  qtree => q(INDEX_TO_Q_TREE), &
   &  qcov  => q(INDEX_TO_Q_COV), &
   &  qfre  => q(INDEX_TO_Q_FRE), &
   &  xcov  => w_POINTER_TO_X_COV, &
   &  xtree => q(INDEX_TO_X_TREE), &
   &  wcov  => q(INDEX_TO_W_COV), &
   &  fwork => q(INDEX_TO_W_FRE) &
   &  )
      nmol  = mol_block_nmol(q(qmol))
      neval = ZERO
      call tree_reset(q(qtree), s(stree))
      call c_matrix_eval( &
     &   q(qcov), q(qmol), s(scov), X, Y, CX, CY, &
     &   W(xcov), W(wcov), sort_by_g=sort_by_g &
     & )
      call f_matrix_eval(q(qfre), q(qcov), W(xcov), W(q(INDEX_TO_X_FRE)), W(fwork))
      call Hungarian(nmol, nmol, W(q(INDEX_TO_X_FRE)), W(fwork))
      lboud = W(fwork)
      ubofs = ZERO
      ! Precompute SO3 F^a for all leaves once; evaluate_nodes reads these directly.
      if (q(INDEX_TO_Q_D_SO3) > 0) then
        call fa_matrices_eval(nmol, mol_block_nsym(q(qmol)), q(INDEX_TO_Q_D_SO3), &
       &                      q(qcov), W(xcov), W(q(INDEX_TO_X_SO3)))
      end if
      if (.not. zfill) return
      block
        real(RK) :: ZEROS(ND)
        ZEROS = ZERO
        call evaluate_nodes(nmol, RHUGE, q, s, ZEROS, W, W(xtree), neval)
      end block
    end associate
  end subroutine bb_block_setup
!
  pure subroutine bb_block_inheritance(q, s, W, p, r, Z)
    integer(IK), intent(in)    :: q(*), p(*), r(*)
    integer(IK), intent(inout) :: s(*)
    real(RK), intent(inout)    :: W(*)
    real(RK), intent(in)       :: Z(*)
    integer(IK)                :: znode, nmol
    associate ( &
   &  qmol  => q_POINTER_TO_Q_MOL, &
   &  neval => W(INDEX_TO_N_EVAL), &
   &  qtree => q(INDEX_TO_Q_TREE), &
   &  stree => s_POINTER_TO_S_TREE, &
   &  xtree => q(INDEX_TO_X_TREE), &
   &  ptree => p(INDEX_TO_Q_TREE), &
   &  ztree => p(INDEX_TO_X_TREE), &
   &  rtree => s_POINTER_TO_S_TREE &
   &  )
      nmol  = mol_block_nmol(q(qmol))
      znode = ztree + (tree_current_pointer(p(ptree), r(rtree)) - 1) * ND
      call tree_reset(q(qtree), s(stree))
      call evaluate_nodes(nmol, RHUGE, q, s, Z(znode), W, W(xtree), neval)
    end associate
  end subroutine bb_block_inheritance
!
  pure subroutine bb_block_descend(UB, q, s, W)
    real(RK), intent(in)       :: UB
    integer(IK), intent(in)    :: q(*)
    integer(IK), intent(inout) :: s(*)
    real(RK), intent(inout)    :: W(*)
    real(RK)                   :: ubval
    integer(IK)                :: nmol, pp
    associate ( &
   &  qmol  => q_POINTER_TO_Q_MOL, &
   &  neval => W(INDEX_TO_N_EVAL), &
   &  ubofs => W(INDEX_TO_OFFSET), &
   &  stree => s_POINTER_TO_S_TREE, &
   &  qtree => q(INDEX_TO_Q_TREE), &
   &  xtree => q(INDEX_TO_X_TREE) &
   &  )
      nmol  = mol_block_nmol(q(qmol))
      ubval = UB - ubofs
      block
        do
          call tree_select_top_node(q(qtree), s(stree), ND, ubval, W(xtree))
          if (tree_queue_is_bottom(q(qtree), s(stree)) &
       & .or. tree_queue_is_empty(q(qtree), s(stree))) exit
          pp = xtree + (tree_current_pointer(q(qtree), s(stree)) - 1) * ND
          call tree_descend(q(qtree), s(stree))
          call evaluate_nodes(nmol, ubval, q, s, W(pp), W, W(xtree), neval)
        end do
      end block
    end associate
  end subroutine bb_block_descend
!
  pure subroutine bb_block_ascend(UB, q, s, W)
    real(RK), intent(in)       :: UB
    integer(IK), intent(in)    :: q(*)
    integer(IK), intent(inout) :: s(*)
    real(RK), intent(in)       :: W(*)
    real(RK)                   :: ubval
    associate ( &
   &  ubofs => W(INDEX_TO_OFFSET), &
   &  stree => s_POINTER_TO_S_TREE, &
   &  qtree => q(INDEX_TO_Q_TREE), &
   &  xtree => q(INDEX_TO_X_TREE) &
   &  )
      ubval = UB - ubofs
      do
        if (tree_queue_is_left(q(qtree), s(stree), ND, ubval, W(xtree)) &
     & .or. tree_queue_is_root(q(qtree), s(stree))) exit
        call tree_ascend(q(qtree), s(stree))
      end do
    end associate
  end subroutine bb_block_ascend
!
!| Evaluate sigma nodes at the current tree level.
!  UB_adj: block-adjusted upper bound (UB - ubofs).  Pass RHUGE during init.
!  F^a matrices are precomputed once per leaf (shared across all iper iterations),
!  then the per-iper m×m Hungarian input is assembled by dropping one row.
  pure subroutine evaluate_nodes(nmol, UB_adj, q, s, Z, W, xtree, neval)
    integer(IK), intent(in)    :: nmol
    real(RK), intent(in)       :: UB_adj
    integer(IK), intent(in)    :: q(*)
    integer(IK), intent(inout) :: s(*)
    real(RK), intent(in)       :: Z(ND)
    real(RK), intent(inout)    :: W(*), xtree(ND, *), neval
    integer(IK)                :: l, px, pw, m, nw, nh, nper, nsym, iper, perm(nmol)
    integer(IK)                :: dso3_val
    associate ( &
   &  qcov  => q(INDEX_TO_Q_COV), &
   &  stree => s_POINTER_TO_S_TREE, &
   &  qtree => q(INDEX_TO_Q_TREE), &
   &  xcov  => w_POINTER_TO_X_COV &
   &  )
      l     = tree_current_level(s(stree))
      m     = nmol - l
      nw    = sdmin_worksize()
      nh    = Hungarian_worksize(m, m)
      px    = tree_queue_pointer(q(qtree), s(stree))
      nsym  = tree_n_sym(q(qtree))
      nper  = tree_n_perm(q(qtree), s(stree))
      call tree_current_permutation(q(qtree), s(stree), perm)
      pw       = px + nsym
      dso3_val = q(INDEX_TO_Q_D_SO3)
!
      if (dso3_val == 0) then
        ! D=0: traditional path — use stored global F matrix, one Hungarian per iper
        block
          integer(IK) :: iper2, xfre
          real(RK)    :: Fsub(max(1, m), max(1, m)), Wh(max(6, 2 * m + 6))
          real(RK)    :: w1a_0(1)
          xfre = q(INDEX_TO_X_FRE)
          do iper2 = 1, nper
            if (m > 0) then
              call subm(l, nmol, iper2, perm, W(xfre), Fsub)
              call Hungarian(m, m, Fsub(1, 1), Wh(1))
              w1a_0(1) = Wh(1)
            else
              w1a_0(1) = ZERO
            end if
            call evaluate_queue(iper2, perm(l + iper2 - 1), l, &
           &   m, nw, nh, nsym, nper, nmol, 0_IK, q(qcov), perm, &
           &   W(xcov), Z, xtree(1, px), xtree(1, pw), xtree(2, pw), UB_adj, w1a_0)
            pw = pw + nsym
          end do
        end block
      else
        ! D>0: read precomputed F^a from W(xso3); n_leaves × nmol² column-major blocks.
        ! Per evaluate_nodes: O(nper × n_leaves × m³) Hungarian — a constant factor vs D=0.
        block
          integer(IK) :: iper2, j, n_leaves, xso3
          real(RK)    :: Fa_iper(max(1, m), max(1, m))
          real(RK)    :: Wh(max(6, 2 * m + 6))
          real(RK)    :: w1a(ishft(1_IK, dso3_val))
!
          n_leaves = ishft(1_IK, dso3_val)
          xso3     = q(INDEX_TO_X_SO3)
!
          do iper2 = 1, nper
            if (m > 0) then
              do j = 0, n_leaves - 1
                call subm(l, nmol, iper2, perm, W(xso3 + j * nmol * nmol), Fa_iper)
                call Hungarian(m, m, Fa_iper(1, 1), Wh(1))
                w1a(j + 1) = Wh(1)
              end do
            else
              w1a = ZERO
            end if
            call evaluate_queue(iper2, perm(l + iper2 - 1), l, &
           &   m, nw, nh, nsym, nper, nmol, dso3_val, q(qcov), perm, &
           &   W(xcov), Z, xtree(1, px), xtree(1, pw), xtree(2, pw), UB_adj, w1a)
            pw = pw + nsym
          end do
        end block
      end if
!
      neval = neval + real(nsym * nper, RK)
    end associate
  end subroutine evaluate_nodes
!
!| Evaluate sigma nodes at level (iper) with per-partition F^a bounds.
!  w1a(a) = W1^a is precomputed by the caller (evaluate_nodes).
!  X(mmap_L) = min_a(W1^a - ub_a) gives a tighter lower bound for sigma pruning.
  pure subroutine evaluate_queue(iper, iabp, l, m, nw, nh, nsym, nper, nmol, &
                                  dso3_val, qcov, perm, C, Z, X, W1, W2, UB_adj, w1a)
    integer(IK), intent(in)    :: iper, iabp, l, m, nw, nh, nsym, nper, nmol
    integer(IK), intent(in)    :: dso3_val
    integer(IK), intent(in)    :: qcov(*), perm(*)
    real(RK), intent(in)       :: C(*), Z(ND), UB_adj, w1a(*)
    real(RK), intent(inout)    :: X(ND, nsym, nper), W1(*), W2(nw, *)
    integer(IK)                :: isym, j, n_leaves
    real(RK)                   :: Cmat(D, D), Kmat(4, 4), lam(4), Vmat(4, 4)
    real(RK)                   :: CS(4, max(1, dso3_val)), ub_j, xL, x_leaf
!
    n_leaves = ishft(1_IK, dso3_val)
!
    do isym = 1, nsym
      call copy(ND, Z, X(1, isym, iper))
      call c_matrix_add(qcov, l, iabp, isym, C, X(mmap_G, isym, iper), X(mmap_C, isym, iper))
      Cmat = reshape(X(mmap_C:mmap_C + DD - 1, isym, iper), [D, D])
      call build_K(Cmat, Kmat)
      call eigh4(Kmat, lam, Vmat)
!
      xL = RHUGE
      do j = 0, n_leaves - 1
        call so3_decode_constraints(dso3_val, j, CS)
        call constrained_upper(Kmat, lam, Vmat, CS, dso3_val, SO3_TOL, ub_j)
        x_leaf = w1a(j + 1) - ub_j
        if (x_leaf < xL) xL = x_leaf
      end do
      X(mmap_L, isym, iper) = xL
    end do
  end subroutine evaluate_queue
!
!| Compute F^a for all SO3 leaves and store as n_leaves column-major nmol×nmol blocks.
!  Fa_store(I_mol, J_pos, a+1) = -max_s constrained_upper(K_{I_mol,J_pos,s}, CS_a).
!  Called once in bb_block_setup; evaluate_nodes reads via subm — no recomputation.
!  c_matrix outer (slow) stride is J_pos, inner (fast) stride is I_mol.
  pure subroutine fa_matrices_eval(nmol, nsym, dso3, qcov, C, Fa_store)
    integer(IK), intent(in) :: nmol, nsym, dso3, qcov(*)
    real(RK), intent(in)    :: C(*)
    real(RK), intent(out)   :: Fa_store(nmol, nmol, ishft(1_IK, dso3))
    integer(IK)             :: a, I_mol, J_pos, s, k_base, cb_q, cl_q
    real(RK)                :: CS(4, max(1, dso3)), Kij(4, 4), lij(4), Vij(4, 4), Cij(D, D)
    real(RK)                :: ub_s, ub_max
!
    cb_q = c_matrix_blocksize(qcov)
    cl_q = cb_q * nmol
    do a = 0, ishft(1_IK, dso3) - 1
      call so3_decode_constraints(dso3, a, CS)
      do J_pos = 1, nmol
        do I_mol = 1, nmol
          ub_max = -RHUGE
          do s = 1, nsym
            k_base = cl_q * (J_pos - 1) + cb_q * (I_mol - 1) + DD * (s - 1) + 2
            call copy(DD, C(k_base), Cij(1, 1))
            call build_K(Cij, Kij)
            call eigh4(Kij, lij, Vij)
            call constrained_upper(Kij, lij, Vij, CS, dso3, SO3_TOL, ub_s)
            if (ub_s > ub_max) ub_max = ub_s
          end do
          Fa_store(I_mol, J_pos, a + 1) = -ub_max
        end do
      end do
    end do
  end subroutine fa_matrices_eval
!
!| Decode leaf_id j (0-indexed, D_so3 bits) into FIXED standard-basis half-spaces.
!  CS(:, i) = e_{axis_i} * sgn_i where axis_i = mod(i,4)+1, sgn from bit.
!  Using fixed axes (not eigenvectors) ensures distinct leaves give distinct
!  constrained bounds, which is necessary for SO3 pruning to work.
  pure subroutine so3_decode_constraints(D_so3, leaf_id, CS)
    integer(IK), intent(in) :: D_so3, leaf_id
    real(RK), intent(out)   :: CS(4, D_so3)
    integer(IK)             :: i, axis
    real(RK)                :: sgn
    CS = ZERO
    do i = 0, D_so3 - 1
      axis = mod(i, 4) + 1
      sgn  = ONE - 2.0_RK * real(iand(ishft(leaf_id, -i), 1_IK), RK)
      CS(axis, i + 1) = sgn   ! only the axis component is nonzero
    end do
  end subroutine so3_decode_constraints
!
  pure subroutine subm(l, n, r, perm, X, Y)
    integer(IK), intent(in) :: l, n, r, perm(*)
    real(RK), intent(in)    :: X(n, n)
    real(RK), intent(inout) :: Y(n - l, n - l)
    integer(IK)             :: i, j
    do concurrent(j=l + 1:n)
      do concurrent(i=l:l + r - 2)
        Y(i - l + 1, j - l) = X(perm(i), j)
      end do
      do concurrent(i=l + r:n)
        Y(i - l, j - l) = X(perm(i), j)
      end do
    end do
  end subroutine subm
!
  pure function bb_block_is_left(UB, q, s, W) result(res)
    real(RK), intent(in)    :: UB
    integer(IK), intent(in) :: q(*), s(*)
    real(RK), intent(in)    :: W(*)
    real(RK)                :: ubval
    logical                 :: res
    associate ( &
   &  ubofs => W(INDEX_TO_OFFSET), &
   &  stree => s_POINTER_TO_S_TREE, &
   &  qtree => q(INDEX_TO_Q_TREE), &
   &  wtree => q(INDEX_TO_X_TREE) &
   &  )
      ubval = UB - ubofs
      res   = tree_queue_is_left(q(qtree), s(stree), ND, ubval, W(wtree))
    end associate
  end function bb_block_is_left
!
  pure function bb_block_tree_is_empty(q, s) result(res)
    integer(IK), intent(in) :: q(*), s(*)
    logical                 :: res
    associate ( &
   &  stree => s_POINTER_TO_S_TREE, &
   &  qtree => q(INDEX_TO_Q_TREE) &
   &  )
      res = tree_queue_is_empty(q(qtree), s(stree))
    end associate
  end function bb_block_tree_is_empty
!
  pure function bb_block_tree_is_finished(q, s) result(res)
    integer(IK), intent(in) :: q(*), s(*)
    logical                 :: res
    associate ( &
   &  stree => s_POINTER_TO_S_TREE, &
   &  qtree => q(INDEX_TO_Q_TREE) &
   &  )
      res = tree_queue_is_empty(q(qtree), s(stree)) &
     &.and. tree_queue_is_root(q(qtree), s(stree))
    end associate
  end function bb_block_tree_is_finished
!
  pure function bb_block_is_bottom(q, s) result(res)
    integer(IK), intent(in) :: q(*), s(*)
    logical                 :: res
    associate ( &
   &  stree => s_POINTER_TO_S_TREE, &
   &  qtree => q(INDEX_TO_Q_TREE) &
   &  )
      res = tree_queue_is_selected(q(qtree), s(stree)) &
     &.and. tree_queue_is_bottom(q(qtree), s(stree))
    end associate
  end function bb_block_is_bottom
!
  pure function bb_block_current_level(q, s) result(res)
    integer(IK), intent(in) :: q(*), s(*)
    integer(IK)             :: res
    res = tree_current_level(s(s_POINTER_TO_S_TREE))
  end function bb_block_current_level
!
  pure function bb_block_current_value(q, s, W) result(res)
    integer(IK), intent(in) :: q(*), s(*)
    real(RK), intent(in)    :: W(*)
    real(RK)                :: res
    integer(IK)             :: t
    associate ( &
   &  stree => s_POINTER_TO_S_TREE, &
   &  qtree => q(INDEX_TO_Q_TREE), &
   &  wtree => q(INDEX_TO_X_TREE) &
   &  )
      t   = wtree + mmap_L - 1 + ND * (tree_current_pointer(q(qtree), s(stree)) - 1)
      res = W(t)
    end associate
  end function bb_block_current_value
!
  pure function bb_block_lowest_value(q, s, W) result(res)
    integer(IK), intent(in) :: q(*), s(*)
    real(RK), intent(in)    :: W(*)
    real(RK)                :: res
    associate ( &
   &  stree => s_POINTER_TO_S_TREE, &
   &  qtree => q(INDEX_TO_Q_TREE), &
   &  wtree => q(INDEX_TO_X_TREE) &
   &  )
      res = tree_lowest_value(q(qtree), s(stree), ND, W(wtree)) + W(INDEX_TO_OFFSET)
    end associate
  end function bb_block_lowest_value
!
  pure subroutine bb_block_set_ub_offset(W, ubofs)
    real(RK), intent(inout) :: W(*)
    real(RK), intent(in)    :: ubofs
    W(INDEX_TO_OFFSET) = ubofs
  end subroutine bb_block_set_ub_offset
!
  pure function bb_block_lowerbound(W) result(res)
    real(RK), intent(in) :: W(*)
    real(RK)             :: res
    res = W(INDEX_TO_LBOUND)
  end function bb_block_lowerbound
!
  pure function bb_block_evaluation_count(W) result(res)
    real(RK), intent(in) :: W(*)
    real(RK)             :: res
    res = W(INDEX_TO_N_EVAL)
  end function bb_block_evaluation_count
!
  pure function bb_block_log_ncomb(q) result(res)
    integer(IK), intent(in) :: q(*)
    real(RK)                :: res
    res = tree_log_ncomb(q(q(INDEX_TO_Q_TREE)))
  end function bb_block_log_ncomb
!
  pure function bb_block_autocorr(q, W) result(res)
    integer(IK), intent(in) :: q(*)
    real(RK), intent(in)    :: W(*)
    real(RK)                :: res
    associate ( &
   &  qcov => q(INDEX_TO_Q_COV), &
   &  xcov => w_POINTER_TO_X_COV &
   &  )
      call c_matrix_autocorr(q(qcov), W(xcov), res)
    end associate
  end function bb_block_autocorr
!
  pure subroutine bb_block_save_state(q, s, z)
    integer(IK), intent(in)    :: q(*), s(*)
    integer(IK), intent(inout) :: z(*)
    associate ( &
   &  stree => s_POINTER_TO_S_TREE, &
   &  qtree => q(INDEX_TO_Q_TREE) &
   &  )
      call tree_current_sequence(q(qtree), s(stree), z)
    end associate
  end subroutine bb_block_save_state
!
  pure subroutine bb_block_swap_indices(q, s, z, IX)
    integer(IK), intent(in)    :: q(*), s(*), z(*)
    integer(IK), intent(inout) :: IX(*)
    integer(IK)                :: nmol, napm
    associate ( &
   &  qcov  => q(INDEX_TO_Q_COV), &
   &  scov  => q(INDEX_TO_S_COV), &
   &  qtree => q(INDEX_TO_Q_TREE), &
   &  qmol  => q_POINTER_TO_Q_MOL &
   &  )
      nmol = mol_block_nmol(q(qmol))
      napm = mol_block_napm(q(qmol))
      block
        integer(IK) :: jper(nmol), iper(nmol), imap(nmol)
        call tree_sequence_to_permutation(q(qtree), z, jper)
        call c_matrix_swap_indices(q(qcov), s(scov), jper, iper)
        call tree_sequence_to_mapping(q(qtree), z, imap)
        call swap_ix(nmol, napm, iper, imap, q(qmol), IX)
      end block
    end associate
  contains
    pure subroutine swap_ix(nmol, napm, iper, imap, b, IX)
      integer(IK), intent(in)    :: nmol, napm, iper(nmol), imap(nmol), b(*)
      integer(IK), intent(inout) :: IX(napm, nmol)
      integer(IK)                :: IT(napm, nmol), i
      do concurrent(i=1:nmol)
        IT(:, iper(i)) = IX(:, i)
        call mol_block_swap_ix(b, imap(i), 1, IT(1, iper(i)))
      end do
      IX = IT
    end subroutine swap_ix
  end subroutine bb_block_swap_indices
!
  pure subroutine bb_block_swap_y(q, s, z, Y)
    integer(IK), intent(in) :: q(*), s(*), z(*)
    real(RK), intent(inout) :: Y(*)
    integer(IK)             :: nmol, napm
    associate ( &
   &  qcov  => q(INDEX_TO_Q_COV), &
   &  scov  => q(INDEX_TO_S_COV), &
   &  qtree => q(INDEX_TO_Q_TREE), &
   &  qmol  => q_POINTER_TO_Q_MOL &
   &  )
      nmol = mol_block_nmol(q(qmol))
      napm = mol_block_napm(q(qmol))
      block
        integer(IK) :: jper(nmol), iper(nmol), imap(nmol)
        call tree_sequence_to_permutation(q(qtree), z, jper)
        call c_matrix_swap_indices(q(qcov), s(scov), jper, iper)
        call tree_sequence_to_mapping(q(qtree), z, imap)
        call swap_y(nmol, napm, iper, imap, q(qmol), Y)
      end block
    end associate
  contains
    pure subroutine swap_y(nmol, napm, iper, imap, b, Y)
      integer(IK), intent(in) :: nmol, napm, iper(nmol), imap(nmol), b(*)
      real(RK), intent(inout) :: Y(D, napm, nmol)
      real(RK)                :: T(D, napm, nmol)
      integer(IK)             :: i, dm, dmn
      dm  = D * napm
      dmn = dm * nmol
      do concurrent(i=1:nmol)
        call copy(dm, Y(:, :, i), T(:, :, iper(i)))
        call mol_block_swap(b, imap(i), T(1, 1, iper(i)))
      end do
      call copy(dmn, T, Y)
    end subroutine swap_y
  end subroutine bb_block_swap_y
!
  pure subroutine bb_block_covmat_add(q, z, W, G, C)
    integer(IK), intent(in) :: q(*), z(*)
    real(RK), intent(in)    :: W(*)
    real(RK), intent(inout) :: G, C(*)
    integer(IK)             :: nmol
    associate ( &
   &  qcov  => q(INDEX_TO_Q_COV), &
   &  qtree => q(INDEX_TO_Q_TREE), &
   &  xcov  => w_POINTER_TO_X_COV, &
   &  qmol  => q_POINTER_TO_Q_MOL &
   &  )
      nmol = mol_block_nmol(q(qmol))
      block
        integer(IK) :: i, iper(nmol), imap(nmol)
        call tree_sequence_to_permutation(q(qtree), z, iper)
        call tree_sequence_to_mapping(q(qtree), z, imap)
        do i = 1, nmol
          call c_matrix_add(q(qcov), i, iper(i), imap(i) + 1, W(xcov), G, C)
        end do
      end block
    end associate
  end subroutine bb_block_covmat_add
!
  pure elemental subroutine bb_block_destroy(this)
    type(bb_block), intent(inout) :: this
    if (ALLOCATED(this%q)) deallocate (this%q)
    if (ALLOCATED(this%s)) deallocate (this%s)
  end subroutine bb_block_destroy
!
  pure subroutine copy(N, X, Y)
    integer(IK), intent(in) :: N
    real(RK), intent(in)    :: X(*)
    real(RK), intent(inout) :: Y(*)
    integer(IK)             :: i
    do concurrent(i=1:N)
      Y(i) = X(i)
    end do
  end subroutine copy
!
end module mod_bb_block
