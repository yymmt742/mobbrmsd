!| SO3-extended branch-and-bound block (all 2^D leaves precomputed, adaptively pruned).
!
!  At setup, F^a is precomputed for ALL 2^D leaf regions.  During B&B, a leaf k is
!  globally pruned (deactivated) when W1G_k >= UB_adj.  evaluate_nodes loops only over
!  active leaves.  No split/merge is needed; the partition is fixed at depth D_max.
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
  public :: bb_block_fa_init_all
  public :: bb_block_get_w1g_all
  public :: bb_block_n_leaf
  public :: bb_block_deactivate_leaf
  public :: bb_block_dmax
  public :: bb_block_ub_adj
  public :: so3_decode_constraints
  public :: fa_matrix_eval_single
  public :: bb_block_collect_cands
  public :: bb_block_cand_xL
  public :: bb_block_fa_eval_region
  public :: bb_block_fa_eval_cs
  public :: bb_block_cij_at_q
  public :: bb_block_unconstrained_eval_q
  public :: bb_block_leaf_sigma_bb_cs
  public :: bb_block_get_act_flags
  public :: bb_block_set_act_flags
  public :: bb_block_activate_leaf
  public :: bb_block_nsym
  public :: bb_block_xL_root
  public :: bb_block_leaf_eval
  public :: bb_block_leaf_sigma_bb
  public :: bb_block_unconstrained_eval
  public :: bb_block_fa_eval_unconstrained
  public :: bb_block_cmat_add_perm
  public :: bb_block_eval_cmat
  public :: SO3BB_MAX_NMOL
  public :: SO3BB_MAX_NBLOCK
  public :: SO3BB_MAX_CAND
!
  integer(IK), parameter :: SO3BB_MAX_NMOL   = 20_IK
  integer(IK), parameter :: SO3BB_MAX_NBLOCK = 16_IK
  integer(IK), parameter :: SO3BB_MAX_CAND   = SO3BB_MAX_NMOL * (SO3BB_MAX_NMOL - 1) / 2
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
  integer(IK), parameter :: INDEX_TO_X_SO3      = 10  ! pointer to n_leaf SO3 F^a matrices in W
  integer(IK), parameter :: INDEX_TO_X_W1G      = 11  ! pointer to W1G array (n_leaf reals) in W
  integer(IK), parameter :: INDEX_TO_X_ACT      = 12  ! pointer to activity flags (n_leaf reals) in W
  integer(IK), parameter :: bb_block_HEADER_FIXED_SIZE &
   & = SIZE([INDEX_TO_Q_COV,   INDEX_TO_Q_FRE,   INDEX_TO_Q_TREE, &
   &         INDEX_TO_X_FRE,   INDEX_TO_X_TREE,  INDEX_TO_W_COV, &
   &         INDEX_TO_W_FRE,   INDEX_TO_S_COV,   INDEX_TO_Q_D_SO3, &
   &         INDEX_TO_X_SO3,   INDEX_TO_X_W1G,   INDEX_TO_X_ACT])
!
  integer(IK), parameter :: q_POINTER_TO_Q_MOL  = bb_block_HEADER_FIXED_SIZE + 1
  integer(IK), parameter :: s_POINTER_TO_S_TREE = 1
!
  !| W fixed header — only 3 entries; SO3 state is encoded in activity flags in W(xact..).
  integer(IK), parameter :: INDEX_TO_N_EVAL     = 1
  integer(IK), parameter :: INDEX_TO_LBOUND     = 2
  integer(IK), parameter :: INDEX_TO_OFFSET     = 3
  integer(IK), parameter :: bb_block_MEM_FIXED_SIZE = 3
  integer(IK), parameter :: w_POINTER_TO_X_COV  = bb_block_MEM_FIXED_SIZE + 1  ! = 4
!
  real(RK), parameter :: SO3_TOL = 1.0E-8_RK
!
! Phase-B heuristic: switch from D=0 to D_max only for deep sigma nodes
! (remaining molecules m <= SO3_SWITCH_DEPTH).  At shallow levels the branching
! factor is large but each node is cheap; at deep levels nodes are fewer so the
! tighter SO3 bound is worth its extra cost.  Finding a tight UB early at deep
! levels also feeds back to prune shallow-level nodes globally.
! Set SO3_SWITCH_DEPTH = HUGE(0_IK) to use D_max at ALL levels (current full behaviour).
! Set SO3_SWITCH_DEPTH = 0 to use D=0 at ALL levels (pure sigma B&B, ignores SO3).
  integer(IK), parameter :: SO3_SWITCH_DEPTH = 6_IK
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
    integer(IK)                       :: nmol_val, dso3_val, n_leaf
    associate ( &
   &  qmol   => q_POINTER_TO_Q_MOL, &
   &  qcov   => q(INDEX_TO_Q_COV), &
   &  qfre   => q(INDEX_TO_Q_FRE), &
   &  qtree  => q(INDEX_TO_Q_TREE), &
   &  xfre   => q(INDEX_TO_X_FRE), &
   &  xso3   => q(INDEX_TO_X_SO3), &
   &  xw1g   => q(INDEX_TO_X_W1G), &
   &  xact   => q(INDEX_TO_X_ACT), &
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
      n_leaf   = merge(ishft(1_IK, dso3_val), 0_IK, dso3_val > 0)
      qcov   = qmol + SIZE(b%q)
      qfre   = qcov + SIZE(c%q)
      qtree  = qfre + SIZE(f%q)
      scov   = stree + SIZE(t%s)
      wcov   = w_POINTER_TO_X_COV + c_matrix_memsize(c%q)
      xfre   = wcov
      ! SO3 F^a: n_leaf × nmol² reals (stored as reduced-cost matrices after Hungarian)
      xso3   = xfre + f_matrix_memsize(f%q)
      if (dso3_val > 0) then
        xw1g = xso3 + n_leaf * nmol_val * nmol_val  ! W1G values: one per leaf
        xact = xw1g + n_leaf                          ! activity flags: one per leaf
        wfre = xact + n_leaf                          ! tree starts here
      else
        xw1g = xso3   ! D=0: no SO3 data
        xact = xso3
        wfre = xso3
      end if
      xtree  = wfre
      allocate (this%q, source=[q, b%q, c%q, f%q, t%q])
      allocate (this%s, source=[t%s, c%s])
    end associate
  end subroutine bb_block_init
!
  pure function bb_block_memsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK)             :: res, nmol, n_leaf, dso3_val
    associate ( &
   &  qmol  => q_POINTER_TO_Q_MOL, &
   &  qcov  => q(INDEX_TO_Q_COV), &
   &  qfre  => q(INDEX_TO_Q_FRE), &
   &  qtree => q(INDEX_TO_Q_TREE) &
   &  )
      nmol     = mol_block_nmol(q(qmol))
      dso3_val = q(INDEX_TO_Q_D_SO3)
      n_leaf   = merge(ishft(1_IK, dso3_val), 0_IK, dso3_val > 0)
      res = bb_block_MEM_FIXED_SIZE &
     &    + c_matrix_memsize(q(qcov)) &
     &    + f_matrix_memsize(q(qfre)) &
     &    + merge(n_leaf * (nmol ** 2 + 2), 0_IK, dso3_val > 0) &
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
      ! Precompute F^a for all 2^D leaves and set all leaves active.
      if (q(INDEX_TO_Q_D_SO3) > 0) then
        call bb_block_fa_init_all(q, W)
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
!  For D>0: reads all active F^a regions from W(xso3); activity from W(xact..).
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
      ! Phase-B heuristic: use D=0 (global F) when remaining molecules m > SO3_SWITCH_DEPTH.
      ! Switch to D_max (all SO3 leaves) only when m <= SO3_SWITCH_DEPTH.
      ! This avoids the 2^D per-node overhead at shallow levels where branching is wide.
      if (dso3_val == 0 .or. m > SO3_SWITCH_DEPTH) then
        ! D=0: traditional path — use stored global F matrix, one Hungarian per iper
        block
          integer(IK) :: iper2, xfre
          real(RK)    :: Fsub(max(1, m), max(1, m)), Wh(max(6, 2 * m + 6))
          real(RK)    :: w1a_0(2)
          xfre = q(INDEX_TO_X_FRE)
          do iper2 = 1, nper
            if (m > 0) then
              call subm(l, nmol, iper2, perm, W(xfre), Fsub)
              call Hungarian(m, m, Fsub(1, 1), Wh(1))
              w1a_0(1) = Wh(1); w1a_0(2) = Wh(1)
            else
              w1a_0 = ZERO
            end if
            call evaluate_queue(iper2, perm(l + iper2 - 1), l, &
           &   m, nw, nh, nsym, nper, nmol, 0_IK, 0_IK, 0_IK, 0_IK, q(qcov), perm, &
           &   W(xcov), Z, xtree(1, px), xtree(1, pw), xtree(2, pw), UB_adj, w1a_0)
            pw = pw + nsym
          end do
        end block
      else
        ! D>0: all-leaves path — loop over active leaves only.
        block
          integer(IK) :: iper2, k, n_act, ia
          integer(IK) :: xso3, xw1g, xact, n_leaf
          xso3   = q(INDEX_TO_X_SO3)
          xw1g   = q(INDEX_TO_X_W1G)
          xact   = q(INDEX_TO_X_ACT)
          n_leaf = ishft(1_IK, dso3_val)
          ! Count active leaves
          n_act = 0
          do k = 0, n_leaf - 1
            if (W(xact + k) > 0.5_RK) n_act = n_act + 1
          end do
          if (n_act == 0) then
            ! No active leaves — nothing to evaluate
            neval = neval + real(nsym * nper, RK)
            return
          end if
          block
            integer(IK) :: act_leaves(max(1, n_act))
            real(RK)    :: Fa_iper(max(1, m), max(1, m))
            real(RK)    :: Wh(max(6, 2 * m + 6))
            real(RK)    :: w1a_all(max(1, n_act))
            ! Collect active leaf indices
            ia = 0
            do k = 0, n_leaf - 1
              if (W(xact + k) > 0.5_RK) then
                ia = ia + 1
                act_leaves(ia) = k
              end if
            end do
            do iper2 = 1, nper
              if (m > 0) then
                do ia = 1, n_act
                  k = act_leaves(ia)
                  call subm(l, nmol, iper2, perm, W(xso3 + k * nmol * nmol), Fa_iper)
                  call Hungarian(m, m, Fa_iper(1, 1), Wh(1))
                  w1a_all(ia) = Wh(1)
                end do
              else
                w1a_all(1:n_act) = ZERO
              end if
              call evaluate_queue_multi(iper2, perm(l + iper2 - 1), l, &
             &   m, nw, nh, nsym, nper, nmol, dso3_val, n_act, act_leaves, q(qcov), perm, &
             &   W(xcov), Z, xtree(1, px), xtree(1, pw), xtree(2, pw), UB_adj, w1a_all)
              pw = pw + nsym
            end do
          end block
        end block
      end if
!
      neval = neval + real(nsym * nper, RK)
    end associate
  end subroutine evaluate_nodes
!
!| Evaluate sigma nodes at level (iper) using the global (D=0) F matrix path.
!  w1a(1)=w1a(2)=W1 from partial Hungarian on the global reduced-cost F submatrix.
!  Computes X(mmap_L) = min_j(w1a(j) - constrained_upper(K, CS_j)) as lower bound.
!  For D=0: d_live=0, j1=j2=0, so both j give the same canonical-only CS → one value.
  pure subroutine evaluate_queue(iper, iabp, l, m, nw, nh, nsym, nper, nmol, &
                                  dso3_max, d_live, j1, j2, qcov, perm, C, Z, X, W1, W2, UB_adj, w1a)
    integer(IK), intent(in)    :: iper, iabp, l, m, nw, nh, nsym, nper, nmol
    integer(IK), intent(in)    :: dso3_max, d_live, j1, j2
    integer(IK), intent(in)    :: qcov(*), perm(*)
    real(RK), intent(in)       :: C(*), Z(ND), UB_adj, w1a(2)
    real(RK), intent(inout)    :: X(ND, nsym, nper), W1(*), W2(nw, *)
    integer(IK)                :: isym, jj, leaf_idx
    real(RK)                   :: Cmat(D, D), Kmat(4, 4), lam(4), Vmat(4, 4)
    real(RK)                   :: CS(4, max(1, d_live + 1)), ub_j, xL, x_leaf
!
    do isym = 1, nsym
      call copy(ND, Z, X(1, isym, iper))
      call c_matrix_add(qcov, l, iabp, isym, C, X(mmap_G, isym, iper), X(mmap_C, isym, iper))
      Cmat = reshape(X(mmap_C:mmap_C + DD - 1, isym, iper), [D, D])
      call build_K(Cmat, Kmat)
      call eigh4(Kmat, lam, Vmat)
!
      xL = RHUGE
      do jj = 0, 1
        leaf_idx = merge(j1, j2, jj == 0)
        call so3_decode_constraints(d_live, leaf_idx, CS)
        call constrained_upper(Kmat, lam, Vmat, CS, d_live + 1, SO3_TOL, ub_j)
        x_leaf = w1a(jj + 1) - ub_j
        if (x_leaf < xL) xL = x_leaf
      end do
      X(mmap_L, isym, iper) = xL
    end do
  end subroutine evaluate_queue
!
!| Evaluate sigma nodes at level (iper) with per-partition F^a bounds (D>0 path).
!  n_act active leaves; act_leaves(1..n_act) are their 0-based indices at depth dso3_max.
!  w1a_all(ia) = W1^{a_{act_leaves(ia)}} precomputed by evaluate_nodes.
!  X(mmap_L) = min over active leaves of (W1^{leaf} - ub_{leaf}) for sigma pruning.
  pure subroutine evaluate_queue_multi(iper, iabp, l, m, nw, nh, nsym, nper, nmol, &
                                        dso3_max, n_act, act_leaves, qcov, perm, C, Z, X, W1, W2, UB_adj, w1a_all)
    integer(IK), intent(in)    :: iper, iabp, l, m, nw, nh, nsym, nper, nmol
    integer(IK), intent(in)    :: dso3_max, n_act, act_leaves(*)
    integer(IK), intent(in)    :: qcov(*), perm(*)
    real(RK), intent(in)       :: C(*), Z(ND), UB_adj, w1a_all(*)
    real(RK), intent(inout)    :: X(ND, nsym, nper), W1(*), W2(nw, *)
    integer(IK)                :: isym, ia, leaf_idx
    real(RK)                   :: Cmat(D, D), Kmat(4, 4), lam(4), Vmat(4, 4)
    real(RK)                   :: CS(4, max(1, dso3_max + 1)), ub_j, xL, x_leaf
!
    do isym = 1, nsym
      call copy(ND, Z, X(1, isym, iper))
      call c_matrix_add(qcov, l, iabp, isym, C, X(mmap_G, isym, iper), X(mmap_C, isym, iper))
      Cmat = reshape(X(mmap_C:mmap_C + DD - 1, isym, iper), [D, D])
      call build_K(Cmat, Kmat)
      call eigh4(Kmat, lam, Vmat)
!
      xL = RHUGE
      do ia = 1, n_act
        leaf_idx = act_leaves(ia)
        call so3_decode_constraints(dso3_max, leaf_idx, CS)
        call constrained_upper(Kmat, lam, Vmat, CS, dso3_max + 1, SO3_TOL, ub_j)
        x_leaf = w1a_all(ia) - ub_j
        if (x_leaf < xL) xL = x_leaf
      end do
      X(mmap_L, isym, iper) = xL
    end do
  end subroutine evaluate_queue_multi
!
!| Compute F^a for a single SO3 leaf (leaf_j at depth dso3) into an nmol×nmol matrix.
!  Fa_out(I_mol, J_pos) = -max_s constrained_upper(K_{I_mol,J_pos,s}, CS_{leaf_j}).
  pure subroutine fa_matrix_eval_single(nmol, nsym, dso3, leaf_j, qcov, C, Fa_out)
    integer(IK), intent(in) :: nmol, nsym, dso3, leaf_j, qcov(*)
    real(RK), intent(in)    :: C(*)
    real(RK), intent(out)   :: Fa_out(nmol, nmol)
    integer(IK)             :: I_mol, J_pos, s, k_base, cb_q, cl_q
    real(RK)                :: CS(4, max(1, dso3 + 1)), Kij(4, 4), lij(4), Vij(4, 4), Cij(D, D)
    real(RK)                :: ub_s, ub_max
!
    cb_q = c_matrix_blocksize(qcov)
    cl_q = cb_q * nmol
    call so3_decode_constraints(dso3, leaf_j, CS)
    do J_pos = 1, nmol
      do I_mol = 1, nmol
        ub_max = -RHUGE
        do s = 1, nsym
          k_base = cl_q * (J_pos - 1) + cb_q * (I_mol - 1) + DD * (s - 1) + 2
          call copy(DD, C(k_base), Cij(1, 1))
          call build_K(Cij, Kij)
          call eigh4(Kij, lij, Vij)
          call constrained_upper(Kij, lij, Vij, CS, dso3 + 1, SO3_TOL, ub_s)
          if (ub_s > ub_max) ub_max = ub_s
        end do
        Fa_out(I_mol, J_pos) = -ub_max
      end do
    end do
  end subroutine fa_matrix_eval_single
!
!| Precompute F^a for ALL 2^D leaves, run Hungarian on each (storing reduced-cost matrix),
!  record W1G values, and set all activity flags to 1 (active).
!  Called from bb_block_setup when D>0.
  pure subroutine bb_block_fa_init_all(q, W)
    integer(IK), intent(in)    :: q(*)
    real(RK), intent(inout)    :: W(*)
    integer(IK)                :: nmol, nsym, xso3, xw1g, xact, hwrk, dso3_val, n_leaf, k
    nmol     = mol_block_nmol(q(q_POINTER_TO_Q_MOL))
    nsym     = mol_block_nsym(q(q_POINTER_TO_Q_MOL))
    dso3_val = q(INDEX_TO_Q_D_SO3)
    n_leaf   = ishft(1_IK, dso3_val)
    xso3     = q(INDEX_TO_X_SO3)
    xw1g     = q(INDEX_TO_X_W1G)
    xact     = q(INDEX_TO_X_ACT)
    hwrk     = Hungarian_worksize(nmol, nmol)
    block
      real(RK) :: Wh(hwrk)
      do k = 0, n_leaf - 1
        ! Compute F^a for leaf k into W(xso3 + k*nmol^2)
        call fa_matrix_eval_single(nmol, nsym, dso3_val, k, &
       &   q(q(INDEX_TO_Q_COV)), W(w_POINTER_TO_X_COV), W(xso3 + k * nmol * nmol))
        ! Run Hungarian — modifies F^a in place to reduced-cost matrix, Wh(1) = W1G
        call Hungarian(nmol, nmol, W(xso3 + k * nmol * nmol), Wh(1))
        W(xw1g + k) = Wh(1)   ! store W1G for leaf k
        W(xact + k) = ONE     ! mark leaf k as active
      end do
    end block
  end subroutine bb_block_fa_init_all
!
!| Return all W1G values (one per leaf) for this block.
  pure subroutine bb_block_get_w1g_all(q, W, n_leaf_out, w1g)
    integer(IK), intent(in)  :: q(*)
    real(RK), intent(in)     :: W(*)
    integer(IK), intent(out) :: n_leaf_out
    real(RK), intent(out)    :: w1g(*)
    integer(IK)              :: k, xw1g, dso3_val, n_leaf
    dso3_val  = q(INDEX_TO_Q_D_SO3)
    n_leaf    = merge(ishft(1_IK, dso3_val), 0_IK, dso3_val > 0)
    xw1g      = q(INDEX_TO_X_W1G)
    n_leaf_out = n_leaf
    do k = 0, n_leaf - 1
      w1g(k + 1) = W(xw1g + k)
    end do
  end subroutine bb_block_get_w1g_all
!
!| Return n_leaf = 2^D for this block (0 if D=0).
  pure function bb_block_n_leaf(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK)             :: res, d
    d   = q(INDEX_TO_Q_D_SO3)
    res = merge(ishft(1_IK, d), 0_IK, d > 0)
  end function bb_block_n_leaf
!
!| Deactivate leaf k (0-based) for this block.
  pure subroutine bb_block_deactivate_leaf(q, W, k)
    integer(IK), intent(in)  :: q(*), k
    real(RK), intent(inout)  :: W(*)
    integer(IK)              :: xact
    xact = q(INDEX_TO_X_ACT)
    W(xact + k) = ZERO
  end subroutine bb_block_deactivate_leaf
!
!| Return maximum SO3 partition depth (D_max) for this block.
  pure function bb_block_dmax(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK)             :: res
    res = q(INDEX_TO_Q_D_SO3)
  end function bb_block_dmax
!
!| Return block-adjusted upper bound: UB - ubofs.
  pure function bb_block_ub_adj(UB, W) result(res)
    real(RK), intent(in) :: UB, W(*)
    real(RK)             :: res
    res = UB - W(INDEX_TO_OFFSET)
  end function bb_block_ub_adj
!
!| Decode leaf_id j (0-indexed, D_so3 bits) into half-space constraint matrix CS(4, D_so3+1).
!  Column 1: canonical q[1]>=0.  Columns 2..D_so3+1: partition half-spaces q^T dir_i >= 0.
!  Direction table (18 base vectors in q-space, first component always 0):
!    Levels 0-2:  axis-aligned (q2, q3, q4)           — 8 octant regions
!    Levels 3-8:  face-diagonal (q2+q3, q2+q4, q3+q4, q2-q3, q2-q4, q3-q4) — 64 regions
!    Levels 9-17: body-diagonal and further combinations — 512+ regions
!  Each new level genuinely halves the existing SO3 regions; no redundancy up to level 17.
  pure subroutine so3_decode_constraints(D_so3, leaf_id, CS)
    integer(IK), intent(in) :: D_so3, leaf_id
    real(RK), intent(out)   :: CS(4, D_so3 + 1)
    integer(IK) :: i
    real(RK)    :: sgn
    ! 18-entry direction table; dir(j,i) is the j-th quaternion component of direction i (0-based).
    ! Only components 2,3,4 (Fortran indices) are non-zero — component 1 handled by canonical constraint.
    real(RK), parameter :: DIRS(4, 0:17) = reshape([ &
      ZERO,  ONE,  ZERO,  ZERO, &  ! 0: q2
      ZERO,  ZERO,  ONE,  ZERO, &  ! 1: q3
      ZERO,  ZERO,  ZERO,  ONE, &  ! 2: q4
      ZERO,  ONE,  ONE,  ZERO, &   ! 3: q2+q3
      ZERO,  ONE,  ZERO,  ONE, &   ! 4: q2+q4
      ZERO,  ZERO,  ONE,  ONE, &   ! 5: q3+q4
      ZERO,  ONE, -ONE,  ZERO, &   ! 6: q2-q3
      ZERO,  ONE,  ZERO, -ONE, &   ! 7: q2-q4
      ZERO,  ZERO,  ONE, -ONE, &   ! 8: q3-q4
      ZERO,  ONE,  ONE,  ONE, &    ! 9: q2+q3+q4
      ZERO,  ONE,  ONE, -ONE, &    ! 10: q2+q3-q4
      ZERO,  ONE, -ONE,  ONE, &    ! 11: q2-q3+q4
      ZERO, -ONE,  ONE,  ONE, &    ! 12: -q2+q3+q4
      ZERO,  2.0_RK,  ONE,  ZERO, &   ! 13: 2q2+q3
      ZERO,  2.0_RK,  ZERO,  ONE, &   ! 14: 2q2+q4
      ZERO,  ONE,  2.0_RK,  ZERO, &   ! 15: q2+2q3
      ZERO,  ZERO,  2.0_RK,  ONE, &   ! 16: 2q3+q4
      ZERO,  ONE,  ZERO,  2.0_RK  &   ! 17: q2+2q4
    ], [4, 18])
    CS = ZERO
    CS(1, 1) = ONE   ! canonical: q[1] >= 0
    do i = 0, D_so3 - 1
      sgn = ONE - 2.0_RK * real(iand(ishft(leaf_id, -i), 1_IK), RK)
      CS(:, i + 2) = sgn * DIRS(:, mod(i, 18_IK))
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
!| Collect sigma candidates from saved optimal sequence z_opt (length nmol).
!  Returns ncand candidates — the M(M-1)/2 right siblings from the greedy descent.
!  For candidate ic at level cand_l(ic) with molecule cand_mol(ic):
!    - cand_G_pref(ic), cand_Cmat_pref(:,ic): accumulated G and Cmat BEFORE level cand_l(ic)
!    - cand_perm(:,ic): perm array for sub-matrix extraction (positions l+1..nmol are remaining mols)
!  Supports nsym=1 only (prefix uses symmetry 1 throughout).
!| Returns nsym for this block.
  pure function bb_block_nsym(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK)             :: res
    res = mol_block_nsym(q(q_POINTER_TO_Q_MOL))
  end function bb_block_nsym
!
!| Compute raw (non-Hungarian) F^a for SO3 region (d_so3, k_so3) into Fa_out(nmol,nmol).
  pure subroutine bb_block_fa_eval_region(q, W, d_so3, k_so3, Fa_out)
    integer(IK), intent(in)  :: q(*), d_so3, k_so3
    real(RK), intent(in)     :: W(*)
    real(RK), intent(out)    :: Fa_out(SO3BB_MAX_NMOL, SO3BB_MAX_NMOL)
    integer(IK)              :: nmol, nsym, i, j
    associate ( &
   &  qcov => q(INDEX_TO_Q_COV), &
   &  qmol => q_POINTER_TO_Q_MOL, &
   &  xcov => w_POINTER_TO_X_COV &
   &  )
      nmol = mol_block_nmol(q(qmol))
      nsym = mol_block_nsym(q(qmol))
      ! Use compact buffer: fa_matrix_eval_single needs stride=nmol
      block
        real(RK) :: Fa_tmp(nmol, nmol)
        call fa_matrix_eval_single(nmol, nsym, d_so3, k_so3, q(qcov), W(xcov), Fa_tmp)
        do j = 1, nmol
          do i = 1, nmol
            Fa_out(i, j) = Fa_tmp(i, j)
          end do
        end do
      end block
    end associate
  end subroutine bb_block_fa_eval_region
!
!| Compute raw F^a for a given CS (constraint matrix) directly, into Fa_out.
!  CS(4, ncs): ncs half-space constraints.  Fa_out(i,j) = -max_s CU(K_{i,j,s}, CS).
  pure subroutine bb_block_fa_eval_cs(q, W, ncs, CS, Fa_out)
    integer(IK), intent(in)  :: q(*), ncs
    real(RK), intent(in)     :: W(*), CS(4, ncs)
    real(RK), intent(out)    :: Fa_out(SO3BB_MAX_NMOL, SO3BB_MAX_NMOL)
    integer(IK)              :: nmol, nsym, i, j, s, k_base, cb_q, cl_q, I_mol, J_pos
    real(RK)                 :: Kij(4, 4), lij(4), Vij(4, 4), Cij(D, D)
    real(RK)                 :: ub_s, ub_max
    associate ( &
   &  qcov => q(INDEX_TO_Q_COV), &
   &  qmol => q_POINTER_TO_Q_MOL, &
   &  xcov => w_POINTER_TO_X_COV &
   &  )
      nmol   = mol_block_nmol(q(qmol))
      nsym   = mol_block_nsym(q(qmol))
      cb_q   = c_matrix_blocksize(q(qcov))
      cl_q   = cb_q * nmol
      do J_pos = 1, nmol
        do I_mol = 1, nmol
          ub_max = -RHUGE
          do s = 1, nsym
            k_base = cl_q * (J_pos - 1) + cb_q * (I_mol - 1) + DD * (s - 1) + 2
            call copy(DD, W(xcov + k_base - 1), Cij(1, 1))
            call build_K(Cij, Kij)
            call eigh4(Kij, lij, Vij)
            call constrained_upper(Kij, lij, Vij, CS, ncs, SO3_TOL, ub_s)
            if (ub_s > ub_max) ub_max = ub_s
          end do
          Fa_out(I_mol, J_pos) = -ub_max
        end do
      end do
    end associate
  end subroutine bb_block_fa_eval_cs
!
!| C_{ij} = max_s Tr(R q_rot K_{i,j,s}) — direct quadratic form at a specific quaternion.
!  No eigendecomposition; ~100× cheaper than bb_block_fa_eval_cs.
!  Use at SO3-BB leaves so all pairs share the same R (eliminates Weyl gap in assignment).
  pure subroutine bb_block_cij_at_q(q, W, q_rot, Cij_out)
    integer(IK), intent(in) :: q(*)
    real(RK), intent(in)    :: W(*), q_rot(4)
    real(RK), intent(out)   :: Cij_out(SO3BB_MAX_NMOL, SO3BB_MAX_NMOL)
    integer(IK) :: nmol, nsym, s, k_base, cb_q, cl_q, I_mol, J_pos
    real(RK)    :: Kij(4, 4), Cij_mat(D, D), val, val_max
    associate ( &
   &  qcov => q(INDEX_TO_Q_COV), &
   &  qmol => q_POINTER_TO_Q_MOL, &
   &  xcov => w_POINTER_TO_X_COV &
   &  )
      nmol = mol_block_nmol(q(qmol))
      nsym = mol_block_nsym(q(qmol))
      cb_q = c_matrix_blocksize(q(qcov))
      cl_q = cb_q * nmol
      do J_pos = 1, nmol
        do I_mol = 1, nmol
          val_max = -RHUGE
          do s = 1, nsym
            k_base = cl_q * (J_pos - 1) + cb_q * (I_mol - 1) + DD * (s - 1) + 2
            call copy(DD, W(xcov + k_base - 1), Cij_mat(1, 1))
            call build_K(Cij_mat, Kij)
            val = dot_product(q_rot, matmul(Kij, q_rot))
            if (val > val_max) val_max = val
          end do
          Cij_out(I_mol, J_pos) = val_max
        end do
      end do
    end associate
  end subroutine bb_block_cij_at_q
!
!| Mini sigma B&B at an SO3 leaf with explicit CS matrix (ncs half-space constraints).
!  Finds sigma* = argmax_sigma CU(K(sigma), CS) and returns its -CU value.
!  Fa_cs(i,j) = -max_s CU(K_{i,j,s}, CS): pre-computed individual-pair bounds for pruning.
!  Returns: neg_cu_out = -CU(K(sigma*), CS), perm_out = sigma*.
  pure subroutine bb_block_leaf_sigma_bb_cs(q, W, nmol, ncs, CS, Fa_cs, neg_cu_out, perm_out)
    integer(IK), intent(in)  :: q(*), nmol, ncs
    real(RK), intent(in)     :: W(*), CS(4, ncs), Fa_cs(SO3BB_MAX_NMOL, SO3BB_MAX_NMOL)
    real(RK), intent(out)    :: neg_cu_out
    integer(IK), intent(out) :: perm_out(SO3BB_MAX_NMOL)
    integer(IK), parameter   :: MXSTK = 2 * SO3BB_MAX_NMOL + 4
    integer(IK) :: stk_l(MXSTK), stk_j(MXSTK), sp
    integer(IK) :: l, j, m, s_var, nsym, best_s
    integer(IK) :: perm(SO3BB_MAX_NMOL)
    logical     :: used_pos(SO3BB_MAX_NMOL)
    real(RK)    :: G_stk(0:SO3BB_MAX_NMOL), Cmat_stk(DD, 0:SO3BB_MAX_NMOL)
    real(RK)    :: fa_stk(0:SO3BB_MAX_NMOL)
    real(RK)    :: G_tmp, Cmat_tmp(DD), ub_s, ub_best, cu_val, lb
    real(RK)    :: Kmat(4, 4), lam(4), Vmat(4, 4)
    associate( &
   &  qcov => q(INDEX_TO_Q_COV), &
   &  qmol => q_POINTER_TO_Q_MOL, &
   &  xcov => w_POINTER_TO_X_COV &
   &  )
      nsym = mol_block_nsym(q(qmol))
      neg_cu_out = RHUGE
      perm_out(1:nmol) = 0
      G_stk(0) = ZERO; Cmat_stk(:, 0) = ZERO; fa_stk(0) = ZERO
      perm(1:nmol) = 0; used_pos(1:nmol) = .false.
      sp = 1; stk_l(1) = 1; stk_j(1) = 1
      do while (sp > 0)
        l = stk_l(sp); j = stk_j(sp); sp = sp - 1
        if (perm(l) /= 0) then
          used_pos(perm(l)) = .false.; perm(l) = 0
        end if
        do while (j <= nmol .and. used_pos(j)); j = j + 1; end do
        if (j > nmol) cycle
        perm(l) = j; used_pos(j) = .true.
        if (sp < MXSTK) then; sp = sp + 1; stk_l(sp) = l; stk_j(sp) = j + 1; end if
        G_stk(l) = G_stk(l - 1); Cmat_stk(:, l) = Cmat_stk(:, l - 1)
        best_s = 1
        if (nsym > 1) then
          ub_best = -RHUGE
          do s_var = 1, nsym
            G_tmp = ZERO; Cmat_tmp = ZERO
            call c_matrix_add(q(qcov), j, l, s_var, W(xcov), G_tmp, Cmat_tmp)
            call build_K(reshape(Cmat_tmp, [D, D]), Kmat)
            call eigh4(Kmat, lam, Vmat)
            call constrained_upper(Kmat, lam, Vmat, CS, ncs, SO3_TOL, ub_s)
            if (ub_s > ub_best) then; ub_best = ub_s; best_s = s_var; end if
          end do
        end if
        call c_matrix_add(q(qcov), j, l, best_s, W(xcov), G_stk(l), Cmat_stk(:, l))
        fa_stk(l) = fa_stk(l - 1) + Fa_cs(l, j)
        m = nmol - l
        if (m > 0) then
          block
            real(RK)    :: Fa_sub(max(1, m), max(1, m)), Wh(max(6, 2 * m + 6))
            integer(IK) :: ia, ib, av(SO3BB_MAX_NMOL), nv
            nv = 0
            do ib = 1, nmol
              if (.not. used_pos(ib)) then; nv = nv + 1; av(nv) = ib; end if
            end do
            do ib = 1, m
              do ia = 1, m; Fa_sub(ia, ib) = Fa_cs(l + ia, av(ib)); end do
            end do
            call Hungarian(m, m, Fa_sub(1, 1), Wh(1))
            lb = fa_stk(l) + Wh(1)
          end block
        else
          lb = fa_stk(l)
        end if
        if (lb >= neg_cu_out) then
          used_pos(j) = .false.; perm(l) = 0; cycle
        end if
        if (l == nmol) then
          call build_K(reshape(Cmat_stk(:, l), [D, D]), Kmat)
          call eigh4(Kmat, lam, Vmat)
          call constrained_upper(Kmat, lam, Vmat, CS, ncs, SO3_TOL, cu_val)
          if (-cu_val < neg_cu_out) then
            neg_cu_out = -cu_val; perm_out(1:nmol) = perm(1:nmol)
          end if
        else
          if (sp < MXSTK) then; sp = sp + 1; stk_l(sp) = l + 1; stk_j(sp) = 1; end if
        end if
      end do
    end associate
  end subroutine bb_block_leaf_sigma_bb_cs
!
!| Like bb_block_unconstrained_eval but also returns the optimal unit quaternion q_opt.
  pure subroutine bb_block_unconstrained_eval_q(q, W, nmol, perm, neg_lmax_out, q_opt)
    integer(IK), intent(in)  :: q(*), nmol
    real(RK), intent(in)     :: W(*)
    integer(IK), intent(in)  :: perm(SO3BB_MAX_NMOL)
    real(RK), intent(out)    :: neg_lmax_out, q_opt(4)
    integer(IK)              :: i_mol, j_pos, s_var, nsym, best_s
    real(RK)                 :: G_leaf, Cmat_leaf(DD), G_tmp, Cmat_tmp(DD)
    real(RK)                 :: Kmat(4, 4), lam(4), Vmat(4, 4)
    associate( &
   &  qcov => q(INDEX_TO_Q_COV), &
   &  qmol => q_POINTER_TO_Q_MOL, &
   &  xcov => w_POINTER_TO_X_COV &
   &  )
      nsym = mol_block_nsym(q(qmol))
      G_leaf = ZERO; Cmat_leaf = ZERO
      do i_mol = 1, nmol
        j_pos = perm(i_mol)
        if (j_pos < 1 .or. j_pos > nmol) cycle
        best_s = 1
        if (nsym > 1) then
          block
            real(RK) :: lam_best
            lam_best = -RHUGE
            do s_var = 1, nsym
              G_tmp = ZERO; Cmat_tmp = ZERO
              call c_matrix_add(q(qcov), j_pos, i_mol, s_var, W(xcov), G_tmp, Cmat_tmp)
              call build_K(reshape(Cmat_tmp, [D, D]), Kmat)
              call eigh4(Kmat, lam, Vmat)
              if (lam(4) > lam_best) then; lam_best = lam(4); best_s = s_var; end if
            end do
          end block
        end if
        call c_matrix_add(q(qcov), j_pos, i_mol, best_s, W(xcov), G_leaf, Cmat_leaf)
      end do
      call build_K(reshape(Cmat_leaf, [D, D]), Kmat)
      call eigh4(Kmat, lam, Vmat)
      neg_lmax_out = -lam(4)
      q_opt = Vmat(:, 4)
      if (q_opt(1) < ZERO) q_opt = -q_opt
    end associate
  end subroutine bb_block_unconstrained_eval_q
!
!| Copy activity flags into flags(0:n_leaf-1) for saving.
  pure subroutine bb_block_get_act_flags(q, W, n_leaf, flags)
    integer(IK), intent(in)  :: q(*), n_leaf
    real(RK), intent(in)     :: W(*)
    real(RK), intent(out)    :: flags(0:*)
    integer(IK)              :: k, xact
    xact = q(INDEX_TO_X_ACT)
    do k = 0, n_leaf - 1
      flags(k) = W(xact + k)
    end do
  end subroutine bb_block_get_act_flags
!
!| Restore activity flags from flags(0:n_leaf-1).
  pure subroutine bb_block_set_act_flags(q, W, n_leaf, flags)
    integer(IK), intent(in)    :: q(*), n_leaf
    real(RK), intent(inout)    :: W(*)
    real(RK), intent(in)       :: flags(0:*)
    integer(IK)                :: k, xact
    xact = q(INDEX_TO_X_ACT)
    do k = 0, n_leaf - 1
      W(xact + k) = flags(k)
    end do
  end subroutine bb_block_set_act_flags
!
!| Activate leaf k (0-based).
  pure subroutine bb_block_activate_leaf(q, W, k)
    integer(IK), intent(in)  :: q(*), k
    real(RK), intent(inout)  :: W(*)
    W(q(INDEX_TO_X_ACT) + k) = ONE
  end subroutine bb_block_activate_leaf
!
  pure subroutine bb_block_collect_cands(q, W, z_opt, ncand, &
                                            cand_l, cand_mol, &
                                            cand_G_pref, cand_Cmat_pref, cand_perm)
    integer(IK), intent(in)  :: q(*)
    real(RK), intent(in)     :: W(*)
    integer(IK), intent(in)  :: z_opt(*)
    integer(IK), intent(out) :: ncand
    integer(IK), intent(out) :: cand_l(SO3BB_MAX_CAND)
    integer(IK), intent(out) :: cand_mol(SO3BB_MAX_CAND)
    real(RK), intent(out)    :: cand_G_pref(SO3BB_MAX_CAND)
    real(RK), intent(out)    :: cand_Cmat_pref(DD, SO3BB_MAX_CAND)
    integer(IK), intent(out) :: cand_perm(SO3BB_MAX_NMOL, SO3BB_MAX_CAND)
    integer(IK)              :: nmol, l, m, lll, ic, ip
    integer(IK)              :: jper(SO3BB_MAX_NMOL)
    logical                  :: used(SO3BB_MAX_NMOL)
    real(RK)                 :: G_pref, Cmat_pref(DD)
    associate ( &
   &  qcov  => q(INDEX_TO_Q_COV), &
   &  qmol  => q_POINTER_TO_Q_MOL, &
   &  qtree => q(INDEX_TO_Q_TREE), &
   &  xcov  => w_POINTER_TO_X_COV &
   &  )
      nmol  = mol_block_nmol(q(qmol))
      ncand = 0
      cand_l   = 0
      cand_mol = 0
      cand_perm = 0
      cand_G_pref = ZERO
      cand_Cmat_pref = ZERO
      call tree_sequence_to_permutation(q(qtree), z_opt, jper)
      G_pref    = ZERO
      Cmat_pref = ZERO
      used = .false.
      do l = 1, nmol - 1
        ! Enumerate alternative molecules at level l
        do m = 1, nmol
          if (.not. used(m) .and. m /= jper(l)) then
            ncand = ncand + 1
            if (ncand > SO3BB_MAX_CAND) then; ncand = SO3BB_MAX_CAND; return; end if
            ic = ncand
            cand_l(ic)   = l
            cand_mol(ic) = m
            cand_G_pref(ic)       = G_pref
            cand_Cmat_pref(:, ic) = Cmat_pref
            ! Build perm: prefix fills 1..l, then remaining = {jper(l..nmol)} \ {m}
            do lll = 1, l - 1
              cand_perm(lll, ic) = jper(lll)
            end do
            cand_perm(l, ic) = m
            ip = l + 1
            do lll = l, nmol
              if (jper(lll) /= m) then
                cand_perm(ip, ic) = jper(lll)
                ip = ip + 1
              end if
            end do
          end if
        end do
        ! Advance optimal prefix by level l (sym=1)
        call c_matrix_add(q(qcov), l, jper(l), 1_IK, W(xcov), G_pref, Cmat_pref)
        used(jper(l)) = .true.
      end do
    end associate
  end subroutine bb_block_collect_cands
!
!| Evaluate one sigma candidate against SO3 region (d_so3, k_so3).
!  Returns xL = W1^a_{d,k} - max_isym constrained_upper(K_{isym}, CS_{d,k}).
!  Candidate is prunable from region (d,k) when xL >= UB_adj.
!  Fa_dk(nmol,nmol): raw (non-Hungarian-reduced) F^a for region (d,k).
  pure subroutine bb_block_cand_xL(q, W, nmol, l, mol_alt, G_pref_in, Cmat_pref_in, &
                                      perm_cand, d_so3, k_so3, Fa_dk, xL_out)
    integer(IK), intent(in) :: q(*), nmol, l, mol_alt, d_so3, k_so3
    integer(IK), intent(in) :: perm_cand(SO3BB_MAX_NMOL)
    real(RK), intent(in)    :: W(*), G_pref_in, Cmat_pref_in(DD)
    ! Fa_dk is SO3BB_MAX_NMOL x SO3BB_MAX_NMOL; only first nmol x nmol block is used
    real(RK), intent(in)    :: Fa_dk(SO3BB_MAX_NMOL, SO3BB_MAX_NMOL)
    real(RK), intent(out)   :: xL_out
    integer(IK)             :: nsym, isym, m, i, j
    real(RK)                :: G_tmp, Cmat_tmp(DD), Kmat(4, 4), lam(4), Vmat(4, 4)
    real(RK)                :: CS(4, max(1, d_so3 + 1)), ub, max_ub, w1a
    real(RK)                :: Fa_compact(nmol, nmol)
    associate ( &
   &  qcov => q(INDEX_TO_Q_COV), &
   &  qmol => q_POINTER_TO_Q_MOL, &
   &  xcov => w_POINTER_TO_X_COV &
   &  )
      nsym = mol_block_nsym(q(qmol))
      m    = nmol - l
      call so3_decode_constraints(d_so3, k_so3, CS)
      ! Copy nmol x nmol block into compact layout for subm/Hungarian
      do j = 1, nmol
        do i = 1, nmol
          Fa_compact(i, j) = Fa_dk(i, j)
        end do
      end do
      ! W1^a: Hungarian on (m x m) sub-matrix of raw Fa_compact
      if (m > 0) then
        block
          real(RK) :: Fa_sub(max(1, m), max(1, m)), Wh(max(6, 2 * m + 6))
          call subm(l, nmol, 1_IK, perm_cand, Fa_compact, Fa_sub)
          call Hungarian(m, m, Fa_sub(1, 1), Wh(1))
          w1a = Wh(1)
        end block
      else
        w1a = ZERO
      end if
      ! max over symmetries of constrained_upper for tightest (most permissive) lower bound
      max_ub = -RHUGE
      do isym = 1, nsym
        G_tmp    = G_pref_in
        Cmat_tmp = Cmat_pref_in
        call c_matrix_add(q(qcov), l, mol_alt, isym, W(xcov), G_tmp, Cmat_tmp)
        call build_K(reshape(Cmat_tmp, [D, D]), Kmat)
        call eigh4(Kmat, lam, Vmat)
        call constrained_upper(Kmat, lam, Vmat, CS, d_so3 + 1, SO3_TOL, ub)
        if (ub > max_ub) max_ub = ub
      end do
      xL_out = w1a - max_ub
    end associate
  end subroutine bb_block_cand_xL
!
!| Full-sigma lower bound for SO3 region (d,k): Hungarian on the complete raw F^a matrix.
!  xL_out = min_sigma sum_i Fa_dk(i, sigma(i))  [Fa(i,j) = -constrained_upper(K_ij, CS)]
!  perm_out(i_mol) = j_pos (molecule i -> position j in optimal assignment; 0 if unassigned)
!  Prunable from region when xL_out >= UB_adj.
  pure subroutine bb_block_xL_root(nmol, Fa_dk, xL_out, perm_out)
    integer(IK), intent(in)  :: nmol
    real(RK), intent(in)     :: Fa_dk(SO3BB_MAX_NMOL, SO3BB_MAX_NMOL)
    real(RK), intent(out)    :: xL_out
    integer(IK), intent(out) :: perm_out(SO3BB_MAX_NMOL)
    integer(IK)              :: i, j
    block
      ! Wh layout: W(1)=cost, W(2..4)=work, W(5..n+4)=y(col potentials), W(n+5..)=work
      real(RK) :: Fa_compact(nmol, nmol), Wh(max(6, 2 * nmol + 6))
      real(RK) :: rc_min, rc_ij
      logical   :: col_used(nmol)
      do j = 1, nmol
        do i = 1, nmol
          Fa_compact(i, j) = Fa_dk(i, j)
        end do
      end do
      call Hungarian(nmol, nmol, Fa_compact(1, 1), Wh(1))
      xL_out = Wh(1)
      ! Extract assignment using reduced-cost zeros.
      ! Hungarian stores column potentials y(j) at Wh(4+j).
      ! Reduced-cost rc(i,j) = Fa(i,j) - u(i) - y(j), where u(i) = min_j(Fa(i,j)-y(j)).
      ! Optimal assignment (i->j): rc(i,j) = 0.
      perm_out(1:nmol) = 0_IK
      col_used(1:nmol) = .false.
      do i = 1, nmol
        rc_min = RHUGE
        do j = 1, nmol
          rc_ij = Fa_compact(i, j) - Wh(4 + j)
          if (rc_ij < rc_min) rc_min = rc_ij
        end do
        do j = 1, nmol
          if (.not. col_used(j)) then
            rc_ij = Fa_compact(i, j) - Wh(4 + j) - rc_min
            if (rc_ij < 1.0e-8_RK) then
              perm_out(i) = j
              col_used(j) = .true.
              exit
            end if
          end if
        end do
      end do
      ! Fallback: degenerate reduced-cost ties can leave some rows unassigned.
      ! Complete the permutation by assigning remaining unclaimed columns to
      ! unassigned rows (arbitrary choice — avoids partial-C-matrix λmax bug).
      block
        integer(IK) :: j_free
        j_free = 1
        do i = 1, nmol
          if (perm_out(i) == 0) then
            do while (j_free <= nmol)
              if (.not. col_used(j_free)) exit
              j_free = j_free + 1
            end do
            if (j_free <= nmol) then
              perm_out(i) = j_free
              col_used(j_free) = .true.
            end if
          end if
        end do
      end block
    end block
  end subroutine bb_block_xL_root
!
!| Leaf evaluation: given assignment perm (i_mol -> j_pos), compute
!  neg_ub_out = -constrained_upper(K_combined, CS_{d,k}).
!  Constrained CU keeps xL and W(UB) in the same comparison space, enabling SO3 branch pruning.
  pure subroutine bb_block_leaf_eval(q, W, nmol, d_so3, k_so3, perm, neg_ub_out)
    integer(IK), intent(in)  :: q(*), nmol, d_so3, k_so3
    real(RK), intent(in)     :: W(*)
    integer(IK), intent(in)  :: perm(SO3BB_MAX_NMOL)
    real(RK), intent(out)    :: neg_ub_out
    integer(IK)              :: i_mol, j_pos, s, nsym, best_s
    real(RK)                 :: G_leaf, Cmat_leaf(DD), G_tmp, Cmat_tmp(DD)
    real(RK)                 :: Kmat(4, 4), lam(4), Vmat(4, 4), ub_cur, ub_best, ub_leaf
    real(RK)                 :: CS(4, max(1, d_so3 + 1))
    associate ( &
   &  qcov => q(INDEX_TO_Q_COV), &
   &  qmol => q_POINTER_TO_Q_MOL, &
   &  xcov => w_POINTER_TO_X_COV &
   &  )
      nsym   = mol_block_nsym(q(qmol))
      call so3_decode_constraints(d_so3, k_so3, CS)
      G_leaf = ZERO
      Cmat_leaf = ZERO
      do i_mol = 1, nmol
        j_pos = perm(i_mol)
        if (j_pos < 1 .or. j_pos > nmol) cycle
        best_s = 1
        if (nsym > 1) then
          ub_best = -RHUGE
          do s = 1, nsym
            G_tmp = ZERO; Cmat_tmp = ZERO
            call c_matrix_add(q(qcov), j_pos, i_mol, s, W(xcov), G_tmp, Cmat_tmp)
            call build_K(reshape(Cmat_tmp, [D, D]), Kmat)
            call eigh4(Kmat, lam, Vmat)
            call constrained_upper(Kmat, lam, Vmat, CS, d_so3 + 1, SO3_TOL, ub_cur)
            if (ub_cur > ub_best) then; ub_best = ub_cur; best_s = s; end if
          end do
        end if
        call c_matrix_add(q(qcov), j_pos, i_mol, best_s, W(xcov), G_leaf, Cmat_leaf)
      end do
      call build_K(reshape(Cmat_leaf, [D, D]), Kmat)
      call eigh4(Kmat, lam, Vmat)
      call constrained_upper(Kmat, lam, Vmat, CS, d_so3 + 1, SO3_TOL, ub_leaf)
      neg_ub_out = -ub_leaf
    end associate
  end subroutine bb_block_leaf_eval
!
!| Mini sigma B&B at a single SO3 leaf: find sigma* = argmax_sigma constrained_upper(K(sigma), CS_{d,k}).
!  Uses Fa_dk (raw, non-Hungarian-reduced) for Hungarian lower bounds on partial assignments.
!  Returns the best permutation perm_out (mol->pos) and its -constrained_upper value neg_cu_out.
!  When D_CONV is large enough that R* lies interior to the leaf containing R*, constrained_upper = lambda_max exactly.
  pure subroutine bb_block_leaf_sigma_bb(q, W, nmol, d_so3, k_so3, Fa_dk, neg_cu_out, perm_out)
    integer(IK), intent(in)  :: q(*), nmol, d_so3, k_so3
    real(RK), intent(in)     :: W(*), Fa_dk(SO3BB_MAX_NMOL, SO3BB_MAX_NMOL)
    real(RK), intent(out)    :: neg_cu_out
    integer(IK), intent(out) :: perm_out(SO3BB_MAX_NMOL)
    integer(IK), parameter   :: MXSTK = 2 * SO3BB_MAX_NMOL + 4
    integer(IK) :: stk_l(MXSTK), stk_j(MXSTK), sp
    integer(IK) :: l, j, m, s_var, nsym, best_s
    integer(IK) :: perm(SO3BB_MAX_NMOL)
    logical     :: used_pos(SO3BB_MAX_NMOL)
    real(RK)    :: G_stk(0:SO3BB_MAX_NMOL), Cmat_stk(DD, 0:SO3BB_MAX_NMOL)
    real(RK)    :: fa_stk(0:SO3BB_MAX_NMOL)
    real(RK)    :: G_tmp, Cmat_tmp(DD), ub_s, ub_best, cu_val, lb
    real(RK)    :: Kmat(4, 4), lam(4), Vmat(4, 4)
    real(RK)    :: CS(4, max(1, d_so3 + 1))
    associate( &
   &  qcov => q(INDEX_TO_Q_COV), &
   &  qmol => q_POINTER_TO_Q_MOL, &
   &  xcov => w_POINTER_TO_X_COV &
   &  )
      nsym = mol_block_nsym(q(qmol))
      call so3_decode_constraints(d_so3, k_so3, CS)
      neg_cu_out = RHUGE
      perm_out(1:nmol) = 0
      G_stk(0) = ZERO; Cmat_stk(:, 0) = ZERO; fa_stk(0) = ZERO
      perm(1:nmol) = 0; used_pos(1:nmol) = .false.
      ! Push root: level 1, try position 1 first
      sp = 1; stk_l(1) = 1; stk_j(1) = 1
      do while (sp > 0)
        l = stk_l(sp); j = stk_j(sp); sp = sp - 1
        ! Clear previous assignment at level l
        if (perm(l) /= 0) then
          used_pos(perm(l)) = .false.
          perm(l) = 0
        end if
        ! Advance j to next unused position
        do while (j <= nmol .and. used_pos(j))
          j = j + 1
        end do
        if (j > nmol) cycle  ! no positions left at this level — backtrack
        ! Assign molecule l to position j
        perm(l) = j; used_pos(j) = .true.
        ! Push continuation (try j+1 at same level on return)
        if (sp < MXSTK) then
          sp = sp + 1; stk_l(sp) = l; stk_j(sp) = j + 1
        end if
        ! Accumulate prefix K for level l: choose symmetry maximising constrained_upper(K_{l,j,s}, CS)
        G_stk(l) = G_stk(l - 1); Cmat_stk(:, l) = Cmat_stk(:, l - 1)
        best_s = 1
        if (nsym > 1) then
          ub_best = -RHUGE
          do s_var = 1, nsym
            G_tmp = ZERO; Cmat_tmp = ZERO
            call c_matrix_add(q(qcov), j, l, s_var, W(xcov), G_tmp, Cmat_tmp)
            call build_K(reshape(Cmat_tmp, [D, D]), Kmat)
            call eigh4(Kmat, lam, Vmat)
            call constrained_upper(Kmat, lam, Vmat, CS, d_so3 + 1, SO3_TOL, ub_s)
            if (ub_s > ub_best) then; ub_best = ub_s; best_s = s_var; end if
          end do
        end if
        call c_matrix_add(q(qcov), j, l, best_s, W(xcov), G_stk(l), Cmat_stk(:, l))
        fa_stk(l) = fa_stk(l - 1) + Fa_dk(l, j)
        ! Lower bound: prefix Fa cost + Hungarian on remaining sub-matrix
        m = nmol - l
        if (m > 0) then
          block
            real(RK)    :: Fa_sub(max(1, m), max(1, m)), Wh(max(6, 2 * m + 6))
            integer(IK) :: ia, ib, av(SO3BB_MAX_NMOL), nv
            nv = 0
            do ib = 1, nmol
              if (.not. used_pos(ib)) then; nv = nv + 1; av(nv) = ib; end if
            end do
            do ib = 1, m
              do ia = 1, m
                Fa_sub(ia, ib) = Fa_dk(l + ia, av(ib))
              end do
            end do
            call Hungarian(m, m, Fa_sub(1, 1), Wh(1))
            lb = fa_stk(l) + Wh(1)
          end block
        else
          lb = fa_stk(l)
        end if
        ! Prune if lower bound cannot improve current best
        if (lb >= neg_cu_out) then
          used_pos(j) = .false.; perm(l) = 0
          sp = sp - 1  ! remove continuation pushed above
          cycle
        end if
        if (l == nmol) then
          ! Complete assignment: evaluate constrained_upper(K_combined, CS)
          call build_K(reshape(Cmat_stk(:, l), [D, D]), Kmat)
          call eigh4(Kmat, lam, Vmat)
          call constrained_upper(Kmat, lam, Vmat, CS, d_so3 + 1, SO3_TOL, cu_val)
          if (-cu_val < neg_cu_out) then
            neg_cu_out = -cu_val
            perm_out(1:nmol) = perm(1:nmol)
          end if
          ! Continuation on stack will try j+1 at this level
        else
          ! Descend to level l+1
          if (sp < MXSTK) then
            sp = sp + 1; stk_l(sp) = l + 1; stk_j(sp) = 1
          end if
        end if
      end do
    end associate
  end subroutine bb_block_leaf_sigma_bb
!
!| Compute unconstrained -lambda_max(K_combined(perm)) for exact RMSD verification.
!  perm(i_mol) = j_pos (molecule -> position mapping).
  pure subroutine bb_block_unconstrained_eval(q, W, nmol, perm, neg_lmax_out)
    integer(IK), intent(in)  :: q(*), nmol
    real(RK), intent(in)     :: W(*)
    integer(IK), intent(in)  :: perm(SO3BB_MAX_NMOL)
    real(RK), intent(out)    :: neg_lmax_out
    integer(IK)              :: i_mol, j_pos, s_var, nsym, best_s
    real(RK)                 :: G_leaf, Cmat_leaf(DD), G_tmp, Cmat_tmp(DD)
    real(RK)                 :: Kmat(4, 4), lam(4), Vmat(4, 4)
    associate( &
   &  qcov => q(INDEX_TO_Q_COV), &
   &  qmol => q_POINTER_TO_Q_MOL, &
   &  xcov => w_POINTER_TO_X_COV &
   &  )
      nsym = mol_block_nsym(q(qmol))
      G_leaf = ZERO; Cmat_leaf = ZERO
      do i_mol = 1, nmol
        j_pos = perm(i_mol)
        if (j_pos < 1 .or. j_pos > nmol) cycle
        best_s = 1
        if (nsym > 1) then
          block
            real(RK) :: lam_best
            lam_best = -RHUGE
            do s_var = 1, nsym
              G_tmp = ZERO; Cmat_tmp = ZERO
              call c_matrix_add(q(qcov), j_pos, i_mol, s_var, W(xcov), G_tmp, Cmat_tmp)
              call build_K(reshape(Cmat_tmp, [D, D]), Kmat)
              call eigh4(Kmat, lam, Vmat)
              if (lam(4) > lam_best) then; lam_best = lam(4); best_s = s_var; end if
            end do
          end block
        end if
        call c_matrix_add(q(qcov), j_pos, i_mol, best_s, W(xcov), G_leaf, Cmat_leaf)
      end do
      call build_K(reshape(Cmat_leaf, [D, D]), Kmat)
      call eigh4(Kmat, lam, Vmat)
      neg_lmax_out = -lam(4)
    end associate
  end subroutine bb_block_unconstrained_eval
!
!| Unconstrained F^a: Fa_out(i,j) = -max_s λ_max(K_{i,j,s}). No CS constraint needed.
!  Same inner loop as bb_block_fa_eval_cs but skips constrained_upper (cheap, ~100x faster).
  pure subroutine bb_block_fa_eval_unconstrained(q, W, Fa_out)
    integer(IK), intent(in) :: q(*)
    real(RK), intent(in)    :: W(*)
    real(RK), intent(out)   :: Fa_out(SO3BB_MAX_NMOL, SO3BB_MAX_NMOL)
    integer(IK) :: nmol, nsym, s, k_base, cb_q, cl_q, I_mol, J_pos
    real(RK)    :: Kij(4, 4), lij(4), Vij(4, 4), Cij(D, D)
    real(RK)    :: ub_s, ub_max
    associate ( &
   &  qcov => q(INDEX_TO_Q_COV), &
   &  qmol => q_POINTER_TO_Q_MOL, &
   &  xcov => w_POINTER_TO_X_COV &
   &  )
      nmol   = mol_block_nmol(q(qmol))
      nsym   = mol_block_nsym(q(qmol))
      cb_q   = c_matrix_blocksize(q(qcov))
      cl_q   = cb_q * nmol
      do J_pos = 1, nmol
        do I_mol = 1, nmol
          ub_max = -RHUGE
          do s = 1, nsym
            k_base = cl_q * (J_pos - 1) + cb_q * (I_mol - 1) + DD * (s - 1) + 2
            call copy(DD, W(xcov + k_base - 1), Cij(1, 1))
            call build_K(Cij, Kij)
            call eigh4(Kij, lij, Vij)
            ub_s = lij(4)
            if (ub_s > ub_max) ub_max = ub_s
          end do
          Fa_out(I_mol, J_pos) = -ub_max
        end do
      end do
    end associate
  end subroutine bb_block_fa_eval_unconstrained
!
!| Accumulate covariance-matrix contribution from one block's permutation.
!  G_inout and Cmat_inout must be initialized to zero before the first call across blocks.
  pure subroutine bb_block_cmat_add_perm(q, W, nmol, perm, G_inout, Cmat_inout)
    integer(IK), intent(in)    :: q(*), nmol
    real(RK), intent(in)       :: W(*)
    integer(IK), intent(in)    :: perm(SO3BB_MAX_NMOL)
    real(RK), intent(inout)    :: G_inout, Cmat_inout(DD)
    integer(IK) :: i_mol, j_pos, s_var, nsym, best_s
    real(RK)    :: G_tmp, Cmat_tmp(DD)
    real(RK)    :: Kmat(4, 4), lam(4), Vmat(4, 4)
    associate( &
   &  qcov => q(INDEX_TO_Q_COV), &
   &  qmol => q_POINTER_TO_Q_MOL, &
   &  xcov => w_POINTER_TO_X_COV &
   &  )
      nsym = mol_block_nsym(q(qmol))
      do i_mol = 1, nmol
        j_pos = perm(i_mol)
        if (j_pos < 1 .or. j_pos > nmol) cycle
        best_s = 1
        if (nsym > 1) then
          block
            real(RK) :: lam_best
            lam_best = -RHUGE
            do s_var = 1, nsym
              G_tmp = ZERO; Cmat_tmp = ZERO
              call c_matrix_add(q(qcov), j_pos, i_mol, s_var, W(xcov), G_tmp, Cmat_tmp)
              call build_K(reshape(Cmat_tmp, [D, D]), Kmat)
              call eigh4(Kmat, lam, Vmat)
              if (lam(4) > lam_best) then; lam_best = lam(4); best_s = s_var; end if
            end do
          end block
        end if
        call c_matrix_add(q(qcov), j_pos, i_mol, best_s, W(xcov), G_inout, Cmat_inout)
      end do
    end associate
  end subroutine bb_block_cmat_add_perm
!
!| Compute -lambda_max and optimal quaternion from a pre-combined covariance-matrix vector.
  pure subroutine bb_block_eval_cmat(Cmat, neg_lmax_out, q_opt)
    real(RK), intent(in)  :: Cmat(DD)
    real(RK), intent(out) :: neg_lmax_out, q_opt(4)
    real(RK) :: Kmat(4, 4), lam(4), Vmat(4, 4)
    call build_K(reshape(Cmat, [D, D]), Kmat)
    call eigh4(Kmat, lam, Vmat)
    neg_lmax_out = -lam(4)
    q_opt = Vmat(:, 4)
    if (q_opt(1) < ZERO) q_opt = -q_opt
  end subroutine bb_block_eval_cmat
!
end module mod_bb_block
