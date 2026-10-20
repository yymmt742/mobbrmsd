!| Manage multiple bb_blocks and execute multi-component Branch-and-Bound.
module mod_bb_list
  use mod_params, only: IK, RK, ONE => RONE, TWO => RTWO, HALF => RHALF, ZERO => RZERO, RHUGE
  use mod_dimspec_functions, only: D, DD, compute_com
  use mod_bb_block
  use mod_rotation
  implicit none
  private
  public :: bb_list
  public :: bb_list_init
  public :: bb_list_memsize
  public :: bb_list_n_block
  public :: bb_list_n_atoms
  public :: bb_list_log_n_nodes
  public :: bb_list_setup
  public :: bb_list_run
  public :: bb_list_swap_y
  public :: bb_list_swap_indices
  public :: bb_list_rotation_matrix
  public :: bb_list_is_finished
  public :: bb_list_destroy
  public :: bb_list_INDEX_TO_AUTOCORR
  public :: bb_list_INDEX_TO_UPPERBOUND
  public :: bb_list_INDEX_TO_LOWERBOUND
  public :: bb_list_INDEX_TO_N_EVAL
  public :: bb_list_INDEX_TO_LOG_N_COMB
  public :: bb_list_run_so3bb
!
  integer(IK), parameter :: header_size = 1
  integer(IK), parameter :: bb_list_NUMBER_OF_SPEACIES = 1 ! number of block
!
  integer(IK), parameter :: header_sttsize = 1
  integer(IK), parameter :: bb_list_INDEX_TO_SPEACIES = 1
  integer(IK), parameter :: bb_list_INDEX_TO_BESTSTATE = 2 ! pointer to best state vector
!
  integer(IK), parameter :: bb_list_INDEX_TO_AUTOCORR = 1
  integer(IK), parameter :: bb_list_INDEX_TO_UPPERBOUND = 2
  integer(IK), parameter :: bb_list_INDEX_TO_LOWERBOUND = 3
  integer(IK), parameter :: bb_list_INDEX_TO_N_EVAL = 4
  integer(IK), parameter :: bb_list_INDEX_TO_LOG_N_COMB = 5
  integer(IK), parameter :: header_memsize = 5
!| This derived type is mainly used for passing during initialization.
  type bb_list
    sequence
    integer(IK), allocatable :: q(:)
    !! integer array
    integer(IK), allocatable :: s(:)
    !! work integer array
  end type bb_list
!
!| Constructer
  interface bb_list
    module procedure bb_list_new
  end interface bb_list
!
contains
!| Constructer
  pure function bb_list_new(n, blk) result(res)
    integer, intent(in)        :: n
    type(bb_block), intent(in) :: blk(n)
    type(bb_list)              :: res
    call bb_list_init(res, n, blk)
  end function bb_list_new
!
!| Constructer
  pure subroutine bb_list_init(this, n, blk)
    type(bb_list), intent(inout) :: this
    integer, intent(in)          :: n
    type(bb_block), intent(in)   :: blk(n)
    integer(IK)                  :: q(header_size), s(header_sttsize)
    integer(IK)                  :: pq(n), pa(n), px(n), ps(n), pw(n)
    integer(IK)                  :: i, j, nstat
    associate ( &
   &  nb => q(bb_list_NUMBER_OF_SPEACIES), &
   &  sb => s(bb_list_INDEX_TO_SPEACIES) &
   &  )
      nb = SIZE(blk)
      sb = 0
!
      j = header_size + 5 * nb + 1
      do i = 1, nb
        pq(i) = j
        j = j + SIZE(blk(i)%q)
      end do
      nstat = SUM([(bb_block_statesize(blk(i)%q), i=1, nb)])
      j = header_sttsize + nstat + 1
      do i = 1, nb
        ps(i) = j
        j = j + SIZE(blk(i)%s)
      end do
      j = header_memsize + 1
      do i = 1, nb
        pw(i) = j
        j = j + bb_block_memsize(blk(i)%q) + bb_block_worksize(blk(i)%q)
      end do
      j = 1
      do i = 1, nb
        px(i) = j
        j = j + bb_block_molsize(blk(i)%q)
      end do
      j = 1
      do i = 1, nb
        pa(i) = j
        j = j + bb_block_natm(blk(i)%q)
      end do
!
      allocate (this%q, source=[q, pq, ps, pw, px, pa, [(blk(i)%q, i=1, SIZE(blk))]])
      allocate (this%s, source=[s, [(-1, i=1, nstat)], [(blk(i)%s, i=1, SIZE(blk))]])
    end associate
  end subroutine bb_list_init
!
!| Inquire worksize of f_matrix.
  pure function bb_list_memsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! bb_block.
    integer(IK)             :: res, i, j
    associate (n => q(bb_list_NUMBER_OF_SPEACIES))
      res = header_memsize
      j = q_pointer(q)
      do i = 1, n
        res = res + bb_block_memsize(q(q(j))) + bb_block_worksize(q(q(j)))
        j = j + 1
      end do
    end associate
  end function bb_list_memsize
!
!| Setup
  pure subroutine bb_list_setup(q, s, X, Y, W, remove_com, sort_by_g)
    integer(IK), intent(in)       :: q(*)
    !! header
    integer(IK), intent(inout)    :: s(*)
    !! state
    real(RK), intent(in)          :: X(*)
    !! reference coordinate
    real(RK), intent(in)          :: Y(*)
    !! target coordinate
    real(RK), intent(inout)       :: W(*)
    !! work array
    logical, intent(in), optional :: remove_com
    !! if true, remove centroids.
    !  default [.true.]
    logical, intent(in), optional :: sort_by_g
    !! if true, row is sorted respect to G of reference coordinate.
    !  default [.true.]
    real(RK)                      :: CX(D), CY(D)
    !! centroids
    integer(IK)                   :: i, ps, pq, px, pw, n_atoms
    associate ( &
       n_block => q(bb_list_NUMBER_OF_SPEACIES), &
   &   sb => s(bb_list_INDEX_TO_SPEACIES), &
   &   ac => W(bb_list_INDEX_TO_AUTOCORR), &
   &   ub => W(bb_list_INDEX_TO_UPPERBOUND), &
   &   lb => W(bb_list_INDEX_TO_LOWERBOUND), &
   &   nv => W(bb_list_INDEX_TO_N_EVAL), &
   &   cm => W(bb_list_INDEX_TO_LOG_N_COMB) &
   &  )
      sb = 0
      ub = ZERO
      !lb = -RHUGE
      nv = ZERO
      ps = s_pointer(q)
      px = x_pointer(q)
      pw = w_pointer(q)
      pq = q_pointer(q)
!
      n_atoms = bb_list_n_atoms(q)
!
      if (PRESENT(remove_com)) then
        if (remove_com) then
          call compute_com(D, n_atoms, X, CX)
          call compute_com(D, n_atoms, Y, CY)
        else
          CX = ZERO; CY = ZERO
        end if
      else
        call compute_com(D, n_atoms, X, CX)
        call compute_com(D, n_atoms, Y, CY)
      end if
!
      do concurrent(i=0:n_block - 1)
        call bb_block_setup( &
       &  q(q(pq + i)), &
       &  X(q(px + i)), &
       &  Y(q(px + i)), &
       &  CX, CY, &
       &  s(q(ps + i)), W(q(pw + i)), &
       &  zfill=(i == 0),&
       &  sort_by_g=sort_by_g &
       & )
      end do
!
      ac = ZERO
      do i = n_block - 1, 0, -1
        call bb_block_set_ub_offset(W(q(pw + i)), ac)
        ac = ac + bb_block_lowerbound(W(q(pw + i)))
      end do
      ac = ZERO
      do i = 0, n_block - 1
        ac = ac + bb_block_autocorr(q(q(pq + i)), W(q(pw + i)))
      end do
!
      lb = -HALF * ac
!
      cm = ZERO
      do i = 0, n_block - 1
        cm = cm + bb_block_log_ncomb(q(q(pq + i)))
      end do
      call save_state(q(pq), q(ps), q, s)
    end associate
  end subroutine bb_list_setup
!
!| run branch and bound
  pure subroutine bb_list_run(q, s, W, cutoff, ub_cutoff, difflim, maxeval, difflim_absolute)
    integer(IK), intent(in)           :: q(*)
    !! header
    integer(IK), intent(inout)        :: s(*)
    !! state
    real(RK), intent(inout)           :: W(*)
    !! work array
    real(RK), intent(in), optional    :: cutoff
    !! The search ends when lowerbound is determined
    !  to be greater than to cutoff (in RMSD).
    real(RK), intent(in), optional    :: ub_cutoff
    !! The search ends when lowerbound is determined
    !  to be greater than to cutoff (in RMSD).
    real(RK), intent(in), optional    :: difflim
    !! The search ends when the difference
    !  between the lower and upper gap is less than
    !  \(\text{threshold} = (G / 2) * \text{difflim}^2\).
    !  default = 0.0.
    integer(IK), intent(in), optional :: maxeval
    !! The search ends when ncount exceeds maxiter.
    !  If maxeval=0, run only once, and early return.
    logical, intent(in), optional     :: difflim_absolute
    !! If True, use absolute difflim value for diff threshold.
    !  Since the gap between the upperbound and lowerbound corresponds to SD,
    !  difflim is converted to the RMSD scale, such that
    !  \(\text{threshold} = \text{difflim}^2 * n_atoms\).
    !  default False.
    real(RK)                          :: coff, ucut, diff, nlim
    integer(IK)                       :: pq, ps, pw
    associate ( &
   &   b => s(bb_list_INDEX_TO_SPEACIES), &
   &   ac => W(bb_list_INDEX_TO_AUTOCORR), &
   &   ub => W(bb_list_INDEX_TO_UPPERBOUND), &
   &   lb => W(bb_list_INDEX_TO_LOWERBOUND), &
   &   nv => W(bb_list_INDEX_TO_N_EVAL) &
   &  )
      b = MAX(b, 1)
      pq = q_pointer(q)
      ps = s_pointer(q)
      pw = w_pointer(q)
!
      if (PRESENT(cutoff)) then
        coff = HALF * (cutoff**2 * bb_list_n_atoms(q) - ac)
      else
        coff = RHUGE
      end if
!
      if (PRESENT(ub_cutoff)) then
        ucut = HALF * (ub_cutoff**2 * bb_list_n_atoms(q) - ac)
      else
        ucut = RHUGE
      end if
!
      if (PRESENT(difflim)) then
        if (PRESENT(difflim_absolute)) then
          if (difflim_absolute) then
            diff = MAX(ZERO, difflim**2 * bb_list_n_atoms(q)) ! use absolute delta (as RMSD).
          else
            diff = MAX(ZERO, HALF * ac * difflim) ! use relative delta.
          end if
        else
          diff = MAX(ZERO, HALF * ac * difflim) ! use relative delta.
        end if
      else
        diff = ZERO
      end if
!
      if (PRESENT(maxeval)) then
        if (maxeval == 0) then
          call run_bb(q(pq), q(ps), q(pw), q, s, W) ! run only once, and early return.
          return
        elseif (maxeval > 0) then
          nlim = real(maxeval, RK)  ! finite run
        else
          nlim = RHUGE ! unlimited run if maxeval < 0
        end if
      else
        nlim = RHUGE ! unlimited run
      end if
!
      call update_lowerbound(b, q(pq), q(ps), q(pw), q, s, W)
!
      do while (nv < nlim &
          .and. lb < coff &
     &    .and. lb + diff <= ub)
        call run_bb(q(pq), q(ps), q(pw), q, s, W)
        if (bb_list_is_finished(q, s) .or. ub >= ucut) exit
      end do
    end associate
  end subroutine bb_list_run
!
  pure subroutine run_bb(pq, ps, pw, q, s, W)
    integer(IK), intent(in)    :: pq(*), ps(*), pw(*), q(*)
    integer(IK), intent(inout) :: s(*)
    real(RK), intent(inout)    :: W(*)
    associate ( &
   &   n => q(bb_list_NUMBER_OF_SPEACIES), &
   &   b => s(bb_list_INDEX_TO_SPEACIES), &
   &   ub => W(bb_list_INDEX_TO_UPPERBOUND), &
   &   lb => W(bb_list_INDEX_TO_LOWERBOUND), &
   &   nv => W(bb_list_INDEX_TO_N_EVAL) &
   &  )
!
!     Expansion process
!
      do
        call bb_block_descend(ub, q(pq(b)), s(ps(b)), W(pw(b)))
        if (b == n .or. bb_block_tree_is_empty(q(pq(b)), s(ps(b)))) exit
        b = b + 1
        call bb_block_inheritance(q(pq(b)), s(ps(b)), W(pw(b)), &
       &                          q(pq(b - 1)), s(ps(b - 1)), W(pw(b - 1)))
      end do
!
!     Update upperbound and state
!
      if (bb_block_is_bottom(q(pq(b)), s(ps(b))) .and. b == n) then
        block
          real(RK) :: cv
          cv = bb_block_current_value(q(pq(b)), s(ps(b)), W(pw(b)))
          if (ub > cv) then
            ub = cv
            call save_state(pq, ps, q, s)
            if (bb_block_dmax(q(pq(1))) > 0) &
           &  call bb_list_so3_try_prune(ub, pq, pw, q, W)
          end if
        end block
      end if
!
!     Update lowerbound
!
      call update_lowerbound(b, pq, ps, pw, q, s, W)
!
!     ascend process
!
      do
        call bb_block_ascend(ub, q(pq(b)), s(ps(b)), W(pw(b)))
        if (b == 1 .or. bb_block_is_left(ub, q(pq(b)), s(ps(b)), W(pw(b)))) exit
        b = b - 1
      end do
!
      block
        integer(IK) :: i
        nv = ZERO
        do i = 1, n
          nv = nv + bb_block_evaluation_count(W(pw(i)))
        end do
      end block
    end associate
  end subroutine run_bb
!
!| Globally prune SO3 leaves where W1G_k >= UB_adj for block 1.
!  Uses block 1's W1G values (which encode the tightest per-block bound since
!  UB_adj_1 = UB - sum(LB_2..n)).  Pruning is applied to all blocks simultaneously.
  pure subroutine bb_list_so3_try_prune(ub, pq, pw, q, W)
    real(RK), intent(in)    :: ub
    integer(IK), intent(in) :: pq(*), pw(*), q(*)
    real(RK), intent(inout) :: W(*)
    integer(IK)             :: k, n_leaf, n_leaf_out, n, i
    real(RK)                :: ub_adj_1
!
    if (bb_block_dmax(q(pq(1))) == 0) return  ! D=0, no SO3 partition
    n_leaf = bb_block_n_leaf(q(pq(1)))
    if (n_leaf == 0) return
!
    ub_adj_1 = bb_block_ub_adj(ub, W(pw(1)))
    n = q(bb_list_NUMBER_OF_SPEACIES)
!
    block
      real(RK) :: w1g_all(max(1, n_leaf))
      call bb_block_get_w1g_all(q(pq(1)), W(pw(1)), n_leaf_out, w1g_all)
      do k = 0, n_leaf - 1
        if (w1g_all(k + 1) >= ub_adj_1) then
          ! Leaf k is globally pruned — deactivate in all blocks
          do i = 1, n
            call bb_block_deactivate_leaf(q(pq(i)), W(pw(i)), k)
          end do
        end if
      end do
    end block
  end subroutine bb_list_so3_try_prune
!
  pure subroutine update_lowerbound(n, pq, ps, pw, q, s, W)
    integer(IK), intent(in)    :: n, pq(n), ps(n), pw(n)
    integer(IK), intent(in)    :: q(*), s(*)
    real(RK), intent(inout)    :: W(*)
    real(RK)                   :: lv
    integer(IK)                :: b
    associate ( &
   &  ub => W(bb_list_INDEX_TO_UPPERBOUND), &
   &  lb => W(bb_list_INDEX_TO_LOWERBOUND) &
   &  )
      lv = RHUGE
      do b = 1, n
        lv = MIN(lv, bb_block_lowest_value(q(pq(b)), s(ps(b)), W(pw(b))))
      end do
      lb = MIN(MAX(lb, lv), ub)
    end associate
  end subroutine update_lowerbound
!
  pure subroutine save_state(pq, ps, q, s)
    integer(IK), intent(in)    :: pq(*), ps(*)
    integer(IK), intent(in)    :: q(*)
    integer(IK), intent(inout) :: s(*)
    integer(IK)                :: i, j
    associate (n => q(bb_list_NUMBER_OF_SPEACIES))
      j = bb_list_INDEX_TO_BESTSTATE
      do i = 1, n
        call bb_block_save_state(q(pq(i)), s(ps(i)), s(j))
        j = j + bb_block_statesize(q(pq(i)))
      end do
    end associate
  end subroutine save_state
!
!| Swap target coordinate.
  pure subroutine bb_list_swap_y(q, s, Y)
    integer(IK), intent(in) :: q(*)
    !! header
    integer(IK), intent(in) :: s(*)
    !! state
    real(RK), intent(inout) :: Y(*)
    !! target coordinate
    integer(IK)             :: i, pb, pq, ps, px
    associate (n_block => q(bb_list_NUMBER_OF_SPEACIES))
      px = x_pointer(q)
      ps = s_pointer(q)
      pq = q_pointer(q)
      pb = bb_list_INDEX_TO_BESTSTATE
!
      do i = 0, n_block - 1
        call bb_block_swap_y(q(q(pq + i)), s(q(ps + i)), s(pb), Y(q(px + i)))
        pb = pb + bb_block_statesize(q(q(pq + i)))
      end do
    end associate
  end subroutine bb_list_swap_y
!
!| Swap target coordinate.
  pure subroutine bb_list_swap_indices(q, s, IX, base)
    integer(IK), intent(in)           :: q(*)
    !! header
    integer(IK), intent(in)           :: s(*)
    !! state
    integer(IK), intent(inout)        :: IX(*)
    !! swap indices
    integer(IK), intent(in), optional :: base
    !! manual index base, default 1.
    integer(IK)                :: i, pb, pq, ps, pa
    associate (n_block => q(bb_list_NUMBER_OF_SPEACIES))
      pa = a_pointer(q)
      ps = s_pointer(q)
      pq = q_pointer(q)
      pb = bb_list_INDEX_TO_BESTSTATE
!
      if (PRESENT(base)) then
        do concurrent(i=1:bb_list_n_atoms(q))
          IX(i) = i + base - 1
        end do
      else
        do concurrent(i=1:bb_list_n_atoms(q))
          IX(i) = i
        end do
      end if
      do i = 0, n_block - 1
        call bb_block_swap_indices(q(q(pq + i)), s(q(ps + i)), s(pb), IX(q(pa + i)))
        pb = pb + bb_block_statesize(q(q(pq + i)))
      end do
    end associate
  end subroutine bb_list_swap_indices
!
!| Sum covariance matrix by saved state z.
  pure subroutine bb_list_rotation_matrix(q, s, W, R)
    integer(IK), intent(in) :: q(*)
    !! integer array
    integer(IK), intent(in) :: s(*)
    !! state
    real(RK), intent(in)    :: W(*)
    !! main memory
    real(RK), intent(inout) :: R(*)
    !! rotation matrix
    real(RK)                :: G, C(DD), V(rotation_worksize())
    integer(IK)             :: i, pb, pq, pw
    associate (n_block => q(bb_list_NUMBER_OF_SPEACIES))
      pb = bb_list_INDEX_TO_BESTSTATE
      pw = w_pointer(q)
      pq = q_pointer(q)
!
      G = ZERO
      C = ZERO
!
      do i = 0, n_block - 1
        call bb_block_covmat_add(q(q(pq + i)), s(pb), W(q(pw + i)), G, C)
        pb = pb + bb_block_nmol(q(q(pq + i)))
      end do
!
      call estimate_rotation(G, C, R, V)
    end associate
  end subroutine bb_list_rotation_matrix
!
!| Returns number of molecular blocks.
  pure function bb_list_n_block(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! bb_block.
    integer(IK)             :: res
    associate (n_block => q(bb_list_NUMBER_OF_SPEACIES))
      res = n_block
    end associate
  end function bb_list_n_block
!
!| Returns number of total atoms.
  pure function bb_list_n_atoms(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! bb_block.
    integer(IK)             :: res, i, j
    associate (n_block => q(bb_list_NUMBER_OF_SPEACIES))
      res = 0
      j = q_pointer(q)
      do i = 1, n_block
        res = res + bb_block_natm(q(q(j)))
        j = j + 1
      end do
    end associate
  end function bb_list_n_atoms
!
!| Returns the logarithm of the total number of nodes.
  pure function bb_list_log_n_nodes(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! bb_block.
    integer(IK)             :: i, j
    real(RK)                :: res
    associate (n_block => q(bb_list_NUMBER_OF_SPEACIES))
      res = ZERO
      j = q_pointer(q)
      do i = 1, n_block
        res = res + bb_block_log_ncomb(q(q(j)))
        j = j + 1
      end do
    end associate
  end function bb_list_log_n_nodes
!
!| Returns bb is finished.
  pure function bb_list_is_finished(q, s) result(res)
    integer(IK), intent(in) :: q(*)
    !! header
    integer(IK), intent(in) :: s(*)
    !! state
    logical                 :: res
    integer(IK)             :: bq, bs
    associate (sb => s(bb_list_INDEX_TO_SPEACIES))
!     early return
      res = sb == 1; if (.not. res) return
      bq = q(q_pointer(q) + sb - 1)
      bs = q(s_pointer(q) + sb - 1)
      res = bb_block_tree_is_finished(q(bq), s(bs))
    end associate
  end function bb_list_is_finished
!
!| destractor
  pure elemental subroutine bb_list_destroy(this)
    type(bb_list), intent(inout) :: this
    if (ALLOCATED(this%q)) deallocate (this%q)
  end subroutine bb_list_destroy
!
!| Outer SO3 B&B with sigma candidate filtering.
!  Phase 1: one greedy descent (maxeval=0) → tight UB and optimal path.
!  Phase 2: DFS over SO3 binary tree; at each node (d,k) compute F^a once,
!    evaluate surviving candidates → filter; 0 survivors prunes SO3 branch;
!    ≤ CAND_THRESH survivors or d≥d_max triggers restricted sigma BB.
!  Each restricted sigma BB starts fresh (s reset to template) but uses the
!  current W(UB) for pruning — so the UB tightens monotonically across regions.
!  Single-block (n_block=1) only.  Handles nsym=1 exactly; nsym>1 is conservative.
  pure subroutine bb_list_run_so3bb(q, s, W, d_max_so3bb, cutoff, ub_cutoff, difflim, maxeval)
    integer(IK), intent(in)           :: q(*)
    integer(IK), intent(inout)        :: s(*)
    real(RK), intent(inout)           :: W(*)
    integer(IK), intent(in)           :: d_max_so3bb
    real(RK), intent(in), optional    :: cutoff, ub_cutoff, difflim
    integer(IK), intent(in), optional :: maxeval
    integer(IK), parameter :: MAX_SO3_DEPTH = 64_IK
    integer(IK), parameter :: CAND_THRESH   = 2_IK
    ! s state: total size = q(ps) + 2*nmol = (nmol+2) + 2*nmol = 3*nmol+2 (for n=1 block)
    integer(IK), parameter :: S_BUF = 3 * SO3BB_MAX_NMOL + 10
    integer(IK) :: s_template(S_BUF), best_state(SO3BB_MAX_NMOL)
    integer(IK) :: s_size
    ! SO3 explicit stack
    integer(IK) :: stk_d(MAX_SO3_DEPTH + 1), stk_k(MAX_SO3_DEPTH + 1)
    integer(IK) :: stk_ns(MAX_SO3_DEPTH + 1)
    logical     :: stk_alive(SO3BB_MAX_CAND, MAX_SO3_DEPTH + 1)
    integer(IK) :: sp
    ! Candidate data (from Phase 1 greedy path)
    integer(IK) :: ncand
    integer(IK) :: cand_l(SO3BB_MAX_CAND)
    integer(IK) :: cand_mol(SO3BB_MAX_CAND)
    real(RK)    :: cand_G_pref(SO3BB_MAX_CAND)
    real(RK)    :: cand_Cmat_pref(DD, SO3BB_MAX_CAND)
    integer(IK) :: cand_perm(SO3BB_MAX_NMOL, SO3BB_MAX_CAND)
    ! Working variables
    integer(IK) :: pq, ps, pw
    integer(IK) :: nmol, dmax, n_leaf, ic, k, j
    integer(IK) :: d_cur, k_cur, n_surv, new_nsurv, leaf_start, leaf_end
    integer(IK) :: z_opt(SO3BB_MAX_NMOL)
    logical     :: alive(SO3BB_MAX_CAND), new_alive(SO3BB_MAX_CAND)
    real(RK)    :: UB_adj, UB_global, xL_cand
    real(RK)    :: Fa_dk(SO3BB_MAX_NMOL, SO3BB_MAX_NMOL)
    real(RK)    :: act_saved(0:max(1, SO3BB_MAX_NMOL * SO3BB_MAX_NMOL) - 1)
    associate (n => q(bb_list_NUMBER_OF_SPEACIES))
      ! Fallback: multi-block → standard sigma BB
      if (n /= 1) then
        call bb_list_run(q, s, W, cutoff=cutoff, ub_cutoff=ub_cutoff, &
       &                 difflim=difflim, maxeval=maxeval)
        return
      end if
      pq   = q_pointer(q)
      ps   = s_pointer(q)
      pw   = w_pointer(q)
      nmol = bb_block_nmol(q(q(pq)))
      dmax = MIN(bb_block_dmax(q(q(pq))), d_max_so3bb)
      n_leaf = merge(ishft(1_IK, dmax), 0_IK, dmax > 0)
      ! s array size: header_sttsize + nstat + SIZE(blk%s)
      ! = 1 + nmol + (nmol+1 tree + nmol c_matrix) = 3*nmol + 2
      s_size = q(ps) + 2 * nmol   ! q(ps)=ps(1)=nmol+2; s_size=(nmol+2)+2*nmol=3*nmol+2
      ! Save s template BEFORE Phase 1 so each restricted sigma BB starts from root
      do j = 1, s_size; s_template(j) = s(j); end do
      ! Phase 1: one greedy descent → tight UB
      call bb_list_run(q, s, W, maxeval=0_IK)
      if (bb_list_is_finished(q, s) .or. dmax == 0) then
        call bb_list_run(q, s, W, cutoff=cutoff, ub_cutoff=ub_cutoff, &
       &                 difflim=difflim, maxeval=maxeval)
        return
      end if
      UB_global = W(bb_list_INDEX_TO_UPPERBOUND)
      UB_adj    = bb_block_ub_adj(UB_global, W(q(pw)))
      ! Save best state from Phase 1 (will track global best across regions)
      do j = 1, nmol; best_state(j) = s(bb_list_INDEX_TO_BESTSTATE + j - 1); end do
      ! Extract optimal sequence for candidate collection
      do j = 1, nmol; z_opt(j) = best_state(j); end do
      ! Collect M(M-1)/2 sigma candidates from the greedy descent path
      call bb_block_collect_cands(q(q(pq)), W(q(pw)), z_opt, ncand, &
                                    cand_l, cand_mol, cand_G_pref, cand_Cmat_pref, cand_perm)
      if (ncand == 0) then
        call bb_list_run(q, s, W, cutoff=cutoff, ub_cutoff=ub_cutoff, &
       &                 difflim=difflim, maxeval=maxeval)
        return
      end if
      ! Save activity flags
      call bb_block_get_act_flags(q(q(pq)), W(q(pw)), n_leaf, act_saved)
      ! SO3 DFS: root (d=0, k=0), all candidates alive
      sp = 1
      stk_d(sp) = 0_IK;  stk_k(sp) = 0_IK;  stk_ns(sp) = ncand
      do ic = 1, ncand; stk_alive(ic, sp) = .true.; end do
      do while (sp > 0)
        d_cur  = stk_d(sp); k_cur = stk_k(sp); n_surv = stk_ns(sp)
        do ic = 1, ncand; alive(ic) = stk_alive(ic, sp); end do
        sp = sp - 1
        if (n_surv == 0) cycle
        ! Compute raw F^a for region (d_cur, k_cur)
        call bb_block_fa_eval_region(q(q(pq)), W(q(pw)), d_cur, k_cur, Fa_dk)
        ! Re-read UB (tightens monotonically as sigma BBS run in previous regions)
        UB_adj = bb_block_ub_adj(W(bb_list_INDEX_TO_UPPERBOUND), W(q(pw)))
        ! Filter candidates: prune those whose lower bound ≥ UB in this region
        new_nsurv = 0; new_alive = .false.
        do ic = 1, ncand
          if (.not. alive(ic)) cycle
          call bb_block_cand_xL(q(q(pq)), W(q(pw)), nmol, &
         &                       cand_l(ic), cand_mol(ic), &
         &                       cand_G_pref(ic), cand_Cmat_pref(1, ic), &
         &                       cand_perm(1, ic), &
         &                       d_cur, k_cur, Fa_dk, xL_cand)
          if (xL_cand < UB_adj) then
            new_nsurv = new_nsurv + 1
            new_alive(ic) = .true.
          end if
        end do
        if (new_nsurv == 0) cycle  ! all candidates pruned in this SO3 region
        if (d_cur >= dmax .or. new_nsurv <= CAND_THRESH) then
          ! Run fresh sigma BB restricted to SO3 region (d_cur, k_cur)
          leaf_start = k_cur * ishft(1_IK, dmax - d_cur)
          leaf_end   = leaf_start + ishft(1_IK, dmax - d_cur) - 1
          do k = 0, n_leaf - 1
            if (k >= leaf_start .and. k <= leaf_end) then
              if (act_saved(k) > 0.5_RK) then
                call bb_block_activate_leaf(q(q(pq)), W(q(pw)), k)
              else
                call bb_block_deactivate_leaf(q(q(pq)), W(q(pw)), k)
              end if
            else
              call bb_block_deactivate_leaf(q(q(pq)), W(q(pw)), k)
            end if
          end do
          ! Reset sigma state to template; W(UB) is unchanged (carries best so far)
          do j = 1, s_size; s(j) = s_template(j); end do
          call bb_list_run(q, s, W, cutoff=cutoff, ub_cutoff=ub_cutoff, &
         &                 difflim=difflim, maxeval=maxeval)
          ! Track global best across regions
          if (W(bb_list_INDEX_TO_UPPERBOUND) < UB_global) then
            UB_global = W(bb_list_INDEX_TO_UPPERBOUND)
            do j = 1, nmol
              best_state(j) = s(bb_list_INDEX_TO_BESTSTATE + j - 1)
            end do
          end if
          ! Restore activity flags for next iteration
          call bb_block_set_act_flags(q(q(pq)), W(q(pw)), n_leaf, act_saved)
        else
          ! Split: push right child first so left is processed first (DFS)
          if (sp + 2 <= MAX_SO3_DEPTH) then
            sp = sp + 1
            stk_d(sp) = d_cur + 1; stk_k(sp) = 2 * k_cur + 1; stk_ns(sp) = new_nsurv
            do ic = 1, ncand; stk_alive(ic, sp) = new_alive(ic); end do
            sp = sp + 1
            stk_d(sp) = d_cur + 1; stk_k(sp) = 2 * k_cur;     stk_ns(sp) = new_nsurv
            do ic = 1, ncand; stk_alive(ic, sp) = new_alive(ic); end do
          end if
        end if
      end do
      ! Restore original activity flags and ensure s holds the global best state
      call bb_block_set_act_flags(q(q(pq)), W(q(pw)), n_leaf, act_saved)
      do j = 1, nmol
        s(bb_list_INDEX_TO_BESTSTATE + j - 1) = best_state(j)
      end do
    end associate
  end subroutine bb_list_run_so3bb
!
!  ---
!
  pure function s_pointer(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK)             :: res
    res = header_size + q(bb_list_NUMBER_OF_SPEACIES) + 1
  end function s_pointer
!
  pure function w_pointer(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK)             :: res
    res = header_size + 2 * q(bb_list_NUMBER_OF_SPEACIES) + 1
  end function w_pointer
!
  pure function x_pointer(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK)             :: res
    res = header_size + 3 * q(bb_list_NUMBER_OF_SPEACIES) + 1
  end function x_pointer
!
  pure function a_pointer(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK)             :: res
    res = header_size + 4 * q(bb_list_NUMBER_OF_SPEACIES) + 1
  end function a_pointer
!
  pure function q_pointer(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK)             :: res
    res = header_size + 1
  end function q_pointer
!
end module mod_bb_list

