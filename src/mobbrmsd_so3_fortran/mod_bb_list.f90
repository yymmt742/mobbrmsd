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
  public :: bb_list_run_sigma_so3bb_hybrid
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
!| Outer SO3 B&B: DFS over adaptive binary partition of SO3 space.
!  Phase 1: greedy descent → tight initial UB (unconstrained).
!  Phase 2: DFS with explicit CS matrix stored per stack entry.
!    depth 0-2: split along q2, q3, q4 to fix the octant sign.
!    depth >= 3: split along octant-adaptive diagonals (6-cycle based on oct signs).
!    Total: 2^D_CONV genuine SO3 regions (no integer overflow, no repeated axes).
!    Each node: F^a from constrained_upper, Hungarian → xL; xL >= UB → prune.
!    At leaf: Phases A/B/C attempt to tighten the upper bound.
!  Handles n_block species sharing the same rotation; falls back to sigma BB when n > SO3BB_MAX_NBLOCK.
  pure subroutine bb_list_run_so3bb(q, s, W, cutoff, ub_cutoff, difflim, maxeval)
    integer(IK), intent(in)           :: q(*)
    integer(IK), intent(inout)        :: s(*)
    real(RK), intent(inout)           :: W(*)
    real(RK), intent(in), optional    :: cutoff, ub_cutoff, difflim
    integer(IK), intent(in), optional :: maxeval
    integer(IK), parameter :: D_CONV   = 9_IK
    integer(IK), parameter :: MAX_NCS  = D_CONV + 2
    integer(IK), parameter :: STK_SIZE = D_CONV + 3
    ! DFS stack
    real(RK)    :: stk_CS(4, MAX_NCS, STK_SIZE)
    integer(IK) :: stk_ncs(STK_SIZE), stk_depth(STK_SIZE), stk_oct(3, STK_SIZE)
    integer(IK) :: sp
    integer(IK) :: pq, pw, n_block, ib, j, sb_off, n_so3, iter
    integer(IK) :: d_cur, ncs_cur, oct_cur(3), oct_child(3), kk
    real(RK)    :: CS_cur(4, MAX_NCS), axis(4)
    ! Per-block data (sized to maximums; only 1:n_block slices are used)
    integer(IK) :: nmols(SO3BB_MAX_NBLOCK)
    integer(IK) :: perm_stars(SO3BB_MAX_NMOL, SO3BB_MAX_NBLOCK)
    integer(IK) :: perm_bests(SO3BB_MAX_NMOL, SO3BB_MAX_NBLOCK)
    integer(IK) :: perm_iters(SO3BB_MAX_NMOL, SO3BB_MAX_NBLOCK)
    real(RK)    :: Fa_all(SO3BB_MAX_NMOL, SO3BB_MAX_NMOL, SO3BB_MAX_NBLOCK)
    real(RK)    :: Cij_scratch(SO3BB_MAX_NMOL, SO3BB_MAX_NMOL)
    ! Unconstrained F^a (precomputed once; node-independent cheap lower bound)
    real(RK)    :: Fa_uncstr(SO3BB_MAX_NMOL, SO3BB_MAX_NMOL, SO3BB_MAX_NBLOCK)
    real(RK)    :: xL_uncstr, xL_uncstr_ib
    ! Combined eval buffers
    real(RK)    :: Cmat_comb(DD), G_comb
    real(RK)    :: xL, xL_ib, q_iter(4), neg_lmax_iter
    logical     :: found_any
    associate (n => q(bb_list_NUMBER_OF_SPEACIES))
      if (n > SO3BB_MAX_NBLOCK) then
        call bb_list_run(q, s, W, cutoff=cutoff, ub_cutoff=ub_cutoff, &
       &                 difflim=difflim, maxeval=maxeval)
        return
      end if
      pq      = q_pointer(q)
      pw      = w_pointer(q)
      n_block = n
      do ib = 0, n_block - 1
        nmols(ib + 1) = bb_block_nmol(q(q(pq + ib)))
      end do
      call bb_list_run(q, s, W, maxeval=0_IK)
      if (bb_list_is_finished(q, s)) then
        call bb_list_run(q, s, W, cutoff=cutoff, ub_cutoff=ub_cutoff, &
       &                 difflim=difflim, maxeval=maxeval)
        return
      end if
      ! Pre-compute unconstrained Fa once (no CS, node-independent cheap lower bound).
      ! xL_uncstr = Σ_k Hungarian(-λ_max(K_k)): global early-termination threshold.
      xL_uncstr = ZERO
      do ib = 0, n_block - 1
        call bb_block_fa_eval_unconstrained(q(q(pq + ib)), W(q(pw + ib)), &
       &                                     Fa_uncstr(:, :, ib + 1))
        call bb_block_xL_root(nmols(ib + 1), Fa_uncstr(:, :, ib + 1), &
       &                       xL_uncstr_ib, perm_stars(:, ib + 1))
        xL_uncstr = xL_uncstr + xL_uncstr_ib
      end do
      found_any = .false.
      perm_bests = 0
      n_so3 = 0_IK
      ! Push root: canonical q1 >= 0 only
      sp               = 1
      stk_ncs(sp)      = 1
      stk_CS(:, 1, sp) = ZERO
      stk_CS(1, 1, sp) = ONE
      stk_depth(sp)    = 0
      stk_oct(:, sp)   = 0
      do while (sp > 0)
        d_cur                = stk_depth(sp)
        ncs_cur              = stk_ncs(sp)
        CS_cur(:, 1:ncs_cur) = stk_CS(:, 1:ncs_cur, sp)
        oct_cur              = stk_oct(:, sp)
        sp = sp - 1
        n_so3 = n_so3 + 1
        ! Tier 1 (cheap, node-independent): prune when global unconstrained lb >= UB.
        ! xL_uncstr = Σ_k Hungarian(-λ_max) is constant; serves as early-termination trigger.
        if (xL_uncstr >= W(bb_list_INDEX_TO_UPPERBOUND)) cycle
        ! Tier 2 (full CU): compute Fa_cs with constrained_upper (fast when v_max in CS).
        xL = ZERO
        do ib = 0, n_block - 1
          call bb_block_fa_eval_cs(q(q(pq + ib)), W(q(pw + ib)), ncs_cur, &
         &                          CS_cur(:, 1:ncs_cur), Fa_all(:, :, ib + 1))
          call bb_block_xL_root(nmols(ib + 1), Fa_all(:, :, ib + 1), xL_ib, &
         &                       perm_stars(:, ib + 1))
          xL = xL + xL_ib
        end do
        if (xL >= W(bb_list_INDEX_TO_UPPERBOUND)) cycle
        if (d_cur >= D_CONV) then
          ! -- Phase A: evaluate combined K(σ_H_1,...,σ_H_n) and get optimal q_H. --
          Cmat_comb = ZERO; G_comb = ZERO
          do ib = 0, n_block - 1
            call bb_block_cmat_add_perm(q(q(pq + ib)), W(q(pw + ib)), nmols(ib + 1), &
           &                             perm_stars(:, ib + 1), G_comb, Cmat_comb)
          end do
          call bb_block_eval_cmat(Cmat_comb, neg_lmax_iter, q_iter)
          if (neg_lmax_iter < W(bb_list_INDEX_TO_UPPERBOUND)) then
            W(bb_list_INDEX_TO_UPPERBOUND) = neg_lmax_iter
            perm_bests = perm_stars
            found_any = .true.
            sb_off = bb_list_INDEX_TO_BESTSTATE
            do ib = 0, n_block - 1
              do j = 1, nmols(ib + 1)
                if (perm_stars(j, ib + 1) >= 1 .and. perm_stars(j, ib + 1) <= nmols(ib + 1)) &
                  s(sb_off + perm_stars(j, ib + 1) - 1) = j
              end do
              sb_off = sb_off + nmols(ib + 1)
            end do
          end if
          ! -- Phase B1: alternating optimization from q_H (4 iterations). --
          perm_iters = perm_stars
          do iter = 1, 4
            Cmat_comb = ZERO; G_comb = ZERO
            do ib = 0, n_block - 1
              call bb_block_cij_at_q(q(q(pq + ib)), W(q(pw + ib)), q_iter, Cij_scratch)
              Cij_scratch = -Cij_scratch
              call bb_block_xL_root(nmols(ib + 1), Cij_scratch, xL_ib, perm_iters(:, ib + 1))
              call bb_block_cmat_add_perm(q(q(pq + ib)), W(q(pw + ib)), nmols(ib + 1), &
             &                             perm_iters(:, ib + 1), G_comb, Cmat_comb)
            end do
            call bb_block_eval_cmat(Cmat_comb, neg_lmax_iter, q_iter)
            if (neg_lmax_iter < W(bb_list_INDEX_TO_UPPERBOUND)) then
              W(bb_list_INDEX_TO_UPPERBOUND) = neg_lmax_iter
              perm_bests = perm_iters
              found_any = .true.
              sb_off = bb_list_INDEX_TO_BESTSTATE
              do ib = 0, n_block - 1
                do j = 1, nmols(ib + 1)
                  if (perm_iters(j, ib + 1) >= 1 .and. perm_iters(j, ib + 1) <= nmols(ib + 1)) &
                    s(sb_off + perm_iters(j, ib + 1) - 1) = j
                end do
                sb_off = sb_off + nmols(ib + 1)
              end do
            end if
          end do
          ! -- Phase B2: alternating optimization from leaf-centroid quaternion (4 iterations). --
          q_iter = ZERO
          do kk = 1, ncs_cur
            q_iter = q_iter + CS_cur(:, kk)
          end do
          q_iter = q_iter / max(sqrt(dot_product(q_iter, q_iter)), 1.0E-30_RK)
          if (q_iter(1) < ZERO) q_iter = -q_iter
          do iter = 1, 4
            Cmat_comb = ZERO; G_comb = ZERO
            do ib = 0, n_block - 1
              call bb_block_cij_at_q(q(q(pq + ib)), W(q(pw + ib)), q_iter, Cij_scratch)
              Cij_scratch = -Cij_scratch
              call bb_block_xL_root(nmols(ib + 1), Cij_scratch, xL_ib, perm_iters(:, ib + 1))
              call bb_block_cmat_add_perm(q(q(pq + ib)), W(q(pw + ib)), nmols(ib + 1), &
             &                             perm_iters(:, ib + 1), G_comb, Cmat_comb)
            end do
            call bb_block_eval_cmat(Cmat_comb, neg_lmax_iter, q_iter)
            if (neg_lmax_iter < W(bb_list_INDEX_TO_UPPERBOUND)) then
              W(bb_list_INDEX_TO_UPPERBOUND) = neg_lmax_iter
              perm_bests = perm_iters
              found_any = .true.
              sb_off = bb_list_INDEX_TO_BESTSTATE
              do ib = 0, n_block - 1
                do j = 1, nmols(ib + 1)
                  if (perm_iters(j, ib + 1) >= 1 .and. perm_iters(j, ib + 1) <= nmols(ib + 1)) &
                    s(sb_off + perm_iters(j, ib + 1) - 1) = j
                end do
                sb_off = sb_off + nmols(ib + 1)
              end do
            end if
          end do
          ! -- Phase C: per-block constrained sigma B&B, then combined unconstrained eval. --
          ! Skipped when UB − xL < 4·eps·|UB|: gap is below machine-precision and Phase C
          ! cannot find a numerically significant improvement.
          ! For n_block>1, per-block Phase C is independent; post-C alternating refinement
          ! corrects cases where independent optima do not combine to the joint optimum.
          phase_c: block
            real(RK)    :: neg_cu_k
            integer(IK) :: perm_cu_k(SO3BB_MAX_NMOL)
            if (W(bb_list_INDEX_TO_UPPERBOUND) - xL < &
           &    4.0_RK * epsilon(ONE) * abs(W(bb_list_INDEX_TO_UPPERBOUND))) exit phase_c
            Cmat_comb = ZERO; G_comb = ZERO
            do ib = 0, n_block - 1
              call bb_block_leaf_sigma_bb_cs(q(q(pq + ib)), W(q(pw + ib)), nmols(ib + 1), &
             &                               ncs_cur, CS_cur(:, 1:ncs_cur), &
             &                               Fa_all(:, :, ib + 1), neg_cu_k, perm_cu_k)
              if (neg_cu_k < RHUGE) then
                perm_iters(:, ib + 1) = perm_cu_k
              else
                perm_iters(:, ib + 1) = perm_stars(:, ib + 1)
              end if
              call bb_block_cmat_add_perm(q(q(pq + ib)), W(q(pw + ib)), nmols(ib + 1), &
             &                             perm_iters(:, ib + 1), G_comb, Cmat_comb)
            end do
            call bb_block_eval_cmat(Cmat_comb, neg_lmax_iter, q_iter)
            if (neg_lmax_iter < W(bb_list_INDEX_TO_UPPERBOUND)) then
              W(bb_list_INDEX_TO_UPPERBOUND) = neg_lmax_iter
              perm_bests = perm_iters
              found_any = .true.
              sb_off = bb_list_INDEX_TO_BESTSTATE
              do ib = 0, n_block - 1
                do j = 1, nmols(ib + 1)
                  if (perm_iters(j, ib + 1) >= 1 .and. perm_iters(j, ib + 1) <= nmols(ib + 1)) &
                    s(sb_off + perm_iters(j, ib + 1) - 1) = j
                end do
                sb_off = sb_off + nmols(ib + 1)
              end do
            end if
            ! Post-C alternating refinement (only meaningful when n_block > 1).
            if (n_block > 1) then
              do iter = 1, 4
                Cmat_comb = ZERO; G_comb = ZERO
                do ib = 0, n_block - 1
                  call bb_block_cij_at_q(q(q(pq + ib)), W(q(pw + ib)), q_iter, Cij_scratch)
                  Cij_scratch = -Cij_scratch
                  call bb_block_xL_root(nmols(ib + 1), Cij_scratch, xL_ib, perm_iters(:, ib + 1))
                  call bb_block_cmat_add_perm(q(q(pq + ib)), W(q(pw + ib)), nmols(ib + 1), &
                 &                             perm_iters(:, ib + 1), G_comb, Cmat_comb)
                end do
                call bb_block_eval_cmat(Cmat_comb, neg_lmax_iter, q_iter)
                if (neg_lmax_iter < W(bb_list_INDEX_TO_UPPERBOUND)) then
                  W(bb_list_INDEX_TO_UPPERBOUND) = neg_lmax_iter
                  perm_bests = perm_iters
                  found_any = .true.
                  sb_off = bb_list_INDEX_TO_BESTSTATE
                  do ib = 0, n_block - 1
                    do j = 1, nmols(ib + 1)
                      if (perm_iters(j, ib + 1) >= 1 .and. perm_iters(j, ib + 1) <= nmols(ib + 1)) &
                        s(sb_off + perm_iters(j, ib + 1) - 1) = j
                    end do
                    sb_off = sb_off + nmols(ib + 1)
                  end do
                end if
              end do
            end if
          end block phase_c
        else
          if (sp + 2 <= STK_SIZE) then
            call so3_next_axis(d_cur, oct_cur, axis)
            ! Right child: -(axis) >= 0 (pushed first → processed last)
            sp = sp + 1
            stk_depth(sp)              = d_cur + 1
            stk_ncs(sp)                = ncs_cur + 1
            stk_CS(:, 1:ncs_cur, sp)   = CS_cur(:, 1:ncs_cur)
            stk_CS(:, ncs_cur + 1, sp) = -axis
            oct_child = oct_cur
            if (d_cur < 3) oct_child(d_cur + 1) = -1_IK
            stk_oct(:, sp) = oct_child
            ! Left child: +(axis) >= 0 (pushed last → processed first)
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
      if (found_any) then
        block
          real(RK) :: neg_lmax_final, q_dummy(4)
          Cmat_comb = ZERO; G_comb = ZERO
          do ib = 0, n_block - 1
            call bb_block_cmat_add_perm(q(q(pq + ib)), W(q(pw + ib)), nmols(ib + 1), &
           &                             perm_bests(:, ib + 1), G_comb, Cmat_comb)
          end do
          call bb_block_eval_cmat(Cmat_comb, neg_lmax_final, q_dummy)
          if (neg_lmax_final < W(bb_list_INDEX_TO_UPPERBOUND)) &
            W(bb_list_INDEX_TO_UPPERBOUND) = neg_lmax_final
        end block
      end if
      W(bb_list_INDEX_TO_N_EVAL) = real(max(1_IK, n_so3), RK)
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
!| Splitting half-space axis for SO3 adaptive binary tree at given depth and octant signs.
!  depth 0: e2 = (0,1,0,0), depth 1: e3, depth 2: e4.
!  depth >= 3: octant-adaptive diagonal, 6-cycle:
!    sd=0: (0, ε2, -ε3, 0)         sd=3: (0, ε2,  ε3, -ε4)
!    sd=1: (0, ε2,  0, -ε4)        sd=4: (0, ε2, -ε3,  ε4)
!    sd=2: (0,  0, ε3, -ε4)        sd=5: (0,-ε2,  ε3,  ε4)
!  oct(1..3) = signs of q2, q3, q4 (set at depths 0, 1, 2 respectively; ±1 at depth >= 3).
  pure subroutine so3_next_axis(depth, oct, axis)
    integer(IK), intent(in) :: depth, oct(3)
    real(RK), intent(out)   :: axis(4)
    integer(IK)             :: sd
    axis = ZERO
    if (depth < 3) then
      axis(depth + 2) = ONE
    else
      sd = mod(depth - 3_IK, 6_IK)
      select case (sd)
      case (0)
        axis(2) =  real(oct(1), RK);  axis(3) = -real(oct(2), RK)
      case (1)
        axis(2) =  real(oct(1), RK);  axis(4) = -real(oct(3), RK)
      case (2)
        axis(3) =  real(oct(2), RK);  axis(4) = -real(oct(3), RK)
      case (3)
        axis(2) =  real(oct(1), RK);  axis(3) =  real(oct(2), RK);  axis(4) = -real(oct(3), RK)
      case (4)
        axis(2) =  real(oct(1), RK);  axis(3) = -real(oct(2), RK);  axis(4) =  real(oct(3), RK)
      case (5)
        axis(2) = -real(oct(1), RK);  axis(3) =  real(oct(2), RK);  axis(4) =  real(oct(3), RK)
      end select
    end if
  end subroutine so3_next_axis
!
!| Hybrid sigma-SO3 B&B: outer sigma DFS to depth l_stop, inner SO3 BB for remaining.
!  Only n_block=1 is supported; falls back to bb_list_run_so3bb for n_block>1.
!  l_stop in [1, nmol-1]: how many molecules to fix in the outer sigma DFS.
  pure subroutine bb_list_run_sigma_so3bb_hybrid(q, s, W, l_stop, cutoff, ub_cutoff, difflim, maxeval)
    integer(IK), intent(in)           :: q(*)
    integer(IK), intent(inout)        :: s(*)
    real(RK), intent(inout)           :: W(*)
    integer(IK), intent(in)           :: l_stop
    real(RK), intent(in), optional    :: cutoff, ub_cutoff, difflim
    integer(IK), intent(in), optional :: maxeval
    integer(IK) :: pq, pw, n_block, nmol, l_stop_use, sb_off, j
    integer(IK) :: nmols(SO3BB_MAX_NBLOCK)
    integer(IK) :: perm_out(SO3BB_MAX_NMOL)
    real(RK)    :: Fa_uncstr(SO3BB_MAX_NMOL, SO3BB_MAX_NMOL, 1)
    real(RK)    :: xL_uncstr, xL_uncstr_ib
    integer(IK) :: perm_stars(SO3BB_MAX_NMOL, SO3BB_MAX_NBLOCK)
    logical     :: found
    associate (n => q(bb_list_NUMBER_OF_SPEACIES))
      if (n > 1) then
        call bb_list_run_so3bb(q, s, W, cutoff=cutoff, ub_cutoff=ub_cutoff, &
       &                        difflim=difflim, maxeval=maxeval)
        return
      end if
      pq      = q_pointer(q)
      pw      = w_pointer(q)
      n_block = n
      nmols(1) = bb_block_nmol(q(q(pq)))
      nmol = nmols(1)
      if (nmol <= 1) then
        call bb_list_run(q, s, W, cutoff=cutoff, ub_cutoff=ub_cutoff, &
       &                 difflim=difflim, maxeval=maxeval)
        return
      end if
      l_stop_use = max(1_IK, min(l_stop, nmol - 1_IK))
      ! Run initial sigma BB to get a starting UB
      call bb_list_run(q, s, W, maxeval=0_IK)
      if (bb_list_is_finished(q, s)) then
        call bb_list_run(q, s, W, cutoff=cutoff, ub_cutoff=ub_cutoff, &
       &                 difflim=difflim, maxeval=maxeval)
        return
      end if
      ! Precompute unconstrained Fa
      call bb_block_fa_eval_unconstrained(q(q(pq)), W(q(pw)), Fa_uncstr(:, :, 1))
      call bb_block_xL_root(nmol, Fa_uncstr(:, :, 1), xL_uncstr, perm_stars(:, 1))
      if (xL_uncstr >= W(bb_list_INDEX_TO_UPPERBOUND)) return
      ! Run hybrid
      found = .false.
      call bb_block_sigma_so3bb_hybrid(q(q(pq)), W(q(pw)), nmol, l_stop_use, &
     &                                  Fa_uncstr(:, :, 1), W(bb_list_INDEX_TO_UPPERBOUND), &
     &                                  perm_out, found)
      if (found) then
        sb_off = bb_list_INDEX_TO_BESTSTATE
        do j = 1, nmol
          if (perm_out(j) >= 1 .and. perm_out(j) <= nmol) &
            s(sb_off + perm_out(j) - 1) = j
        end do
      end if
      W(bb_list_INDEX_TO_N_EVAL) = ONE
    end associate
  end subroutine bb_list_run_sigma_so3bb_hybrid
!
end module mod_bb_list

