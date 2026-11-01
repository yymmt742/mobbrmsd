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
  public :: bb_list_run_swap_so3bb_analyze
  public :: bb_list_run_exact_so3bb
  public :: bb_list_run_exact_so3bb_profiled
  public :: bb_list_run_so3bb_prio
  public :: bb_list_exact_so3_extra_memsize
  public :: bb_list_run_exact_so3bb_for_sigma
  public :: bb_list_run_so3outer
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
!| Extra memsize required for bb_list_run_exact_so3bb_for_sigma.
!  DFS stack is now a local array; no extra W space needed.
  pure function bb_list_exact_so3_extra_memsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK)             :: res
    res = 0_IK
  end function bb_list_exact_so3_extra_memsize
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
  pure subroutine bb_list_run_so3bb(q, s, W, cutoff, ub_cutoff, difflim, maxeval, sort)
    integer(IK), intent(in)           :: q(*)
    integer(IK), intent(inout)        :: s(*)
    real(RK), intent(inout)           :: W(*)
    real(RK), intent(in), optional    :: cutoff, ub_cutoff, difflim
    integer(IK), intent(in), optional :: maxeval
    logical, intent(in), optional     :: sort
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
    logical     :: found_any, do_sort
    do_sort = .true.; if (present(sort)) do_sort = sort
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
        else
          if (sp + 2 <= STK_SIZE) then
            call so3_next_axis(d_cur, oct_cur, axis)
            if (do_sort) then
              ! Priority: evaluate xL for both children, push higher-xL first (explored last).
              block
                real(RK)    :: CS_ch(4, MAX_NCS), xL_pos, xL_neg, xL_ib_tmp
                integer(IK) :: pm_tmp(SO3BB_MAX_NMOL, SO3BB_MAX_NBLOCK)
                integer(IK) :: oct_pos(3), oct_neg(3)
                CS_ch(:, 1:ncs_cur) = CS_cur(:, 1:ncs_cur)
                CS_ch(:, ncs_cur + 1) = axis
                xL_pos = ZERO
                do ib = 0, n_block - 1
                  call bb_block_fa_eval_cs(q(q(pq + ib)), W(q(pw + ib)), ncs_cur + 1, &
                 &    CS_ch(:, 1:ncs_cur + 1), Fa_all(:, :, ib + 1))
                  call bb_block_xL_root(nmols(ib + 1), Fa_all(:, :, ib + 1), &
                 &    xL_ib_tmp, pm_tmp(:, ib + 1))
                  xL_pos = xL_pos + xL_ib_tmp
                end do
                CS_ch(:, ncs_cur + 1) = -axis
                xL_neg = ZERO
                do ib = 0, n_block - 1
                  call bb_block_fa_eval_cs(q(q(pq + ib)), W(q(pw + ib)), ncs_cur + 1, &
                 &    CS_ch(:, 1:ncs_cur + 1), Fa_all(:, :, ib + 1))
                  call bb_block_xL_root(nmols(ib + 1), Fa_all(:, :, ib + 1), &
                 &    xL_ib_tmp, pm_tmp(:, ib + 1))
                  xL_neg = xL_neg + xL_ib_tmp
                end do
                oct_pos = oct_cur; if (d_cur < 3) oct_pos(d_cur + 1) = +1_IK
                oct_neg = oct_cur; if (d_cur < 3) oct_neg(d_cur + 1) = -1_IK
                if (xL_pos <= xL_neg) then
                  ! +axis has smaller lb (better) → push -axis first, +axis last
                  sp = sp + 1; stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur + 1
                  stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
                  stk_CS(:, ncs_cur + 1, sp) = -axis; stk_oct(:, sp) = oct_neg
                  sp = sp + 1; stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur + 1
                  stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
                  stk_CS(:, ncs_cur + 1, sp) = axis; stk_oct(:, sp) = oct_pos
                else
                  ! -axis has smaller lb (better) → push +axis first, -axis last
                  sp = sp + 1; stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur + 1
                  stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
                  stk_CS(:, ncs_cur + 1, sp) = axis; stk_oct(:, sp) = oct_pos
                  sp = sp + 1; stk_depth(sp) = d_cur + 1; stk_ncs(sp) = ncs_cur + 1
                  stk_CS(:, 1:ncs_cur, sp) = CS_cur(:, 1:ncs_cur)
                  stk_CS(:, ncs_cur + 1, sp) = -axis; stk_oct(:, sp) = oct_neg
                end if
              end block
            else
              ! Original DFS: right (-axis) pushed first → processed last
              sp = sp + 1
              stk_depth(sp)              = d_cur + 1
              stk_ncs(sp)                = ncs_cur + 1
              stk_CS(:, 1:ncs_cur, sp)   = CS_cur(:, 1:ncs_cur)
              stk_CS(:, ncs_cur + 1, sp) = -axis
              oct_child = oct_cur
              if (d_cur < 3) oct_child(d_cur + 1) = -1_IK
              stk_oct(:, sp) = oct_child
              ! Left (+axis) pushed last → processed first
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
!| Longest-edge bisection of a 4-simplex on S^3.
!  Finds the longest edge (ia,ib), returns the bisection midpoint qM and the
!  half-space normal axis = (V(:,ia) - V(:,ib)) / |...|.
  pure subroutine so3_leb_split(V4, axis, ia, ib, qM)
    real(RK),    intent(in)  :: V4(4, 4)
    real(RK),    intent(out) :: axis(4), qM(4)
    integer(IK), intent(out) :: ia, ib
    real(RK)    :: d2, d2_max, nrm
    integer(IK) :: ii, jj
    d2_max = -ONE;  ia = 1;  ib = 2
    do ii = 1, 3
      do jj = ii + 1, 4
        d2 = sum((V4(:, ii) - V4(:, jj))**2)
        if (d2 > d2_max) then
          d2_max = d2;  ia = ii;  ib = jj
        end if
      end do
    end do
    axis = V4(:, ia) - V4(:, ib)
    nrm  = sqrt(dot_product(axis, axis))
    if (nrm > ZERO) axis = axis / nrm
    qM   = V4(:, ia) + V4(:, ib)
    nrm  = sqrt(dot_product(qM, qM))
    if (nrm > ZERO) qM = qM / nrm
  end subroutine so3_leb_split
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
!| Swap-neighborhood SO3BB analysis for a single-block system.
!  1. Runs sigma BB to get σ* and UB_sigma.
!  2. For each of nmol*(nmol-1)/2 pairwise swaps of σ*:
!       Phase A: prune if neg_lmax_O3(swap) >= UB_so3.
!       Else: run fixed-permutation SO3 tree (bb_block_cmat_so3bb).
!  Returns UB_sigma (O3-optimal), UB_swap (best SO3 neg_lmax found),
!  n_cand, n_pruned_A, n_leaves_total.
!  UB_so3 is initialized to UB_sigma (O3 bound) before the swap loop,
!  so Phase A prunes swaps whose O3 bound alone can't improve the sigma result.
  pure subroutine bb_list_run_swap_so3bb_analyze(q, s, W, &
 &    UB_sigma_out, UB_swap_out, n_cand, n_pruned_A, n_leaves_sigma, n_leaves_swaps)
    integer(IK), intent(in)    :: q(*)
    integer(IK), intent(inout) :: s(*)
    real(RK), intent(inout)    :: W(*)
    real(RK), intent(out)      :: UB_sigma_out, UB_swap_out
    integer(IK), intent(out)   :: n_cand, n_pruned_A
    integer(IK), intent(out)   :: n_leaves_sigma   ! SO3 leaves from σ_greedy fixed-perm search
    integer(IK), intent(out)   :: n_leaves_swaps   ! SO3 leaves from surviving swap searches
    integer(IK) :: pq, pw, nmol, i_mol, j_mol, n_leaves_ij
    integer(IK) :: perm_sigma(SO3BB_MAX_NMOL), perm_swap(SO3BB_MAX_NMOL)
    real(RK)    :: Fa_uncstr(SO3BB_MAX_NMOL, SO3BB_MAX_NMOL), xL_greedy
    real(RK)    :: Cmat_swap(DD), G_swap, neg_lmax_O3, neg_lmax_so3_ij, UB_so3
    real(RK)    :: q_dum(4)

    n_cand = 0;  n_pruned_A = 0;  n_leaves_sigma = 0;  n_leaves_swaps = 0
    UB_sigma_out = RHUGE;  UB_swap_out = RHUGE

    associate (n => q(bb_list_NUMBER_OF_SPEACIES))
      if (n /= 1) return
      pq   = q_pointer(q)
      pw   = w_pointer(q)
      nmol = bb_block_nmol(q(q(pq)))
      if (nmol <= 1) return

      ! Step 1: get greedy permutation σ_greedy via Hungarian on pairwise O3 matrix.
      ! bb_list_setup must have been called beforehand (sets up W(xcov) = C-matrix data).
      call bb_block_fa_eval_unconstrained(q(q(pq)), W(q(pw)), Fa_uncstr)
      call bb_block_xL_root(nmol, Fa_uncstr, xL_greedy, perm_sigma)
      ! perm_sigma(mol) = pos: the greedy molecule→position mapping.
      ! Compute actual neg_lmax_O3(σ_greedy) = UB_sigma for comparison.
      Cmat_swap = ZERO;  G_swap = ZERO
      call bb_block_cmat_add_perm(q(q(pq)), W(q(pw)), nmol, perm_sigma, G_swap, Cmat_swap)
      call bb_block_eval_cmat(Cmat_swap, neg_lmax_O3, q_dum)
      UB_sigma_out = neg_lmax_O3

      ! Process σ_greedy: fixed-perm SO3BB with RHUGE initial UB (always runs).
      Cmat_swap = ZERO;  G_swap = ZERO
      call bb_block_cmat_add_perm(q(q(pq)), W(q(pw)), nmol, perm_sigma, G_swap, Cmat_swap)
      UB_so3 = RHUGE
      call bb_block_cmat_so3bb(Cmat_swap, UB_so3, neg_lmax_so3_ij, n_leaves_ij)
      n_leaves_sigma = n_leaves_ij
      if (neg_lmax_so3_ij < UB_so3) UB_so3 = neg_lmax_so3_ij

      ! Step 2: all M(M-1)/2 swap neighbors, pruned by Phase A vs UB_so3=neg_lmax_SO3(σ_greedy).
      n_cand = nmol * (nmol - 1) / 2
      do i_mol = 1, nmol - 1
        do j_mol = i_mol + 1, nmol
          perm_swap(1:nmol)  = perm_sigma(1:nmol)
          perm_swap(i_mol)   = perm_sigma(j_mol)
          perm_swap(j_mol)   = perm_sigma(i_mol)

          Cmat_swap = ZERO;  G_swap = ZERO
          call bb_block_cmat_add_perm(q(q(pq)), W(q(pw)), nmol, perm_swap, G_swap, Cmat_swap)
          call bb_block_eval_cmat(Cmat_swap, neg_lmax_O3, q_dum)

          if (neg_lmax_O3 >= UB_so3) then
            n_pruned_A = n_pruned_A + 1
            cycle
          end if
          call bb_block_cmat_so3bb(Cmat_swap, UB_so3, neg_lmax_so3_ij, n_leaves_ij)
          n_leaves_swaps = n_leaves_swaps + n_leaves_ij
          if (neg_lmax_so3_ij < UB_so3) UB_so3 = neg_lmax_so3_ij
        end do
      end do
      UB_swap_out = UB_so3
    end associate
  end subroutine bb_list_run_swap_so3bb_analyze
!
!| Exact SO3BB via sigma BB tree traversal.
!  Runs the sigma BB DFS but evaluates each leaf permutation with fixed-permutation SO3BB
!  (bb_block_cmat_so3bb) instead of O3. Uses UB_SO3 (not UB_O3) for sigma BB pruning,
!  so the result is the exact SO3BB optimum.
!
!  Correctness: any pruned branch has O3 LB > UB_SO3. Since neg_lmax_SO3(sigma) >=
!  neg_lmax_O3(sigma) >= O3 LB > UB_SO3 for all sigma in the branch, pruning is safe.
!| One DFS step of sigma BB with fixed-permutation SO3BB at each leaf.
!  Mirrors run_bb but replaces the O3 leaf evaluation with SO3BB.
  pure subroutine run_bb_exact_so3(UB_so3, n_ls, n_lso3, pq, ps, pw, q, s, W)
    real(RK), intent(inout)    :: UB_so3
    integer(IK), intent(inout) :: n_ls, n_lso3
    integer(IK), intent(in)    :: pq(*), ps(*), pw(*), q(*)
    integer(IK), intent(inout) :: s(*)
    real(RK), intent(inout)    :: W(*)
    associate ( &
   &  n => q(bb_list_NUMBER_OF_SPEACIES), &
   &  b => s(bb_list_INDEX_TO_SPEACIES), &
   &  ub => W(bb_list_INDEX_TO_UPPERBOUND), &
   &  nv => W(bb_list_INDEX_TO_N_EVAL) &
   &  )
!     Descent: same as run_bb but uses UB_so3 for pruning
      do
        call bb_block_descend(UB_so3, q(pq(b)), s(ps(b)), W(pw(b)))
        if (b == n .or. bb_block_tree_is_empty(q(pq(b)), s(ps(b)))) exit
        b = b + 1
        call bb_block_inheritance(q(pq(b)), s(ps(b)), W(pw(b)), &
       &                          q(pq(b - 1)), s(ps(b - 1)), W(pw(b - 1)))
      end do
!     Leaf evaluation: SO3BB instead of O3
      if (bb_block_is_bottom(q(pq(b)), s(ps(b))) .and. b == n) then
        block
          real(RK)    :: cv, Cmat(DD), G, neg_so3
          integer(IK) :: perm(SO3BB_MAX_NMOL), nmol, n_lv
          n_ls = n_ls + 1
          nmol = bb_block_nmol(q(pq(b)))
          cv = bb_block_current_value(q(pq(b)), s(ps(b)), W(pw(b)))
          if (cv < UB_so3) then
            call bb_block_current_perm(q(pq(b)), s(ps(b)), nmol, perm)
            G = ZERO; Cmat = ZERO
            call bb_block_cmat_add_perm(q(pq(b)), W(pw(b)), nmol, perm, G, Cmat)
            call bb_block_cmat_so3bb_deep(Cmat, UB_so3, neg_so3, n_lv)
            n_lso3 = n_lso3 + n_lv
            if (neg_so3 < UB_so3) then
              UB_so3 = neg_so3
              ub = UB_so3
              call save_state(pq, ps, q, s)
            end if
          end if
        end block
      end if
!     LB update
      call update_lowerbound(b, pq, ps, pw, q, s, W)
!     Ascent: same as run_bb
      do
        call bb_block_ascend(UB_so3, q(pq(b)), s(ps(b)), W(pw(b)))
        if (b == 1 .or. bb_block_is_left(UB_so3, q(pq(b)), s(ps(b)), W(pw(b)))) exit
        b = b - 1
      end do
      block
        integer(IK) :: i
        nv = ZERO
        do i = 1, n
          nv = nv + bb_block_evaluation_count(W(pw(i)))
        end do
      end block
    end associate
  end subroutine run_bb_exact_so3
!
!| Exact SO3BB with SO3-based sigma pruning: explicit sigma DFS with per-level SO3 LB + exact SO3 at leaves.
!  At each intermediate sigma level l, prunes if -λ_max(K(C_partial(l))) + H_rem_uncstr >= UB.
!  At full sigma leaves (all molecules assigned), runs bb_block_cmat_so3bb_deep for exact result.
!  For n_block=1 only.
  pure subroutine run_bb_exact_so3_outerprune(UB_so3, n_ls, n_lso3, n_inter, pq, ps, pw, q, s, W, Fa_uncstr)
    use mod_Hungarian, only: Hungarian
    real(RK), intent(inout)    :: UB_so3
    integer(IK), intent(inout) :: n_ls, n_lso3, n_inter
    integer(IK), intent(in)    :: pq(*), ps(*), pw(*), q(*)
    integer(IK), intent(inout) :: s(*)
    real(RK), intent(inout)    :: W(*)
    real(RK), intent(in)       :: Fa_uncstr(SO3BB_MAX_NMOL, SO3BB_MAX_NMOL)
    integer(IK), parameter     :: MXSTK = 2 * SO3BB_MAX_NMOL + 4
    integer(IK) :: stk_l(MXSTK), stk_j(MXSTK), sp
    integer(IK) :: perm(SO3BB_MAX_NMOL), perm_add(SO3BB_MAX_NMOL)
    logical     :: used_pos(SO3BB_MAX_NMOL)
    real(RK)    :: Cmat(DD, 0:SO3BB_MAX_NMOL), G(0:SO3BB_MAX_NMOL)
    real(RK)    :: Kmat(4, 4), lam(4), Vmat(4, 4), lb_out
    integer(IK) :: av(SO3BB_MAX_NMOL)
    real(RK)    :: neg_so3
    integer(IK) :: nmol, l_out, j_out, mol, pos, m_rem, nv, ia, ib, n_lv

    nmol = bb_block_nmol(q(pq(1)))
    if (nmol <= 0) return

    Cmat(:, 0) = ZERO;  G(0) = ZERO
    perm(1:nmol) = 0;   used_pos(1:nmol) = .false.
    sp = 1;  stk_l(1) = 1;  stk_j(1) = 1

    outer_dfs: do while (sp > 0)
      l_out = stk_l(sp);  j_out = stk_j(sp);  sp = sp - 1
      if (perm(l_out) /= 0) then
        used_pos(perm(l_out)) = .false.;  perm(l_out) = 0
      end if
      do while (j_out <= nmol .and. used_pos(j_out));  j_out = j_out + 1;  end do
      if (j_out > nmol) cycle outer_dfs

      perm(l_out) = j_out;  used_pos(j_out) = .true.
      if (sp < MXSTK) then
        sp = sp + 1;  stk_l(sp) = l_out;  stk_j(sp) = j_out + 1
      end if

      ! Incremental C matrix: copy level l_out-1, then add molecule l_out at position j_out
      G(l_out) = G(l_out - 1);  Cmat(:, l_out) = Cmat(:, l_out - 1)
      perm_add(1:nmol) = 0;  perm_add(l_out) = j_out
      call bb_block_cmat_add_perm(q(pq(1)), W(pw(1)), nmol, perm_add, G(l_out), Cmat(:, l_out))

      if (l_out < nmol) then
        ! SO3 pruning bound: -λ_max(K(C_partial)) + H_rem_uncstr
        n_inter = n_inter + 1
        call build_K(reshape(Cmat(:, l_out), [D, D]), Kmat);  call eigh4(Kmat, lam, Vmat)
        m_rem = nmol - l_out;  nv = 0
        do ib = 1, nmol
          if (.not. used_pos(ib)) then;  nv = nv + 1;  av(nv) = ib;  end if
        end do
        block
          real(RK) :: Fa_sub(max(1, m_rem), max(1, m_rem))
          real(RK) :: Wh(max(6, 2 * m_rem + 6))
          do ib = 1, m_rem
            do ia = 1, m_rem;  Fa_sub(ia, ib) = Fa_uncstr(l_out + ia, av(ib));  end do
          end do
          call Hungarian(m_rem, m_rem, Fa_sub(1, 1), Wh(1))
          lb_out = -lam(4) + Wh(1)
        end block
        if (lb_out >= UB_so3) then
          used_pos(j_out) = .false.;  perm(l_out) = 0;  cycle outer_dfs
        end if
        if (sp < MXSTK) then
          sp = sp + 1;  stk_l(sp) = l_out + 1;  stk_j(sp) = 1
        end if
      else
        ! Full sigma leaf: exact SO3 B&B
        n_ls = n_ls + 1
        neg_so3 = RHUGE
        call bb_block_cmat_so3bb_deep(Cmat(:, l_out), UB_so3, neg_so3, n_lv)
        n_lso3 = n_lso3 + n_lv
        if (neg_so3 < UB_so3) then
          UB_so3 = neg_so3
          W(bb_list_INDEX_TO_UPPERBOUND) = UB_so3
          do mol = 1, nmol
            pos = perm(mol)
            if (pos >= 1 .and. pos <= nmol) &
              s(bb_list_INDEX_TO_BESTSTATE + pos - 1) = mol
          end do
        end if
      end if
    end do outer_dfs
  end subroutine run_bb_exact_so3_outerprune
!
!| Exact SO3BB via sigma BB tree traversal.
!  For n_block=1: uses run_bb_exact_so3_outerprune (explicit sigma DFS with SO3 pruning).
!  For n_block>1: uses run_bb_exact_so3 (sigma BB tree + per-leaf SO3 BB).
  pure subroutine bb_list_run_exact_so3bb(q, s, W, &
 &    UB_so3_out, n_leaves_sigma, n_leaves_so3, n_inter_out)
    integer(IK), intent(in)    :: q(*)
    integer(IK), intent(inout) :: s(*)
    real(RK), intent(inout)    :: W(*)
    real(RK), intent(out)      :: UB_so3_out
    integer(IK), intent(out)   :: n_leaves_sigma, n_leaves_so3, n_inter_out
    integer(IK) :: pq, ps, pw
    real(RK)    :: UB_so3

    UB_so3_out = RHUGE; n_leaves_sigma = 0; n_leaves_so3 = 0; n_inter_out = 0

    associate ( &
 &    n => q(bb_list_NUMBER_OF_SPEACIES), &
 &    b => s(bb_list_INDEX_TO_SPEACIES), &
 &    ub => W(bb_list_INDEX_TO_UPPERBOUND), &
 &    lb => W(bb_list_INDEX_TO_LOWERBOUND) &
 &    )
      b = MAX(b, 1)
      pq = q_pointer(q); ps = s_pointer(q); pw = w_pointer(q)

      UB_so3 = RHUGE
      ub = UB_so3

      if (n == 1) then
        ! Single-block: explicit sigma DFS with SO3 pruning at each intermediate level
        block
          real(RK) :: Fa_uncstr(SO3BB_MAX_NMOL, SO3BB_MAX_NMOL)
          call bb_block_fa_eval_unconstrained(q(q(pq)), W(q(pw)), Fa_uncstr)
          call run_bb_exact_so3_outerprune(UB_so3, n_leaves_sigma, n_leaves_so3, n_inter_out, &
         &                                  q(pq), q(ps), q(pw), q, s, W, Fa_uncstr)
        end block
      else
        call update_lowerbound(b, q(pq), q(ps), q(pw), q, s, W)
        do
          call run_bb_exact_so3(UB_so3, n_leaves_sigma, n_leaves_so3, &
         &                      q(pq), q(ps), q(pw), q, s, W)
          if (bb_list_is_finished(q, s)) exit
          ub = UB_so3
          call update_lowerbound(b, q(pq), q(ps), q(pw), q, s, W)
          if (lb >= UB_so3) exit
        end do
      end if

      UB_so3_out = UB_so3
    end associate
  end subroutine bb_list_run_exact_so3bb
!
!| Profile exact SO3BB: records per-sigma-leaf SO3BB work counts and wall times.
!  Non-pure — uses system_clock for timing.
!  leaf_ran(i)    : .true. if leaf i triggered SO3BB (cv < UB_so3 at visit time)
!  leaf_so3_n(i)  : number of SO3BB leaf nodes evaluated for sigma leaf i
!  leaf_us(i)     : wall clock time in microseconds for that SO3BB call (0 if skipped)
!  n_ls_out       : total sigma leaves visited
  subroutine bb_list_run_exact_so3bb_profiled(q, s, W, UB_so3_out, &
 &    n_ls_out, n_lso3_out, leaf_ran, leaf_so3_n, leaf_us, max_leaf)
    integer(IK), intent(in)    :: q(*)
    integer(IK), intent(inout) :: s(*)
    real(RK), intent(inout)    :: W(*)
    real(RK), intent(out)      :: UB_so3_out
    integer(IK), intent(out)   :: n_ls_out, n_lso3_out
    integer(IK), intent(in)    :: max_leaf
    logical, intent(out)       :: leaf_ran(max_leaf)
    integer(IK), intent(out)   :: leaf_so3_n(max_leaf)
    real(RK), intent(out)      :: leaf_us(max_leaf)
    integer(IK) :: pq, ps, pw, cr, t_prev, t_now
    real(RK)    :: UB_so3

    UB_so3_out = RHUGE; n_ls_out = 0; n_lso3_out = 0
    leaf_ran = .false.; leaf_so3_n = 0; leaf_us = ZERO

    associate ( &
 &    n => q(bb_list_NUMBER_OF_SPEACIES), &
 &    b => s(bb_list_INDEX_TO_SPEACIES), &
 &    ub => W(bb_list_INDEX_TO_UPPERBOUND), &
 &    lb => W(bb_list_INDEX_TO_LOWERBOUND) &
 &    )
      b = MAX(b, 1)
      pq = q_pointer(q); ps = s_pointer(q); pw = w_pointer(q)
      call system_clock(count_rate=cr)
      call system_clock(t_prev)  ! start of search

      UB_so3 = RHUGE
      ub = UB_so3
      call update_lowerbound(b, q(pq), q(ps), q(pw), q, s, W)

      do
        do
          call bb_block_descend(UB_so3, q(q(pq + b - 1)), s(q(ps + b - 1)), W(q(pw + b - 1)))
          if (b == n .or. bb_block_tree_is_empty(q(q(pq + b - 1)), s(q(ps + b - 1)))) exit
          b = b + 1
          call bb_block_inheritance( &
         &  q(q(pq + b - 1)), s(q(ps + b - 1)), W(q(pw + b - 1)), &
         &  q(q(pq + b - 2)), s(q(ps + b - 2)), W(q(pw + b - 2)))
        end do

        if (bb_block_is_bottom(q(q(pq + b - 1)), s(q(ps + b - 1))) .and. b == n) then
          block
            real(RK)    :: cv, Cmat(DD), G, neg_so3
            integer(IK) :: perm(SO3BB_MAX_NMOL), nmol, n_lv, il
            n_ls_out = n_ls_out + 1
            il = n_ls_out
            nmol = bb_block_nmol(q(q(pq + b - 1)))
            cv = bb_block_current_value(q(q(pq + b - 1)), s(q(ps + b - 1)), W(q(pw + b - 1)))
            !-- Record inter-leaf time (time since previous leaf or start of search) --
            call system_clock(t_now)
            if (il <= max_leaf) then
              leaf_us(il) = real(t_now - t_prev, RK) / real(cr, RK) * 1.0e3_RK  ! ms
            end if
            t_prev = t_now
            if (cv < UB_so3 .and. il <= max_leaf) then
              leaf_ran(il) = .true.
              call bb_block_current_perm(q(q(pq + b - 1)), s(q(ps + b - 1)), nmol, perm)
              G = ZERO; Cmat = ZERO
              call bb_block_cmat_add_perm(q(q(pq + b - 1)), W(q(pw + b - 1)), nmol, perm, G, Cmat)
              call bb_block_cmat_so3bb(Cmat, UB_so3, neg_so3, n_lv)
              leaf_so3_n(il) = n_lv
              n_lso3_out = n_lso3_out + n_lv
              if (neg_so3 < UB_so3) then
                UB_so3 = neg_so3
                ub = UB_so3
                call save_state(q(pq), q(ps), q, s)
              end if
            end if
          end block
        end if

        call update_lowerbound(b, q(pq), q(ps), q(pw), q, s, W)
        do
          call bb_block_ascend(UB_so3, q(q(pq + b - 1)), s(q(ps + b - 1)), W(q(pw + b - 1)))
          if (b == 1 .or. bb_block_is_left( &
         &    UB_so3, q(q(pq + b - 1)), s(q(ps + b - 1)), W(q(pw + b - 1)))) exit
          b = b - 1
        end do

        if (bb_list_is_finished(q, s)) exit
        ub = UB_so3
        call update_lowerbound(b, q(pq), q(ps), q(pw), q, s, W)
        if (lb >= UB_so3) exit
      end do

      UB_so3_out = UB_so3
    end associate
  end subroutine bb_list_run_exact_so3bb_profiled
!
!| Priority-scheduled exact SO3BB.
!  Step 1 : SO3BB is run eagerly at the FIRST sigma leaf → finite UB_so3 for pruning.
!  Phase 1: sigma BB DFS (using UB_so3 from step 1) collects remaining sigma leaves
!           with cv < UB_so3 into a cv-sorted ALLOCATABLE buffer.  No SO3BB is called.
!  Phase 2: SO3BB evaluated in cv-ascending order; early exit when sl_cv(il) >= UB_so3.
!           Tightest-O3-leaf first drops UB_so3 fastest, skipping remaining leaves.
!  Correctness: pruned branches have O3 LB >= UB_so3 (SO3 value >= UB_so3) — safe.
  subroutine bb_list_run_so3bb_prio(q, s, W, UB_so3_out, n_leaves_sigma, n_leaves_so3, sort)
    integer(IK), intent(in)    :: q(*)
    integer(IK), intent(inout) :: s(*)
    real(RK), intent(inout)    :: W(*)
    real(RK), intent(out)      :: UB_so3_out
    integer(IK), intent(out)   :: n_leaves_sigma, n_leaves_so3
    logical, intent(in), optional :: sort
    integer(IK), parameter     :: MAX_NSTATE = SO3BB_MAX_NMOL * SO3BB_MAX_NBLOCK
    integer(IK)                :: state_step1(MAX_NSTATE)
    real(RK),    allocatable   :: sl_cv(:), sl_Cmat(:,:)
    integer(IK), allocatable   :: sl_state(:,:)
    integer(IK) :: sl_cap, n_sl, nstate, pq, ps, pw
    real(RK)    :: sig_ub, UB_so3
    logical     :: do_sort
    do_sort = .true.; if (present(sort)) do_sort = sort

    UB_so3_out = RHUGE; n_leaves_sigma = 0; n_leaves_so3 = 0
    n_sl = 0; sl_cap = 64_IK
    allocate(sl_cv(sl_cap), sl_Cmat(DD, sl_cap), sl_state(MAX_NSTATE, sl_cap))

    associate ( &
 &    n  => q(bb_list_NUMBER_OF_SPEACIES), &
 &    b  => s(bb_list_INDEX_TO_SPEACIES), &
 &    ub => W(bb_list_INDEX_TO_UPPERBOUND), &
 &    lb => W(bb_list_INDEX_TO_LOWERBOUND) &
 &    )
      b = MAX(b, 1)
      pq = q_pointer(q); ps = s_pointer(q); pw = w_pointer(q)

      block
        integer(IK) :: ib
        nstate = 0
        do ib = 0, n - 1
          nstate = nstate + bb_block_statesize(q(q(pq + ib)))
        end do
      end block

      ! === Step 1: one sigma BB Descend+Update+Ascend (cost n_mol*(n_mol-1)) ===
      ! sig_ub = first leaf sigma value (lower bound on neg_lmax_SO3),
      ! BESTSTATE = first leaf perm, n_mol*(n_mol-1)-1 nodes pre-evaluated in sigma tree.
      call bb_list_run(q, s, W, maxeval=0_IK)
      n_leaves_sigma = 1
      sig_ub = ub   ! sigma BB upper bound; tightens dynamically during Phase 1
      state_step1(1:nstate) = s(bb_list_INDEX_TO_BESTSTATE : &
     &                          bb_list_INDEX_TO_BESTSTATE + nstate - 1)

      ! === Phase 1: continue sigma BB DFS from step-1 state ===
      ! Uses sig_ub (same as sigma BB's ub) for pruning — identical structure to
      ! bb_list_run_exact_so3bb but collecting Cmats instead of running SO3BB.
      ! sig_ub tightens whenever a leaf with lower cv is found, matching ③'s pruning.
      if (.not. bb_list_is_finished(q, s)) then
        call update_lowerbound(b, q(pq), q(ps), q(pw), q, s, W)
        if (lb < sig_ub) then
          do
            do
              call bb_block_descend(sig_ub, q(q(pq + b - 1)), s(q(ps + b - 1)), W(q(pw + b - 1)))
              if (b == n .or. bb_block_tree_is_empty(q(q(pq + b - 1)), s(q(ps + b - 1)))) exit
              b = b + 1
              call bb_block_inheritance( &
             &  q(q(pq + b - 1)), s(q(ps + b - 1)), W(q(pw + b - 1)), &
             &  q(q(pq + b - 2)), s(q(ps + b - 2)), W(q(pw + b - 2)))
            end do

            if (bb_block_is_bottom(q(q(pq + b - 1)), s(q(ps + b - 1))) .and. b == n) then
              block
                real(RK)    :: cv, Cmat(DD), G
                integer(IK) :: perm(SO3BB_MAX_NMOL), nmol_ib, ib
                n_leaves_sigma = n_leaves_sigma + 1
                cv = bb_block_current_value(q(q(pq + b - 1)), s(q(ps + b - 1)), W(q(pw + b - 1)))
                if (cv < sig_ub) then
                  sig_ub = cv  ! sigma BB ub tightens: same update as run_bb
                  G = ZERO; Cmat = ZERO
                  do ib = 0, n - 1
                    nmol_ib = bb_block_nmol(q(q(pq + ib)))
                    call bb_block_current_perm(q(q(pq + ib)), s(q(ps + ib)), nmol_ib, perm)
                    call bb_block_cmat_add_perm(q(q(pq + ib)), W(q(pw + ib)), nmol_ib, perm, G, Cmat)
                  end do
                  ! Grow buffer if needed
                  if (n_sl == sl_cap) then
                    block
                      real(RK),    allocatable :: tmp_cv(:), tmp_Cmat(:,:)
                      integer(IK), allocatable :: tmp_state(:,:)
                      integer(IK) :: new_cap
                      new_cap = sl_cap * 2_IK
                      allocate(tmp_cv(new_cap), tmp_Cmat(DD, new_cap), &
                     &         tmp_state(MAX_NSTATE, new_cap))
                      tmp_cv(1:n_sl)       = sl_cv(1:n_sl)
                      tmp_Cmat(:, 1:n_sl)  = sl_Cmat(:, 1:n_sl)
                      tmp_state(:, 1:n_sl) = sl_state(:, 1:n_sl)
                      call move_alloc(tmp_cv, sl_cv)
                      call move_alloc(tmp_Cmat, sl_Cmat)
                      call move_alloc(tmp_state, sl_state)
                      sl_cap = new_cap
                    end block
                  end if
                  call save_state(q(pq), q(ps), q, s)
                  if (do_sort) then
                    block
                      integer(IK) :: ins, i
                      ins = n_sl + 1
                      do i = n_sl, 1, -1
                        if (sl_cv(i) <= cv) exit
                        sl_cv(i + 1)              = sl_cv(i)
                        sl_Cmat(:, i + 1)         = sl_Cmat(:, i)
                        sl_state(1:nstate, i + 1) = sl_state(1:nstate, i)
                        ins = i
                      end do
                      sl_cv(ins)              = cv
                      sl_Cmat(:, ins)         = Cmat
                      sl_state(1:nstate, ins) = s(bb_list_INDEX_TO_BESTSTATE : &
                     &                             bb_list_INDEX_TO_BESTSTATE + nstate - 1)
                      n_sl = n_sl + 1
                    end block
                  else
                    n_sl = n_sl + 1
                    sl_cv(n_sl)              = cv
                    sl_Cmat(:, n_sl)         = Cmat
                    sl_state(1:nstate, n_sl) = s(bb_list_INDEX_TO_BESTSTATE : &
                   &                             bb_list_INDEX_TO_BESTSTATE + nstate - 1)
                  end if
                end if
              end block
            end if

            call update_lowerbound(b, q(pq), q(ps), q(pw), q, s, W)
            do
              call bb_block_ascend(sig_ub, q(q(pq + b - 1)), s(q(ps + b - 1)), W(q(pw + b - 1)))
              if (b == 1 .or. bb_block_is_left( &
             &    sig_ub, q(q(pq + b - 1)), s(q(ps + b - 1)), W(q(pw + b - 1)))) exit
              b = b - 1
            end do
            if (bb_list_is_finished(q, s)) exit
            ub = sig_ub   ! keep sigma BB's ub in sync with sig_ub
            call update_lowerbound(b, q(pq), q(ps), q(pw), q, s, W)
            if (lb >= sig_ub) exit
          end do
        end if
      end if

      ! === Phase 2: SO3BB in cv-ascending order; UB_so3 starts at RHUGE ===
      ! Leaves collected in Phase 1 have cv < sig_ub (< first-leaf sigma value).
      ! Processing in cv order means the best leaf runs first → UB_so3 drops
      ! to near-optimal after the first SO3BB, pruning most of the buffer.
      UB_so3 = RHUGE
      block
        integer(IK) :: il, n_lv, best_il
        real(RK)    :: neg_so3
        best_il = 0
        do il = 1, n_sl
          if (sl_cv(il) >= UB_so3) then; if (do_sort) exit; cycle; end if
          call bb_block_cmat_so3bb(sl_Cmat(:, il), UB_so3, neg_so3, n_lv)
          n_leaves_so3 = n_leaves_so3 + n_lv
          if (neg_so3 < UB_so3) then
            UB_so3 = neg_so3
            best_il = il
          end if
        end do
        if (best_il > 0) then
          ub = UB_so3
          s(bb_list_INDEX_TO_BESTSTATE : bb_list_INDEX_TO_BESTSTATE + nstate - 1) = &
         &  sl_state(1:nstate, best_il)
          UB_so3_out = UB_so3
        else
          ! No Phase-2 leaf improved on Phase-1's sigma BB bound;
          ! first leaf from step 1 (sig_ub) is the best we found.
          s(bb_list_INDEX_TO_BESTSTATE : bb_list_INDEX_TO_BESTSTATE + nstate - 1) = &
         &  state_step1(1:nstate)
          UB_so3_out = sig_ub
        end if
      end block
    end associate

    deallocate(sl_cv, sl_Cmat, sl_state)
  end subroutine bb_list_run_so3bb_prio
!
!| Exact SO3 B&B for a sigma-DFS node: given partial permutation sigma_l(1:l),
!  performs a depth-50 quaternion binary tree search for the optimal rotation and
!  free-molecule assignment, updating W(bb_list_INDEX_TO_UPPERBOUND) if improved.
!
!  Evaluation function at each SO3 region a:
!    L = max_{R∈a} tr[R C_l] + max_σ' Σ_{i=l+1}^{nmol} F^a_{i,σ'(i)}
!  where C_l = Σ_{i=1}^{l} C_{i,σ_l(i)} (fixed part, precomputed once),
!        F^a_{ij} = max_{R∈a} tr[R C_{ij}] (per-pair analytic upper bound).
!  First term: constrained_upper(K_l, CS). Second term: Hungarian on Fa_rem.
!  Leaf (depth 50): evaluate via Rayleigh quotient at region center q_center.
!
!  Only n_block=1 is supported; returns immediately if n > 1 or l >= nmol.
!  W must be allocated with at least bb_list_memsize(q) + bb_list_exact_so3_extra_memsize(q) reals.
  pure subroutine bb_list_run_exact_so3bb_for_sigma(q, s, W, sigma_l, l)
    integer(IK), intent(in)    :: q(*), l
    integer(IK), intent(in)    :: sigma_l(l)
    integer(IK), intent(inout) :: s(*)
    real(RK), intent(inout)    :: W(*)
    ! DFS depth D_CONV_E=9: at most 2^9=512 leaves, exact constrained_upper at each.
    integer(IK), parameter :: D_CONV_E   = 9_IK
    integer(IK), parameter :: MAX_NCS_E  = D_CONV_E + 2_IK
    integer(IK), parameter :: STK_SIZE_E = D_CONV_E + 3_IK
    real(RK),    parameter :: SO3_TOL_E  = 1.0E-8_RK
    ! DFS stack (local arrays; no extra W space needed)
    real(RK)    :: stk_CS(4, MAX_NCS_E, STK_SIZE_E)
    integer(IK) :: stk_ncs(STK_SIZE_E), stk_depth(STK_SIZE_E), stk_oct(3, STK_SIZE_E)
    integer(IK) :: sp, d_cur, ncs_cur, oct_cur(3), oct_child(3)
    real(RK)    :: CS_cur(4, MAX_NCS_E), axis(4)
    integer(IK) :: pq, pw, nmol, nmol_rem
    integer(IK) :: i, ia, ib, j, sb_off
    logical     :: pos_used(SO3BB_MAX_NMOL)
    integer(IK) :: rem_mols(SO3BB_MAX_NMOL), rem_pos(SO3BB_MAX_NMOL)
    integer(IK) :: perm_full(SO3BB_MAX_NMOL), perm_rem(SO3BB_MAX_NMOL)
    real(RK)    :: G_l, Cmat_l(DD), G_rem_val, delta_lb, R_sq, xL_rem
    real(RK)    :: Fa_rem_local(SO3BB_MAX_NMOL, SO3BB_MAX_NMOL)
    logical     :: lap_gap_fires
    associate (n => q(bb_list_NUMBER_OF_SPEACIES))
      if (n /= 1) return
      pq   = q_pointer(q)
      pw   = w_pointer(q)
      nmol = bb_block_nmol(q(q(pq)))
      if (l < 0 .or. l >= nmol) return
      nmol_rem = nmol - l
      ! Build rem_mols (l+1..nmol) and rem_pos (unassigned positions)
      pos_used(1:nmol) = .false.
      do i = 1, l
        if (sigma_l(i) >= 1 .and. sigma_l(i) <= nmol) pos_used(sigma_l(i)) = .true.
      end do
      do ia = 1, nmol_rem
        rem_mols(ia) = l + ia
      end do
      ia = 0
      do ib = 1, nmol
        if (.not. pos_used(ib)) then
          ia = ia + 1
          rem_pos(ia) = ib
        end if
      end do
      if (ia /= nmol_rem) return
      ! Precompute Cmat_l (fixed-assignment contribution; constant throughout tree)
      perm_full(1:nmol) = 0
      if (l > 0) perm_full(1:l) = sigma_l(1:l)
      G_l = ZERO; Cmat_l = ZERO
      call bb_block_cmat_add_perm(q(q(pq)), W(q(pw)), nmol, perm_full, G_l, Cmat_l)
      ! Precompute G_rem_val: total inertia of remaining molecules (constant)
      G_rem_val = ZERO
      if (nmol_rem > 0) then
        block
          integer(IK) :: perm_rem_tmp(SO3BB_MAX_NMOL)
          real(RK)    :: Cmat_rem_tmp(DD)
          perm_rem_tmp = 0_IK
          do ia = 1, nmol_rem
            perm_rem_tmp(rem_mols(ia)) = rem_pos(ia)
          end do
          Cmat_rem_tmp = ZERO
          call bb_block_cmat_add_perm(q(q(pq)), W(q(pw)), nmol, perm_rem_tmp, G_rem_val, Cmat_rem_tmp)
        end block
      end if
      ! Initialize DFS stack: root CS = {(1,0,0,0)}, depth = 0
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
        ! Compute per-pair CS-constrained Fa and LAP for remaining molecules
        if (nmol_rem > 0) then
          call bb_block_fa_eval_cs_rem(q(q(pq)), W(q(pw)), nmol_rem, &
            rem_mols(1:nmol_rem), rem_pos(1:nmol_rem), &
            ncs_cur, CS_cur(:, 1:ncs_cur), Fa_rem_local)
          if (nmol_rem > 1) then
            block
              real(RK) :: delta_intra
              call bb_block_xL_root_gap(nmol_rem, Fa_rem_local, xL_rem, perm_rem, delta_lb)
              call bb_block_intra_sym_gap(q(q(pq)), W(q(pw)), nmol_rem, &
                rem_mols(1:nmol_rem), rem_pos(1:nmol_rem), perm_rem, &
                ncs_cur, CS_cur(:, 1:ncs_cur), delta_intra)
              delta_lb = min(delta_lb, delta_intra)
            end block
          else
            call bb_block_xL_root(nmol_rem, Fa_rem_local, xL_rem, perm_rem)
            delta_lb = ZERO
          end if
        else
          xL_rem = ZERO; delta_lb = ZERO; perm_rem = 0
        end if
        ! LAP gap pruning: (σ_rem*, τ_rem*) are provably uniform in CS when
        !   16 * G_rem² * ε² < delta_lb²,  delta_lb = min(delta_inter, delta_intra)
        !   delta_inter: inter-molecular LAP gap (bb_block_xL_root_gap)
        !   delta_intra: min over assigned pairs of (CU_best - CU_second) over symmetry ops
        !   ε² = 4 for d<3, ε² = 2 for d≥3 (see bb_list_run_so3bb for derivation)
        lap_gap_fires = .false.
        if (nmol_rem > 1 .and. delta_lb > ZERO) then
          if (d_cur < 3) then; R_sq = 4.0_RK; else; R_sq = 2.0_RK; end if
          lap_gap_fires = (16.0_RK * G_rem_val * G_rem_val * R_sq < delta_lb * delta_lb)
        end if
        if (lap_gap_fires .or. d_cur >= D_CONV_E) then
          ! Evaluate constrained_upper for sigma_rem candidates within this CS region.
          ! When lap_gap_fires: perm_rem is provably the joint-optimal assignment throughout CS
          !   (LAP gap guarantees sigma* is uniform), so one CU call suffices.
          ! At a leaf (d_cur >= D_CONV_E) without the gap: per-pair LAP (perm_rem) maximizes
          !   sum_ia max_q Cij, but the joint optimal may use a different assignment.
          !   For nmol_rem=2 we enumerate both assignments to stay exact; larger nmol_rem
          !   relies on perm_rem alone (approximate — LAP gap is expected to fire before leaves
          !   for typical data when nmol_rem is large).
          block
            integer(IK) :: perm_try(SO3BB_MAX_NMOL), perm_full_rem(SO3BB_MAX_NMOL)
            real(RK)    :: Cmat_rem(DD), G_dummy, K_tot(4, 4), lam_tot(4), V_tot(4, 4), ub_tot
            integer(IK) :: n_try, itry
            n_try = merge(2, 1, .not. lap_gap_fires .and. nmol_rem == 2)
            do itry = 1, n_try
              if (itry == 1) then
                perm_try(1:nmol_rem) = perm_rem(1:nmol_rem)
              else
                ! nmol_rem == 2: try the other assignment
                perm_try(1) = perm_rem(2); perm_try(2) = perm_rem(1)
              end if
              perm_full_rem = 0_IK
              do ia = 1, nmol_rem
                ib = perm_try(ia)
                if (ib >= 1 .and. ib <= nmol_rem) perm_full_rem(rem_mols(ia)) = rem_pos(ib)
              end do
              G_dummy = ZERO; Cmat_rem = ZERO
              call bb_block_cmat_add_perm(q(q(pq)), W(q(pw)), nmol, perm_full_rem, G_dummy, Cmat_rem)
              call build_K(reshape(Cmat_l + Cmat_rem, [D, D]), K_tot)
              call eigh4(K_tot, lam_tot, V_tot)
              call constrained_upper(K_tot, lam_tot, V_tot, CS_cur(:, 1:ncs_cur), ncs_cur, SO3_TOL_E, ub_tot)
              if (-ub_tot < W(bb_list_INDEX_TO_UPPERBOUND)) then
                W(bb_list_INDEX_TO_UPPERBOUND) = -ub_tot
                perm_full(1:nmol) = 0
                if (l > 0) perm_full(1:l) = sigma_l(1:l)
                do ia = 1, nmol_rem
                  ib = perm_try(ia)
                  if (ib >= 1 .and. ib <= nmol_rem) perm_full(rem_mols(ia)) = rem_pos(ib)
                end do
                sb_off = bb_list_INDEX_TO_BESTSTATE
                do ia = 1, nmol
                  ib = perm_full(ia)
                  if (ib >= 1 .and. ib <= nmol) s(sb_off + ib - 1) = ia
                end do
              end if
            end do
          end block
        else
          ! Branch: push +axis (explored first) and -axis (explored last)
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
    end associate
  end subroutine bb_list_run_exact_so3bb_for_sigma
!
!| Pure SO3 B&B with sigma-marginalized bounds (n_block=1 only).
!  Best-first (by UB): both children go to S; always expand highest-UB node.
!  UB = -xL (Hungarian relaxation; valid over all sigma in CS).
!  LB = max(lambda_max(K(perm_star)), lambda_max(K(perm_best))) if q_opt in CS,
!       else centroid Rayleigh quotient (perm_best = current best sigma from W).
!  State update uses exact eigenvalue from bb_block_eval_cmat.
!  Warm start must be done by the caller (e.g. bb_list_run_so3outer).
  pure subroutine run_bb_so3_outer(pq, pw, q, s, W, n_nodes, n_leaves, n_eps_leaves, &
 &                                  depth_hist, gap_sum, gap_min, gap_max, &
 &                                  prune_hist, lb_sum, lb_min, lb_max)
    integer(IK), intent(in)    :: pq(*), pw(*)
    integer(IK), intent(in)    :: q(*)
    integer(IK), intent(inout) :: s(*)
    real(RK), intent(inout)    :: W(*)
    integer(IK), intent(inout) :: n_nodes, n_leaves, n_eps_leaves
    integer(IK), intent(inout), optional :: depth_hist(0:)
    real(RK),    intent(inout), optional :: gap_sum(0:)
    real(RK),    intent(inout), optional :: gap_min(0:)
    real(RK),    intent(inout), optional :: gap_max(0:)
    integer(IK), intent(inout), optional :: prune_hist(0:)
    real(RK),    intent(inout), optional :: lb_sum(0:)
    real(RK),    intent(inout), optional :: lb_min(0:)
    real(RK),    intent(inout), optional :: lb_max(0:)
    integer(IK), parameter :: D_CONV   = 100_IK
    integer(IK), parameter :: MAX_DIAG_NODES = 5000_IK
    integer(IK), parameter :: MAX_NCS  = D_CONV + 2_IK
    integer(IK), parameter :: STK_SIZE = 4096_IK  ! heap-allocated; large for best-first
    real(RK),    parameter :: SO3_TOL  = 1.0E-8_RK
    ! Focus nodes
    real(RK)    :: f_CS(4, MAX_NCS, 2)
    integer(IK) :: f_ncs(2), f_d(2)
    real(RK)    :: f_V(4, 4, 2)
    real(RK)    :: f_UB(2), f_LB(2)
    logical     :: f_active(2)
    ! Queue S (best-first by UB = -xL) -- allocatable to avoid stack overflow
    real(RK), allocatable    :: s_CS(:, :, :)
    integer(IK), allocatable :: s_ncs(:), s_d(:)
    real(RK), allocatable    :: s_UB(:), s_V(:, :, :)
    integer(IK) :: n_S, ibest, i
    ! Branching workspace
    integer(IK) :: fi, ch_ncs, ch_d, ia, ib
    real(RK)    :: ch_CS_p(4, MAX_NCS), ch_CS_m(4, MAX_NCS)
    real(RK)    :: ch_V_p(4, 4), ch_V_m(4, 4)
    real(RK)    :: ch_UB_p, ch_LB_p, ch_UB_m, ch_LB_m
    real(RK)    :: axis(4), qM(4)
    logical     :: changed, in_cs
    ! Node evaluation workspace
    real(RK)    :: Fa_cs(SO3BB_MAX_NMOL, SO3BB_MAX_NMOL)
    real(RK)    :: Cmat_comb(DD), G_tmp
    real(RK)    :: K_node(4, 4)
    real(RK)    :: q_sum(4), q_center(4), norm_q, neg_lmax_exact, q_opt_dum(4), lb_val, xL
    real(RK)    :: G_UB_now
    integer(IK) :: perm_star(SO3BB_MAX_NMOL)
    ! Top-k LB: current-best-sigma workspace
    integer(IK) :: perm_best(SO3BB_MAX_NMOL)
    real(RK)    :: Cmat_best(DD), G_tmp2, lam_best(4), V_best(4, 4), lb_constrained
    integer(IK) :: nmol, j, kk

    nmol = bb_block_nmol(q(pq(1)))
    if (nmol <= 0) return

    allocate(s_CS(4, MAX_NCS, STK_SIZE), s_ncs(STK_SIZE), &
             s_d(STK_SIZE), s_UB(STK_SIZE), s_V(4, 4, STK_SIZE))
    n_S = 8
    do i = 1, 8
      s_ncs(i) = 4_IK;  s_d(i) = 3_IK;  s_UB(i) = RHUGE
      s_CS(:, :, i) = ZERO;  s_V(:, :, i) = ZERO
      s_CS(1, 1, i) = ONE;                          s_V(1, 1, i) = ONE
      s_CS(2, 2, i) = real(1-2*mod(i-1,   2), RK); s_V(2, 2, i) = s_CS(2, 2, i)
      s_CS(3, 3, i) = real(1-2*mod((i-1)/2, 2), RK); s_V(3, 3, i) = s_CS(3, 3, i)
      s_CS(4, 4, i) = real(1-2*mod((i-1)/4, 2), RK); s_V(4, 4, i) = s_CS(4, 4, i)
    end do
    f_active(1) = .false.; f_active(2) = .false.

    do
      !--- Refill inactive focus slots from S (best-first by UB = -xL) ---
      do fi = 1, 2
        if (f_active(fi) .or. n_S == 0) cycle
        ibest = 1
        do i = 2, n_S
          if (s_UB(i) > s_UB(ibest)) ibest = i
        end do
        f_ncs(fi) = s_ncs(ibest); f_d(fi) = s_d(ibest)
        f_V(:, :, fi) = s_V(:, :, ibest)
        f_CS(:, 1:f_ncs(fi), fi) = s_CS(:, 1:f_ncs(fi), ibest)
        if (ibest < n_S) then
          s_ncs(ibest) = s_ncs(n_S); s_d(ibest) = s_d(n_S)
          s_V(:, :, ibest) = s_V(:, :, n_S); s_UB(ibest) = s_UB(n_S)
          s_CS(:, 1:s_ncs(ibest), ibest) = s_CS(:, 1:s_ncs(ibest), n_S)
        end if
        n_S = n_S - 1
        !--- Evaluate node ---
        n_nodes = n_nodes + 1
        call bb_block_fa_eval_cs(q(pq(1)), W(pw(1)), f_ncs(fi), f_CS(:, 1:f_ncs(fi), fi), Fa_cs)
        if (any(Fa_cs(1:nmol, 1:nmol) >= RHUGE * 0.5_RK)) then
          xL = RHUGE
        else
          call bb_block_xL_root(nmol, Fa_cs, xL, perm_star)
        end if
        if (xL >= W(bb_list_INDEX_TO_UPPERBOUND)) then
          if (present(prune_hist)) &
            prune_hist(min(f_d(fi), ubound(prune_hist, 1))) = &
            prune_hist(min(f_d(fi), ubound(prune_hist, 1))) + 1_IK
          f_active(fi) = .false.; cycle
        end if
        if (present(depth_hist)) then
          depth_hist(min(f_d(fi), ubound(depth_hist, 1))) = &
            depth_hist(min(f_d(fi), ubound(depth_hist, 1))) + 1_IK
          if (present(gap_sum)) then
            gap_sum(min(f_d(fi), ubound(gap_sum, 1))) = &
              gap_sum(min(f_d(fi), ubound(gap_sum, 1))) &
              + (-xL)
          end if
          if (present(gap_min)) then
            gap_min(min(f_d(fi), ubound(gap_min, 1))) = &
              min(gap_min(min(f_d(fi), ubound(gap_min, 1))), -xL)
          end if
          if (present(gap_max)) then
            gap_max(min(f_d(fi), ubound(gap_max, 1))) = &
              max(gap_max(min(f_d(fi), ubound(gap_max, 1))), -xL)
          end if
        end if
        f_UB(fi) = -xL  ! valid UB on achievable lambda_max over all sigma in CS
        G_tmp = ZERO; Cmat_comb = ZERO
        call bb_block_cmat_add_perm(q(pq(1)), W(pw(1)), nmol, perm_star, G_tmp, Cmat_comb)
        call bb_block_eval_cmat(Cmat_comb, neg_lmax_exact, q_opt_dum)
        if (neg_lmax_exact < W(bb_list_INDEX_TO_UPPERBOUND)) then
          W(bb_list_INDEX_TO_UPPERBOUND) = neg_lmax_exact
          do j = 1, nmol
            if (perm_star(j) >= 1 .and. perm_star(j) <= nmol) &
              s(bb_list_INDEX_TO_BESTSTATE + perm_star(j) - 1) = j
          end do
        end if
        call build_K(reshape(Cmat_comb, [D, D]), K_node)
        in_cs = .true.
        do kk = 1, f_ncs(fi)
          if (dot_product(q_opt_dum, f_CS(:, kk, fi)) < ZERO) then
            in_cs = .false.; exit
          end if
        end do
        if (.not. in_cs) then
          in_cs = .true.
          do kk = 1, f_ncs(fi)
            if (dot_product(-q_opt_dum, f_CS(:, kk, fi)) < ZERO) then
              in_cs = .false.; exit
            end if
          end do
        end if
        if (in_cs) then
          lb_val = -neg_lmax_exact
        else
          q_sum = f_V(:,1,fi) + f_V(:,2,fi) + f_V(:,3,fi) + f_V(:,4,fi)
          norm_q = sqrt(dot_product(q_sum, q_sum))
          if (norm_q < 1.0E-30_RK) norm_q = ONE
          q_center = q_sum / norm_q
          lb_val = dot_product(q_center, matmul(K_node, q_center))
        end if
        ! Top-k LB: constrained max of perm_best (current global-best sigma) in this CS
        perm_best = 0_IK
        do j = 1, nmol
          kk = s(bb_list_INDEX_TO_BESTSTATE + j - 1)
          if (kk >= 1_IK .and. kk <= nmol) perm_best(kk) = j
        end do
        if (all(perm_best(1:nmol) >= 1_IK)) then
          G_tmp2 = ZERO; Cmat_best = ZERO
          call bb_block_cmat_add_perm(q(pq(1)), W(pw(1)), nmol, perm_best, G_tmp2, Cmat_best)
          call build_K(reshape(Cmat_best, [D, D]), K_node)
          call eigh4(K_node, lam_best, V_best)
          call constrained_upper(K_node, lam_best, V_best, f_CS(:, :, fi), f_ncs(fi), SO3_TOL, lb_constrained)
          lb_val = max(lb_val, lb_constrained)
          ! B案: update incumbent if constrained max of perm_best exceeds current best
          if (-lb_constrained < W(bb_list_INDEX_TO_UPPERBOUND)) then
            W(bb_list_INDEX_TO_UPPERBOUND) = -lb_constrained
          end if
        end if
        f_LB(fi) = lb_val
        if (present(lb_sum)) &
          lb_sum(min(f_d(fi), ubound(lb_sum, 1))) = lb_sum(min(f_d(fi), ubound(lb_sum, 1))) + lb_val
        if (present(lb_min)) &
          lb_min(min(f_d(fi), ubound(lb_min, 1))) = min(lb_min(min(f_d(fi), ubound(lb_min, 1))), lb_val)
        if (present(lb_max)) &
          lb_max(min(f_d(fi), ubound(lb_max, 1))) = max(lb_max(min(f_d(fi), ubound(lb_max, 1))), lb_val)
        if (present(depth_hist) .and. n_nodes >= MAX_DIAG_NODES) then
          f_active(fi) = .false.; exit
        end if
        if (f_d(fi) >= D_CONV .or. (-W(bb_list_INDEX_TO_UPPERBOUND)) - f_LB(fi) <= SO3_TOL) then
          n_leaves = n_leaves + 1
          if ((-W(bb_list_INDEX_TO_UPPERBOUND)) - f_LB(fi) <= SO3_TOL) n_eps_leaves = n_eps_leaves + 1
          f_active(fi) = .false.
        else
          f_active(fi) = .true.
        end if
      end do

      !--- Global convergence: if max active UB ≤ incumbent + SO3_TOL,
      !    no unexplored region can improve on the incumbent → terminate early ---
      G_UB_now = -RHUGE
      if (f_active(1)) G_UB_now = max(G_UB_now, f_UB(1))
      if (f_active(2)) G_UB_now = max(G_UB_now, f_UB(2))
      do i = 1, n_S
        if (s_UB(i) > -W(bb_list_INDEX_TO_UPPERBOUND)) &
          G_UB_now = max(G_UB_now, s_UB(i))
      end do
      if (G_UB_now - (-W(bb_list_INDEX_TO_UPPERBOUND)) <= SO3_TOL) exit

      if (.not. f_active(1) .and. .not. f_active(2)) then
        if (n_S == 0) exit
        cycle
      end if

      !--- Prune: discard focus whose UB = -xL ≤ global best lambda_max ---
      changed = .false.
      do fi = 1, 2
        if (f_active(fi) .and. f_UB(fi) <= -W(bb_list_INDEX_TO_UPPERBOUND)) then
          f_active(fi) = .false.; changed = .true.
        end if
      end do
      !--- Crossing: discard the weaker focus if UB(one) ≤ LB(other) ---
      if (f_active(1) .and. f_active(2)) then
        if (f_UB(2) <= f_LB(1)) then
          f_active(2) = .false.; changed = .true.
        else if (f_UB(1) <= f_LB(2)) then
          f_active(1) = .false.; changed = .true.
        end if
      end if
      if (changed) cycle
      if (.not. f_active(1) .and. .not. f_active(2)) then
        if (n_S == 0) exit
        cycle
      end if

      !--- Select focus to branch: higher UB (best-first) ---
      if (f_active(1) .and. f_active(2)) then
        fi = merge(1, 2, f_UB(1) >= f_UB(2))
      else if (f_active(1)) then
        fi = 1
      else
        fi = 2
      end if

      !--- Branch focus fi ---
      call so3_leb_split(f_V(:, :, fi), axis, ia, ib, qM)
      ch_ncs = f_ncs(fi) + 1; ch_d = f_d(fi) + 1
      ch_CS_p(:, 1:f_ncs(fi)) = f_CS(:, 1:f_ncs(fi), fi); ch_CS_p(:, ch_ncs) =  axis
      ch_CS_m(:, 1:f_ncs(fi)) = f_CS(:, 1:f_ncs(fi), fi); ch_CS_m(:, ch_ncs) = -axis
      ch_V_p = f_V(:, :, fi); ch_V_p(:, ib) = qM
      ch_V_m = f_V(:, :, fi); ch_V_m(:, ia) = qM

      if (ch_d >= D_CONV) then
        !--- Both children are leaves: evaluate at centroid and close focus fi ---
        ! Plus leaf
        n_nodes = n_nodes + 1; n_leaves = n_leaves + 1
        call bb_block_fa_eval_cs(q(pq(1)), W(pw(1)), ch_ncs, ch_CS_p(:, 1:ch_ncs), Fa_cs)
        if (any(Fa_cs(1:nmol, 1:nmol) >= RHUGE * 0.5_RK)) then
          xL = RHUGE
        else
          call bb_block_xL_root(nmol, Fa_cs, xL, perm_star)
        end if
        if (xL < W(bb_list_INDEX_TO_UPPERBOUND)) then
          G_tmp = ZERO; Cmat_comb = ZERO
          call bb_block_cmat_add_perm(q(pq(1)), W(pw(1)), nmol, perm_star, G_tmp, Cmat_comb)
          call bb_block_eval_cmat(Cmat_comb, neg_lmax_exact, q_opt_dum)
          if (neg_lmax_exact < W(bb_list_INDEX_TO_UPPERBOUND)) then
            W(bb_list_INDEX_TO_UPPERBOUND) = neg_lmax_exact
            do j = 1, nmol
              if (perm_star(j) >= 1 .and. perm_star(j) <= nmol) &
                s(bb_list_INDEX_TO_BESTSTATE + perm_star(j) - 1) = j
            end do
          end if
          call build_K(reshape(Cmat_comb, [D, D]), K_node)
          in_cs = .true.
          do kk = 1, ch_ncs
            if (dot_product(q_opt_dum, ch_CS_p(:, kk)) < ZERO) then
              in_cs = .false.; exit
            end if
          end do
          if (.not. in_cs) then
            in_cs = .true.
            do kk = 1, ch_ncs
              if (dot_product(-q_opt_dum, ch_CS_p(:, kk)) < ZERO) then
                in_cs = .false.; exit
              end if
            end do
          end if
          if (in_cs) then
            lb_val = -neg_lmax_exact
          else
            q_sum = ch_V_p(:,1) + ch_V_p(:,2) + ch_V_p(:,3) + ch_V_p(:,4)
            norm_q = sqrt(dot_product(q_sum, q_sum))
            if (norm_q < 1.0E-30_RK) norm_q = ONE
            q_center = q_sum / norm_q
            lb_val = dot_product(q_center, matmul(K_node, q_center))
          end if
          if ((-W(bb_list_INDEX_TO_UPPERBOUND)) - lb_val <= SO3_TOL) n_eps_leaves = n_eps_leaves + 1
        else
          if (present(prune_hist)) &
            prune_hist(min(ch_d, ubound(prune_hist, 1))) = prune_hist(min(ch_d, ubound(prune_hist, 1))) + 1_IK
        end if
        ! Minus leaf
        n_nodes = n_nodes + 1; n_leaves = n_leaves + 1
        call bb_block_fa_eval_cs(q(pq(1)), W(pw(1)), ch_ncs, ch_CS_m(:, 1:ch_ncs), Fa_cs)
        if (any(Fa_cs(1:nmol, 1:nmol) >= RHUGE * 0.5_RK)) then
          xL = RHUGE
        else
          call bb_block_xL_root(nmol, Fa_cs, xL, perm_star)
        end if
        if (xL < W(bb_list_INDEX_TO_UPPERBOUND)) then
          G_tmp = ZERO; Cmat_comb = ZERO
          call bb_block_cmat_add_perm(q(pq(1)), W(pw(1)), nmol, perm_star, G_tmp, Cmat_comb)
          call bb_block_eval_cmat(Cmat_comb, neg_lmax_exact, q_opt_dum)
          if (neg_lmax_exact < W(bb_list_INDEX_TO_UPPERBOUND)) then
            W(bb_list_INDEX_TO_UPPERBOUND) = neg_lmax_exact
            do j = 1, nmol
              if (perm_star(j) >= 1 .and. perm_star(j) <= nmol) &
                s(bb_list_INDEX_TO_BESTSTATE + perm_star(j) - 1) = j
            end do
          end if
          call build_K(reshape(Cmat_comb, [D, D]), K_node)
          in_cs = .true.
          do kk = 1, ch_ncs
            if (dot_product(q_opt_dum, ch_CS_m(:, kk)) < ZERO) then
              in_cs = .false.; exit
            end if
          end do
          if (.not. in_cs) then
            in_cs = .true.
            do kk = 1, ch_ncs
              if (dot_product(-q_opt_dum, ch_CS_m(:, kk)) < ZERO) then
                in_cs = .false.; exit
              end if
            end do
          end if
          if (in_cs) then
            lb_val = -neg_lmax_exact
          else
            q_sum = ch_V_m(:,1) + ch_V_m(:,2) + ch_V_m(:,3) + ch_V_m(:,4)
            norm_q = sqrt(dot_product(q_sum, q_sum))
            if (norm_q < 1.0E-30_RK) norm_q = ONE
            q_center = q_sum / norm_q
            lb_val = dot_product(q_center, matmul(K_node, q_center))
          end if
          if ((-W(bb_list_INDEX_TO_UPPERBOUND)) - lb_val <= SO3_TOL) n_eps_leaves = n_eps_leaves + 1
        else
          if (present(prune_hist)) &
            prune_hist(min(ch_d, ubound(prune_hist, 1))) = prune_hist(min(ch_d, ubound(prune_hist, 1))) + 1_IK
        end if
        f_active(fi) = .false.
      else
        !--- Internal children: evaluate (UB = -xL, LB = centroid Rayleigh) ---
        ! Plus child
        n_nodes = n_nodes + 1
        call bb_block_fa_eval_cs(q(pq(1)), W(pw(1)), ch_ncs, ch_CS_p(:, 1:ch_ncs), Fa_cs)
        if (any(Fa_cs(1:nmol, 1:nmol) >= RHUGE * 0.5_RK)) then
          xL = RHUGE
        else
          call bb_block_xL_root(nmol, Fa_cs, xL, perm_star)
        end if
        if (xL < W(bb_list_INDEX_TO_UPPERBOUND)) then
          ch_UB_p = -xL
          G_tmp = ZERO; Cmat_comb = ZERO
          call bb_block_cmat_add_perm(q(pq(1)), W(pw(1)), nmol, perm_star, G_tmp, Cmat_comb)
          call bb_block_eval_cmat(Cmat_comb, neg_lmax_exact, q_opt_dum)
          if (neg_lmax_exact < W(bb_list_INDEX_TO_UPPERBOUND)) then
            W(bb_list_INDEX_TO_UPPERBOUND) = neg_lmax_exact
            do j = 1, nmol
              if (perm_star(j) >= 1 .and. perm_star(j) <= nmol) &
                s(bb_list_INDEX_TO_BESTSTATE + perm_star(j) - 1) = j
            end do
          end if
          call build_K(reshape(Cmat_comb, [D, D]), K_node)
          in_cs = .true.
          do kk = 1, ch_ncs
            if (dot_product(q_opt_dum, ch_CS_p(:, kk)) < ZERO) then
              in_cs = .false.; exit
            end if
          end do
          if (.not. in_cs) then
            in_cs = .true.
            do kk = 1, ch_ncs
              if (dot_product(-q_opt_dum, ch_CS_p(:, kk)) < ZERO) then
                in_cs = .false.; exit
              end if
            end do
          end if
          if (in_cs) then
            ch_LB_p = -neg_lmax_exact
          else
            q_sum = ch_V_p(:,1) + ch_V_p(:,2) + ch_V_p(:,3) + ch_V_p(:,4)
            norm_q = sqrt(dot_product(q_sum, q_sum))
            if (norm_q < 1.0E-30_RK) norm_q = ONE
            q_center = q_sum / norm_q
            ch_LB_p = dot_product(q_center, matmul(K_node, q_center))
          end if
        else
          ch_UB_p = -RHUGE; ch_LB_p = -RHUGE
          if (present(prune_hist)) &
            prune_hist(min(ch_d, ubound(prune_hist, 1))) = prune_hist(min(ch_d, ubound(prune_hist, 1))) + 1_IK
        end if
        ! Minus child
        n_nodes = n_nodes + 1
        call bb_block_fa_eval_cs(q(pq(1)), W(pw(1)), ch_ncs, ch_CS_m(:, 1:ch_ncs), Fa_cs)
        if (any(Fa_cs(1:nmol, 1:nmol) >= RHUGE * 0.5_RK)) then
          xL = RHUGE
        else
          call bb_block_xL_root(nmol, Fa_cs, xL, perm_star)
        end if
        if (xL < W(bb_list_INDEX_TO_UPPERBOUND)) then
          ch_UB_m = -xL
          G_tmp = ZERO; Cmat_comb = ZERO
          call bb_block_cmat_add_perm(q(pq(1)), W(pw(1)), nmol, perm_star, G_tmp, Cmat_comb)
          call bb_block_eval_cmat(Cmat_comb, neg_lmax_exact, q_opt_dum)
          if (neg_lmax_exact < W(bb_list_INDEX_TO_UPPERBOUND)) then
            W(bb_list_INDEX_TO_UPPERBOUND) = neg_lmax_exact
            do j = 1, nmol
              if (perm_star(j) >= 1 .and. perm_star(j) <= nmol) &
                s(bb_list_INDEX_TO_BESTSTATE + perm_star(j) - 1) = j
            end do
          end if
          call build_K(reshape(Cmat_comb, [D, D]), K_node)
          in_cs = .true.
          do kk = 1, ch_ncs
            if (dot_product(q_opt_dum, ch_CS_m(:, kk)) < ZERO) then
              in_cs = .false.; exit
            end if
          end do
          if (.not. in_cs) then
            in_cs = .true.
            do kk = 1, ch_ncs
              if (dot_product(-q_opt_dum, ch_CS_m(:, kk)) < ZERO) then
                in_cs = .false.; exit
              end if
            end do
          end if
          if (in_cs) then
            ch_LB_m = -neg_lmax_exact
          else
            q_sum = ch_V_m(:,1) + ch_V_m(:,2) + ch_V_m(:,3) + ch_V_m(:,4)
            norm_q = sqrt(dot_product(q_sum, q_sum))
            if (norm_q < 1.0E-30_RK) norm_q = ONE
            q_center = q_sum / norm_q
            ch_LB_m = dot_product(q_center, matmul(K_node, q_center))
          end if
        else
          ch_UB_m = -RHUGE; ch_LB_m = -RHUGE
          if (present(prune_hist)) &
            prune_hist(min(ch_d, ubound(prune_hist, 1))) = prune_hist(min(ch_d, ubound(prune_hist, 1))) + 1_IK
        end if

        !--- Place children: BOTH go to S (best-first; pop by UB on next refill) ---
        f_active(fi) = .false.
        if (ch_UB_p > -W(bb_list_INDEX_TO_UPPERBOUND)) then
          if ((-W(bb_list_INDEX_TO_UPPERBOUND)) - ch_LB_p <= SO3_TOL) then
            n_leaves = n_leaves + 1; n_eps_leaves = n_eps_leaves + 1
          else if (n_S < STK_SIZE) then
            n_S = n_S + 1
            s_ncs(n_S) = ch_ncs; s_d(n_S) = ch_d; s_V(:, :, n_S) = ch_V_p
            s_UB(n_S) = ch_UB_p; s_CS(:, 1:ch_ncs, n_S) = ch_CS_p(:, 1:ch_ncs)
          end if
        end if
        if (ch_UB_m > -W(bb_list_INDEX_TO_UPPERBOUND)) then
          if ((-W(bb_list_INDEX_TO_UPPERBOUND)) - ch_LB_m <= SO3_TOL) then
            n_leaves = n_leaves + 1; n_eps_leaves = n_eps_leaves + 1
          else if (n_S < STK_SIZE) then
            n_S = n_S + 1
            s_ncs(n_S) = ch_ncs; s_d(n_S) = ch_d; s_V(:, :, n_S) = ch_V_m
            s_UB(n_S) = ch_UB_m; s_CS(:, 1:ch_ncs, n_S) = ch_CS_m(:, 1:ch_ncs)
          end if
        end if
      end if
    end do
    deallocate(s_CS, s_ncs, s_d, s_V, s_UB)
  end subroutine run_bb_so3_outer
!
!| Pure SO3 B&B (outer loop) with warm start.
!  Warm start: one greedy sigma BB step (maxeval=0) for initial UB.
!  SO3 B&B: quaternion subdivision to D_CONV=30, sigma-marginalized bounds.
!  Only supports n_block=1.
  pure subroutine bb_list_run_so3outer(q, s, W, UB_so3_out, n_so3_nodes, n_so3_leaves, n_so3_eps_leaves, &
 &                                      depth_hist, gap_sum, gap_min, gap_max, &
 &                                      prune_hist, lb_sum, lb_min, lb_max)
    integer(IK), intent(in)    :: q(*)
    integer(IK), intent(inout) :: s(*)
    real(RK), intent(inout)    :: W(*)
    real(RK), intent(out)      :: UB_so3_out
    integer(IK), intent(out)   :: n_so3_nodes, n_so3_leaves, n_so3_eps_leaves
    integer(IK), intent(inout), optional :: depth_hist(0:)
    real(RK),    intent(inout), optional :: gap_sum(0:), gap_min(0:), gap_max(0:)
    integer(IK), intent(inout), optional :: prune_hist(0:)
    real(RK),    intent(inout), optional :: lb_sum(0:), lb_min(0:), lb_max(0:)
    integer(IK) :: pq, pw

    UB_so3_out = RHUGE;  n_so3_nodes = 0;  n_so3_leaves = 0;  n_so3_eps_leaves = 0

    associate ( &
   &  n  => q(bb_list_NUMBER_OF_SPEACIES), &
   &  ub => W(bb_list_INDEX_TO_UPPERBOUND) &
   &  )
      ub = RHUGE
      call bb_list_run(q, s, W, maxeval=0_IK)
      if (n /= 1) return

      pq = q_pointer(q);  pw = w_pointer(q)
      call run_bb_so3_outer(q(pq), q(pw), q, s, W, n_so3_nodes, n_so3_leaves, n_so3_eps_leaves, &
 &                          depth_hist, gap_sum, gap_min, gap_max, prune_hist, lb_sum, lb_min, lb_max)
      UB_so3_out = ub
    end associate
  end subroutine bb_list_run_so3outer
!
end module mod_bb_list

