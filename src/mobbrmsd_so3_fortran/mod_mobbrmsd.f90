!| molecular orientation corrected RMSD with branch-and-bound.
module mod_mobbrmsd
  use mod_dimspec_functions, only: D, setup_dimension
  use mod_params, only: &
 &      IK, &
 &      RK, &
 &      ONE => RONE, &
 &      ZERO => RZERO, &
 &      TEN => RTEN, &
 &      LN_TO_L10, &
 &      RHUGE
  use mod_bb_list
  use mod_bb_block
  use mod_mobbrmsd_state
  implicit none
  private
  public :: mol_block_input
  public :: mol_block_input_add_molecule
  public :: mol_block_input_destroy
  public :: setup_dimension
  public :: mobbrmsd_input_init
  public :: mobbrmsd_input
  public :: mobbrmsd_input_add_molecule
  public :: mobbrmsd_input_destroy
  public :: mobbrmsd_state
  public :: mobbrmsd
  public :: mobbrmsd_init
  public :: mobbrmsd_run
  public :: mobbrmsd_restart
  public :: mobbrmsd_n_dims
  public :: mobbrmsd_n_block
  public :: mobbrmsd_n_atoms
  public :: mobbrmsd_log_n_nodes
  public :: mobbrmsd_frac_n_nodes
  public :: mobbrmsd_exp_n_nodes
  public :: mobbrmsd_attributes
  public :: mobbrmsd_memsize
  public :: mobbrmsd_swap
  public :: mobbrmsd_swap_and_rotation
  public :: mobbrmsd_swap_indices
  public :: mobbrmsd_dump
  public :: mobbrmsd_load
  public :: mobbrmsd_destroy
  public :: mobbrmsd_run_so3bb
  public :: mobbrmsd_run_so3bb_so3prio
  public :: mobbrmsd_run_hybrid
  public :: mobbrmsd_run_swap_so3bb_analyze
  public :: mobbrmsd_run_exact_so3bb
  public :: mobbrmsd_run_exact_so3bb_profiled
  public :: mobbrmsd_run_so3outer
  public :: mobbrmsd_run_so3bb_prio
  public :: mobbrmsd_run_so3bb_noprio
  public :: mobbrmsd_run_sigma
  public :: mobbrmsd_run_so3bb_for_sigma
!
!| mol_block_input (for python interface)
  type mol_block_input
    sequence
    private
    integer(IK) :: m
    !! number of atoms per molecule
    integer(IK) :: n
    !! number of molecule
    integer(IK), allocatable :: sym(:, :)
    !! molecular symmetry
  end type mol_block_input
!
!| mobbrmsd_input
  type mobbrmsd_input
    sequence
    private
    type(mol_block_input), allocatable :: blk(:)
  end type mobbrmsd_input
!
!| mobbrmsd
  type mobbrmsd
    private
    sequence
    integer(IK)              :: d
    !! spatial dimension
    integer(IK), allocatable :: q(:)
    !! header array
    integer(IK), allocatable :: s(:)
    !! state template
  end type mobbrmsd
!
  interface mobbrmsd_init
    module procedure mobbrmsd_init_mobb, mobbrmsd_init_block
  end interface mobbrmsd_init
!
  interface mobbrmsd
    module procedure mobbrmsd_new, mobbrmsd_new_from_block
  end interface mobbrmsd
!
contains
!
!| init
  pure subroutine mobbrmsd_input_init(this)
    type(mobbrmsd_input), intent(inout) :: this
    !! self
    if (ALLOCATED(this%blk)) deallocate (this%blk)
  end subroutine mobbrmsd_input_init
!
!| add molecule
  pure subroutine mobbrmsd_input_add_molecule(this, m, n, sym)
    type(mobbrmsd_input), intent(inout) :: this
    !! self
    integer(IK), intent(in)             :: m
    !! number of atoms per molecule
    integer(IK), intent(in)             :: n
    !! number of molecule
    integer(IK), intent(in), optional   :: sym(:, :)
    !! molecular symmetry, sym(m, s-1)
    call mol_block_input_add_molecule(this%blk, m, n, sym)
  end subroutine mobbrmsd_input_add_molecule
!
!| destractor
  pure elemental subroutine mobbrmsd_input_destroy(this)
    type(mobbrmsd_input), intent(inout) :: this
    if (ALLOCATED(this%blk)) deallocate (this%blk)
  end subroutine mobbrmsd_input_destroy
!
! ------
!
!| add molecule
  pure subroutine mol_block_input_add_molecule(this, m, n, sym)
    type(mol_block_input), allocatable, intent(inout) :: this(:)
    !! mol_block_input array
    integer(IK), intent(in)            :: m
    !! number of atoms per molecule
    integer(IK), intent(in)            :: n
    !! number of molecule
    integer(IK), intent(in), optional  :: sym(:, :)
    !! molecular symmetry
    type(mol_block_input), allocatable :: blocks(:)
    integer(IK)                        :: nblock, i
!
    nblock = 1
    if (ALLOCATED(this)) nblock = nblock + SIZE(this)
!
    allocate (blocks(nblock))
    do concurrent(i=1:nblock - 1)
      blocks(i)%m = this(i)%m
      blocks(i)%n = this(i)%n
      call MOVE_ALLOC(from=this(i)%sym, to=blocks(i)%sym)
    end do
!
    blocks(nblock)%m = m
    blocks(nblock)%n = n
    if (PRESENT(sym)) then
      if (SIZE(sym) > 0) blocks(nblock)%sym = sym
    end if
!
    call MOVE_ALLOC(from=blocks, to=this)
!
  end subroutine mol_block_input_add_molecule
!
!| destractor
  pure elemental subroutine mol_block_input_destroy(this)
    type(mol_block_input), intent(inout) :: this
    if (ALLOCATED(this%sym)) deallocate (this%sym)
  end subroutine mol_block_input_destroy
!
! ------
!
!| constructor
  pure elemental function mobbrmsd_new(inp) result(res)
    type(mobbrmsd_input), intent(in) :: inp
    !! mobbrmsd_input
    type(mobbrmsd)                   :: res
    res = mobbrmsd_new_from_block(inp%blk)
  end function mobbrmsd_new
!
!| constructor, from mol_block_input. (for python interface)
  pure function mobbrmsd_new_from_block(blocks) result(res)
    type(mol_block_input), intent(in) :: blocks(:)
    !! mol_block_input array
    type(mobbrmsd)                    :: res
    call mobbrmsd_init_block(res, SIZE(blocks), blocks)
  end function mobbrmsd_new_from_block
!
!| constructor
  pure subroutine mobbrmsd_init_mobb(this, inp, dso3)
    type(mobbrmsd), intent(inout)    :: this
    !! self
    type(mobbrmsd_input), intent(in) :: inp
    !! mobbrmsd_input
    integer(IK), intent(in), optional :: dso3
    !! SO3 partition depth (default 5)
    if (.not. ALLOCATED(inp%blk)) return
    call mobbrmsd_init_block(this, SIZE(inp%blk), inp%blk, dso3)
  end subroutine mobbrmsd_init_mobb
!
!| constructor
  pure subroutine mobbrmsd_init_block(this, nblock, blocks, dso3)
    type(mobbrmsd), intent(inout)     :: this
    !! self
    integer(IK), intent(in)           :: nblock
    !! mobbrmsd_input
    type(mol_block_input), intent(in) :: blocks(nblock)
    !! number of block
    integer(IK), intent(in), optional :: dso3
    !! SO3 partition depth (default 5)
    type(bb_block)                    :: bbblk(nblock)
    !! blocks
    type(bb_list)                     :: bblst
    integer(IK)                       :: i
    do concurrent(i=1:nblock)
      if (ALLOCATED(blocks(i)%sym)) then
        call bb_block_init(bbblk(i), blocks(i)%m, blocks(i)%n, sym=blocks(i)%sym, d_so3=dso3)
      else
        call bb_block_init(bbblk(i), blocks(i)%m, blocks(i)%n, d_so3=dso3)
      end if
    end do
    call bb_list_init(bblst, nblock, bbblk)
    this%d = D
    this%q = bblst%q
    this%s = [bblst%s, mobbrmsd_state_NOT_YET_RUN_FLAG]
    call bb_block_destroy(bbblk)
    call bb_list_destroy(bblst)
  end subroutine mobbrmsd_init_block
!
!| run mobbrmsd
  pure subroutine mobbrmsd_run( &
 &                  this, &
 &                  state, &
 &                  X, Y, W, &
 &                  cutoff, &
 &                  ub_cutoff, &
 &                  difflim, &
 &                  maxeval, &
 &                  remove_com, &
 &                  sort_by_g, &
 &                  get_rotation, &
 &                  difflim_absolute &
 &                 )
    type(mobbrmsd), intent(in)          :: this
    !! mobbrmsd
    type(mobbrmsd_state), intent(inout) :: state
    !! mobbrmsd_state, the result is contained in this structure.
    real(RK), intent(in)                :: X(*)
    !! reference coordinate
    real(RK), intent(in)                :: Y(*)
    !! target coordinate
    real(RK), intent(inout), optional   :: W(*)
    !! work array, must be > header%memsize()
    real(RK), intent(in), optional      :: cutoff
    !! The search ends when lowerbound is determined to be greater than to cutoff.
    real(RK), intent(in), optional      :: ub_cutoff
    !! The search ends when upperbound is determined to be greater than to ub_cutoff.
    real(RK), intent(in), optional      :: difflim
    !! The search ends when the difference between the lower and upper bounds is less than difflim.
    integer(IK), intent(in), optional   :: maxeval
    !! The search ends when ncount exceeds maxiter.
    logical, intent(in), optional       :: remove_com
    !! if true, remove centroids. default [.true.]
    logical, intent(in), optional       :: sort_by_g
    !! if true, row is sorted respect to G of reference coordinate. default [.true.]
    logical, intent(in), optional       :: get_rotation
    !! if true, calculate rotation matrix. default [.false.]
    logical, intent(in), optional       :: difflim_absolute
    !! if true, use absolute difflim. default [.false.]
    integer(IK)                         :: d_
!
    if (PRESENT(get_rotation)) then
      d_ = MERGE(this%d, 0, get_rotation)
    else
      d_ = 0
    end if
    call mobbrmsd_state_init(state, d_, mobbrmsd_n_atoms(this), this%s) ! if d_<1, omit rotation matrix calculation.
!
    if (PRESENT(W)) then
      call bb_list_setup(&
     &       this%q, &
     &       state%s,  &
     &       X,  &
     &       Y,  &
     &       W, &
     &       remove_com=remove_com, &
     &       sort_by_g=sort_by_g &
     &      )
      call mobbrmsd_restart( &
     &       this, &
     &       state,  &
     &       W, &
     &       cutoff=cutoff, &
     &       ub_cutoff=ub_cutoff, &
     &       difflim=difflim, &
     &       maxeval=maxeval, &
     &       difflim_absolute=difflim_absolute &
     &      )
    else
      block
        real(RK), allocatable :: T(:)
        allocate (T(mobbrmsd_memsize(this)))
        call bb_list_setup(&
       &       this%q, &
       &       state%s,  &
       &       X,  &
       &       Y,  &
       &       T, &
       &       remove_com=remove_com &
       &      )
        call mobbrmsd_restart( &
       &       this, &
       &       state,  &
       &       T, &
       &       cutoff=cutoff, &
       &       ub_cutoff=ub_cutoff, &
       &       difflim=difflim, &
       &       maxeval=maxeval, &
       &       difflim_absolute=difflim_absolute &
       &      )
      end block
    end if
  end subroutine mobbrmsd_run
!
!| run mobbrmsd
  pure subroutine mobbrmsd_restart( &
 &                  this, &
 &                  state, &
 &                  W, &
 &                  cutoff, &
 &                  ub_cutoff, &
 &                  difflim, &
 &                  maxeval, &
 &                  difflim_absolute &
 &                 )
    type(mobbrmsd), intent(in)           :: this
    !! mobbrmsd
    type(mobbrmsd_state), intent(inout)  :: state
    !! mobbrmsd_state, the result is contained in this structure.
    real(RK), intent(inout)              :: W(*)
    !! work array, must be > header%memsize()
    real(RK), intent(in), optional       :: cutoff
    !! The search ends when lowerbound is determined to be greater than to cutoff.
    real(RK), intent(in), optional       :: ub_cutoff
    !! The search ends when lowerbound is determined to be greater than to ub_cutoff.
    real(RK), intent(in), optional       :: difflim
    !! The search ends when the difference between the lower and upper bounds is less than difflim.
    integer(IK), intent(in), optional    :: maxeval
    !! The search ends when ncount exceeds maxiter.
    logical, intent(in), optional        :: difflim_absolute
    !! if true, use absolute difflim. default [.false.]
    integer(IK)                          :: ss
    call bb_list_run( &
      &    this%q, &
      &    state%s, &
      &    W, &
      &    cutoff=cutoff, &
      &    ub_cutoff=ub_cutoff, &
      &    difflim=difflim, &
      &    maxeval=maxeval, &
      &    difflim_absolute=difflim_absolute &
      &   )
    associate ( &
   &   ac => state%z(mobbrmsd_state_INDEX_TO_AUTOCORR), &
   &   ub => state%z(mobbrmsd_state_INDEX_TO_UPPERBOUND), &
   &   lb => state%z(mobbrmsd_state_INDEX_TO_LOWERBOUND), &
   &   ne => state%z(mobbrmsd_state_INDEX_TO_N_EVAL), &
   &   lr => state%z(mobbrmsd_state_INDEX_TO_LOG_RATIO), &
   &   rt => mobbrmsd_state_INDEX_TO_ROTMAT, &
   &   bbac => W(bb_list_INDEX_TO_AUTOCORR), &
   &   bbub => W(bb_list_INDEX_TO_UPPERBOUND), &
   &   bblb => W(bb_list_INDEX_TO_LOWERBOUND), &
   &   bbne => W(bb_list_INDEX_TO_N_EVAL), &
   &   bbln => W(bb_list_INDEX_TO_LOG_N_COMB) &
    )
      ac = bbac
      ub = bbub
      lb = bblb
      ne = bbne
      lr = LOG(bbne) - bbln
      ss = SIZE(state%s)
      if (bb_list_is_finished(this%q, state%s)) then
        state%s(ss) = mobbrmsd_state_IS_FINISHED_FLAG
      else
        state%s(ss) = mobbrmsd_state_ISNOT_FINISHED_FLAG
      end if
      if (mobbrmsd_state_has_rotation_matrix(state)) call bb_list_rotation_matrix(this%q, state%s, W, state%z(rt))
    end associate
  end subroutine mobbrmsd_restart
!
!| SO3 outer B&B using full-sigma Hungarian lower bound for SO3 pruning.
!  SO3 tree depth is taken from the block config (set via dso3 at mobbrmsd_init).
!  Calls bb_list_setup then bb_list_run_so3bb.  Results are stored in state.
  pure subroutine mobbrmsd_run_so3bb( &
 &                  this, state, X, Y, &
 &                  cutoff, ub_cutoff, difflim, maxeval, &
 &                  remove_com, sort_by_g &
 &                 )
    type(mobbrmsd), intent(in)          :: this
    type(mobbrmsd_state), intent(inout) :: state
    real(RK), intent(in)                :: X(*), Y(*)
    real(RK), intent(in), optional      :: cutoff, ub_cutoff, difflim
    integer(IK), intent(in), optional   :: maxeval
    logical, intent(in), optional       :: remove_com, sort_by_g
    integer(IK) :: ss
    real(RK), allocatable :: T(:)
    call mobbrmsd_state_init(state, 0_IK, mobbrmsd_n_atoms(this), this%s)
    allocate(T(mobbrmsd_memsize(this)))
    call bb_list_setup(this%q, state%s, X, Y, T, remove_com=remove_com, sort_by_g=sort_by_g)
    call bb_list_run_so3bb(this%q, state%s, T, &
   &                       cutoff=cutoff, ub_cutoff=ub_cutoff, &
   &                       difflim=difflim, maxeval=maxeval)
    associate ( &
   &   ac => state%z(mobbrmsd_state_INDEX_TO_AUTOCORR), &
   &   ub => state%z(mobbrmsd_state_INDEX_TO_UPPERBOUND), &
   &   lb => state%z(mobbrmsd_state_INDEX_TO_LOWERBOUND), &
   &   ne => state%z(mobbrmsd_state_INDEX_TO_N_EVAL), &
   &   lr => state%z(mobbrmsd_state_INDEX_TO_LOG_RATIO), &
   &   bbac => T(bb_list_INDEX_TO_AUTOCORR), &
   &   bbub => T(bb_list_INDEX_TO_UPPERBOUND), &
   &   bblb => T(bb_list_INDEX_TO_LOWERBOUND), &
   &   bbne => T(bb_list_INDEX_TO_N_EVAL), &
   &   bbln => T(bb_list_INDEX_TO_LOG_N_COMB) &
    )
      ac = bbac; ub = bbub; lb = bblb; ne = bbne; lr = LOG(bbne) - bbln
    end associate
    ss = SIZE(state%s)
    if (bb_list_is_finished(this%q, state%s)) then
      state%s(ss) = mobbrmsd_state_IS_FINISHED_FLAG
    else
      state%s(ss) = mobbrmsd_state_ISNOT_FINISHED_FLAG
    end if
    deallocate(T)
  end subroutine mobbrmsd_run_so3bb
!
!| SO3BB with child-priority (better lower-bound child explored first within SO3 DFS).
  pure subroutine mobbrmsd_run_so3bb_so3prio( &
 &                  this, state, X, Y, &
 &                  cutoff, ub_cutoff, difflim, maxeval, &
 &                  remove_com, sort_by_g &
 &                 )
    type(mobbrmsd), intent(in)          :: this
    type(mobbrmsd_state), intent(inout) :: state
    real(RK), intent(in)                :: X(*), Y(*)
    real(RK), intent(in), optional      :: cutoff, ub_cutoff, difflim
    integer(IK), intent(in), optional   :: maxeval
    logical, intent(in), optional       :: remove_com, sort_by_g
    integer(IK) :: ss
    real(RK), allocatable :: T(:)
    call mobbrmsd_state_init(state, 0_IK, mobbrmsd_n_atoms(this), this%s)
    allocate(T(mobbrmsd_memsize(this)))
    call bb_list_setup(this%q, state%s, X, Y, T, remove_com=remove_com, sort_by_g=sort_by_g)
    call bb_list_run_so3bb(this%q, state%s, T, &
   &                       cutoff=cutoff, ub_cutoff=ub_cutoff, &
   &                       difflim=difflim, maxeval=maxeval, sort=.true.)
    associate ( &
   &   ac => state%z(mobbrmsd_state_INDEX_TO_AUTOCORR), &
   &   ub => state%z(mobbrmsd_state_INDEX_TO_UPPERBOUND), &
   &   lb => state%z(mobbrmsd_state_INDEX_TO_LOWERBOUND), &
   &   ne => state%z(mobbrmsd_state_INDEX_TO_N_EVAL), &
   &   lr => state%z(mobbrmsd_state_INDEX_TO_LOG_RATIO), &
   &   bbac => T(bb_list_INDEX_TO_AUTOCORR), &
   &   bbub => T(bb_list_INDEX_TO_UPPERBOUND), &
   &   bblb => T(bb_list_INDEX_TO_LOWERBOUND), &
   &   bbne => T(bb_list_INDEX_TO_N_EVAL), &
   &   bbln => T(bb_list_INDEX_TO_LOG_N_COMB) &
    )
      ac = bbac; ub = bbub; lb = bblb; ne = bbne; lr = LOG(bbne) - bbln
    end associate
    ss = SIZE(state%s)
    if (bb_list_is_finished(this%q, state%s)) then
      state%s(ss) = mobbrmsd_state_IS_FINISHED_FLAG
    else
      state%s(ss) = mobbrmsd_state_ISNOT_FINISHED_FLAG
    end if
    deallocate(T)
  end subroutine mobbrmsd_run_so3bb_so3prio
!
!| Hybrid sigma-SO3 B&B: outer sigma DFS to depth l_stop, inner SO3 BB for remaining.
  pure subroutine mobbrmsd_run_hybrid( &
 &                  this, state, X, Y, l_stop, &
 &                  cutoff, ub_cutoff, difflim, maxeval, &
 &                  remove_com, sort_by_g &
 &                 )
    type(mobbrmsd), intent(in)          :: this
    type(mobbrmsd_state), intent(inout) :: state
    real(RK), intent(in)                :: X(*), Y(*)
    integer(IK), intent(in)             :: l_stop
    real(RK), intent(in), optional      :: cutoff, ub_cutoff, difflim
    integer(IK), intent(in), optional   :: maxeval
    logical, intent(in), optional       :: remove_com, sort_by_g
    integer(IK) :: ss
    real(RK), allocatable :: T(:)
    call mobbrmsd_state_init(state, 0_IK, mobbrmsd_n_atoms(this), this%s)
    allocate(T(mobbrmsd_memsize(this)))
    call bb_list_setup(this%q, state%s, X, Y, T, remove_com=remove_com, sort_by_g=sort_by_g)
    call bb_list_run_sigma_so3bb_hybrid(this%q, state%s, T, l_stop, &
   &                                    cutoff=cutoff, ub_cutoff=ub_cutoff, &
   &                                    difflim=difflim, maxeval=maxeval)
    associate ( &
   &   ac => state%z(mobbrmsd_state_INDEX_TO_AUTOCORR), &
   &   ub => state%z(mobbrmsd_state_INDEX_TO_UPPERBOUND), &
   &   lb => state%z(mobbrmsd_state_INDEX_TO_LOWERBOUND), &
   &   ne => state%z(mobbrmsd_state_INDEX_TO_N_EVAL), &
   &   lr => state%z(mobbrmsd_state_INDEX_TO_LOG_RATIO), &
   &   bbac => T(bb_list_INDEX_TO_AUTOCORR), &
   &   bbub => T(bb_list_INDEX_TO_UPPERBOUND), &
   &   bblb => T(bb_list_INDEX_TO_LOWERBOUND), &
   &   bbne => T(bb_list_INDEX_TO_N_EVAL), &
   &   bbln => T(bb_list_INDEX_TO_LOG_N_COMB) &
    )
      ac = bbac; ub = bbub; lb = bblb; ne = bbne; lr = LOG(bbne) - bbln
    end associate
    ss = SIZE(state%s)
    if (bb_list_is_finished(this%q, state%s)) then
      state%s(ss) = mobbrmsd_state_IS_FINISHED_FLAG
    else
      state%s(ss) = mobbrmsd_state_ISNOT_FINISHED_FLAG
    end if
    deallocate(T)
  end subroutine mobbrmsd_run_hybrid
!
!| Swap-neighborhood SO3BB analysis (single-block only).
!  Runs sigma BB, then fixed-permutation SO3BB for σ* and all M(M-1)/2 swap neighbors.
!  Returns UB_sigma (O3-optimal from sigma BB), UB_swap (best SO3 neg_lmax found),
!  n_cand (M(M-1)/2), n_pruned_A (Phase A prune count), n_leaves_total (SO3 leaves visited).
  pure subroutine mobbrmsd_run_swap_so3bb_analyze( &
 &    this, state, X, Y, UB_sigma_out, UB_swap_out, n_cand, n_pruned_A, n_leaves_sigma, n_leaves_swaps)
    type(mobbrmsd), intent(in)          :: this
    type(mobbrmsd_state), intent(inout) :: state
    real(RK), intent(in)                :: X(*), Y(*)
    real(RK), intent(out)               :: UB_sigma_out, UB_swap_out
    integer(IK), intent(out)            :: n_cand, n_pruned_A, n_leaves_sigma, n_leaves_swaps
    real(RK), allocatable :: T(:)
    call mobbrmsd_state_init(state, 0_IK, mobbrmsd_n_atoms(this), this%s)
    allocate(T(mobbrmsd_memsize(this)))
    call bb_list_setup(this%q, state%s, X, Y, T)
    call bb_list_run_swap_so3bb_analyze(this%q, state%s, T, &
   &    UB_sigma_out, UB_swap_out, n_cand, n_pruned_A, n_leaves_sigma, n_leaves_swaps)
    associate ( &
   &   ac => state%z(mobbrmsd_state_INDEX_TO_AUTOCORR), &
   &   ub => state%z(mobbrmsd_state_INDEX_TO_UPPERBOUND), &
   &   lb => state%z(mobbrmsd_state_INDEX_TO_LOWERBOUND), &
   &   ne => state%z(mobbrmsd_state_INDEX_TO_N_EVAL), &
   &   lr => state%z(mobbrmsd_state_INDEX_TO_LOG_RATIO), &
   &   bbac => T(bb_list_INDEX_TO_AUTOCORR), &
   &   bbub => T(bb_list_INDEX_TO_UPPERBOUND), &
   &   bblb => T(bb_list_INDEX_TO_LOWERBOUND), &
   &   bbne => T(bb_list_INDEX_TO_N_EVAL), &
   &   bbln => T(bb_list_INDEX_TO_LOG_N_COMB) &
    )
      ac = bbac;  ub = UB_swap_out;  lb = bblb;  ne = bbne;  lr = LOG(bbne) - bbln
    end associate
    deallocate(T)
  end subroutine mobbrmsd_run_swap_so3bb_analyze
!
!| Exact SO3BB via sigma BB tree traversal.
!  Traverses the sigma BB tree and evaluates each leaf permutation with fixed-perm SO3BB.
!  Guaranteed to return the exact SO3BB optimal (same as mobbrmsd_run with dso3=9).
  pure subroutine mobbrmsd_run_exact_so3bb( &
 &    this, state, X, Y, UB_so3_out, n_leaves_sigma, n_leaves_so3, n_inter_out)
    type(mobbrmsd), intent(in)          :: this
    type(mobbrmsd_state), intent(inout) :: state
    real(RK), intent(in)                :: X(*), Y(*)
    real(RK), intent(out)               :: UB_so3_out
    integer(IK), intent(out)            :: n_leaves_sigma, n_leaves_so3
    integer(IK), intent(out), optional  :: n_inter_out
    integer(IK)                         :: n_inter_loc
    real(RK), allocatable :: T(:)
    call mobbrmsd_state_init(state, 0_IK, mobbrmsd_n_atoms(this), this%s)
    allocate(T(mobbrmsd_memsize(this)))
    call bb_list_setup(this%q, state%s, X, Y, T)
    call bb_list_run_exact_so3bb(this%q, state%s, T, &
   &    UB_so3_out, n_leaves_sigma, n_leaves_so3, n_inter_loc)
    if (present(n_inter_out)) n_inter_out = n_inter_loc
    associate ( &
 &     ac => state%z(mobbrmsd_state_INDEX_TO_AUTOCORR), &
 &     ub => state%z(mobbrmsd_state_INDEX_TO_UPPERBOUND), &
 &     lb => state%z(mobbrmsd_state_INDEX_TO_LOWERBOUND), &
 &     ne => state%z(mobbrmsd_state_INDEX_TO_N_EVAL), &
 &     lr => state%z(mobbrmsd_state_INDEX_TO_LOG_RATIO), &
 &     bbac => T(bb_list_INDEX_TO_AUTOCORR), &
 &     bblb => T(bb_list_INDEX_TO_LOWERBOUND), &
 &     bbne => T(bb_list_INDEX_TO_N_EVAL), &
 &     bbln => T(bb_list_INDEX_TO_LOG_N_COMB) &
    )
      ac = bbac;  ub = UB_so3_out;  lb = bblb;  ne = bbne;  lr = LOG(bbne) - bbln
    end associate
    deallocate(T)
  end subroutine mobbrmsd_run_exact_so3bb
!
!| Priority-scheduled SO3BB wrapper: Phase 1 collects sigma leaves (cv-sorted),
!  Phase 2 evaluates SO3BB in cv-ascending order for fast UB_so3 tightening.
  subroutine mobbrmsd_run_so3bb_prio( &
 &    this, state, X, Y, UB_so3_out, n_leaves_sigma, n_leaves_so3)
    type(mobbrmsd), intent(in)          :: this
    type(mobbrmsd_state), intent(inout) :: state
    real(RK), intent(in)                :: X(*), Y(*)
    real(RK), intent(out)               :: UB_so3_out
    integer(IK), intent(out)            :: n_leaves_sigma, n_leaves_so3
    real(RK), allocatable :: T(:)
    call mobbrmsd_state_init(state, 0_IK, mobbrmsd_n_atoms(this), this%s)
    allocate(T(mobbrmsd_memsize(this)))
    call bb_list_setup(this%q, state%s, X, Y, T)
    call bb_list_run_so3bb_prio(this%q, state%s, T, &
   &    UB_so3_out, n_leaves_sigma, n_leaves_so3)
    associate ( &
 &     ac => state%z(mobbrmsd_state_INDEX_TO_AUTOCORR), &
 &     ub => state%z(mobbrmsd_state_INDEX_TO_UPPERBOUND), &
 &     lb => state%z(mobbrmsd_state_INDEX_TO_LOWERBOUND), &
 &     ne => state%z(mobbrmsd_state_INDEX_TO_N_EVAL), &
 &     lr => state%z(mobbrmsd_state_INDEX_TO_LOG_RATIO), &
 &     bbac => T(bb_list_INDEX_TO_AUTOCORR), &
 &     bblb => T(bb_list_INDEX_TO_LOWERBOUND), &
 &     bbne => T(bb_list_INDEX_TO_N_EVAL), &
 &     bbln => T(bb_list_INDEX_TO_LOG_N_COMB) &
    )
      ac = bbac;  ub = UB_so3_out;  lb = bblb;  ne = bbne;  lr = LOG(bbne) - bbln
    end associate
    deallocate(T)
  end subroutine mobbrmsd_run_so3bb_prio
!
!| Priority SO3BB without cv-sort: same Phase1+Phase2 but leaves appended (DFS order), no early exit.
  subroutine mobbrmsd_run_so3bb_noprio( &
 &    this, state, X, Y, UB_so3_out, n_leaves_sigma, n_leaves_so3)
    type(mobbrmsd), intent(in)          :: this
    type(mobbrmsd_state), intent(inout) :: state
    real(RK), intent(in)                :: X(*), Y(*)
    real(RK), intent(out)               :: UB_so3_out
    integer(IK), intent(out)            :: n_leaves_sigma, n_leaves_so3
    real(RK), allocatable :: T(:)
    call mobbrmsd_state_init(state, 0_IK, mobbrmsd_n_atoms(this), this%s)
    allocate(T(mobbrmsd_memsize(this)))
    call bb_list_setup(this%q, state%s, X, Y, T)
    call bb_list_run_so3bb_prio(this%q, state%s, T, &
   &    UB_so3_out, n_leaves_sigma, n_leaves_so3, sort=.false.)
    associate ( &
 &     ac => state%z(mobbrmsd_state_INDEX_TO_AUTOCORR), &
 &     ub => state%z(mobbrmsd_state_INDEX_TO_UPPERBOUND), &
 &     lb => state%z(mobbrmsd_state_INDEX_TO_LOWERBOUND), &
 &     ne => state%z(mobbrmsd_state_INDEX_TO_N_EVAL), &
 &     lr => state%z(mobbrmsd_state_INDEX_TO_LOG_RATIO), &
 &     bbac => T(bb_list_INDEX_TO_AUTOCORR), &
 &     bblb => T(bb_list_INDEX_TO_LOWERBOUND), &
 &     bbne => T(bb_list_INDEX_TO_N_EVAL), &
 &     bbln => T(bb_list_INDEX_TO_LOG_N_COMB) &
    )
      ac = bbac;  ub = UB_so3_out;  lb = bblb;  ne = bbne;  lr = LOG(bbne) - bbln
    end associate
    deallocate(T)
  end subroutine mobbrmsd_run_so3bb_noprio
!
!| Vanilla sigma BB (no SO3BB): runs bb_list_run to convergence.
  subroutine mobbrmsd_run_sigma(this, state, X, Y)
    type(mobbrmsd), intent(in)          :: this
    type(mobbrmsd_state), intent(inout) :: state
    real(RK), intent(in)                :: X(*), Y(*)
    real(RK), allocatable :: T(:)
    call mobbrmsd_state_init(state, 0_IK, mobbrmsd_n_atoms(this), this%s)
    allocate(T(mobbrmsd_memsize(this)))
    call bb_list_setup(this%q, state%s, X, Y, T)
    call bb_list_run(this%q, state%s, T)
    associate ( &
 &   ac => state%z(mobbrmsd_state_INDEX_TO_AUTOCORR), &
 &   ub => state%z(mobbrmsd_state_INDEX_TO_UPPERBOUND), &
 &   lb => state%z(mobbrmsd_state_INDEX_TO_LOWERBOUND), &
 &   ne => state%z(mobbrmsd_state_INDEX_TO_N_EVAL), &
 &   lr => state%z(mobbrmsd_state_INDEX_TO_LOG_RATIO), &
 &   bbac => T(bb_list_INDEX_TO_AUTOCORR), &
 &   bbub => T(bb_list_INDEX_TO_UPPERBOUND), &
 &   bblb => T(bb_list_INDEX_TO_LOWERBOUND), &
 &   bbne => T(bb_list_INDEX_TO_N_EVAL), &
 &   bbln => T(bb_list_INDEX_TO_LOG_N_COMB) &
    )
      ac = bbac; ub = bbub; lb = bblb; ne = bbne; lr = LOG(bbne) - bbln
    end associate
    deallocate(T)
  end subroutine mobbrmsd_run_sigma
!
!| Profile exact SO3BB: records per-sigma-leaf SO3BB timing and node counts.
  subroutine mobbrmsd_run_exact_so3bb_profiled( &
 &    this, state, X, Y, UB_so3_out, n_ls_out, n_lso3_out, &
 &    leaf_ran, leaf_so3_n, leaf_us, max_leaf)
    type(mobbrmsd), intent(in)          :: this
    type(mobbrmsd_state), intent(inout) :: state
    real(RK), intent(in)                :: X(*), Y(*)
    real(RK), intent(out)               :: UB_so3_out
    integer(IK), intent(out)            :: n_ls_out, n_lso3_out
    integer(IK), intent(in)             :: max_leaf
    logical, intent(out)                :: leaf_ran(max_leaf)
    integer(IK), intent(out)            :: leaf_so3_n(max_leaf)
    real(RK), intent(out)               :: leaf_us(max_leaf)
    real(RK), allocatable :: T(:)
    call mobbrmsd_state_init(state, 0_IK, mobbrmsd_n_atoms(this), this%s)
    allocate(T(mobbrmsd_memsize(this)))
    call bb_list_setup(this%q, state%s, X, Y, T)
    call bb_list_run_exact_so3bb_profiled(this%q, state%s, T, UB_so3_out, &
   &    n_ls_out, n_lso3_out, leaf_ran, leaf_so3_n, leaf_us, max_leaf)
    associate ( &
 &     ac => state%z(mobbrmsd_state_INDEX_TO_AUTOCORR), &
 &     ub => state%z(mobbrmsd_state_INDEX_TO_UPPERBOUND), &
 &     lb => state%z(mobbrmsd_state_INDEX_TO_LOWERBOUND), &
 &     ne => state%z(mobbrmsd_state_INDEX_TO_N_EVAL), &
 &     lr => state%z(mobbrmsd_state_INDEX_TO_LOG_RATIO), &
 &     bbac => T(bb_list_INDEX_TO_AUTOCORR), &
 &     bblb => T(bb_list_INDEX_TO_LOWERBOUND), &
 &     bbne => T(bb_list_INDEX_TO_N_EVAL), &
 &     bbln => T(bb_list_INDEX_TO_LOG_N_COMB) &
    )
      ac = bbac;  ub = UB_so3_out;  lb = bblb;  ne = bbne;  lr = LOG(bbne) - bbln
    end associate
    deallocate(T)
  end subroutine mobbrmsd_run_exact_so3bb_profiled
!
!| Returns spatial dimension
  pure elemental function mobbrmsd_n_dims(this) result(res)
    type(mobbrmsd), intent(in) :: this
    !! this
    integer(IK)                :: res
    res = this%d
  end function mobbrmsd_n_dims
!
!| Returns number of molecular blocks
  pure elemental function mobbrmsd_n_block(this) result(res)
    type(mobbrmsd), intent(in) :: this
    !! this
    integer(IK)                :: res
    res = bb_list_n_block(this%q)
  end function mobbrmsd_n_block
!
!| Returns header_memsize
  pure elemental function mobbrmsd_memsize(this) result(res)
    type(mobbrmsd), intent(in) :: this
    !! this
    integer(IK)                :: res
    res = bb_list_memsize(this%q)
  end function mobbrmsd_memsize
!
!| Returns n_atoms
  pure elemental function mobbrmsd_n_atoms(this) result(res)
    type(mobbrmsd), intent(in) :: this
    !! this
    integer(IK)                :: res
    res = bb_list_n_atoms(this%q)
  end function mobbrmsd_n_atoms
!
!| Returns log_n_nodes
  pure elemental function mobbrmsd_log_n_nodes(this) result(res)
    type(mobbrmsd), intent(in) :: this
    !! this
    real(RK)                   :: res
    res = bb_list_log_n_nodes(this%q)
  end function mobbrmsd_log_n_nodes
!
!| returns number of nodes in fraction.
  pure function mobbrmsd_frac_n_nodes(this) result(res)
    type(mobbrmsd), intent(in) :: this
    !! this
    real(RK)                   :: tmp, res
    tmp = LN_TO_L10 * bb_list_log_n_nodes(this%q)
    res = TEN**(tmp - real(INT(tmp), RK))
  end function mobbrmsd_frac_n_nodes
!
!| returns number of nodes in exp.
  pure function mobbrmsd_exp_n_nodes(this) result(res)
    type(mobbrmsd), intent(in) :: this
    !! this
    integer(IK)                :: res
    res = INT(LN_TO_L10 * bb_list_log_n_nodes(this%q), IK)
  end function mobbrmsd_exp_n_nodes
!
!| returns permutation indices for target coordinates.
  pure subroutine mobbrmsd_swap_indices(this, state, IX, base)
    type(mobbrmsd), intent(in)        :: this
    !! mobbrmsd header
    type(mobbrmsd_state), intent(in)  :: state
    !! this
    integer(IK), intent(inout)        :: IX(*)
    !! coordinate
    integer(IK), intent(in), optional :: base
    !! manual index base, default 1.
    call bb_list_swap_indices(this%q, state%s, IX, base)
  end subroutine mobbrmsd_swap_indices
!
!| swap and rotation y
  pure subroutine mobbrmsd_swap(this, state, Y)
    type(mobbrmsd), intent(in)       :: this
    !! mobbrmsd header
    type(mobbrmsd_state), intent(in) :: state
    !! this
    real(RK), intent(inout)           :: Y(*)
    !! coordinate Y
    call bb_list_swap_y(this%q, state%s, Y)
  end subroutine mobbrmsd_swap
!
!| swap and rotation y
  pure subroutine mobbrmsd_swap_and_rotation(this, state, Y)
    type(mobbrmsd), intent(in)       :: this
    !! mobbrmsd header
    type(mobbrmsd_state), intent(in) :: state
    !! this
    real(RK), intent(inout)           :: Y(*)
    !! coordinate Y
    call bb_list_swap_y(this%q, state%s, Y)
    if (mobbrmsd_state_has_rotation_matrix(state)) &
   &  call rotate(this%d, mobbrmsd_n_atoms(this), state%z(mobbrmsd_state_INDEX_TO_ROTMAT), Y)
  contains
    pure subroutine rotate(n_dims, n_atoms, R, X)
      integer(IK), intent(in) :: n_dims, n_atoms
      real(RK), intent(in)    :: R(n_dims, n_dims)
      real(RK), intent(inout) :: X(n_dims, n_atoms)
      real(RK)                :: T(n_dims, n_atoms)
      T = MATMUL(TRANSPOSE(R), X)
      X = T
    end subroutine rotate
  end subroutine mobbrmsd_swap_and_rotation
!
!| attributes
  pure subroutine mobbrmsd_attributes(this, n_dim, n_atom, n_mem, n_header, n_int, n_float)
    type(mobbrmsd), intent(in)         :: this
    !! this
    integer(IK), intent(out), optional :: n_dim
    !! n_dim
    integer(IK), intent(out), optional :: n_atom
    !! length of memory
    integer(IK), intent(out), optional :: n_mem
    !! length of memory
    integer(IK), intent(out), optional :: n_header
    !! length of header array q
    integer(IK), intent(out), optional :: n_int
    !! length of state array s
    integer(IK), intent(out), optional :: n_float
    !! length of state array z
    if (PRESENT(n_dim)) n_dim = this%d
    if (PRESENT(n_atom)) n_atom = mobbrmsd_n_atoms(this)
    if (PRESENT(n_mem)) n_mem = mobbrmsd_memsize(this)
    if (PRESENT(n_header)) n_header = 3 + SIZE(this%q) + SIZE(this%s)
    call mobbrmsd_state_attributes(this%d, this%s, n_int, n_float)
  end subroutine mobbrmsd_attributes
!
!| dump header as integer array
  pure function mobbrmsd_dump(this) result(res)
    type(mobbrmsd), intent(in) :: this
    !! this
    integer(IK), allocatable   :: res(:)
    allocate (res, source=[this%d, SIZE(this%q), this%q, SIZE(this%s), this%s])
  end function mobbrmsd_dump
!
!| load integer array as header
  pure subroutine mobbrmsd_load(this, q)
    type(mobbrmsd), intent(inout) :: this
    !! this
    integer(IK), intent(in)       :: q(:)
    !! header array
    integer(IK)                   :: sq, ss, i
    this%d = q(1)
    sq = q(2)
    if (sq < 1) then
      this%q = [(0, i=1, 0)]
    else
      this%q = q(3:2 + sq)
    end if
    ss = q(3 + sq)
    if (ss < 1) then
      this%s = [(0, i=1, 0)]
    else
      this%s = q(3 + sq:2 + sq + ss)
    end if
  end subroutine mobbrmsd_load
!
  pure elemental subroutine mobbrmsd_destroy(this)
    type(mobbrmsd), intent(inout) :: this
    if (ALLOCATED(this%q)) deallocate (this%q)
    if (ALLOCATED(this%s)) deallocate (this%s)
  end subroutine mobbrmsd_destroy
!
!| Run bb_list_run_exact_so3bb_for_sigma: exact SO3 B&B for a given partial permutation.
!  sigma_l(1:l) fixes the first l molecule-position assignments; remaining are searched.
!  Only n_block=1 is supported; falls back silently otherwise.
!  Uses an extended W (bb_list_memsize + bb_list_exact_so3_extra_memsize) for the SO3 stack.
  pure subroutine mobbrmsd_run_so3bb_for_sigma(this, state, X, Y, sigma_l, l)
    type(mobbrmsd), intent(in)          :: this
    type(mobbrmsd_state), intent(inout) :: state
    real(RK), intent(in)                :: X(*), Y(*)
    integer(IK), intent(in)             :: l
    integer(IK), intent(in)             :: sigma_l(l)
    real(RK), allocatable :: T(:)
    integer(IK) :: wsize
    call mobbrmsd_state_init(state, 0_IK, mobbrmsd_n_atoms(this), this%s)
    wsize = bb_list_memsize(this%q) + bb_list_exact_so3_extra_memsize(this%q)
    allocate(T(wsize))
    T = 0.0_RK
    call bb_list_setup(this%q, state%s, X, Y, T)
    call bb_list_run(this%q, state%s, T, maxeval=0_IK)
    call bb_list_run_exact_so3bb_for_sigma(this%q, state%s, T, sigma_l, l)
    associate ( &
 &     ac => state%z(mobbrmsd_state_INDEX_TO_AUTOCORR), &
 &     ub => state%z(mobbrmsd_state_INDEX_TO_UPPERBOUND), &
 &     lb => state%z(mobbrmsd_state_INDEX_TO_LOWERBOUND), &
 &     ne => state%z(mobbrmsd_state_INDEX_TO_N_EVAL), &
 &     lr => state%z(mobbrmsd_state_INDEX_TO_LOG_RATIO), &
 &     bbac => T(bb_list_INDEX_TO_AUTOCORR), &
 &     bbub => T(bb_list_INDEX_TO_UPPERBOUND), &
 &     bblb => T(bb_list_INDEX_TO_LOWERBOUND), &
 &     bbne => T(bb_list_INDEX_TO_N_EVAL), &
 &     bbln => T(bb_list_INDEX_TO_LOG_N_COMB) &
    )
      ac = bbac;  ub = bbub;  lb = bblb;  ne = bbne;  lr = LOG(bbne) - bbln
    end associate
    deallocate(T)
  end subroutine mobbrmsd_run_so3bb_for_sigma
!
!| Pure SO3 B&B (outer loop) with sigma-marginalized bounds.
!  Warm start via one greedy sigma step, then SO3 quaternion subdivision to D_CONV=30.
!  n_block=1 only; returns exact RMSD-optimal permutation and rotation.
  pure subroutine mobbrmsd_run_so3outer( &
 &    this, state, X, Y, UB_so3_out, n_so3_nodes, n_so3_leaves, n_so3_eps_leaves, &
 &    depth_hist, gap_sum, gap_min, gap_max, prune_hist, lb_sum, lb_min, lb_max)
    type(mobbrmsd), intent(in)          :: this
    type(mobbrmsd_state), intent(inout) :: state
    real(RK), intent(in)                :: X(*), Y(*)
    real(RK), intent(out)               :: UB_so3_out
    integer(IK), intent(out)            :: n_so3_nodes, n_so3_leaves, n_so3_eps_leaves
    integer(IK), intent(inout), optional :: depth_hist(0:)
    real(RK),    intent(inout), optional :: gap_sum(0:), gap_min(0:), gap_max(0:)
    integer(IK), intent(inout), optional :: prune_hist(0:)
    real(RK),    intent(inout), optional :: lb_sum(0:), lb_min(0:), lb_max(0:)
    real(RK), allocatable :: T(:)
    call mobbrmsd_state_init(state, 0_IK, mobbrmsd_n_atoms(this), this%s)
    allocate(T(mobbrmsd_memsize(this)))
    call bb_list_setup(this%q, state%s, X, Y, T)
    call bb_list_run_so3outer(this%q, state%s, T, UB_so3_out, n_so3_nodes, n_so3_leaves, n_so3_eps_leaves, &
 &                            depth_hist, gap_sum, gap_min, gap_max, prune_hist, lb_sum, lb_min, lb_max)
    associate ( &
 &     ac => state%z(mobbrmsd_state_INDEX_TO_AUTOCORR), &
 &     ub => state%z(mobbrmsd_state_INDEX_TO_UPPERBOUND), &
 &     lb => state%z(mobbrmsd_state_INDEX_TO_LOWERBOUND), &
 &     ne => state%z(mobbrmsd_state_INDEX_TO_N_EVAL), &
 &     lr => state%z(mobbrmsd_state_INDEX_TO_LOG_RATIO), &
 &     bbac => T(bb_list_INDEX_TO_AUTOCORR), &
 &     bblb => T(bb_list_INDEX_TO_LOWERBOUND), &
 &     bbne => T(bb_list_INDEX_TO_N_EVAL), &
 &     bbln => T(bb_list_INDEX_TO_LOG_N_COMB) &
    )
      ac = bbac;  ub = UB_so3_out;  lb = bblb;  ne = bbne;  lr = LOG(bbne) - bbln
    end associate
    deallocate(T)
  end subroutine mobbrmsd_run_so3outer
!
end module mod_mobbrmsd

