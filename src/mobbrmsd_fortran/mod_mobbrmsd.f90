!| molecular orientation corrected RMSD with branch-and-bound.
!
!  Three methods of the search are available. All of them give the minimum RMSD.
!  The method is selected when `mobbrmsd` is made, and the other procedures are common to them.
!
!  | `method`                            | The search branches on                     | Modules                     |
!  | :---------------------------------- | :----------------------------------------- | :-------------------------- |
!  | `mobbrmsd_METHOD_AUTO`              | Selected from the following two, default   |                             |
!  | `mobbrmsd_METHOD_PERMUTATION`       | The permutations and the symmetry          | `mod_bb_list`               |
!  | `mobbrmsd_METHOD_ROTATION`          | The rotations                              | `mod_so_list`, `mod_so_bb`  |
!  | `mobbrmsd_METHOD_CONSTRAINED_UPPER` | The rotations                              | `mod_so_list`, `mod_so_bb`  |
!
!  `mobbrmsd_METHOD_CONSTRAINED_UPPER` is the same as `mobbrmsd_METHOD_ROTATION`, but uses the exact maximum in
!  the region, `constrained_upper`, for the bounds of the terms. It is for comparison: the nodes are fewer,
!  but it takes more time. They are the same in two dimensions, where the bounds are always exact.
!  The argument `constrained_depth` limits it to the nodes at this depth or smaller, where the depth of the root is 0
!  and that of its children is 1. The other nodes are bounded as in `mobbrmsd_METHOD_ROTATION`.
!  It is not limited if it is negative. It is ignored for the other methods.
!
!  The latter two are for two and three dimensions, and `mobbrmsd_METHOD_PERMUTATION` is used instead for the other
!  dimensions. Any other value is regarded as `mobbrmsd_METHOD_AUTO`.
!  `mobbrmsd_method` returns the method that is used, and never returns `mobbrmsd_METHOD_AUTO`.
!
!### Automatic selection
!
!  `mobbrmsd_METHOD_AUTO` depends only on the numbers of the molecules and the symmetry operations, and not on the
!  coordinates. `mobbrmsd_METHOD_ROTATION` is used if `mobbrmsd_log_n_nodes`, the logarithm of the size of the tree
!  of the permutations, is larger than `so_list_MIN_LOG_N_NODES`, 13 in two dimensions and 19 in three dimensions.
!  Without symmetry operations, it is 9 molecules or more, and 12 or more.
!
!  The limits were determined by the benchmark `tests/test_bench_method.py` for 2 to 20 molecules. The time for
!  unlike structures was longer than that of the faster method by 1 to 2% on the average.
!  If the structures are similar to each other, `mobbrmsd_METHOD_PERMUTATION` is often faster for larger systems
!  as well, and can be specified. Its time varies widely, and that of `mobbrmsd_METHOD_ROTATION` does not.
!
!  They are different in the following points.
!
!  - The number of the evaluated nodes, which is compared with `maxeval`, is that of the divided regions of
!    the rotations for the methods that branch on them. The ratio to the exhaustive search is calculated
!    with the number of the nodes of the tree of the permutations for both.
!  - `sort_by_g` is ignored for the methods that branch on the rotations.
!  - The sizes of the work array and the state are different. Use `mobbrmsd_memsize` and `mobbrmsd_attributes`.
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
  use mod_so_list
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
  public :: mobbrmsd_method
  public :: mobbrmsd_constrained_depth
  public :: mobbrmsd_METHOD_AUTO
  public :: mobbrmsd_METHOD_PERMUTATION
  public :: mobbrmsd_METHOD_ROTATION
  public :: mobbrmsd_METHOD_CONSTRAINED_UPPER
!
  integer(IK), parameter :: mobbrmsd_METHOD_AUTO = 0
  !! Select the method from the numbers of the molecules and the symmetry operations.
  integer(IK), parameter :: mobbrmsd_METHOD_PERMUTATION = 1
  !! Search over the permutations and the symmetry operations of the molecules.
  integer(IK), parameter :: mobbrmsd_METHOD_ROTATION = 2
  !! Search over the rotations.
  integer(IK), parameter :: mobbrmsd_METHOD_CONSTRAINED_UPPER = 3
  !! Search over the rotations with the exact maxima of the terms, for comparison.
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
    integer(IK)              :: method
    !! method of the search
    integer(IK)              :: constrained_depth
    !! largest depth of the nodes bounded by constrained_upper, -1 if it is not limited or not used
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
  pure elemental function mobbrmsd_new(inp, method, constrained_depth) result(res)
    type(mobbrmsd_input), intent(in) :: inp
    !! mobbrmsd_input
    integer(IK), intent(in), optional :: method
    !! method of the search, mobbrmsd_METHOD_*. default [mobbrmsd_METHOD_AUTO]
    integer(IK), intent(in), optional :: constrained_depth
    !! largest depth of the nodes bounded by constrained_upper for mobbrmsd_METHOD_CONSTRAINED_UPPER.
    !! If it is negative, it is not limited. default [-1]
    type(mobbrmsd)                    :: res
    res = mobbrmsd_new_from_block(inp%blk, method, constrained_depth)
  end function mobbrmsd_new
!
!| constructor, from mol_block_input. (for python interface)
  pure function mobbrmsd_new_from_block(blocks, method, constrained_depth) result(res)
    type(mol_block_input), intent(in) :: blocks(:)
    !! mol_block_input array
    integer(IK), intent(in), optional :: method
    !! method of the search, mobbrmsd_METHOD_*. default [mobbrmsd_METHOD_AUTO]
    integer(IK), intent(in), optional :: constrained_depth
    !! largest depth of the nodes bounded by constrained_upper for mobbrmsd_METHOD_CONSTRAINED_UPPER.
    !! If it is negative, it is not limited. default [-1]
    type(mobbrmsd)                    :: res
    call mobbrmsd_init(res, SIZE(blocks), blocks, method, constrained_depth)
  end function mobbrmsd_new_from_block
!
!| constructor
  pure subroutine mobbrmsd_init_mobb(this, inp, method, constrained_depth)
    type(mobbrmsd), intent(inout)    :: this
    !! self
    type(mobbrmsd_input), intent(in) :: inp
    !! mobbrmsd_input
    integer(IK), intent(in), optional :: method
    !! method of the search, mobbrmsd_METHOD_*. default [mobbrmsd_METHOD_AUTO]
    integer(IK), intent(in), optional :: constrained_depth
    !! largest depth of the nodes bounded by constrained_upper for mobbrmsd_METHOD_CONSTRAINED_UPPER.
    !! If it is negative, it is not limited. default [-1]
    if (.not. ALLOCATED(inp%blk)) return
    call mobbrmsd_init_block(this, SIZE(inp%blk), inp%blk, method, constrained_depth)
  end subroutine mobbrmsd_init_mobb
!
!| constructor
  pure subroutine mobbrmsd_init_block(this, nblock, blocks, method, constrained_depth)
    type(mobbrmsd), intent(inout)     :: this
    !! self
    integer(IK), intent(in)           :: nblock
    !! mobbrmsd_input
    type(mol_block_input), intent(in) :: blocks(nblock)
    !! number of block
    integer(IK), intent(in), optional :: method
    !! method of the search, mobbrmsd_METHOD_*. default [mobbrmsd_METHOD_AUTO]
    integer(IK), intent(in), optional :: constrained_depth
    !! largest depth of the nodes bounded by constrained_upper for mobbrmsd_METHOD_CONSTRAINED_UPPER.
    !! If it is negative, it is not limited. default [-1]
    type(bb_block)                    :: bbblk(nblock)
    !! blocks
    type(bb_list)                     :: bblst
    integer(IK)                       :: i
    this%d = D
    this%method = mobbrmsd_METHOD_AUTO
    if (PRESENT(method)) this%method = method
    if (.not. so_list_IS_AVAILABLE) this%method = mobbrmsd_METHOD_PERMUTATION
    this%constrained_depth = -1
    if (PRESENT(constrained_depth) .and. this%method == mobbrmsd_METHOD_CONSTRAINED_UPPER) &
      & this%constrained_depth = MAX(constrained_depth, -1_IK)
    select case (this%method)
    case (mobbrmsd_METHOD_PERMUTATION)
    case (mobbrmsd_METHOD_ROTATION, mobbrmsd_METHOD_CONSTRAINED_UPPER)
      call init_rotation(nblock, blocks, this%q, this%s)
      return
    case default
      call init_rotation(nblock, blocks, this%q, this%s)
      this%method = mobbrmsd_METHOD_ROTATION
      if (so_list_log_n_nodes(this%q) > so_list_MIN_LOG_N_NODES) return
      this%method = mobbrmsd_METHOD_PERMUTATION
    end select
    do concurrent(i=1:nblock)
      if (ALLOCATED(blocks(i)%sym)) then
        call bb_block_init(bbblk(i), blocks(i)%m, blocks(i)%n, sym=blocks(i)%sym)
      else
        call bb_block_init(bbblk(i), blocks(i)%m, blocks(i)%n)
      end if
    end do
    call bb_list_init(bblst, nblock, bbblk)
    this%q = bblst%q
    this%s = [bblst%s, mobbrmsd_state_NOT_YET_RUN_FLAG]
    call bb_block_destroy(bbblk)
    call bb_list_destroy(bblst)
  end subroutine mobbrmsd_init_block
!
!| constructor for the methods that branch on the rotations
  pure subroutine init_rotation(nblock, blocks, q, s)
    integer(IK), intent(in)                 :: nblock
    !! number of block
    type(mol_block_input), intent(in)       :: blocks(nblock)
    !! blocks
    integer(IK), intent(inout), allocatable :: q(:)
    !! header array
    integer(IK), intent(inout), allocatable :: s(:)
    !! state template
    type(so_bb_mol_spec)                    :: spec(nblock)
    integer(IK), allocatable                :: t(:)
    integer(IK)                             :: i
    do i = 1, nblock
      spec(i)%nmol = blocks(i)%n
      spec(i)%napm = blocks(i)%m
      if (.not. ALLOCATED(blocks(i)%sym)) cycle
      spec(i)%nsym = SIZE(blocks(i)%sym, 2) + 1
      spec(i)%sym = blocks(i)%sym
    end do
    call so_list_init(nblock, spec, q, t)
    s = [t, mobbrmsd_state_NOT_YET_RUN_FLAG]
  end subroutine init_rotation
!
!| run mobbrmsd
!
!  Let RMSD_L and RMSD_U be the lower and upper bounds of the RMSD. The latter is the RMSD of the best solution
!  found so far. The conditions for ending the search are written with them. See `bb_list_run` for the details.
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
    !! The search ends when `RMSD_L >= cutoff`. default [not limited]
    real(RK), intent(in), optional      :: ub_cutoff
    !! The search ends when `RMSD_U >= ub_cutoff` after a cycle of the search. default [not limited]
    real(RK), intent(in), optional      :: difflim
    !! The search ends when `RMSD_U**2 - RMSD_L**2 < difflim * G / n_atoms`,
    !! where G is the sum of the auto-correlations of the two structures. default [0.0]
    integer(IK), intent(in), optional   :: maxeval
    !! The search ends when the number of the evaluated nodes >= maxeval.
    !! If maxeval = 0, only one cycle is run. If maxeval < 0, it is not limited. default [-1]
    logical, intent(in), optional       :: remove_com
    !! if true, remove centroids. default [.true.]
    logical, intent(in), optional       :: sort_by_g
    !! if true, row is sorted respect to G of reference coordinate. default [.true.]
    logical, intent(in), optional       :: get_rotation
    !! if true, calculate rotation matrix. default [.false.]
    logical, intent(in), optional       :: difflim_absolute
    !! if true, the threshold for difflim is `2 * difflim**2` instead of `difflim * G / n_atoms`. default [.false.]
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
      call setup(state%s, W)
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
        call setup(state%s, T)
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
  contains
    pure subroutine setup(s, W)
      integer(IK), intent(inout) :: s(*)
      real(RK), intent(inout)    :: W(*)
      if (this%method /= mobbrmsd_METHOD_PERMUTATION) then
        call so_list_setup(this%q, s, X, Y, W, remove_com=remove_com)
      else
        call bb_list_setup(this%q, s, X, Y, W, remove_com=remove_com, sort_by_g=sort_by_g)
      end if
    end subroutine setup
  end subroutine mobbrmsd_run
!
!| run mobbrmsd
!
!  Let RMSD_L and RMSD_U be the lower and upper bounds of the RMSD. The latter is the RMSD of the best solution
!  found so far. The conditions for ending the search are written with them. See `bb_list_run` for the details.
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
    !! The search ends when `RMSD_L >= cutoff`. default [not limited]
    real(RK), intent(in), optional       :: ub_cutoff
    !! The search ends when `RMSD_U >= ub_cutoff` after a cycle of the search. default [not limited]
    real(RK), intent(in), optional       :: difflim
    !! The search ends when `RMSD_U**2 - RMSD_L**2 < difflim * G / n_atoms`,
    !! where G is the sum of the auto-correlations of the two structures. default [0.0]
    integer(IK), intent(in), optional    :: maxeval
    !! The search ends when the number of the evaluated nodes >= maxeval.
    !! If maxeval = 0, only one cycle is run. If maxeval < 0, it is not limited. default [-1]
    logical, intent(in), optional        :: difflim_absolute
    !! if true, the threshold for difflim is `2 * difflim**2` instead of `difflim * G / n_atoms`. default [.false.]
    integer(IK)                          :: ss
    logical                              :: is_finished
    if (this%method /= mobbrmsd_METHOD_PERMUTATION) then
      call so_list_run( &
        &    this%q, &
        &    state%s, &
        &    W, &
        &    cutoff=cutoff, &
        &    ub_cutoff=ub_cutoff, &
        &    difflim=difflim, &
        &    maxeval=maxeval, &
        &    difflim_absolute=difflim_absolute, &
        &    exact=this%method == mobbrmsd_METHOD_CONSTRAINED_UPPER, &
        &    exact_depth=this%constrained_depth &
        &   )
      is_finished = so_list_is_finished(this%q, state%s)
    else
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
      is_finished = bb_list_is_finished(this%q, state%s)
    end if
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
      if (is_finished) then
        state%s(ss) = mobbrmsd_state_IS_FINISHED_FLAG
      else
        state%s(ss) = mobbrmsd_state_ISNOT_FINISHED_FLAG
      end if
      if (mobbrmsd_state_has_rotation_matrix(state)) then
        if (this%method /= mobbrmsd_METHOD_PERMUTATION) then
          call so_list_rotation_matrix(this%q, W, state%z(rt))
        else
          call bb_list_rotation_matrix(this%q, state%s, W, state%z(rt))
        end if
      end if
    end associate
  end subroutine mobbrmsd_restart
!
!| Returns spatial dimension
  pure elemental function mobbrmsd_n_dims(this) result(res)
    type(mobbrmsd), intent(in) :: this
    !! this
    integer(IK)                :: res
    res = this%d
  end function mobbrmsd_n_dims
!
!| Returns the method of the search, mobbrmsd_METHOD_*
  pure elemental function mobbrmsd_method(this) result(res)
    type(mobbrmsd), intent(in) :: this
    !! this
    integer(IK)                :: res
    res = this%method
  end function mobbrmsd_method
!
!| Returns the largest depth of the nodes bounded by constrained_upper, -1 if it is not limited or not used
  pure elemental function mobbrmsd_constrained_depth(this) result(res)
    type(mobbrmsd), intent(in) :: this
    !! this
    integer(IK)                :: res
    res = this%constrained_depth
  end function mobbrmsd_constrained_depth
!
!| Returns number of molecular blocks
  pure elemental function mobbrmsd_n_block(this) result(res)
    type(mobbrmsd), intent(in) :: this
    !! this
    integer(IK)                :: res
    if (this%method /= mobbrmsd_METHOD_PERMUTATION) then
      res = so_list_n_block(this%q)
    else
      res = bb_list_n_block(this%q)
    end if
  end function mobbrmsd_n_block
!
!| Returns header_memsize
  pure elemental function mobbrmsd_memsize(this) result(res)
    type(mobbrmsd), intent(in) :: this
    !! this
    integer(IK)                :: res
    if (this%method /= mobbrmsd_METHOD_PERMUTATION) then
      res = so_list_memsize(this%q)
    else
      res = bb_list_memsize(this%q)
    end if
  end function mobbrmsd_memsize
!
!| Returns n_atoms
  pure elemental function mobbrmsd_n_atoms(this) result(res)
    type(mobbrmsd), intent(in) :: this
    !! this
    integer(IK)                :: res
    if (this%method /= mobbrmsd_METHOD_PERMUTATION) then
      res = so_list_n_atoms(this%q)
    else
      res = bb_list_n_atoms(this%q)
    end if
  end function mobbrmsd_n_atoms
!
!| Returns log_n_nodes
  pure elemental function mobbrmsd_log_n_nodes(this) result(res)
    type(mobbrmsd), intent(in) :: this
    !! this
    real(RK)                   :: res
    if (this%method /= mobbrmsd_METHOD_PERMUTATION) then
      res = so_list_log_n_nodes(this%q)
    else
      res = bb_list_log_n_nodes(this%q)
    end if
  end function mobbrmsd_log_n_nodes
!
!| returns number of nodes in fraction.
  pure function mobbrmsd_frac_n_nodes(this) result(res)
    type(mobbrmsd), intent(in) :: this
    !! this
    real(RK)                   :: tmp, res
    tmp = LN_TO_L10 * mobbrmsd_log_n_nodes(this)
    res = TEN**(tmp - real(INT(tmp), RK))
  end function mobbrmsd_frac_n_nodes
!
!| returns number of nodes in exp.
  pure function mobbrmsd_exp_n_nodes(this) result(res)
    type(mobbrmsd), intent(in) :: this
    !! this
    integer(IK)                :: res
    res = INT(LN_TO_L10 * mobbrmsd_log_n_nodes(this), IK)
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
    if (this%method /= mobbrmsd_METHOD_PERMUTATION) then
      call so_list_swap_indices(this%q, state%s, IX, base)
    else
      call bb_list_swap_indices(this%q, state%s, IX, base)
    end if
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
    if (this%method /= mobbrmsd_METHOD_PERMUTATION) then
      call so_list_swap_y(this%q, state%s, Y)
    else
      call bb_list_swap_y(this%q, state%s, Y)
    end if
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
    call mobbrmsd_swap(this, state, Y)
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
    if (PRESENT(n_header)) n_header = 5 + SIZE(this%q) + SIZE(this%s)
    call mobbrmsd_state_attributes(this%d, this%s, n_int, n_float)
  end subroutine mobbrmsd_attributes
!
!| dump header as integer array
  pure function mobbrmsd_dump(this) result(res)
    type(mobbrmsd), intent(in) :: this
    !! this
    integer(IK), allocatable   :: res(:)
    allocate (res, source=[this%d, this%method, this%constrained_depth, &
      &                       SIZE(this%q), this%q, SIZE(this%s), this%s])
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
    this%method = q(2)
    this%constrained_depth = q(3)
    sq = q(4)
    if (sq < 1) then
      this%q = [(0, i=1, 0)]
    else
      this%q = q(5:4 + sq)
    end if
    ss = q(5 + sq)
    if (ss < 1) then
      this%s = [(0, i=1, 0)]
    else
      this%s = q(6 + sq:5 + sq + ss)
    end if
  end subroutine mobbrmsd_load
!
  pure elemental subroutine mobbrmsd_destroy(this)
    type(mobbrmsd), intent(inout) :: this
    if (ALLOCATED(this%q)) deallocate (this%q)
    if (ALLOCATED(this%s)) deallocate (this%s)
  end subroutine mobbrmsd_destroy
!
end module mod_mobbrmsd

