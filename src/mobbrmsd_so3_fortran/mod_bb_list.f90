!| Stub module — replaces the full branch-and-bound list for the SO3 driver.
!  All subroutines are no-ops; the SO3 engine will override mobbrmsd_run instead.
module mod_bb_list
  use mod_params, only: IK, RK, RZERO, RHUGE
  use mod_bb_block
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
!
!| Indices into the work array W used by mod_mobbrmsd (must match real bb_list).
  integer(IK), parameter :: bb_list_INDEX_TO_AUTOCORR   = 1
  integer(IK), parameter :: bb_list_INDEX_TO_UPPERBOUND = 2
  integer(IK), parameter :: bb_list_INDEX_TO_LOWERBOUND = 3
  integer(IK), parameter :: bb_list_INDEX_TO_N_EVAL     = 4
  integer(IK), parameter :: bb_list_INDEX_TO_LOG_N_COMB = 5
  integer(IK), parameter :: HEADER_MEMSIZE               = 5
!
!| Stub type that mirrors the real bb_list (q, s allocatable integer arrays).
  type bb_list
    sequence
    integer(IK), allocatable :: q(:)
    integer(IK), allocatable :: s(:)
  end type bb_list
!
contains
!
!| Initialise stub list from bb_block array.
  pure subroutine bb_list_init(this, n, blk)
    type(bb_list), intent(inout) :: this
    integer, intent(in)          :: n
    type(bb_block), intent(in)   :: blk(n)
    allocate (this%q(HEADER_MEMSIZE))
    this%q = 0
    allocate (this%s(1))
    this%s = 0
  end subroutine bb_list_init
!
!| Returns work-array size (stub: minimal header).
  pure function bb_list_memsize(q) result(res)
    integer(IK), intent(in) :: q(:)
    integer(IK)             :: res
    res = HEADER_MEMSIZE
  end function bb_list_memsize
!
!| Returns number of molecular blocks (stub: 0).
  pure function bb_list_n_block(q) result(res)
    integer(IK), intent(in) :: q(:)
    integer(IK)             :: res
    res = 0
  end function bb_list_n_block
!
!| Returns total number of atoms (stub: 0).
  pure function bb_list_n_atoms(q) result(res)
    integer(IK), intent(in) :: q(:)
    integer(IK)             :: res
    res = 0
  end function bb_list_n_atoms
!
!| Returns log of number of B&B nodes (stub: 0).
  pure function bb_list_log_n_nodes(q) result(res)
    integer(IK), intent(in) :: q(:)
    real(RK)                :: res
    res = RZERO
  end function bb_list_log_n_nodes
!
!| Set up work array W from coordinate arrays X, Y (stub: no-op).
  pure subroutine bb_list_setup(q, s, X, Y, W, remove_com, sort_by_g)
    integer(IK), intent(in)    :: q(:), s(:)
    real(RK), intent(in)       :: X(*), Y(*)
    real(RK), intent(inout)    :: W(*)
    logical, intent(in), optional :: remove_com, sort_by_g
    W(bb_list_INDEX_TO_AUTOCORR)   = RZERO
    W(bb_list_INDEX_TO_UPPERBOUND) = RHUGE
    W(bb_list_INDEX_TO_LOWERBOUND) = -RHUGE
    W(bb_list_INDEX_TO_N_EVAL)     = 1.0_RK
    W(bb_list_INDEX_TO_LOG_N_COMB) = RZERO
  end subroutine bb_list_setup
!
!| Run the B&B search (stub: no-op — SO3 driver overrides mobbrmsd_run).
  pure subroutine bb_list_run(q, s, W, cutoff, ub_cutoff, difflim, maxeval, difflim_absolute)
    integer(IK), intent(in)       :: q(:), s(:)
    real(RK), intent(inout)       :: W(*)
    real(RK), intent(in), optional :: cutoff, ub_cutoff, difflim
    integer(IK), intent(in), optional :: maxeval
    logical, intent(in), optional  :: difflim_absolute
  end subroutine bb_list_run
!
!| Returns .true. when search is complete (stub: always finished).
  pure function bb_list_is_finished(q, s) result(res)
    integer(IK), intent(in) :: q(:), s(:)
    logical                 :: res
    res = .true.
  end function bb_list_is_finished
!
!| Fill rotation matrix from work array (stub: no-op).
  pure subroutine bb_list_rotation_matrix(q, s, W, R)
    integer(IK), intent(in) :: q(:), s(:)
    real(RK), intent(in)    :: W(*)
    real(RK), intent(inout) :: R(*)
  end subroutine bb_list_rotation_matrix
!
!| Fill permutation index array (stub: no-op).
  pure subroutine bb_list_swap_indices(q, s, IX, base)
    integer(IK), intent(in)          :: q(:), s(:)
    integer(IK), intent(inout)       :: IX(*)
    integer(IK), intent(in), optional :: base
  end subroutine bb_list_swap_indices
!
!| Apply optimal permutation to Y in place (stub: no-op).
  pure subroutine bb_list_swap_y(q, s, Y)
    integer(IK), intent(in)  :: q(:), s(:)
    real(RK), intent(inout)  :: Y(*)
  end subroutine bb_list_swap_y
!
!| Deallocate stub list.
  pure elemental subroutine bb_list_destroy(this)
    type(bb_list), intent(inout) :: this
    if (ALLOCATED(this%q)) deallocate (this%q)
    if (ALLOCATED(this%s)) deallocate (this%s)
  end subroutine bb_list_destroy
!
end module mod_bb_list
