!| Stub module — replaces the full branch-and-bound block for the SO3 driver.
!  Provides only the types and stubs needed for mod_bb_list and mod_mobbrmsd to compile.
module mod_bb_block
  use mod_params, only: IK, RK
  implicit none
  private
  public :: bb_block
  public :: bb_block_init
  public :: bb_block_destroy
!
!| Opaque stub type; no fields needed by the SO3 driver.
  type bb_block
    sequence
    integer(IK) :: m = 0
    integer(IK) :: n = 0
  end type bb_block
!
contains
!
  pure subroutine bb_block_init(this, m, n, sym)
    type(bb_block), intent(inout)     :: this
    integer(IK), intent(in)           :: m
    integer(IK), intent(in)           :: n
    integer(IK), intent(in), optional :: sym(:, :)
    this%m = m
    this%n = n
  end subroutine bb_block_init
!
  pure elemental subroutine bb_block_destroy(this)
    type(bb_block), intent(inout) :: this
    this%m = 0
    this%n = 0
  end subroutine bb_block_destroy
!
end module mod_bb_block
