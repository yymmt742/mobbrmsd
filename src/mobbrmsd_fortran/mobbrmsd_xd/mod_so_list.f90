!| Substitute of `mod_so_list` for the general dimension.
!
!  The search over the rotations is implemented only for two and three dimensions.
!  `so_list_IS_AVAILABLE` is false, and `mod_mobbrmsd` does not call the procedures of this module.
!  They are defined for the compilation, and do nothing.
module mod_so_list
  use mod_params, only: IK, RK, RZERO, RHUGE
  implicit none
  private
  public :: so_list_IS_AVAILABLE
  public :: so_list_MIN_LOG_N_NODES
  public :: so_list_init
  public :: so_list_memsize
  public :: so_list_n_block
  public :: so_list_n_atoms
  public :: so_list_log_n_nodes
  public :: so_list_setup
  public :: so_list_run
  public :: so_list_swap_y
  public :: so_list_swap_indices
  public :: so_list_rotation_matrix
  public :: so_list_is_finished
  public :: so_bb_mol_spec

  logical, parameter :: so_list_IS_AVAILABLE = .false.
  !! True if the search over the rotations is available for the dimension.
  real(RK), parameter :: so_list_MIN_LOG_N_NODES = RHUGE
  !! Limit of `so_list_log_n_nodes` above which the search over the rotations is expected to be faster.

  !| Specification of a kind of molecules. See `mod_so_bb`.
  type so_bb_mol_spec
    integer(IK) :: nmol = 0
    !! Number of the molecules.
    integer(IK) :: napm = 0
    !! Number of the atoms per molecule.
    integer(IK) :: nsym = 1
    !! Number of the intramolecular symmetry operations, including the identity.
    integer(IK), allocatable :: sym(:, :)
    !! Permutations of the atoms for the operations other than the identity.
  end type so_bb_mol_spec

contains

  !| Make the header and the template of the state.
  pure subroutine so_list_init(n, spec, q, s)
    integer(IK), intent(in) :: n
    !! Number of the kinds of the molecules.
    type(so_bb_mol_spec), intent(in) :: spec(n)
    !! Specification of each kind.
    integer(IK), intent(inout), allocatable :: q(:)
    !! Header.
    integer(IK), intent(inout), allocatable :: s(:)
    !! Template of the state.
    if (ALLOCATED(q)) deallocate (q)
    if (ALLOCATED(s)) deallocate (s)
    allocate (q(0), s(0))
  end subroutine so_list_init

  !| Number of the elements of `W`.
  pure function so_list_memsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Header.
    integer(IK) :: res
    !! Number of the elements.
    res = 0_IK
  end function so_list_memsize

  !| Number of the kinds of the molecules.
  pure function so_list_n_block(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Header.
    integer(IK) :: res
    !! Number of the kinds.
    res = 0_IK
  end function so_list_n_block

  !| Total number of the atoms.
  pure function so_list_n_atoms(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Header.
    integer(IK) :: res
    !! Number of the atoms.
    res = 0_IK
  end function so_list_n_atoms

  !| Logarithm of the number of the nodes of the exhaustive search.
  pure function so_list_log_n_nodes(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Header.
    real(RK) :: res
    !! Logarithm of the number.
    res = RZERO
  end function so_list_log_n_nodes

  !| Initialize the state.
  pure subroutine so_list_setup(q, s, X, Y, W, remove_com)
    integer(IK), intent(in)       :: q(*)
    !! Header.
    integer(IK), intent(inout)    :: s(*)
    !! State.
    real(RK), intent(in)          :: X(*)
    !! Reference coordinates.
    real(RK), intent(in)          :: Y(*)
    !! Target coordinates.
    real(RK), intent(inout)       :: W(*)
    !! Work array.
    logical, intent(in), optional :: remove_com
    !! If true, the centroids are removed. The default is true.
  end subroutine so_list_setup

  !| Run the search, or resume it. See `mod_so_bb` for the conditions.
  pure subroutine so_list_run(q, s, W, cutoff, ub_cutoff, difflim, maxeval, difflim_absolute, exact, exact_depth)
    integer(IK), intent(in)           :: q(*)
    !! Header.
    integer(IK), intent(inout)        :: s(*)
    !! State.
    real(RK), intent(inout)           :: W(*)
    !! Work array.
    real(RK), intent(in), optional    :: cutoff
    !! Limit of the lower bound of the RMSD. The default is not limited.
    real(RK), intent(in), optional    :: ub_cutoff
    !! Limit of the upper bound of the RMSD. The default is not limited.
    real(RK), intent(in), optional    :: difflim
    !! Limit of the difference between the bounds. The default is zero.
    integer(IK), intent(in), optional :: maxeval
    !! Limit of the number of the nodes. The default is not limited.
    logical, intent(in), optional     :: difflim_absolute
    !! If true, `difflim` is an absolute value. The default is false.
    logical, intent(in), optional     :: exact
    !! If true, the exact maximum in the region is used as the bound of a term. The default is false.
    integer(IK), intent(in), optional :: exact_depth
    !! Largest depth of the nodes for which `exact` is effective. The default is not limited.
  end subroutine so_list_run

  !| Apply the permutation and the symmetry operations of the best solution to the target coordinates.
  pure subroutine so_list_swap_y(q, s, Y)
    integer(IK), intent(in) :: q(*)
    !! Header.
    integer(IK), intent(in) :: s(*)
    !! State.
    real(RK), intent(inout) :: Y(*)
    !! Target coordinates.
  end subroutine so_list_swap_y

  !| Indices of the target atoms that correspond to the reference atoms in the best solution.
  pure subroutine so_list_swap_indices(q, s, IX, base)
    integer(IK), intent(in)           :: q(*)
    !! Header.
    integer(IK), intent(in)           :: s(*)
    !! State.
    integer(IK), intent(inout)        :: IX(*)
    !! Indices.
    integer(IK), intent(in), optional :: base
    !! Index of the first atom. The default is 1.
  end subroutine so_list_swap_indices

  !| Rotation matrix of the best solution.
  pure subroutine so_list_rotation_matrix(q, W, R)
    integer(IK), intent(in) :: q(*)
    !! Header.
    real(RK), intent(in)    :: W(*)
    !! Work array.
    real(RK), intent(inout) :: R(*)
    !! Rotation matrix.
  end subroutine so_list_rotation_matrix

  !| True if the search has been finished.
  pure function so_list_is_finished(q, s) result(res)
    integer(IK), intent(in) :: q(*)
    !! Header.
    integer(IK), intent(in) :: s(*)
    !! State.
    logical :: res
    !! True if no node is left.
    res = .false.
  end function so_list_is_finished

end module mod_so_list
