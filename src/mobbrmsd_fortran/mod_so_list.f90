!| Interface of `mod_so_bb` for `mod_mobbrmsd`.
!
!  The procedures correspond to those of `mod_bb_list` with the same names,
!  so that `mod_mobbrmsd` can use either of them. The first elements of `W` are also common to both,
!  and their positions are given by `bb_list_INDEX_TO_*`.
!
!  | Array | Content                                                                              |
!  | :---- | :----------------------------------------------------------------------------------- |
!  | `q`   | `q` of `mod_so_bb`                                                                   |
!  | `s`   | `S` of `mod_so_bb`, and the symmetry operation of each molecule of the best solution |
!  | `W`   | `HEADER_MEMSIZE` elements common to `mod_bb_list`, and `W` of `mod_so_bb`            |
!
!  The best solution can be applied to the coordinates only with `q` and `s`.
!
!  This module is for two and three dimensions.
!  `mobbrmsd_xd/mod_so_list.f90` is used for the other dimensions, where `so_list_IS_AVAILABLE` is false.
module mod_so_list
  use mod_dimspec_functions, only: D
  use mod_params, only: IK, RK, RONE
  use mod_bb_list, only: bb_list_INDEX_TO_AUTOCORR, &
                         bb_list_INDEX_TO_UPPERBOUND, &
                         bb_list_INDEX_TO_LOWERBOUND, &
                         bb_list_INDEX_TO_N_EVAL, &
                         bb_list_INDEX_TO_LOG_N_COMB
  use mod_so_bb
  implicit none
  private
  public :: so_bb_mol_spec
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

  logical, parameter :: so_list_IS_AVAILABLE = .true.
  !! True if the search over the rotations is available for the dimension.
  real(RK), parameter :: so_list_MIN_LOG_N_NODES = MERGE(13.0_RK, 19.0_RK, D == 2)
  !! If `so_list_log_n_nodes` is larger than this, the search over the rotations is expected to be faster than
  !! `mod_bb_list`. It was determined by `tests/test_bench_method.py`. See `mod_mobbrmsd`.
  integer(IK), parameter :: HEADER_MEMSIZE = 5_IK
  !! Number of the elements of `W` before those of `mod_so_bb`.
  integer(IK), parameter :: PW = HEADER_MEMSIZE + 1_IK
  !! Position of `W` of `mod_so_bb` in `W`.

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
    type(so_bb) :: b
    if (ALLOCATED(q)) deallocate (q)
    if (ALLOCATED(s)) deallocate (s)
    call so_bb_init(b, n, spec)
    allocate (q, source=b%q)
    allocate (s(so_bb_statsize(q) + so_bb_n_mols(q)))
    s = 0_IK
    call so_bb_destroy(b)
  end subroutine so_list_init

  !| Number of the elements of `W`.
  pure function so_list_memsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Header.
    integer(IK) :: res
    !! Number of the elements.
    res = HEADER_MEMSIZE + so_bb_memsize(q)
  end function so_list_memsize

  !| Number of the kinds of the molecules.
  pure function so_list_n_block(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Header.
    integer(IK) :: res
    !! Number of the kinds.
    res = so_bb_n_kinds(q)
  end function so_list_n_block

  !| Total number of the atoms.
  pure function so_list_n_atoms(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Header.
    integer(IK) :: res
    !! Number of the atoms.
    res = so_bb_n_atoms(q)
  end function so_list_n_atoms

  !| Logarithm of the number of the nodes of the exhaustive search.
  !
  !  This is not a number of the regions of the rotations, but the same value as `bb_list_log_n_nodes`,
  !  i.e. the number for the tree of the permutations and the symmetry operations.
  pure function so_list_log_n_nodes(q) result(res)
    integer(IK), intent(in) :: q(*)
    !! Header.
    real(RK) :: res
    !! Logarithm of the number.
    res = so_bb_log_n_comb(q)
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
    call so_bb_setup(q, W(PW), s, X, Y, remove_com)
    W(bb_list_INDEX_TO_AUTOCORR) = so_bb_gtotal(q, W(PW))
    W(bb_list_INDEX_TO_LOG_N_COMB) = so_bb_log_n_comb(q)
    call update_result(q, s, W)
  end subroutine so_list_setup

  !| Run the search, or resume it. See `mod_so_bb` for the conditions.
  !
  !  `maxeval` is compared with the number of the divided regions of the rotations.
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
    call so_bb_restart(q, W(PW), s, &
                       cutoff=cutoff, &
                       ub_cutoff=ub_cutoff, &
                       difflim=difflim, &
                       maxeval=maxeval, &
                       difflim_absolute=difflim_absolute, &
                       exact=exact, &
                       exact_depth=exact_depth)
    call update_result(q, s, W)
  end subroutine so_list_run

  !| Update the first elements of `W` and the symmetry operations from the state of `mod_so_bb`.
  pure subroutine update_result(q, s, W)
    integer(IK), intent(in)    :: q(*)
    !! Header.
    integer(IK), intent(inout) :: s(*)
    !! State.
    real(RK), intent(inout)    :: W(*)
    !! Work array.
    W(bb_list_INDEX_TO_UPPERBOUND) = so_bb_upperbound(q, W(PW))
    W(bb_list_INDEX_TO_LOWERBOUND) = so_bb_lowerbound(q, W(PW), s)
    ! The root is evaluated even if it is not divided. The logarithm of the number is used by `mod_mobbrmsd`
    W(bb_list_INDEX_TO_N_EVAL) = MAX(RONE, REAL(so_bb_n_nodes(q, s), RK))
    call so_bb_symmetry(q, W(PW), s, s(so_bb_statsize(q) + 1))
  end subroutine update_result

  !| Apply the permutation and the symmetry operations of the best solution to the target coordinates.
  pure subroutine so_list_swap_y(q, s, Y)
    integer(IK), intent(in) :: q(*)
    !! Header.
    integer(IK), intent(in) :: s(*)
    !! State.
    real(RK), intent(inout) :: Y(D, *)
    !! Target coordinates.
    integer(IK) :: IX(so_bb_n_atoms(q)), i
    real(RK)    :: T(D, so_bb_n_atoms(q))
    call so_bb_swap_indices(q, s, s(so_bb_statsize(q) + 1), IX)
    do i = 1, SIZE(IX)
      T(:, i) = Y(:, IX(i))
    end do
    do i = 1, SIZE(IX)
      Y(:, i) = T(:, i)
    end do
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
    integer(IK) :: i
    call so_bb_swap_indices(q, s, s(so_bb_statsize(q) + 1), IX)
    if (.not. PRESENT(base)) return
    do i = 1, so_bb_n_atoms(q)
      IX(i) = IX(i) + base - 1
    end do
  end subroutine so_list_swap_indices

  !| Rotation matrix of the best solution.
  !
  !  It is the transpose of `so_bb_rotation`, as `bb_list_rotation_matrix` is.
  pure subroutine so_list_rotation_matrix(q, W, R)
    integer(IK), intent(in) :: q(*)
    !! Header.
    real(RK), intent(in)    :: W(*)
    !! Work array.
    real(RK), intent(inout) :: R(D, D)
    !! Rotation matrix.
    R = TRANSPOSE(so_bb_rotation(q, W(PW)))
  end subroutine so_list_rotation_matrix

  !| True if the search has been finished.
  pure function so_list_is_finished(q, s) result(res)
    integer(IK), intent(in) :: q(*)
    !! Header.
    integer(IK), intent(in) :: s(*)
    !! State.
    logical :: res
    !! True if no node is left.
    res = so_bb_is_done(q, s)
  end function so_list_is_finished

end module mod_so_list
