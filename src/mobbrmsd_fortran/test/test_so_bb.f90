!| Unit tests for `mod_so_bb`.
!
!  See `mod_so_bb` for the definition of \( f \) and the layout of the arrays `q`, `W` and `S`.
!
!  1. `so_bb_init` makes the parameter block, and `so_bb_destroy` deallocates it.
!  2. `so_bb_setup` initializes the state, and `so_bb_gtotal` returns \( G \).
!  3. The search agrees with the enumeration of all the permutations, for one to three kinds.
!  4. The search agrees with that over the permutations by `mod_bb_list`.
!  5. The search finds the permutation and the rotation that were applied to the reference.
!  6. The search is stopped by `max_iter` and resumed, even from the copies of the state.
!     The result is identical to that of the search without a stop.
!  7. Degenerate coordinates do not break the search.
!  8. The number of the molecules is not limited. A problem without molecules is finished at once.
!  9. A kind with symmetry operations is solved. The value is checked by `test_so_bb_exact`.
! 10. The solution is the same for every set of starting points of the initial AO.
! 11. The solution does not depend on `ub_iter`, and the nodes are reduced by it.
! 12. The upper bound of a region is not smaller than \( f \) in the region, for any split matrices.
!     The comparison of the solutions does not show an error of the bound if AO finds the best solution.
! 13. The lower bound increases, is not larger than the minimum, and agrees with it at the end.
! 14. The search is stopped by `cutoff`, `ub_cutoff`, `difflim` and `maxeval` if and only if the condition
!     is satisfied. The result after `so_bb_restart` is identical to that of the search without a stop.
! 15. `cutoff` gives the same decision as `bb_list_run`.
!
!  Every solution is also checked by `check_solution`, i.e. the permutation and the rotation must
!  reproduce the best value.
!
program test_so_bb
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_dimspec_functions, only: D
#ifdef USE_DIM3
  use mod_so3_cs, only: ang_to_S
#endif
  use mod_so_dimspec, only: so_dfs_node, so_dfs_root, so_dfs_child, so_dfs_has_interior, &
                            SO_DFS_N_BRANCH, SO_DFS_LEVEL_SIZE, SO_DFS_MAX_LEVEL, SO_DFS_S_SIZE, &
                            SO_NQ, SO_NK, so_kvec, so_max, so_rotation
  use mod_so_bb
  use mod_so_bb_testutil, only: max_trace, determinant
  use mod_bb_list, only: bb_list, bb_list_init, bb_list_memsize, bb_list_setup, bb_list_run, &
                         bb_list_destroy, bb_list_INDEX_TO_UPPERBOUND, bb_list_INDEX_TO_LOWERBOUND, &
                         bb_list_is_finished
  use mod_bb_block, only: bb_block, bb_block_init, bb_block_destroy
  use mod_unittest
  implicit none
  integer, parameter :: LK = SELECTED_INT_KIND(18)
  !! Kind of the integers of the random number generator.
#ifdef USE_REAL32
  integer, parameter :: place = 4
  !! Number of the decimal places to be compared.
#else
  integer, parameter :: place = 7
  !! Number of the decimal places to be compared.
#endif

  integer(IK), parameter :: LARGE_SYSTEM = MERGE(8_IK, 1_IK, D == 2)
  !! Factor of the number of the molecules in the tests of the stops.
  !! In two dimensions, the search of a small system is finished before it is stopped.

  !| A problem with its working arrays.
  type problem
    type(so_bb) :: b
    !! Parameter block.
    integer(IK) :: nkind = 0
    !! Number of the kinds.
    integer(IK), allocatable :: nmol(:)
    !! Number of the molecules of each kind.
    integer(IK), allocatable :: napm(:)
    !! Number of the atoms per molecule of each kind.
    real(RK), allocatable :: X(:, :)
    !! Reference coordinates.
    real(RK), allocatable :: Y(:, :)
    !! Target coordinates.
    real(RK), allocatable :: W(:)
    !! Real state.
    integer(IK), allocatable :: S(:)
    !! Integer state.
  end type problem

  type(unittest) :: u
  !! Test manager.
  integer(LK) :: seed = 20261230_LK
  !! State of the random number generator.

  call u%init('so_bb: parameter block')
  call test_init()

  call u%init('so_bb: setup')
  call test_setup()

  call u%init('so_cuf_bb: vs brute-force')
  call test_brute_force('1x1', [1], [3], 5)
  call test_brute_force('2x1', [2], [1], 10)
  call test_brute_force('3x1', [3], [1], 20)
  call test_brute_force('4x1', [4], [1], 20)
  call test_brute_force('5x1', [5], [1], 10)
  call test_brute_force('3x2', [3], [2], 20)
  call test_brute_force('4x3', [4], [3], 10)
  call test_brute_force('3x1+2x1', [3, 2], [1, 1], 10)
  call test_brute_force('2x2+3x3', [2, 3], [2, 3], 10)
  call test_brute_force('2x3+1x1+2x2', [2, 1, 2], [3, 1, 2], 10)

  call u%init('so_cuf_bb: vs bb_list')
  call test_bb_list('3x3', [3], [3], 5)
  call test_bb_list('6x2', [6], [2], 3)
  call test_bb_list('2x2+3x3', [2, 3], [2, 3], 5)

  call u%init('so_cuf_bb: known permutation and rotation')
  call test_known_solution([4], [3])
  call test_known_solution([8], [2])
  call test_known_solution([5, 4], [1, 3])
  call test_known_solution([20], [1])

  call u%init('so_cuf_bb: limit of the nodes')
  call test_max_iter()

  call u%init('so_cuf_bb: stop and resume')
  call test_resume(LARGE_SYSTEM * [6], [1])
  call test_resume(LARGE_SYSTEM * [4, 3], [1, 2])

  call u%init('so_bb_lowerbound')
  call test_lowerbound(LARGE_SYSTEM * [6], [1])
  call test_lowerbound(LARGE_SYSTEM * [3, 2], [1, 2])

  call u%init('so_bb_restart: maxeval')
  call test_maxeval()

  call u%init('so_bb_restart: cutoff and ub_cutoff')
  call test_cutoff(LARGE_SYSTEM * [6], [2])
  call test_cutoff(LARGE_SYSTEM * [3, 2], [1, 2])

  call u%init('so_bb_restart: difflim')
  call test_difflim(LARGE_SYSTEM * [6], [2])
  call test_difflim(LARGE_SYSTEM * [3, 2], [1, 2])

  call u%init('so_bb_restart: cutoff vs bb_list')
  call test_cutoff_bb_list()

  call u%init('so_cuf_bb: starting points of the initial AO')
  call test_ao_start()

  call u%init('so_cuf_bb: iterations of the upper bound')
  call test_ub_iter([5], [1])
  call test_ub_iter([3, 3], [2, 1])

  call u%init('so_bb_region_bound')
  call test_region_bound([4], [1], .false.)
  call test_region_bound([2, 3], [2, 1], .false.)
  call u%init('so_bb_region_bound: exact maxima of the terms')
  call test_region_bound([4], [1], .true.)
  call test_region_bound([2, 3], [2, 1], .true.)

  call u%init('so_cuf_bb: degenerate coordinates')
  call test_degenerate()

  call u%init('so_cuf_bb: number of the molecules')
  call test_known_solution([21], [1])
  call test_known_solution([50], [1])
  call test_known_solution([3, 30], [2, 1])
  call test_no_molecules()

  call u%init('so_cuf_bb: symmetry operations')
  call test_symmetry()

  call u%finish_and_terminate()

contains

  !---------------------------------------------------------------------
  ! Helpers
  !---------------------------------------------------------------------

  !| Random number uniformly distributed between -2 and 2, by the Park-Miller generator.
  function rnd() result(res)
    real(RK) :: res
    !! Random number.
    seed = MODULO(seed * 48271_LK, 2147483647_LK)
    res = REAL(4.0D0 * REAL(seed, KIND(0.0D0)) / 2147483647.0D0 - 2.0D0, RK)
  end function rnd

  !| Make a problem with random coordinates. The state is not initialized.
  subroutine make_problem(p, nmol, napm)
    type(problem), intent(out) :: p
    !! Problem.
    integer(IK), intent(in) :: nmol(:)
    !! Number of the molecules of each kind.
    integer(IK), intent(in) :: napm(:)
    !! Number of the atoms per molecule of each kind.
    type(so_bb_mol_spec) :: spec(SIZE(nmol))
    integer(IK) :: i, j, k, natm
    p%nkind = SIZE(nmol)
    p%nmol = nmol
    p%napm = napm
    do k = 1, p%nkind
      spec(k)%nmol = nmol(k); spec(k)%napm = napm(k)
    end do
    call so_bb_init(p%b, p%nkind, spec)
    natm = SUM(nmol * napm)
    allocate (p%X(D, natm), p%Y(D, natm))
    allocate (p%W(so_bb_memsize(p%b%q)), p%S(so_bb_statsize(p%b%q)))
    do j = 1, natm
      do i = 1, D; p%X(i, j) = rnd(); p%Y(i, j) = rnd(); end do
    end do
  end subroutine make_problem

  !| Initialize the state and run the search. The optional arguments are those of `so_cuf_bb`.
  subroutine solve(p, max_iter, cutoff, ub_cutoff, difflim, maxeval)
    type(problem), intent(inout) :: p
    !! Problem.
    integer(IK), intent(in), optional :: max_iter
    !! Maximum number of the nodes in the call.
    real(RK), intent(in), optional :: cutoff
    !! Limit of the lower bound of the RMSD.
    real(RK), intent(in), optional :: ub_cutoff
    !! Limit of the RMSD of the best solution.
    real(RK), intent(in), optional :: difflim
    !! Limit of the difference between the bounds.
    integer(IK), intent(in), optional :: maxeval
    !! Limit of the total number of the nodes.
    call so_bb_setup(p%b%q, p%W, p%S, p%X, p%Y)
    call so_cuf_bb(p%b%q, p%W, p%S, max_iter=max_iter, cutoff=cutoff, ub_cutoff=ub_cutoff, &
                    difflim=difflim, maxeval=maxeval)
  end subroutine solve

  !| Cross-covariance matrix of a molecule and a position, \( \sum_t \mathbf{y}_t \mathbf{x}_t^\top \).
  function xcov(p, k, i, j) result(res)
    type(problem), intent(in) :: p
    !! Problem.
    integer(IK), intent(in) :: k
    !! Kind.
    integer(IK), intent(in) :: i
    !! Molecule of the reference, 1-based within the kind.
    integer(IK), intent(in) :: j
    !! Molecule of the target, 1-based within the kind.
    real(RK) :: res(D, D)
    !! Cross-covariance matrix.
    real(RK) :: cx(D), cy(D), xt(D), yt(D)
    integer(IK) :: a, b, t, n0
    cx = SUM(p%X, 2) / SIZE(p%X, 2)
    cy = SUM(p%Y, 2) / SIZE(p%Y, 2)
    n0 = SUM(p%nmol(:k - 1) * p%napm(:k - 1))
    res = RZERO
    do t = 1, p%napm(k)
      xt = p%X(:, n0 + p%napm(k) * (i - 1) + t) - cx
      yt = p%Y(:, n0 + p%napm(k) * (j - 1) + t) - cy
      do b = 1, D
        do a = 1, D; res(a, b) = res(a, b) + yt(a) * xt(b); end do
      end do
    end do
  end function xcov

  !| \( G \) computed from the coordinates.
  function gtotal(p) result(res)
    type(problem), intent(in) :: p
    !! Problem.
    real(RK) :: res
    !! \( G \).
    real(RK) :: cx(D), cy(D)
    integer(IK) :: j
    cx = SUM(p%X, 2) / SIZE(p%X, 2)
    cy = SUM(p%Y, 2) / SIZE(p%Y, 2)
    res = RZERO
    do j = 1, SIZE(p%X, 2)
      res = res + SUM((p%X(:, j) - cx)**2) + SUM((p%Y(:, j) - cy)**2)
    end do
  end function gtotal

  !| Maximum of \( f \) over all the permutations, by enumeration.
  function brute_force(p) result(res)
    type(problem), intent(in) :: p
    !! Problem.
    real(RK) :: res
    !! Maximum.
    logical :: used(MAXVAL(p%nmol), p%nkind)
    real(RK) :: C0(D, D)
    used = .false.
    C0 = RZERO
    res = -RHUGE
    call enumerate_perm(p, 1_IK, 1_IK, used, C0, res)
  end function brute_force

  !| Assign the molecule `i` of the kind `k` and the following ones to the free positions.
  recursive subroutine enumerate_perm(p, k, i, used, C, best)
    type(problem), intent(in) :: p
    !! Problem.
    integer(IK), intent(in) :: k
    !! Kind.
    integer(IK), intent(in) :: i
    !! Molecule.
    logical, intent(inout) :: used(:, :)
    !! True if the position is already assigned.
    real(RK), intent(in) :: C(D, D)
    !! Sum of the cross-covariance matrices of the assigned molecules.
    real(RK), intent(inout) :: best
    !! Maximum.
    integer(IK) :: j
    if (k > p%nkind) then
      best = MAX(best, max_trace(C))
      return
    end if
    if (i > p%nmol(k)) then
      call enumerate_perm(p, k + 1_IK, 1_IK, used, C, best)
      return
    end if
    do j = 1, p%nmol(k)
      if (used(j, k)) cycle
      used(j, k) = .true.
      call enumerate_perm(p, k, i + 1_IK, used, C + xcov(p, k, i, j), best)
      used(j, k) = .false.
    end do
  end subroutine enumerate_perm

  !| Check that the state is a valid solution.
  !
  !  - `S` is a permutation within each kind.
  !  - \( R \) is a rotation matrix.
  !  - \( f = \sum_i \mathrm{tr}[R C_{i, \sigma(i)}] \).
  subroutine check_solution(p, msg)
    type(problem), intent(in) :: p
    !! Problem.
    character(*), intent(in) :: msg
    !! Name of the test.
    real(RK) :: R(D, D), RRt(D, D), f
    integer(IK) :: a, i, j, k, n0
    logical :: ok
    ok = .true.
    n0 = 0
    do k = 1, p%nkind
      do j = 1, p%nmol(k)
        ok = ok .and. COUNT(p%S(n0 + 1:n0 + p%nmol(k)) == j) == 1
      end do
      n0 = n0 + p%nmol(k)
    end do
    call u%assert_true(ok, msg//' valid permutation')
    if (.not. ok) return

    R = so_bb_rotation(p%b%q, p%W)
    RRt = MATMUL(R, TRANSPOSE(R))
    do a = 1, D; RRt(a, a) = RRt(a, a) - RONE; end do
    call u%assert_almost_equal(RZERO, MAXVAL(ABS(RRt)), msg//' orthogonal', place=place)
    call u%assert_almost_equal(RONE, determinant(R), msg//' det(R) = 1', place=place)

    f = RZERO
    n0 = 0
    do k = 1, p%nkind
      do i = 1, p%nmol(k)
        f = f + SUM(TRANSPOSE(R) * xcov(p, k, i, p%S(n0 + i)))
      end do
      n0 = n0 + p%nmol(k)
    end do
    call u%assert_almost_equal(-so_bb_upperbound(p%b%q, p%W), f, msg//' value of the solution', place=place)
  end subroutine check_solution

  !---------------------------------------------------------------------
  ! Parameter block and state
  !---------------------------------------------------------------------

  !| Two kinds, the second of which has 2 symmetry operations.
  subroutine test_init()
    type(so_bb) :: b
    type(so_bb_mol_spec) :: spec(2)
    spec(1)%nmol = 5; spec(1)%napm = 3
    spec(2)%nmol = 2; spec(2)%napm = 4; spec(2)%nsym = 2
    allocate (spec(2)%sym(4, 1))
    spec(2)%sym(:, 1) = [4, 3, 2, 1]

    call so_bb_init(b, 2_IK, spec)
    call u%assert_true(ALLOCATED(b%q), 'q allocated')
    call u%assert_equal(13_IK, SIZE(b%q, kind=IK), 'size of q')
    call u%assert_true(ALL(b%q == [2, 7, 23, 5, 3, 1, 2, 4, 2, 4, 3, 2, 1]), 'contents of q')
    ! The cross-covariance blocks and the rotation, the stack, and the split matrices of 7 molecules for 5 levels
    call u%assert_equal(2_IK + 5_IK * 5_IK * (1_IK + D * D) + 2_IK * 2_IK * (1_IK + D * D * 2_IK) + SO_NQ &
                        + SO_DFS_LEVEL_SIZE * SO_DFS_MAX_LEVEL + 2_IK * SO_NK * 7_IK * SO_DFS_N_BRANCH * 5_IK, &
                        so_bb_memsize(b%q), 'memsize')
    call u%assert_equal(7_IK + 3_IK + SO_DFS_S_SIZE, so_bb_statsize(b%q), 'statsize')

    ! The previous block is discarded
    call so_bb_init(b, 1_IK, spec(1:1))
    call u%assert_true(ALL(b%q == [1, 5, 15, 5, 3, 1]), 'initialized again')

    call so_bb_destroy(b)
    call u%assert_false(ALLOCATED(b%q), 'q deallocated')
    call so_bb_destroy(b)
    call u%assert_false(ALLOCATED(b%q), 'destroy is repeatable')
  end subroutine test_init

  !| State before the search, and the ranges of `W` and `S` accessed by the module.
  subroutine test_setup()
    type(problem) :: p
    real(RK), allocatable :: W(:)
    integer(IK), allocatable :: S(:)
    real(RK) :: E(D, D)
    integer(IK) :: nw, ns, i
    call make_problem(p, [3, 2], [1, 2])
    nw = SIZE(p%W); ns = SIZE(p%S)
    allocate (W(nw + 1), S(ns + 1))
    W = -99.0_RK; S = -99_IK
    call so_bb_setup(p%b%q, W, S, p%X, p%Y)
    call u%assert_almost_equal(RZERO, so_bb_upperbound(p%b%q, W), 'best value', place=place)
    call u%assert_almost_equal(gtotal(p), so_bb_gtotal(p%b%q, W), 'G', place=place)
    call u%assert_true(ALL(S(1:5) == [1, 2, 3, 1, 2]), 'identity permutation')
    E = so_bb_rotation(p%b%q, W)
    do i = 1, D; E(i, i) = E(i, i) - RONE; end do
    call u%assert_almost_equal(RZERO, MAXVAL(ABS(E)), 'identity rotation', place=place)
    call u%assert_equal(0_IK, so_bb_n_nodes(p%b%q, S), 'no nodes')
    call u%assert_false(so_bb_is_done(p%b%q, S), 'not done')
    call u%assert_false(so_bb_is_exact(p%b%q, S), 'not exact')
    call so_cuf_bb(p%b%q, W, S)
    call u%assert_true(so_bb_is_done(p%b%q, S), 'done')
    call u%assert_true(so_bb_n_nodes(p%b%q, S) > 0_IK, 'number of the nodes')
    call u%assert_true(W(nw + 1) == -99.0_RK .and. S(ns + 1) == -99_IK, 'memsize and statsize are sufficient')
  end subroutine test_setup

  !---------------------------------------------------------------------
  ! Comparison with the other methods
  !---------------------------------------------------------------------

  !| Comparison with `brute_force`.
  subroutine test_brute_force(tag, nmol, napm, ntrial)
    character(*), intent(in) :: tag
    !! Name of the system.
    integer(IK), intent(in) :: nmol(:)
    !! Number of the molecules of each kind.
    integer(IK), intent(in) :: napm(:)
    !! Number of the atoms per molecule of each kind.
    integer, intent(in) :: ntrial
    !! Number of the problems.
    type(problem) :: p
    integer :: i
    do i = 1, ntrial
      call make_problem(p, nmol, napm)
      call solve(p)
      call u%assert_almost_equal(brute_force(p), -so_bb_upperbound(p%b%q, p%W), tag//' brute force', place=place)
      call u%assert_true(so_bb_is_done(p%b%q, p%S), tag//' done')
      call u%assert_true(so_bb_is_exact(p%b%q, p%S), tag//' exact')
      call check_solution(p, tag)
    end do
  end subroutine test_brute_force

  !| Comparison with `mod_bb_list`.
  subroutine test_bb_list(tag, nmol, napm, ntrial)
    character(*), intent(in) :: tag
    !! Name of the system.
    integer(IK), intent(in) :: nmol(:)
    !! Number of the molecules of each kind.
    integer(IK), intent(in) :: napm(:)
    !! Number of the atoms per molecule of each kind.
    integer, intent(in) :: ntrial
    !! Number of the problems.
    type(problem) :: p
    type(bb_list) :: l
    type(bb_block) :: blk(SIZE(nmol))
    real(RK), allocatable :: W(:)
    integer :: i, k
    do k = 1, SIZE(nmol)
      call bb_block_init(blk(k), napm(k), nmol(k))
    end do
    call bb_list_init(l, SIZE(nmol), blk)
    allocate (W(bb_list_memsize(l%q)))
    do i = 1, ntrial
      call make_problem(p, nmol, napm)
      call solve(p)
      call bb_list_setup(l%q, l%s, p%X, p%Y, W)
      call bb_list_run(l%q, l%s, W)
      call u%assert_almost_equal(W(bb_list_INDEX_TO_UPPERBOUND), so_bb_upperbound(p%b%q, p%W), &
                                 tag//' bb_list', place=place)
      call check_solution(p, tag)
    end do
    call bb_list_destroy(l)
    do k = 1, SIZE(nmol); call bb_block_destroy(blk(k)); end do
  end subroutine test_bb_list

  !| The target is the reference with the molecules reversed within each kind, rotated and translated.
  !  The RMSD is zero, i.e. \( f = G / 2 \), and the solution is unique.
  subroutine test_known_solution(nmol, napm)
    integer(IK), intent(in) :: nmol(:)
    !! Number of the molecules of each kind.
    integer(IK), intent(in) :: napm(:)
    !! Number of the atoms per molecule of each kind.
    type(problem) :: p
    real(RK) :: R(D, D)
    integer(IK) :: i, k, n0, m0, na
    call make_problem(p, nmol, napm)
    ! A rotation matrix whose elements are finite decimals
#ifdef USE_DIM2
    R = RESHAPE([-0.28_RK, -0.96_RK, 0.96_RK, -0.28_RK], [2, 2])
#else
    R = RESHAPE([RZERO, RZERO, RONE, -0.28_RK, -0.96_RK, RZERO, 0.96_RK, -0.28_RK, RZERO], [3, 3])
#endif
    n0 = 0; m0 = 0
    do k = 1, p%nkind
      na = napm(k)
      do i = 1, nmol(k)
        p%Y(:, n0 + na * (nmol(k) - i) + 1:n0 + na * (nmol(k) - i + 1)) = &
          MATMUL(TRANSPOSE(R), p%X(:, n0 + na * (i - 1) + 1:n0 + na * i)) + 0.5_RK
      end do
      n0 = n0 + na * nmol(k)
    end do
    call solve(p, max_iter=100_IK)
    call u%assert_almost_equal(RONE, -2.0_RK * so_bb_upperbound(p%b%q, p%W) / so_bb_gtotal(p%b%q, p%W), &
                               'f = G / 2', place=place)
    do k = 1, p%nkind
      call u%assert_true(ALL(p%S(m0 + 1:m0 + nmol(k)) == [(nmol(k) - i + 1_IK, i=1, nmol(k))]), 'permutation')
      m0 = m0 + nmol(k)
    end do
    call u%assert_almost_equal(RZERO, MAXVAL(ABS(so_bb_rotation(p%b%q, p%W) - R)), 'rotation', place=place)
    call u%assert_true(so_bb_is_exact(p%b%q, p%S), 'known, exact')
    call check_solution(p, 'known')
  end subroutine test_known_solution

  !---------------------------------------------------------------------
  ! State of the search
  !---------------------------------------------------------------------

  !| Search with the limit of the nodes, followed by the rest without it.
  subroutine test_max_iter()
    type(problem) :: p, r
    real(RK) :: v0
    integer :: i
    do i = 1, 5
      call make_problem(p, LARGE_SYSTEM * [5], [2])
      r = p
      call solve(r)
      call u%assert_true(so_bb_n_nodes(r%b%q, r%S) > 3_IK, 'more nodes than the limit')

      call solve(p, max_iter=3_IK)
      call u%assert_equal(3_IK, so_bb_n_nodes(p%b%q, p%S), 'nodes = limit')
      call u%assert_false(so_bb_is_done(p%b%q, p%S), 'stopped')
      call u%assert_false(so_bb_is_exact(p%b%q, p%S), 'stopped, not exact')
      call check_solution(p, 'stopped')

      v0 = so_bb_upperbound(p%b%q, p%W)
      call so_cuf_bb(p%b%q, p%W, p%S)
      call u%assert_true(so_bb_is_done(p%b%q, p%S), 'resumed')
      call u%assert_true(so_bb_upperbound(p%b%q, p%W) <= v0, 'not worse than before')
      call u%assert_almost_equal(so_bb_upperbound(r%b%q, r%W), so_bb_upperbound(p%b%q, p%W), &
                                 'same as the search without the limit', place=place)
      call check_solution(p, 'resumed')

      ! Nothing is done after the end of the search
      call so_cuf_bb(p%b%q, p%W, p%S)
      call u%assert_true(ALL(p%S == r%S), 'finished search is not repeated')

      ! Only the initial solution is obtained
      call solve(p, max_iter=0_IK)
      call u%assert_equal(0_IK, so_bb_n_nodes(p%b%q, p%S), 'max_iter = 0')
      call u%assert_false(so_bb_is_done(p%b%q, p%S), 'max_iter = 0, not done')
      call u%assert_true(so_bb_upperbound(p%b%q, p%W) < RZERO, 'max_iter = 0, AO')
      call check_solution(p, 'max_iter = 0')
    end do
  end subroutine test_max_iter

  !| The search is stopped at every `step` nodes, and resumed from the copies of `W` and `S`.
  !
  !  The copies are made in new arrays, and the original ones are destroyed.
  !  The results must be identical to those without a stop, including all the bits of the best value.
  subroutine test_resume(nmol, napm)
    integer(IK), intent(in) :: nmol(:)
    !! Number of the molecules of each kind.
    integer(IK), intent(in) :: napm(:)
    !! Number of the atoms per molecule of each kind.
    type(problem) :: p, r
    real(RK), allocatable :: W(:)
    integer(IK), allocatable :: S(:)
    integer(IK), parameter :: step(3) = [1_IK, 7_IK, 50_IK]
    integer(IK) :: i, n_call
    call make_problem(p, nmol, napm)
    r = p
    call solve(r)
    call u%assert_true(so_bb_is_exact(r%b%q, r%S), 'without a stop')
    do i = 1, SIZE(step)
      call so_bb_setup(p%b%q, p%W, p%S, p%X, p%Y)
      n_call = 0
      do while (.not. so_bb_is_done(p%b%q, p%S))
        W = p%W; S = p%S
        p%W = -99.0_RK; p%S = -99_IK
        call so_cuf_bb(p%b%q, W, S, max_iter=step(i))
        p%W = W; p%S = S
        n_call = n_call + 1
        if (n_call > so_bb_n_nodes(r%b%q, r%S) + 1) exit
      end do
      call u%assert_true(so_bb_is_exact(p%b%q, p%S), 'resumed, exact')
      call u%assert_equal((so_bb_n_nodes(r%b%q, r%S) + step(i) - 1) / step(i), n_call, 'number of the calls')
      call u%assert_true(ALL(p%S == r%S), 'same permutation and number of the nodes')
      call u%assert_true(so_bb_upperbound(p%b%q, p%W) == so_bb_upperbound(r%b%q, r%W), 'same value')
      call u%assert_true(ALL(so_bb_rotation(p%b%q, p%W) == so_bb_rotation(r%b%q, r%W)), 'same rotation')
      call check_solution(p, 'resumed')
    end do
  end subroutine test_resume

  !| RMSD for the value \( -f = v \).
  function rmsd_of(p, v) result(res)
    type(problem), intent(in) :: p
    !! Problem.
    real(RK), intent(in) :: v
    !! \( -f \).
    real(RK) :: res
    !! RMSD.
    res = SQRT(MAX(RZERO, (so_bb_gtotal(p%b%q, p%W) + 2.0_RK * v) / SIZE(p%X, 2)))
  end function rmsd_of

  !| Upper and lower bounds of \( -f \).
  function bounds(p) result(res)
    type(problem), intent(in) :: p
    !! Problem.
    real(RK) :: res(2)
    !! Upper and lower bounds.
    res = [so_bb_upperbound(p%b%q, p%W), so_bb_lowerbound(p%b%q, p%W, p%S)]
  end function bounds

  !| Check that the search `p` agrees with the search `r` without a stop.
  subroutine check_same(p, r, tag)
    type(problem), intent(in) :: p
    !! Problem.
    type(problem), intent(in) :: r
    !! The same problem solved without a stop.
    character(*), intent(in) :: tag
    !! Name of the condition.
    call u%assert_true(so_bb_is_exact(p%b%q, p%S), tag//', exact')
    call u%assert_true(ALL(p%S == r%S), tag//', same permutation and number of the nodes')
    call u%assert_true(so_bb_upperbound(p%b%q, p%W) == so_bb_upperbound(r%b%q, r%W), tag//', same value')
    call u%assert_true(ALL(so_bb_rotation(p%b%q, p%W) == so_bb_rotation(r%b%q, r%W)), tag//', same rotation')
  end subroutine check_same

  !| Lower bound at every node.
  subroutine test_lowerbound(nmol, napm)
    integer(IK), intent(in) :: nmol(:)
    !! Number of the molecules of each kind.
    integer(IK), intent(in) :: napm(:)
    !! Number of the atoms per molecule of each kind.
    type(problem) :: p, r
    real(RK) :: b(2), g, tol, last
    integer(IK) :: i, n
    logical :: is_valid, is_ordered
    do i = 1, 5
      call make_problem(p, nmol, napm)
      r = p
      call solve(r)
      b = bounds(r)
      call u%assert_true(b(1) == b(2), 'equal at the end')
      g = so_bb_gtotal(r%b%q, r%W)
      tol = 100.0_RK * EPSILON(RONE) * g
      call so_bb_setup(p%b%q, p%W, p%S, p%X, p%Y)
      last = so_bb_lowerbound(p%b%q, p%W, p%S)
      call u%assert_true(last == -0.5_RK * g, 'before the search')
      is_valid = .true.; is_ordered = .true.
      do n = 1, so_bb_n_nodes(r%b%q, r%S) + 1
        call so_cuf_bb(p%b%q, p%W, p%S, max_iter=MIN(n - 1, 1_IK))
        b = bounds(p)
        is_valid = is_valid .and. b(2) <= so_bb_upperbound(r%b%q, r%W) + tol
        is_ordered = is_ordered .and. b(2) >= last .and. b(2) <= b(1)
        last = b(2)
      end do
      call u%assert_true(is_valid, 'not larger than the minimum')
      call u%assert_true(is_ordered, 'increasing, and not larger than the upper bound')
      call check_same(p, r, 'one by one')
    end do
  end subroutine test_lowerbound

  !| `maxeval` is the total number of the nodes, while `max_iter` is the number in the call.
  subroutine test_maxeval()
    type(problem) :: p, r
    integer(IK) :: i, n
    do i = 1, 5
      call make_problem(p, LARGE_SYSTEM * [6], [2])
      r = p
      call solve(r, maxeval=-1_IK)
      n = so_bb_n_nodes(r%b%q, r%S)
      call u%assert_true(so_bb_is_exact(r%b%q, r%S), 'negative maxeval is not limited')
      call u%assert_true(n > 9_IK, 'more nodes than the limits')
      call solve(p, maxeval=3_IK)
      call u%assert_equal(3_IK, so_bb_n_nodes(p%b%q, p%S), 'maxeval = 3')
      call check_solution(p, 'maxeval = 3')
      call so_bb_restart(p%b%q, p%W, p%S, maxeval=3_IK)
      call u%assert_equal(3_IK, so_bb_n_nodes(p%b%q, p%S), 'maxeval = 3 again')
      call so_bb_restart(p%b%q, p%W, p%S, maxeval=0_IK)
      call u%assert_equal(4_IK, so_bb_n_nodes(p%b%q, p%S), 'maxeval = 0, one more node')
      call so_bb_restart(p%b%q, p%W, p%S, maxeval=0_IK, cutoff=RZERO)
      call u%assert_equal(5_IK, so_bb_n_nodes(p%b%q, p%S), 'maxeval = 0, the other conditions are ignored')
      call so_bb_restart(p%b%q, p%W, p%S, maxeval=7_IK)
      call u%assert_equal(7_IK, so_bb_n_nodes(p%b%q, p%S), 'maxeval = 7')
      call so_bb_restart(p%b%q, p%W, p%S, max_iter=2_IK)
      call u%assert_equal(9_IK, so_bb_n_nodes(p%b%q, p%S), 'max_iter = 2')
      call u%assert_false(so_bb_is_done(p%b%q, p%S), 'not done')
      call so_bb_restart(p%b%q, p%W, p%S)
      call check_same(p, r, 'maxeval')
      call so_bb_restart(p%b%q, p%W, p%S, maxeval=0_IK)
      call check_same(p, r, 'finished search')
      ! Restart without the first call
      call so_bb_setup(p%b%q, p%W, p%S, p%X, p%Y)
      call so_bb_restart(p%b%q, p%W, p%S)
      call check_same(p, r, 'restart only')
    end do
  end subroutine test_maxeval

  !| Conditions on the RMSD.
  subroutine test_cutoff(nmol, napm)
    integer(IK), intent(in) :: nmol(:)
    !! Number of the molecules of each kind.
    integer(IK), intent(in) :: napm(:)
    !! Number of the atoms per molecule of each kind.
    real(RK), parameter :: ratio(3) = [0.5_RK, 0.8_RK, 0.95_RK]
    real(RK), parameter :: LARGE = SQRT(SQRT(RHUGE))
    type(problem) :: p, r, o
    real(RK) :: b(2), rmsd, c
    integer(IK) :: i, k, n, n_stop
    n_stop = 0
    do i = 1, 5
      call make_problem(p, nmol, napm)
      r = p
      call solve(r)
      rmsd = rmsd_of(r, so_bb_upperbound(r%b%q, r%W))
      ! The cutoff is smaller than the RMSD. The search is stopped at the first node that proves it
      call so_bb_setup(p%b%q, p%W, p%S, p%X, p%Y)
      do k = 1, SIZE(ratio)
        c = ratio(k) * rmsd
        call so_bb_restart(p%b%q, p%W, p%S, cutoff=c)
        b = bounds(p)
        ! The condition may be satisfied at the last node
        if (.not. so_bb_is_done(p%b%q, p%S)) n_stop = n_stop + 1
        call u%assert_true(rmsd_of(p, b(2)) >= c * (RONE - 100.0_RK * EPSILON(RONE)), 'cutoff, lower bound')
        call u%assert_true(b(1) >= b(2), 'cutoff, upper bound')
        n = so_bb_n_nodes(p%b%q, p%S)
        call so_bb_restart(p%b%q, p%W, p%S, cutoff=c)
        call u%assert_equal(n, so_bb_n_nodes(p%b%q, p%S), 'cutoff, already satisfied')
        if (n < 2) cycle
        ! The condition was not satisfied at the node before
        o = p
        call solve(o, maxeval=n - 1_IK)
        b = bounds(o)
        call u%assert_true(rmsd_of(o, b(2)) < c * (RONE + 100.0_RK * EPSILON(RONE)), 'cutoff, not too late')
      end do
      call so_bb_restart(p%b%q, p%W, p%S)
      call check_same(p, r, 'cutoff')
      ! The cutoff is larger than the RMSD
      call solve(p, cutoff=1.01_RK * rmsd)
      call check_same(p, r, 'large cutoff')
      call solve(p, cutoff=LARGE, ub_cutoff=LARGE)
      call check_same(p, r, 'very large cutoff')
      ! The best solution cannot be better than ub_cutoff
      call solve(p, ub_cutoff=0.99_RK * rmsd)
      call u%assert_equal(1_IK, so_bb_n_nodes(p%b%q, p%S), 'ub_cutoff, one node')
      call so_bb_restart(p%b%q, p%W, p%S, ub_cutoff=0.99_RK * rmsd)
      call u%assert_equal(2_IK, so_bb_n_nodes(p%b%q, p%S), 'ub_cutoff, one node for each call')
      call so_bb_restart(p%b%q, p%W, p%S)
      call check_same(p, r, 'ub_cutoff')
      call solve(p, ub_cutoff=10.0_RK * rmsd)
      call check_same(p, r, 'large ub_cutoff')
    end do
    call u%assert_true(n_stop > 0, 'stopped by cutoff')
  end subroutine test_cutoff

  !| The search is repeated with smaller and smaller `difflim`.
  subroutine test_difflim(nmol, napm)
    integer(IK), intent(in) :: nmol(:)
    !! Number of the molecules of each kind.
    integer(IK), intent(in) :: napm(:)
    !! Number of the atoms per molecule of each kind.
    real(RK), parameter :: lim(4) = [0.5_RK, 0.2_RK, 0.1_RK, 0.03_RK]
    type(problem) :: p, r, o
    real(RK) :: b(2), g, diff
    integer(IK) :: i, k, n, n_stop
    logical :: is_abs
    n_stop = 0
    do i = 1, 10
      is_abs = MODULO(i, 2_IK) == 0
      call make_problem(p, nmol, napm)
      r = p
      call solve(r, difflim=RZERO)
      g = so_bb_gtotal(r%b%q, r%W)
      call so_bb_setup(p%b%q, p%W, p%S, p%X, p%Y)
      do k = 1, SIZE(lim)
        diff = 0.5_RK * g * lim(k)
        if (is_abs) diff = lim(k)**2 * SIZE(p%X, 2)
        call so_bb_restart(p%b%q, p%W, p%S, difflim=lim(k), difflim_absolute=is_abs)
        b = bounds(p)
        call u%assert_true(b(1) - b(2) < diff, 'difflim, difference')
        call u%assert_true(b(2) <= so_bb_upperbound(r%b%q, r%W) + 100.0_RK * EPSILON(RONE) * g, 'difflim, lower bound')
        n = so_bb_n_nodes(p%b%q, p%S)
        if (so_bb_is_done(p%b%q, p%S)) cycle
        n_stop = n_stop + 1
        if (n < 2) cycle
        ! The condition was not satisfied at the node before
        o = p
        call solve(o, maxeval=n - 1_IK)
        b = bounds(o)
        call u%assert_true(b(1) - b(2) >= diff, 'difflim, not too late')
      end do
      call so_bb_restart(p%b%q, p%W, p%S)
      call check_same(p, r, 'difflim')
    end do
    call u%assert_true(n_stop > 0, 'stopped by difflim')
  end subroutine test_difflim

  !| The lower bound reaches the cutoff if and only if it does in `bb_list_run`.
  subroutine test_cutoff_bb_list()
    real(RK), parameter :: ratio(4) = [0.6_RK, 0.95_RK, 1.05_RK, 1.5_RK]
    type(problem) :: p
    type(bb_list) :: l
    type(bb_block) :: blk(2)
    real(RK), allocatable :: W(:)
    real(RK) :: rmsd, c, v, b
    integer(IK) :: i, k
    call bb_block_init(blk(1), 2_IK, 3_IK)
    call bb_block_init(blk(2), 3_IK, 2_IK)
    call bb_list_init(l, 2_IK, blk)
    allocate (W(bb_list_memsize(l%q)))
    do i = 1, 5
      call make_problem(p, [3, 2], [2, 3])
      call solve(p)
      rmsd = rmsd_of(p, so_bb_upperbound(p%b%q, p%W))
      do k = 1, SIZE(ratio)
        c = ratio(k) * rmsd
        call solve(p, cutoff=c)
        call bb_list_setup(l%q, l%s, p%X, p%Y, W)
        call bb_list_run(l%q, l%s, W, cutoff=c)
        v = 0.5_RK * (c**2 * SIZE(p%X, 2) - so_bb_gtotal(p%b%q, p%W))
        ! bb_list may leave the lower bound smaller than the minimum at the end of the search
        b = W(bb_list_INDEX_TO_LOWERBOUND)
        if (bb_list_is_finished(l%q, l%s)) b = W(bb_list_INDEX_TO_UPPERBOUND)
        call u%assert_true((b >= v) .eqv. ratio(k) < RONE, 'decision of bb_list')
        call u%assert_true((so_bb_lowerbound(p%b%q, p%W, p%S) >= v) .eqv. ratio(k) < RONE, 'the same decision')
        if (ratio(k) < RONE) cycle
        call u%assert_true(so_bb_is_done(p%b%q, p%S) .and. bb_list_is_finished(l%q, l%s), 'both are finished')
      end do
    end do
    call bb_list_destroy(l)
    do k = 1, 2; call bb_block_destroy(blk(k)); end do
  end subroutine test_cutoff_bb_list

  !| Every set of starting points gives the same solution, and a wider set gives a better initial one.
  subroutine test_ao_start()
    type(problem) :: p
    real(RK) :: v_init(0:4), v
    integer(IK) :: i, k
    do i = 1, 5
      call make_problem(p, [7], [1])
      call solve(p)
      v = so_bb_upperbound(p%b%q, p%W)
      do k = 0, 4   ! 4 is not one of the sets
        call so_bb_setup(p%b%q, p%W, p%S, p%X, p%Y)
        call so_cuf_bb(p%b%q, p%W, p%S, max_iter=0_IK, ao_start=k)
        v_init(k) = so_bb_upperbound(p%b%q, p%W)
        call check_solution(p, 'initial solution')
        call so_cuf_bb(p%b%q, p%W, p%S)
        call u%assert_true(so_bb_is_exact(p%b%q, p%S), 'exact for every set')
        call u%assert_almost_equal(v, so_bb_upperbound(p%b%q, p%W), 'same value for every set', place=place)
      end do
      ! The small set is included in the larger ones
      call u%assert_true(v_init(SO_AO_START_SMALL) <= v_init(SO_AO_START_SINGLE), 'small set vs single')
      call u%assert_true(v_init(SO_AO_START_MEDIUM) <= v_init(SO_AO_START_SMALL), 'medium set vs small set')
      call u%assert_true(v_init(SO_AO_START_LARGE) <= v_init(SO_AO_START_SMALL), 'large set vs small set')
      call u%assert_true(v_init(4) == v_init(SO_AO_START_MEDIUM), 'default for the other values')
    end do
  end subroutine test_ao_start

  !| The upper bound of a region is not smaller than \( f \) at the rotations in the region.
  !
  !  The region contains the best rotation or a random one. The split matrices of the parent
  !  are those of the larger region, or random ones, for which the bound must also be valid.
  subroutine test_region_bound(nmol, napm, exact)
    integer(IK), intent(in) :: nmol(:)
    !! Number of the molecules of each kind.
    integer(IK), intent(in) :: napm(:)
    !! Number of the atoms per molecule of each kind.
    logical, intent(in) :: exact
    !! If true, the exact maxima of the terms are used.
    integer(IK), parameter :: MAX_DEPTH = 7_IK
    type(problem) :: p
    type(so_dfs_node) :: node
    real(RK) :: qt(SO_NQ), f, ub(3), scale, gap(2, MAX_DEPTH), K(SO_NK), val
    real(RK), allocatable :: T_par(:, :, :), T_rnd(:, :, :), T(:, :, :)
    integer(IK) :: trial, i, j, l, depth, ic, n, n_bound
    logical :: ok(3)
    n = SUM(nmol)
    allocate (T_par(SO_NK, n, 2), T_rnd(SO_NK, n, 2), T(SO_NK, n, 2))
    ok = .true.; gap = RZERO; n_bound = 0
    do trial = 1, 30
      call make_problem(p, nmol, napm)
      call solve(p)
      if (MODULO(trial, 2) == 0) then
        ! tr(R Q^T) = D for Q = R
        call so_kvec(TRANSPOSE(so_bb_rotation(p%b%q, p%W)), K)
        call so_max(K, val, qt)
        call u%assert_almost_equal(REAL(D, RK), val, 'rotation to the unit vector', place=place)
      else
        do i = 1, SO_NQ; qt(i) = rnd(); end do
      end if
      qt = qt / SQRT(SUM(qt**2))
      if (D == 3 .and. qt(1) < RZERO) qt = -qt
      f = value_at(p, qt)
      if (MODULO(trial, 2) == 0) then
        call u%assert_almost_equal(-so_bb_upperbound(p%b%q, p%W), f, 'best rotation', place=place)
      end if
      scale = so_bb_gtotal(p%b%q, p%W)
      node = so_dfs_root()
      T_par = RHUGE
      do depth = 1, MAX_DEPTH
        do ic = 1, SO_DFS_N_BRANCH
          if (.not. so_dfs_has_interior(so_dfs_child(node, ic))) cycle
          if (in_node(so_dfs_child(node, ic), qt)) exit
        end do
        if (ic > SO_DFS_N_BRANCH) exit   ! on a boundary within the rounding error
        node = so_dfs_child(node, ic)
        ! The targets are not attainable, so that all the iterations are done
        call so_bb_region_bound(p%b%q, p%W, node, f - 0.1_RK * scale, 0_IK, T_par, ub(1), T, exact)
        if (ub(1) > 0.5_RK * RHUGE) cycle
        call so_bb_region_bound(p%b%q, p%W, node, f - 0.1_RK * scale, 100_IK, T_par, ub(2), T, exact)
        T_par = T
        do l = 1, 2; do j = 1, n; do i = 1, SO_NK; T_rnd(i, j, l) = scale * rnd() / n; end do; end do; end do
        call so_bb_region_bound(p%b%q, p%W, node, f - 0.01_RK * scale, 100_IK, T_rnd, ub(3), T, exact)
        n_bound = n_bound + 1
        ok = ok .and. ub >= f - 64.0_RK * EPSILON(RONE) * scale
        gap(:, depth) = gap(:, depth) + (ub(1:2) - f) / scale
      end do
    end do
    print '(a,7es9.1)', '# mean of (ub - f) / G, without the iterations:', gap(1, :) / 30
    print '(a,7es9.1)', '# mean of (ub - f) / G, with the iterations   :', gap(2, :) / 30
    call u%assert_true(n_bound > 100_IK, 'bounds are available')
    call u%assert_true(ok(1), 'ub >= f, without the iterations')
    call u%assert_true(ok(2), 'ub >= f, with the iterations')
    call u%assert_true(ok(3), 'ub >= f, from random matrices')
    call u%assert_true(ALL(gap(2, :) <= gap(1, :)), 'not looser by the iterations')
    ! The gap is proportional to the size of the region, which is halved by each division. It is 1/16 in theory.
    ! In three dimensions, it decreases faster because the bounds at the shallow levels are loose
    call u%assert_true(gap(2, MAX_DEPTH) < MERGE(0.1_RK, 0.05_RK, D == 2) * gap(1, 3), 'ub converges to f')
  end subroutine test_region_bound

  !| Maximum of \( f \) over the permutations at a rotation, by enumeration.
  function value_at(p, qt) result(res)
    type(problem), intent(in) :: p
    !! Problem.
    real(RK), intent(in) :: qt(SO_NQ)
    !! Rotation, a unit vector.
    real(RK) :: res
    !! Value.
    real(RK) :: C(D, D)
    logical :: used(MAXVAL(p%nmol))
    C = RZERO; res = -HUGE(res); used = .false.
    call enumerate_at(p, qt, 1_IK, 1_IK, used, C, res)
  end function value_at

  !| Assign the molecule `i` of the kind `k` and the following ones, and update the maximum.
  recursive subroutine enumerate_at(p, qt, k, i, used, C, best)
    type(problem), intent(in) :: p
    !! Problem.
    real(RK), intent(in) :: qt(SO_NQ)
    !! Rotation, a unit vector.
    integer(IK), intent(in) :: k
    !! Kind.
    integer(IK), intent(in) :: i
    !! Molecule.
    logical, intent(inout) :: used(:)
    !! True for the positions of the kind that have been assigned.
    real(RK), intent(in) :: C(D, D)
    !! Sum of the cross-covariance matrices.
    real(RK), intent(inout) :: best
    !! Maximum.
    logical :: next(SIZE(used))
    real(RK) :: R(D, D)
    integer(IK) :: j
    if (k > p%nkind) then
      call so_rotation(qt, R)
      best = MAX(best, SUM(TRANSPOSE(R) * C))
      return
    end if
    if (i > p%nmol(k)) then
      next = .false.
      call enumerate_at(p, qt, k + 1_IK, 1_IK, next, C, best)
      return
    end if
    do j = 1, p%nmol(k)
      if (used(j)) cycle
      used(j) = .true.
      call enumerate_at(p, qt, k, i + 1_IK, used, C + xcov(p, k, i, j), best)
      used(j) = .false.
    end do
  end subroutine enumerate_at

  !| True if a rotation is in the region of a node.
  function in_node(node, qt) result(res)
    type(so_dfs_node), intent(in) :: node
    !! Node.
    real(RK), intent(in) :: qt(SO_NQ)
    !! Rotation, a unit vector. The scalar part of a quaternion must not be negative.
    logical :: res
    !! True if all the constraints are satisfied.
#ifdef USE_DIM2
    ! arc = (cos, sin) of both ends. The width is not larger than pi.
    res = node%arc(1) * qt(2) - node%arc(2) * qt(1) >= RZERO .and. &
          qt(1) * node%arc(4) - qt(2) * node%arc(3) >= RZERO
#else
    real(RK) :: h(4, 6), s
    call ang_to_S(node%ang, node%oct, h(:, 1), h(:, 2), h(:, 3), h(:, 4), h(:, 5), h(:, 6))
    s = SQRT(SUM(qt(2:4)**2))
    res = ALL(MATMUL(qt, h) >= RZERO) .and. ALL(node%oct * qt(2:4) >= RZERO) .and. &
          s >= node%rad(1) .and. s <= node%rad(3)
#endif
  end function in_node

  !| The solution does not depend on `ub_iter`, and the nodes are reduced by it.
  subroutine test_ub_iter(nmol, napm)
    integer(IK), intent(in) :: nmol(:)
    !! Number of the molecules of each kind.
    integer(IK), intent(in) :: napm(:)
    !! Number of the atoms per molecule of each kind.
    type(problem) :: p
    integer(IK), parameter :: iter(5) = [-1_IK, 0_IK, 1_IK, 30_IK, 200_IK]
    integer(IK) :: i, j, n_nodes(SIZE(iter)), n_default
    real(RK) :: v
    n_nodes = 0; n_default = 0
    do i = 1, 10
      call make_problem(p, nmol, napm)
      v = brute_force(p)
      do j = 1, SIZE(iter)
        call so_bb_setup(p%b%q, p%W, p%S, p%X, p%Y)
        call so_cuf_bb(p%b%q, p%W, p%S, ub_iter=iter(j))
        call u%assert_true(so_bb_is_exact(p%b%q, p%S), 'ub_iter, exact')
        call u%assert_almost_equal(v, -so_bb_upperbound(p%b%q, p%W), 'ub_iter, value', place=place)
        n_nodes(j) = n_nodes(j) + so_bb_n_nodes(p%b%q, p%S)
      end do
      call solve(p)
      n_default = n_default + so_bb_n_nodes(p%b%q, p%S)
    end do
    print '(a,*(i7))', '# nodes for ub_iter = -1, 0, 1, 30, 200, default:', n_nodes, n_default
    call u%assert_equal(n_nodes(2), n_nodes(1), 'negative ub_iter is the same as zero')
    call u%assert_equal(n_nodes(4), n_default, 'default')
    ! The nodes of these systems are too few to be halved in two dimensions
    call u%assert_true(MERGE(1, 2, D == 2) * n_nodes(4) < n_nodes(2), 'nodes are reduced')
    call u%assert_true(n_nodes(5) <= n_nodes(4), 'nodes are reduced by more iterations')
  end subroutine test_ub_iter

  !| Coordinates with which some or all of the cross-covariance matrices vanish.
  subroutine test_degenerate()
    type(problem) :: p
    call make_problem(p, [1], [1])
    call solve(p)
    call check_solution(p, 'one atom')
    call u%assert_almost_equal(RZERO, so_bb_upperbound(p%b%q, p%W), 'one atom', place=place)
    call u%assert_true(so_bb_is_exact(p%b%q, p%S), 'one atom, exact')

    call make_problem(p, [5], [3])
    p%X = RZERO; p%Y = RZERO
    call solve(p)
    call check_solution(p, 'all zero')
    call u%assert_almost_equal(RZERO, so_bb_upperbound(p%b%q, p%W), 'all zero', place=place)
    call u%assert_true(so_bb_is_exact(p%b%q, p%S), 'all zero, exact')

    call make_problem(p, [3], [1])   ! the second molecule is at the centroid
    p%X(:, 3) = -p%X(:, 1); p%X(:, 2) = RZERO
    p%Y(:, 3) = -p%Y(:, 1); p%Y(:, 2) = RZERO
    call solve(p)
    call check_solution(p, 'at the centroid')
    call u%assert_almost_equal(brute_force(p), -so_bb_upperbound(p%b%q, p%W), 'at the centroid', place=place)
  end subroutine test_degenerate

  !| The search is finished without any molecules.
  subroutine test_no_molecules()
    type(problem) :: p
    call make_problem(p, [0], [1])
    call solve(p)
    call u%assert_true(so_bb_is_exact(p%b%q, p%S), 'no molecules, exact')
    call u%assert_equal(0_IK, so_bb_n_nodes(p%b%q, p%S), 'no molecules, no nodes')
    call u%assert_almost_equal(RZERO, so_bb_upperbound(p%b%q, p%W), 'no molecules', place=place)
  end subroutine test_no_molecules

  !| A kind with 2 symmetry operations.
  subroutine test_symmetry()
    type(problem) :: p
    type(so_bb_mol_spec) :: spec(1)
    call make_problem(p, [2], [2])
    spec(1)%nmol = 2; spec(1)%napm = 2; spec(1)%nsym = 2
    allocate (spec(1)%sym(2, 1)); spec(1)%sym(:, 1) = [2, 1]
    call so_bb_init(p%b, 1_IK, spec)
    deallocate (p%W, p%S)
    allocate (p%W(so_bb_memsize(p%b%q)), p%S(so_bb_statsize(p%b%q)))
    call solve(p)
    call u%assert_true(so_bb_is_exact(p%b%q, p%S), 'nsym = 2, exact')
  end subroutine test_symmetry

end program test_so_bb
