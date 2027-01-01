!| Unit tests for `mod_so3_bb`.
!
!  See `mod_so3_bb` for the definition of \( f \) and the layout of the arrays `q`, `W` and `S`.
!
!  1. `so3_bb_init` makes the parameter block, and `so3_bb_destroy` deallocates it.
!  2. `so3_bb_setup` initializes the state, and `so3_bb_gtotal` returns \( G \).
!  3. The search agrees with the enumeration of all the permutations, for one to three kinds.
!  4. The search agrees with that over the permutations by `mod_bb_list`.
!  5. The search finds the permutation and the rotation that were applied to the reference.
!  6. The search is stopped by `max_iter`, and the best solution is taken over by the next search.
!  7. Degenerate coordinates do not break the search.
!  8. A problem with too many molecules is not searched.
!  9. A kind with symmetry operations is solved. The value is checked by `test_so3_bb_exact`.
!
!  Every solution is also checked by `check_solution`, i.e. the permutation and the rotation must
!  reproduce the best value.
!
program test_so3_bb
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_dimspec_functions, only: D
  use mod_constrained_rotation, only: build_K
  use mod_eigh4, only: eigh4
  use mod_so3_bb
  use mod_bb_list, only: bb_list, bb_list_init, bb_list_memsize, bb_list_setup, bb_list_run, &
                         bb_list_destroy, bb_list_INDEX_TO_UPPERBOUND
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

  !| A problem with its working arrays.
  type problem
    type(so3_bb) :: b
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

  call u%init('so3_bb: parameter block')
  call test_init()

  call u%init('so3_bb: setup')
  call test_setup()

  call u%init('so3_cuf_bb: vs brute-force')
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

  call u%init('so3_cuf_bb: vs bb_list')
  call test_bb_list('3x3', [3], [3], 5)
  call test_bb_list('6x2', [6], [2], 3)
  call test_bb_list('2x2+3x3', [2, 3], [2, 3], 5)

  call u%init('so3_cuf_bb: known permutation and rotation')
  call test_known_solution([4], [3])
  call test_known_solution([8], [2])
  call test_known_solution([5, 4], [1, 3])
  call test_known_solution([20], [1])

  call u%init('so3_cuf_bb: limit of the nodes')
  call test_max_iter()

  call u%init('so3_cuf_bb: degenerate coordinates')
  call test_degenerate()

  call u%init('so3_cuf_bb: unsupported problems')
  call test_unsupported()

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
    type(so3_bb_mol_spec) :: spec(SIZE(nmol))
    integer(IK) :: i, j, k, natm
    p%nkind = SIZE(nmol)
    p%nmol = nmol
    p%napm = napm
    do k = 1, p%nkind
      spec(k)%nmol = nmol(k); spec(k)%napm = napm(k)
    end do
    call so3_bb_init(p%b, p%nkind, spec)
    natm = SUM(nmol * napm)
    allocate (p%X(D, natm), p%Y(D, natm))
    allocate (p%W(so3_bb_memsize(p%b%q)), p%S(so3_bb_statsize(p%b%q)))
    do j = 1, natm
      do i = 1, D; p%X(i, j) = rnd(); p%Y(i, j) = rnd(); end do
    end do
  end subroutine make_problem

  !| Initialize the state and run the search.
  subroutine solve(p, max_iter)
    type(problem), intent(inout) :: p
    !! Problem.
    integer(IK), intent(in), optional :: max_iter
    !! Maximum number of the nodes.
    call so3_bb_setup(p%b%q, p%W, p%S, p%X, p%Y)
    call so3_cuf_bb(p%b%q, p%W, p%S, max_iter=max_iter)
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
    real(RK) :: res(3, 3)
    !! Cross-covariance matrix.
    real(RK) :: cx(3), cy(3), xt(3), yt(3)
    integer(IK) :: a, b, t, n0
    cx = SUM(p%X, 2) / SIZE(p%X, 2)
    cy = SUM(p%Y, 2) / SIZE(p%Y, 2)
    n0 = SUM(p%nmol(:k - 1) * p%napm(:k - 1))
    res = RZERO
    do t = 1, p%napm(k)
      xt = p%X(:, n0 + p%napm(k) * (i - 1) + t) - cx
      yt = p%Y(:, n0 + p%napm(k) * (j - 1) + t) - cy
      do b = 1, 3
        do a = 1, 3; res(a, b) = res(a, b) + yt(a) * xt(b); end do
      end do
    end do
  end function xcov

  !| \( G \) computed from the coordinates.
  function gtotal(p) result(res)
    type(problem), intent(in) :: p
    !! Problem.
    real(RK) :: res
    !! \( G \).
    real(RK) :: cx(3), cy(3)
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
    !! Maximum of the largest eigenvalue of \( K \).
    logical :: used(MAXVAL(p%nmol), p%nkind)
    real(RK) :: C0(3, 3)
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
    real(RK), intent(in) :: C(3, 3)
    !! Sum of the cross-covariance matrices of the assigned molecules.
    real(RK), intent(inout) :: best
    !! Maximum of the largest eigenvalue.
    real(RK) :: K10(10), lam(4), V(4, 4), We(40)
    integer(IK) :: j
    if (k > p%nkind) then
      call build_K(C, K10)
      call eigh4(K10, lam, V, We)
      best = MAX(best, lam(4))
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
    real(RK) :: R(3, 3), RRt(3, 3), C(3, 3), f, det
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

    R = so3_bb_rotation(p%b%q, p%W)
    RRt = MATMUL(R, TRANSPOSE(R))
    do a = 1, 3; RRt(a, a) = RRt(a, a) - RONE; end do
    det = R(1, 1) * (R(2, 2) * R(3, 3) - R(3, 2) * R(2, 3)) &
        - R(1, 2) * (R(2, 1) * R(3, 3) - R(3, 1) * R(2, 3)) &
        + R(1, 3) * (R(2, 1) * R(3, 2) - R(3, 1) * R(2, 2))
    call u%assert_almost_equal(RZERO, MAXVAL(ABS(RRt)), msg//' orthogonal', place=place)
    call u%assert_almost_equal(RONE, det, msg//' det(R) = 1', place=place)

    f = RZERO
    n0 = 0
    do k = 1, p%nkind
      do i = 1, p%nmol(k)
        C = xcov(p, k, i, p%S(n0 + i))
        C = MATMUL(R, C)
        f = f + C(1, 1) + C(2, 2) + C(3, 3)
      end do
      n0 = n0 + p%nmol(k)
    end do
    call u%assert_almost_equal(-so3_bb_upperbound(p%b%q, p%W), f, msg//' value of the solution', place=place)
  end subroutine check_solution

  !---------------------------------------------------------------------
  ! Parameter block and state
  !---------------------------------------------------------------------

  !| Two kinds, the second of which has 2 symmetry operations.
  subroutine test_init()
    type(so3_bb) :: b
    type(so3_bb_mol_spec) :: spec(2)
    spec(1)%nmol = 5; spec(1)%napm = 3
    spec(2)%nmol = 2; spec(2)%napm = 4; spec(2)%nsym = 2
    allocate (spec(2)%sym(4, 1))
    spec(2)%sym(:, 1) = [4, 3, 2, 1]

    call so3_bb_init(b, 2_IK, spec)
    call u%assert_true(ALLOCATED(b%q), 'q allocated')
    call u%assert_equal(13_IK, SIZE(b%q, kind=IK), 'size of q')
    call u%assert_true(ALL(b%q == [2, 7, 23, 5, 3, 1, 2, 4, 2, 4, 3, 2, 1]), 'contents of q')
    ! 1 + 5 * 5 * (1 + 9) + 2 * 2 * (1 + 9 * 2) + 4
    call u%assert_equal(331_IK, so3_bb_memsize(b%q), 'memsize')
    ! 7 + 3
    call u%assert_equal(10_IK, so3_bb_statsize(b%q), 'statsize')

    ! The previous block is discarded
    call so3_bb_init(b, 1_IK, spec(1:1))
    call u%assert_true(ALL(b%q == [1, 5, 15, 5, 3, 1]), 'initialized again')

    call so3_bb_destroy(b)
    call u%assert_false(ALLOCATED(b%q), 'q deallocated')
    call so3_bb_destroy(b)
    call u%assert_false(ALLOCATED(b%q), 'destroy is repeatable')
  end subroutine test_init

  !| State before the search, and the ranges of `W` and `S` accessed by the module.
  subroutine test_setup()
    type(problem) :: p
    real(RK), allocatable :: W(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: nw, ns
    call make_problem(p, [3, 2], [1, 2])
    nw = SIZE(p%W); ns = SIZE(p%S)
    allocate (W(nw + 1), S(ns + 1))
    W = -99.0_RK; S = -99_IK
    call so3_bb_setup(p%b%q, W, S, p%X, p%Y)
    call u%assert_almost_equal(RZERO, so3_bb_upperbound(p%b%q, W), 'best value', place=place)
    call u%assert_almost_equal(gtotal(p), so3_bb_gtotal(p%b%q, W), 'G', place=place)
    call u%assert_true(ALL(S(1:5) == [1, 2, 3, 1, 2]), 'identity permutation')
    call u%assert_almost_equal(RZERO, MAXVAL(ABS(so3_bb_rotation(p%b%q, W) &
      - RESHAPE([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3]))), 'identity rotation', place=place)
    call u%assert_equal(0_IK, so3_bb_n_nodes(p%b%q, S), 'no nodes')
    call u%assert_false(so3_bb_is_done(p%b%q, S), 'not done')
    call u%assert_false(so3_bb_is_exact(p%b%q, S), 'not exact')
    call so3_cuf_bb(p%b%q, W, S)
    call u%assert_true(so3_bb_is_done(p%b%q, S), 'done')
    call u%assert_true(so3_bb_n_nodes(p%b%q, S) > 0_IK, 'number of the nodes')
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
      call u%assert_almost_equal(brute_force(p), -so3_bb_upperbound(p%b%q, p%W), tag//' brute force', place=place)
      call u%assert_true(so3_bb_is_done(p%b%q, p%S), tag//' done')
      call u%assert_true(so3_bb_is_exact(p%b%q, p%S), tag//' exact')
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
      call u%assert_almost_equal(W(bb_list_INDEX_TO_UPPERBOUND), so3_bb_upperbound(p%b%q, p%W), &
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
    real(RK) :: R(3, 3)
    integer(IK) :: i, k, n0, m0, na
    call make_problem(p, nmol, napm)
    ! A rotation matrix whose elements are finite decimals
    R = RESHAPE([RZERO, RZERO, RONE, -0.28_RK, -0.96_RK, RZERO, 0.96_RK, -0.28_RK, RZERO], [3, 3])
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
    call u%assert_almost_equal(RONE, -2.0_RK * so3_bb_upperbound(p%b%q, p%W) / so3_bb_gtotal(p%b%q, p%W), &
                               'f = G / 2', place=place)
    do k = 1, p%nkind
      call u%assert_true(ALL(p%S(m0 + 1:m0 + nmol(k)) == [(nmol(k) - i + 1_IK, i=1, nmol(k))]), 'permutation')
      m0 = m0 + nmol(k)
    end do
    call u%assert_almost_equal(RZERO, MAXVAL(ABS(so3_bb_rotation(p%b%q, p%W) - R)), 'rotation', place=place)
    call check_solution(p, 'known')
  end subroutine test_known_solution

  !---------------------------------------------------------------------
  ! State of the search
  !---------------------------------------------------------------------

  !| Search with the limit of the nodes, followed by that without it.
  subroutine test_max_iter()
    type(problem) :: p, r
    real(RK) :: v0
    integer :: i
    do i = 1, 5
      call make_problem(p, [5], [2])
      r = p
      call solve(r)
      call u%assert_true(so3_bb_n_nodes(r%b%q, r%S) > 3_IK, 'more nodes than the limit')

      call solve(p, max_iter=3_IK)
      call u%assert_equal(3_IK, so3_bb_n_nodes(p%b%q, p%S), 'nodes = limit')
      call u%assert_false(so3_bb_is_done(p%b%q, p%S), 'stopped')
      call u%assert_false(so3_bb_is_exact(p%b%q, p%S), 'stopped, not exact')
      call check_solution(p, 'stopped')

      v0 = so3_bb_upperbound(p%b%q, p%W)
      call so3_cuf_bb(p%b%q, p%W, p%S)
      call u%assert_true(so3_bb_is_done(p%b%q, p%S), 'searched again')
      call u%assert_true(so3_bb_upperbound(p%b%q, p%W) <= v0, 'not worse than before')
      call u%assert_almost_equal(so3_bb_upperbound(r%b%q, r%W), so3_bb_upperbound(p%b%q, p%W), &
                                 'same as the search without the limit', place=place)
      call check_solution(p, 'searched again')

      ! The solution on entry is kept although no better one is found
      call so3_cuf_bb(p%b%q, p%W, p%S, max_iter=0_IK)
      call u%assert_equal(0_IK, so3_bb_n_nodes(p%b%q, p%S), 'max_iter = 0')
      call check_solution(p, 'max_iter = 0')
    end do
  end subroutine test_max_iter

  !| Coordinates with which some or all of the cross-covariance matrices vanish.
  subroutine test_degenerate()
    type(problem) :: p
    call make_problem(p, [1], [1])
    call solve(p)
    call check_solution(p, 'one atom')
    call u%assert_almost_equal(RZERO, so3_bb_upperbound(p%b%q, p%W), 'one atom', place=place)
    call u%assert_true(so3_bb_is_exact(p%b%q, p%S), 'one atom, exact')

    call make_problem(p, [5], [3])
    p%X = RZERO; p%Y = RZERO
    call solve(p)
    call check_solution(p, 'all zero')
    call u%assert_almost_equal(RZERO, so3_bb_upperbound(p%b%q, p%W), 'all zero', place=place)
    call u%assert_true(so3_bb_is_exact(p%b%q, p%S), 'all zero, exact')

    call make_problem(p, [3], [1])   ! the second molecule is at the centroid
    p%X(:, 3) = -p%X(:, 1); p%X(:, 2) = RZERO
    p%Y(:, 3) = -p%Y(:, 1); p%Y(:, 2) = RZERO
    call solve(p)
    call check_solution(p, 'at the centroid')
    call u%assert_almost_equal(brute_force(p), -so3_bb_upperbound(p%b%q, p%W), 'at the centroid', place=place)
  end subroutine test_degenerate

  !| Too many molecules, and a kind with 2 symmetry operations.
  subroutine test_unsupported()
    type(problem) :: p
    type(so3_bb_mol_spec) :: spec(1)
    call make_problem(p, [21], [1])
    call solve(p)
    call u%assert_false(so3_bb_is_done(p%b%q, p%S), '21 molecules, not done')
    call u%assert_false(so3_bb_is_exact(p%b%q, p%S), '21 molecules, not exact')
    call u%assert_almost_equal(RZERO, so3_bb_upperbound(p%b%q, p%W), '21 molecules, not searched', place=place)

    call make_problem(p, [2], [2])
    spec(1)%nmol = 2; spec(1)%napm = 2; spec(1)%nsym = 2
    allocate (spec(1)%sym(2, 1)); spec(1)%sym(:, 1) = [2, 1]
    call so3_bb_init(p%b, 1_IK, spec)
    deallocate (p%W, p%S)
    allocate (p%W(so3_bb_memsize(p%b%q)), p%S(so3_bb_statsize(p%b%q)))
    call solve(p)
    call u%assert_true(so3_bb_is_exact(p%b%q, p%S), 'nsym = 2, exact')
  end subroutine test_unsupported

end program test_so3_bb
