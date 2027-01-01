!| Tests of the methods of the search of `mod_mobbrmsd`.
!
!  Every problem is solved by all of `mobbrmsd_METHOD_*`, and the results are compared through the procedures of
!  `mod_mobbrmsd`. In the general dimension, only `mobbrmsd_METHOD_PERMUTATION` is available,
!  and it is tested that the others are replaced by it.
program test_mobbrmsd_method
!$ use omp_lib
  use mod_dimspec_functions, only: D, setup_dimension
  use mod_params, only: R8, RK, IK, ONE => RONE, ZERO => RZERO
  use mod_mobbrmsd
  use mod_mobbrmsd_state
  use mod_mobbrmsd_mst
  use mod_mobbrmsd_batch_run
  use mod_testutil
  use mod_unittest
  implicit none
  integer(IK), parameter :: PERM = mobbrmsd_METHOD_PERMUTATION, ROT = mobbrmsd_METHOD_ROTATION, &
                            CUP = mobbrmsd_METHOD_CONSTRAINED_UPPER
#ifdef USE_REAL32
  real(RK), parameter :: TOL = 2.0E-4_RK
  !! Tolerance of the squared deviation relative to the auto-correlation, or one if it is smaller.
#else
  real(RK), parameter :: TOL = 1.0E-9_RK
  !! Tolerance of the squared deviation relative to the auto-correlation.
#endif
  integer(IK), parameter :: NO_SYM(0) = [integer(IK) ::]
  !! Table of the symmetry operations of a kind without them.
  integer(IK), parameter :: SWAP(4) = [3, 2, 1, 4]
  !! A table with an operation.
  integer(IK), parameter :: CYCLIC(8) = [2, 3, 1, 4, 3, 1, 2, 4]
  !! A table with the operations that are not their own inverses.
  integer(IK), parameter :: ONE_WAY(4) = [2, 3, 1, 4]
  !! A table without the inverse of the operation.
  integer :: n_cup
  !! Number of the problems for `mobbrmsd_METHOD_CONSTRAINED_UPPER`, which is slow in three dimensions.
  type(unittest) :: u

  call setup_dimension(4_IK)
  n_cup = MERGE(2, 10, D == 3)

  call u%init('method: selection')
  call test_selection()
  call u%init('method: a molecule')
  call test_solution([1], [1], [1], NO_SYM, 2)
  call test_solution([4], [1], [3], CYCLIC, 10)
  call u%init('method: molecules')
  call test_solution([1], [5], [1], NO_SYM, 10)
  call test_solution([4], [5], [1], NO_SYM, 10)
  call u%init('method: symmetry')
  call test_solution([4], [4], [2], SWAP, 10)
  call test_solution([4], [3], [3], CYCLIC, 10)
  call test_solution([4], [3], [2], ONE_WAY, 10)
  call u%init('method: kinds of molecules')
  call test_solution([5, 4], [1, 3], [1, 3], CYCLIC, 10)
  call test_solution([4, 2, 4], [2, 3, 2], [2, 1, 3], [SWAP, CYCLIC], 10)
  call u%init('method: stop and restart')
  call test_restart(4, MERGE(5, 6, D > 3), 2, SWAP)
  call u%init('method: constrained_depth')
  call test_depth(4, 5, 2, SWAP, MERGE(5, 10, D == 3))
  call u%init('method: batch run')
  call test_batch(4, 4, 2, SWAP, 5, 4)
  call u%init('method: min_span_tree')
  call test_mst(4, 4, 1, NO_SYM, 10)
#ifndef USE_DIMX
  call u%init('method: many molecules')
  call test_many(3, 40)
#endif
  call u%finish_and_terminate(passing_score=1.0_R8)

contains

  !| Input of the kinds of the molecules. `sym` has the tables of the kinds, one after another.
  function make_input(n, m, s, sym) result(res)
    integer(IK), intent(in) :: n(:), m(:), s(:), sym(:)
    !! Numbers of the atoms, the molecules, the symmetry operations, and the tables.
    type(mobbrmsd_input) :: res
    !! Input.
    integer(IK) :: k, j, l
    j = 0
    do k = 1, SIZE(n)
      l = n(k) * (s(k) - 1)
      call mobbrmsd_input_add_molecule(res, n(k), m(k), sym=RESHAPE(sym(j + 1:j + l), [n(k), s(k) - 1]))
      j = j + l
    end do
  end function make_input

  !| Method selected for the number of the molecules, which is given for two, three and the other dimensions.
  function used(m) result(res)
    integer(IK), intent(in) :: m(3)
    !! Numbers of the molecules.
    integer(IK) :: res
    !! Method.
    res = mobbrmsd_method(mobbrmsd(make_input([4_IK], [m(MIN(D, 4) - 1)], [1_IK], NO_SYM)))
  end function used

  !| The method is used if it is available, and the default is selected from the number of the molecules.
  subroutine test_selection()
    type(mobbrmsd_input) :: inp
    type(mobbrmsd) :: h, g
    integer(IK) :: rot_used, n_header
    rot_used = MERGE(PERM, ROT, D > 3)
    inp = make_input([4_IK], [3_IK], [2_IK], SWAP)
    h = mobbrmsd(inp)
    call u%assert_equal(PERM, mobbrmsd_method(h), 'default')
    h = mobbrmsd(inp, method=99_IK)
    call u%assert_equal(PERM, mobbrmsd_method(h), 'unknown value')
    call u%assert_equal(PERM, mobbrmsd_method(mobbrmsd(inp, method=mobbrmsd_METHOD_AUTO)), 'auto')
    ! Limits of the automatic selection
    call u%assert_equal(PERM, used([8_IK, 11_IK, 30_IK]), 'auto, a few molecules')
    call u%assert_equal(rot_used, used([9_IK, 12_IK, 30_IK]), 'auto, many molecules')
    h = mobbrmsd(inp, method=ROT)
    call u%assert_equal(rot_used, mobbrmsd_method(h), 'rotation')
    g = mobbrmsd(inp, method=CUP)
    call u%assert_equal(MERGE(PERM, CUP, D > 3), mobbrmsd_method(g), 'constrained_upper')
    call mobbrmsd_init(g, inp, method=ROT)
    call u%assert_true(SIZE(mobbrmsd_dump(g)) == SIZE(mobbrmsd_dump(h)), 'init and constructor')
    call mobbrmsd_attributes(h, n_header=n_header)
    call u%assert_equal(SIZE(mobbrmsd_dump(h), KIND=IK), n_header, 'size of the header')
    call mobbrmsd_load(g, mobbrmsd_dump(h))
    call u%assert_true(ALL(mobbrmsd_dump(g) == mobbrmsd_dump(h)), 'dump and load')
    call mobbrmsd_init(g, inp)
    call u%assert_equal(PERM, mobbrmsd_method(g), 'initialized again')
  end subroutine test_selection

  !| All the methods give the same minimum, and the solution has the value.
  subroutine test_solution(n, m, s, sym, n_test)
    integer(IK), intent(in) :: n(:), m(:), s(:), sym(:)
    !! See `make_input`.
    integer, intent(in) :: n_test
    !! Number of the problems.
    type(mobbrmsd_input) :: inp
    type(mobbrmsd) :: h(3)
    type(mobbrmsd_state) :: st, st2
    real(RK), allocatable :: X(:, :), Y(:, :), Z(:, :), W(:)
    real(RK) :: R(D, D), sd(3), err(6), g, a
    integer(IK), allocatable :: IX(:), IX0(:)
    integer(IK) :: na, i, j, t, k
    logical :: ok, com
    inp = make_input(n, m, s, sym)
    h(1) = mobbrmsd(inp, method=PERM); h(2) = mobbrmsd(inp, method=ROT); h(3) = mobbrmsd(inp, method=CUP)
    na = SUM(n * m)
    call u%assert_equal(na, mobbrmsd_n_atoms(h(2)), 'atoms')
    call u%assert_equal(SIZE(n, KIND=IK), mobbrmsd_n_block(h(2)), 'blocks')
    call u%assert_true(ABS(mobbrmsd_log_n_nodes(h(1)) - mobbrmsd_log_n_nodes(h(2))) < 1.0E-4_RK, 'log_n_nodes')
    allocate (X(D, na), Y(D, na), Z(D, na), IX(na), IX0(na))
    err = ZERO; ok = .true.
    do t = 1, n_test
      X = sample(na); Y = sample(na)
      ! Near the solution, and far from the origin
      a = ONE / t
      Y = a * Y + (ONE - a) * X
      com = MODULO(t, 2) == 0
      if (com) X = X + 1.0_RK
      do i = 1, 3
        sd(i) = sd(1)
        if (mobbrmsd_method(h(i)) == CUP .and. t > n_cup) cycle
        if (ALLOCATED(W)) deallocate (W)
        allocate (W(mobbrmsd_memsize(h(i))))
        call mobbrmsd_run(h(i), st, X, Y, W, remove_com=com, get_rotation=.true.)
        g = MAX(ONE, mobbrmsd_state_autovariance(st))   ! zero for an atom
        sd(i) = mobbrmsd_state_squared_deviation(st) / g
        ok = ok .and. mobbrmsd_state_is_finished(st) .and. mobbrmsd_state_n_eval(st) >= 1
        ! The bounds of the finished search, which are used by mobbrmsd_min_span_tree.
        ! mod_bb_list may leave the lower bound smaller
        if (mobbrmsd_method(h(i)) /= PERM) err(5) = MAX(err(5), ABS(mobbrmsd_state_bbgap(st)) / g)
        ! Coordinates
        Z = Y
        if (com) Z = Z - SPREAD(SUM(Z, 2) / na, 2, na)
        call mobbrmsd_swap_and_rotation(h(i), st, Z)
        if (com) Z = Z + SPREAD(SUM(X, 2) / na, 2, na)
        err(1) = MAX(err(1), ABS(SUM((X - Z)**2) / g - sd(i)))
        call mobbrmsd_state_rotation_matrix(st, R)
        err(2) = MAX(err(2), MAXVAL(ABS(MATMUL(R, TRANSPOSE(R)) - eye())))
        ! Indices
        call mobbrmsd_swap_indices(h(i), st, IX)
        call mobbrmsd_swap_indices(h(i), st, IX0, base=0_IK)
        ok = ok .and. ALL(IX == IX0 + 1) .and. ALL([(COUNT(IX == j) == 1, j=1, na)])
        Z = Y
        call mobbrmsd_swap(h(i), st, Z)
        err(3) = MAX(err(3), MAXVAL(ABS(Z - Y(:, IX))))
        ! Without the work array
        call mobbrmsd_run(h(i), st2, X, Y, remove_com=com)
        err(6) = MAX(err(6), ABS(mobbrmsd_state_squared_deviation(st2) / g - sd(i)))
        k = mobbrmsd_state_n_eval(st2)
        ok = ok .and. k == mobbrmsd_state_n_eval(st)
      end do
      err(4) = MAX(err(4), MAXVAL(ABS(sd(2:3) - sd(1))))
    end do
    call u%assert_true(ok, 'finished, and the indices are valid')
    call u%assert_true(err(4) <= TOL, 'the same minimum')
    call u%assert_true(err(1) <= TOL, 'superposed coordinates')
    call u%assert_true(err(2) <= TOL, 'orthogonal')
    call u%assert_true(.not. err(3) > ZERO, 'swap and swap_indices')
    call u%assert_true(err(5) <= TOL, 'bounds are equal')
    call u%assert_true(err(6) <= TOL, 'without the work array')
  end subroutine test_solution

  !| A stopped search is resumed from the arrays, as the Python interface does.
  subroutine test_restart(n, m, s, sym)
    integer, intent(in) :: n, m, s
    integer(IK), intent(in) :: sym(:)
    type(mobbrmsd_input) :: inp
    type(mobbrmsd) :: h, g
    type(mobbrmsd_state) :: st, st2, st3
    real(RK), allocatable :: W(:)
    real(RK) :: X(D, n * m), Y(D, n * m), lb, ub, lb_old, rmsd
    integer(IK) :: i, t
    logical :: bounded, same, stopped
    inp = make_input([INT(n, IK)], [INT(m, IK)], [INT(s, IK)], sym)
    do t = PERM, CUP
      h = mobbrmsd(inp, method=t)
      if (ALLOCATED(W)) deallocate (W)
      allocate (W(mobbrmsd_memsize(h)))
      bounded = .true.; same = .true.; stopped = .false.
      do i = 1, MERGE(1, 10, t == CUP .and. D == 3)
        X = sample(INT(n * m, IK)); Y = sample(INT(n * m, IK))
        call mobbrmsd_run(h, st, X, Y, W)
        rmsd = mobbrmsd_state_rmsd(st)
        call mobbrmsd_run(h, st2, X, Y, W, maxeval=0_IK, get_rotation=.true.)
        lb_old = ZERO
        do
          lb = mobbrmsd_state_lowerbound_as_rmsd(st2)
          ub = mobbrmsd_state_upperbound_as_rmsd(st2)
          bounded = bounded .and. lb <= rmsd * (ONE + TOL) + TOL .and. ub >= rmsd * (ONE - TOL) - TOL
          bounded = bounded .and. lb >= lb_old - TOL
          lb_old = lb
          if (mobbrmsd_state_is_finished(st2)) exit
          stopped = .true.
          ! Only the arrays are kept
          call mobbrmsd_load(g, mobbrmsd_dump(h))
          call mobbrmsd_state_load(st3, mobbrmsd_state_dump(st2), &
                                   mobbrmsd_state_dump_real(st2), mobbrmsd_state_dump_rotation(st2))
          call mobbrmsd_restart(g, st3, W, maxeval=0_IK)
          call mobbrmsd_state_copy(st2, st3)
        end do
        same = same .and. ABS(mobbrmsd_state_rmsd(st2) - rmsd) <= TOL
        call mobbrmsd_swap_and_rotation(h, st2, Y)
        same = same .and. ABS(mobbrmsd_state_n_eval(st2) - mobbrmsd_state_n_eval(st)) <= 1
        ! Conditions in terms of the RMSD
        call mobbrmsd_run(h, st2, X, Y, W, cutoff=0.5_RK * rmsd)
        call mobbrmsd_run(h, st3, X, Y, W, cutoff=2.0_RK * rmsd)
        same = same .and. mobbrmsd_state_lowerbound_as_rmsd(st2) >= 0.5_RK * rmsd * (ONE - TOL)
        same = same .and. mobbrmsd_state_is_finished(st3)
        call mobbrmsd_run(h, st2, X, Y, W, difflim=0.1_RK)
        bounded = bounded .and. mobbrmsd_state_bbgap(st2) <= 0.05_RK * mobbrmsd_state_autovariance(st2)
      end do
      call u%assert_true(stopped, 'stopped')
      call u%assert_true(bounded, 'bounds')
      call u%assert_true(same, 'the same result')
    end do
  end subroutine test_restart

  !| The minimum does not depend on `constrained_depth`. The nodes are those of `mobbrmsd_METHOD_ROTATION` if it is
  !  zero, and those of the default if it is negative or large.
  subroutine test_depth(n, m, s, sym, n_test)
    integer, intent(in) :: n, m, s, n_test
    integer(IK), intent(in) :: sym(:)
    integer(IK), parameter :: DEPTH(6) = [0_IK, 1_IK, 2_IK, 3_IK, 1000_IK, -7_IK]
    type(mobbrmsd_input) :: inp
    type(mobbrmsd) :: h, g
    type(mobbrmsd_state) :: st
    real(RK) :: X(D, n * m), Y(D, n * m), sd, err
    integer(IK) :: i, t, n_eval(SIZE(DEPTH)), n_rot, n_cu, total(SIZE(DEPTH))
    logical :: same
    inp = make_input([INT(n, IK)], [INT(m, IK)], [INT(s, IK)], sym)
    call u%assert_equal(-1_IK, mobbrmsd_constrained_depth(mobbrmsd(inp, method=ROT, constrained_depth=3_IK)), 'ignored')
    call u%assert_equal(-1_IK, mobbrmsd_constrained_depth(mobbrmsd(inp, method=CUP)), 'default')
    h = mobbrmsd(inp, method=CUP, constrained_depth=-7_IK)
    call u%assert_equal(-1_IK, mobbrmsd_constrained_depth(h), 'negative')
    h = mobbrmsd(inp, method=CUP, constrained_depth=3_IK)
    call u%assert_equal(MERGE(-1_IK, 3_IK, D > 3), mobbrmsd_constrained_depth(h), 'given')
    call mobbrmsd_load(g, mobbrmsd_dump(h))
    call u%assert_equal(mobbrmsd_constrained_depth(h), mobbrmsd_constrained_depth(g), 'dump and load')
    err = ZERO; same = .true.; total = 0
    do t = 1, n_test
      X = sample(INT(n * m, IK)); Y = sample(INT(n * m, IK))
      call mobbrmsd_run(mobbrmsd(inp, method=ROT), st, X, Y)
      sd = mobbrmsd_state_squared_deviation(st)
      n_rot = mobbrmsd_state_n_eval(st)
      call mobbrmsd_run(mobbrmsd(inp, method=CUP), st, X, Y)
      n_cu = mobbrmsd_state_n_eval(st)
      do i = 1, SIZE(DEPTH)
        call mobbrmsd_run(mobbrmsd(inp, method=CUP, constrained_depth=DEPTH(i)), st, X, Y)
        err = MAX(err, ABS(mobbrmsd_state_squared_deviation(st) - sd) / mobbrmsd_state_autovariance(st))
        same = same .and. mobbrmsd_state_is_finished(st)
        n_eval(i) = mobbrmsd_state_n_eval(st)
      end do
      same = same .and. n_eval(1) == n_rot .and. ALL(n_eval(5:6) == n_cu)
      total = total + n_eval
    end do
    call u%assert_true(err <= TOL, 'the same minimum for any depth')
    call u%assert_true(same, 'the same nodes at the limits of the depth')
    print '(a,*(i8))', ' nodes for the depth 0, 1, 2, 3, 1000, -7:', total
    if (D == 3) call u%assert_true(total(5) < total(3) .and. total(3) < total(1), 'fewer nodes for the larger depth')
  end subroutine test_depth

  !| Parallel runs for the pairs of the structures.
  subroutine test_batch(n, m, s, sym, n_ref, n_tgt)
    integer, intent(in) :: n, m, s, n_ref, n_tgt
    integer(IK), intent(in) :: sym(:)
    type(mobbrmsd_input) :: inp
    type(mobbrmsd) :: h(2)
    type(mobbrmsd_state) :: st(n_ref * n_tgt, 2), tri(n_ref * (n_ref - 1) / 2, 2)
    real(RK), allocatable :: W(:)
    real(RK) :: X(D, n * m, n_ref), Y(D, n * m, n_tgt)
    integer(IK) :: i, nt
    inp = make_input([INT(n, IK)], [INT(m, IK)], [INT(s, IK)], sym)
    h(1) = mobbrmsd(inp, method=PERM); h(2) = mobbrmsd(inp, method=ROT)
    do i = 1, n_ref; X(:, :, i) = sample(INT(n * m, IK)); end do
    do i = 1, n_tgt; Y(:, :, i) = sample(INT(n * m, IK)); end do
    nt = 1
    !$ nt = omp_get_max_threads()
    do i = 1, 2
      if (ALLOCATED(W)) deallocate (W)
      allocate (W(mobbrmsd_memsize(h(i)) * nt))
      call mobbrmsd_batch_run(INT(n_ref, IK), INT(n_tgt, IK), h(i), st(:, i), X, Y, W)
      call mobbrmsd_batch_tri_run(INT(n_ref, IK), h(i), tri(:, i), X, W)
    end do
    call u%assert_true(MAXVAL(ABS(mobbrmsd_state_rmsd(st(:, 1)) - mobbrmsd_state_rmsd(st(:, 2)))) <= TOL, 'batch')
    call u%assert_true(MAXVAL(ABS(mobbrmsd_state_rmsd(tri(:, 1)) - mobbrmsd_state_rmsd(tri(:, 2)))) <= TOL, 'tri')
    call u%assert_true(mobbrmsd_state_log_sum_n_eval(SIZE(st, 1, IK), st(:, 2)) >= ZERO, 'log_sum_n_eval')
  end subroutine test_batch

  !| Minimum spanning tree.
  subroutine test_mst(n, m, s, sym, n_target)
    integer, intent(in) :: n, m, s, n_target
    integer(IK), intent(in) :: sym(:)
    type(mobbrmsd_input) :: inp
    type(mobbrmsd) :: h(2)
    real(RK) :: X(D, n * m, n_target), weights(n_target - 1, 2), log_n_eval
    integer(IK) :: edges(2, n_target - 1, 2), i, t, n_work
    logical :: same
    inp = make_input([INT(n, IK)], [INT(m, IK)], [INT(s, IK)], sym)
    h(1) = mobbrmsd(inp, method=PERM); h(2) = mobbrmsd(inp, method=ROT)
    same = .true.
    do t = 1, 6
      n_work = MERGE(0, 2 * n_target, MODULO(t, 2) == 0)
      do i = 1, n_target; X(:, :, i) = sample(INT(n * m, IK)); end do
      do i = 1, 2
        call mobbrmsd_min_span_tree(INT(n_target, IK), h(i), X, n_work=n_work, &
                                    edges=edges(:, :, i), weights=weights(:, i), log_n_eval=log_n_eval)
      end do
      same = same .and. ABS(SUM(weights(:, 1)) - SUM(weights(:, 2))) <= TOL * n_target
      do i = 1, n_target - 1
        same = same .and. ANY(ALL(edges(:, :, 2) == SPREAD(edges(:, i, 1), 2, n_target - 1), 1))
      end do
    end do
    call u%assert_true(same, 'the same tree')
  end subroutine test_mst

#ifndef USE_DIMX
  !| The permutations of many molecules can not be enumerated.
  subroutine test_many(n, m)
    integer, intent(in) :: n, m
    type(mobbrmsd) :: h
    type(mobbrmsd_state) :: st
    real(RK) :: X(D, n * m), Y(D, n * m), a
    integer(IK) :: i, t
    logical :: ok
    h = mobbrmsd(make_input([INT(n, IK)], [INT(m, IK)], [1_IK], NO_SYM), method=ROT)
    ok = .true.
    do i = 1, 3
      X = sample(INT(n * m, IK))
      ! Rotated in the plane of the first two axes, and the molecules are in the reverse order
      a = REAL(i, RK)
      Y = X(:, [(n * (m - 1 - t / n) + MODULO(t, n) + 1, t=0, n * m - 1)])
      Y(1:2, :) = MATMUL(RESHAPE([COS(a), SIN(a), -SIN(a), COS(a)], [2, 2]), Y(1:2, :))
      call mobbrmsd_run(h, st, X, Y)
      ok = ok .and. mobbrmsd_state_is_finished(st)
      ok = ok .and. mobbrmsd_state_squared_deviation(st) <= TOL * mobbrmsd_state_autovariance(st)
    end do
    call u%assert_true(ok, 'superposable structures')
  end subroutine test_many
#endif

end program test_mobbrmsd_method
