!| Acceptance test 1 of `so_cuf_bb`: the solution is exact for any composition and any structure.
!
!### Requirement
!
!  `so_cuf_bb` returns the global optimum with the proof, without any limit of the depth, for the systems of
!  one or more kinds of molecules with or without intramolecular symmetry.
!
!### Grid
!
!  A system is \( (n_k, M_k, S_k), k = 1, \dots, K \), where \( n_k \) is the number of the atoms per molecule,
!  \( M_k \) is that of the molecules and \( S_k \) is that of the symmetry operations.
!
!  - \( K = 1 \): \( (n, S) \in \{(1,1), (2,1), (2,2), (3,1), (3,2), (3,3), (3,6)\} \) and
!    \( M = 1, \dots, 6 \).
!  - \( K = 2 \): all the pairs of \( (n, S) \in \{(1,1), (2,2), (3,3)\} \) and \( M_k = 1, 2, 3 \).
!  - \( K = 3 \): \( (n, S) = (1,1), (2,2), (3,3) \) and \( M_k = 1, 2 \).
!
!  The systems with more than `MAX_SIZE` combinations are skipped, because the reference is the enumeration.
!  Each system is tested with `N_RANDOM` random structures and one structure for each of the degenerate shapes
!  in `make_problem`.
!
!### Conditions
!
!  For every problem,
!
!  1. the value agrees with the enumeration within `VALUE_TOL`,
!  2. the permutation and the rotation reproduce the value,
!  3. `so_bb_is_exact` is true. A correct value without the proof is a failure, and
!  4. the same answer is obtained if the search is stopped and restarted repeatedly with all the conditions
!     (`solve_with_stops`). The value, the rotation, the permutation and the number of the nodes are identical,
!     the solution at every stop is valid, and the lower bound at every stop is not larger than the minimum.
!
!  The enumeration itself is also compared with `mod_bb_list`, which searches over the permutations.
program test_so_bb_exact
  use mod_params, only: IK, RK, R8, RONE
  use mod_bb_block, only: bb_block, bb_block_init, bb_block_destroy
  use mod_bb_list, only: bb_list, bb_list_init, bb_list_memsize, bb_list_setup, bb_list_run, &
                         bb_list_destroy, bb_list_INDEX_TO_UPPERBOUND
  use mod_so_bb_testutil
  use mod_unittest
  implicit none
  integer, parameter :: N_RANDOM = 5
  !! Number of the random structures for each system.
  real(KIND(0.0D0)), parameter :: MAX_SIZE = 5.0D4
  !! Maximum number of the combinations to be enumerated.
  integer(IK), parameter :: NODE_CAP = 100000_IK
  !! Limit of the nodes for terminating a failed test.
  integer(IK), parameter :: TYPES(2, 7) = RESHAPE([1, 1, 2, 1, 2, 2, 3, 1, 3, 2, 3, 3, 3, 6], [2, 7])
  !! \( (n, S) \) for \( K = 1 \).
  integer(IK), parameter :: T3(2, 3) = RESHAPE([1, 1, 2, 2, 3, 3], [2, 3])
  !! \( (n, S) \) for \( K = 2, 3 \).

  type(unittest) :: u
  integer :: tally(5, 0:N_SHAPE) = 0
  !! Numbers of the problems, wrong values, invalid solutions, those without the proof and those changed by
  !! the stops, for each shape.
  integer :: n_stop(N_COND) = 0
  !! Number of the searches stopped by each condition.
  integer(IK) :: i, j, a, b, c
  integer :: n_system = 0, n_ref = 0, s

  call u%init('so_cuf_bb: exactness')
  print '(2a)', '# n,M,S of each kind                   random: wrong invalid unproved changed | ', &
    'degenerate: same | max nodes'
  do i = 1, SIZE(TYPES, 2)
    do a = 1, 6
      call test_system([a], TYPES(1:1, i), TYPES(2:2, i))
    end do
  end do
  do i = 1, 3
    do j = i, 3
      do a = 1, 3
        do b = 1, 3
          call test_system([a, b], [T3(1, i), T3(1, j)], [T3(2, i), T3(2, j)])
        end do
      end do
    end do
  end do
  do a = 1, 2
    do b = 1, 2
      do c = 1, 2
        call test_system([a, b, c], T3(1, :), T3(2, :))
      end do
    end do
  end do

  print '(a)', '# shape       problems   wrong  invalid unproved  changed'
  do s = 0, N_SHAPE
    print '(a,a10,5i9)', '# ', SHAPE_NAME(s), tally(:, s)
  end do
  call u%init('so_bb_restart: conditions')
  do s = 1, N_COND
    print '(a,a16,a,i8)', '# stopped by ', COND_NAME(s), ':', n_stop(s)
    call u%assert_true(n_stop(s) > 0, 'stopped by '//TRIM(COND_NAME(s)))
  end do
  call u%init('reference of the exactness test')
  call u%assert_true(n_ref > 0, 'enumeration is compared with bb_list')
  call u%finish_and_terminate(passing_score=1.0_R8)

contains

  !| All the structures of a system.
  subroutine test_system(nmol, napm, nsym)
    integer(IK), intent(in) :: nmol(:)
    !! Number of the molecules of each kind.
    integer(IK), intent(in) :: napm(:)
    !! Number of the atoms per molecule of each kind.
    integer(IK), intent(in) :: nsym(:)
    !! Number of the symmetry operations of each kind.
    type(problem) :: p
    type(result_t) :: r, r_stop
    real(RK) :: f, lower
    logical :: same
    integer :: t, shp, ic, cnt(4, 2)
    integer(IK) :: k, mx
    character(36) :: tag
    if (brute_force_size(nmol, nsym) > MAX_SIZE) return
    n_system = n_system + 1
    write (tag, '(9(i0,:,","))') (napm(k), nmol(k), nsym(k), k=1, SIZE(nmol, kind=IK))
    cnt = 0
    mx = 0
    do t = 1, N_RANDOM + N_SHAPE
      shp = MAX(0, t - N_RANDOM)
      call set_seed(100 * n_system + t)
      call make_problem(p, nmol, napm, nsym, shp)
      f = brute_force(p)
      if (shp == 0 .and. t == 1) call check_reference(p, f, TRIM(tag))
      r = solve(p, NODE_CAP)
      ic = MERGE(1, 2, shp == 0)
      tally(1, shp) = tally(1, shp) + 1
      if (.not. ABS(r%f - f) <= VALUE_TOL * MAX(p%G, RONE)) call add(1, ic, shp, cnt)
      if (.not. r%valid) call add(2, ic, shp, cnt)
      if (.not. r%exact) call add(3, ic, shp, cnt)
      call solve_with_stops(p, NODE_CAP, MODULO(t, N_COND) + 1, r_stop, lower, same, n_stop)
      same = same .and. r_stop%exact .and. r_stop%f == r%f .and. ALL(r_stop%R == r%R) .and. ALL(r_stop%S == r%S)
      same = same .and. lower <= -f + VALUE_TOL * MAX(p%G, RONE)
      if (.not. same) call add(4, ic, shp, cnt)
      mx = MAX(mx, r%n_nodes)
    end do
    print '(a,a36,2(3x,4i8),i12)', '# ', tag, cnt, mx
    call u%assert_true(ALL(cnt(:, 1) == 0), TRIM(tag)//' random')
    call u%assert_true(ALL(cnt(:, 2) == 0), TRIM(tag)//' degenerate')
  end subroutine test_system

  !| Count a failure.
  subroutine add(i, ic, shp, cnt)
    integer, intent(in) :: i, ic, shp
    !! Condition, class of the structure and the shape.
    integer, intent(inout) :: cnt(4, 2)
    !! Counts of the system.
    cnt(i, ic) = cnt(i, ic) + 1
    tally(i + 1, shp) = tally(i + 1, shp) + 1
  end subroutine add

  !| Compare the enumeration with `mod_bb_list`.
  subroutine check_reference(p, f, tag)
    type(problem), intent(in) :: p
    !! Problem.
    real(RK), intent(in) :: f
    !! Result of the enumeration.
    character(*), intent(in) :: tag
    !! Name of the system.
    type(bb_list) :: l
    type(bb_block) :: blk(p%nkind)
    real(RK), allocatable :: W(:)
    integer(IK) :: k
    do k = 1, p%nkind
      if (p%nsym(k) > 1) then
        call bb_block_init(blk(k), p%napm(k), p%nmol(k), sym=symmetry_table(p%napm(k), p%nsym(k)))
      else
        call bb_block_init(blk(k), p%napm(k), p%nmol(k))
      end if
    end do
    call bb_list_init(l, SIZE(blk), blk)
    allocate (W(bb_list_memsize(l%q)))
    call bb_list_setup(l%q, l%s, p%X, p%Y, W)
    call bb_list_run(l%q, l%s, W)
    n_ref = n_ref + 1
    call u%assert_true(ABS(W(bb_list_INDEX_TO_UPPERBOUND) + f) <= 10 * VALUE_TOL * MAX(p%G, RONE), &
                       tag//' reference vs bb_list')
    call bb_list_destroy(l)
    do k = 1, p%nkind; call bb_block_destroy(blk(k)); end do
  end subroutine check_reference

end program test_so_bb_exact
