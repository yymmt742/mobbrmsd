!| Unit tests for `so3_bb_step` and `so3_bb_is_done`.
!
!  A search stopped by `max_iter` is continued by `so3_bb_step`. The molecules have one atom, and the
!  coordinates are random. The tests are compiled if `USE_DIM3` is defined.
!
!  1. `so3_bb_is_done` is true after a search without `max_iter`.
!  2. The best value of the search divided into steps agrees with that of the search at once.
!  3. `so3_bb_is_done` becomes true by calling `so3_bb_step` repeatedly.
!  4. The number of the nodes does not decrease by calling `so3_bb_step`.
!
!@warning
!    These tests do not check `so3_bb_step` at present. They start the search by `so3_bb_run_iso`, which
!    does not use the stack in `S`. Since `so3_bb_is_done` is true from the beginning, `so3_bb_step` is
!    never called. `so3_bb_run` should be used to check it.
!@endwarning
!
program test_so3_bb_step_3ddp
  use mod_params, only: IK, RK, RZERO
  use mod_dimspec_functions, only: D
  use mod_so3_bb
  use mod_unittest
  implicit none
  type(unittest) :: u
  !! Test manager.
#ifdef USE_REAL32
  integer, parameter :: place = 3
  !! Number of the decimal places to be compared.
#else
  integer, parameter :: place = 7
  !! Number of the decimal places to be compared.
#endif

#ifdef USE_DIM3
  call u%init('so3_bb_step: is_done=T after run_iso with no max_iter (nmol=4)')
  call test_full_run_is_done(4_IK)

  call u%init('so3_bb_step: step-wise == single-call (nmol=3)')
  call test_stepwise_matches_single(3_IK)

  call u%init('so3_bb_step: step-wise == single-call (nmol=4)')
  call test_stepwise_matches_single(4_IK)

  call u%init('so3_bb_step: step-wise == single-call (nmol=5)')
  call test_stepwise_matches_single(5_IK)

  call u%init('so3_bb_step: is_done false then true (nmol=5, max_iter=1)')
  call test_partial_then_done(5_IK, 1_IK)

  call u%init('so3_bb_step: n_nodes cumulates correctly (nmol=4)')
  call test_n_nodes_cumulates(4_IK)
#endif /* USE_DIM3 */

  call u%finish_and_terminate()

contains

#ifdef USE_DIM3

  !| Random coordinates, uniformly distributed between -2 and 2.
  subroutine random_coords(natm, X, Y)
    integer(IK), intent(in) :: natm
    !! Number of the atoms.
    real(RK),    intent(out) :: X(*)
    !! Reference coordinates.
    real(RK),    intent(out) :: Y(*)
    !! Target coordinates.
    call random_number(X(1:3*natm))
    call random_number(Y(1:3*natm))
    X(1:3*natm) = X(1:3*natm) * 4.0_RK - 2.0_RK
    Y(1:3*natm) = Y(1:3*natm) * 4.0_RK - 2.0_RK
  end subroutine random_coords

  !| Completion of the search without `max_iter`.
  subroutine test_full_run_is_done(nmol)
    integer(IK), intent(in) :: nmol
    !! Number of the molecules.
    type(so3_bb)             :: b
    type(so3_bb_mol_spec)    :: spec(1)
    real(RK),    allocatable :: W(:), X(:), Y(:)
    integer(IK), allocatable :: S(:)

    spec(1)%nmol = nmol; spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b, 1_IK, spec)

    allocate (W(so3_bb_memsize(b%q)))
    allocate (S(so3_bb_statsize(b%q)))
    allocate (X(D * nmol), Y(D * nmol))

    call random_coords(nmol, X, Y)
    call so3_bb_setup(b%q, W, S, X, Y)
    call so3_bb_run_iso(b%q, W, S, X, Y)

    call u%assert_true(so3_bb_is_done(b%q, S), 'is_done=T after full run_iso')

    deallocate (W, S, X, Y)
    call so3_bb_destroy(b)
  end subroutine test_full_run_is_done

  !| Best value of the search divided into steps of 100 nodes.
  subroutine test_stepwise_matches_single(nmol)
    integer(IK), intent(in) :: nmol
    !! Number of the molecules.
    type(so3_bb)             :: b_full, b_step
    type(so3_bb_mol_spec)    :: spec(1)
    real(RK),    allocatable :: W_full(:), W_step(:), X(:), Y(:)
    integer(IK), allocatable :: S_full(:), S_step(:)
    real(RK)    :: ub_full, ub_step
    integer(IK) :: iter, max_step
    character(len=80) :: msg

    spec(1)%nmol = nmol; spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b_full, 1_IK, spec)
    call so3_bb_init(b_step, 1_IK, spec)

    allocate (W_full(so3_bb_memsize(b_full%q)), W_step(so3_bb_memsize(b_step%q)))
    allocate (S_full(so3_bb_statsize(b_full%q)), S_step(so3_bb_statsize(b_step%q)))
    allocate (X(D * nmol), Y(D * nmol))

    call random_coords(nmol, X, Y)

    ! Search at once
    call so3_bb_setup(b_full%q, W_full, S_full, X, Y)
    call so3_bb_run_iso(b_full%q, W_full, S_full, X, Y)
    ub_full = W_full(so3_bb_INDEX_UPPERBOUND)

    ! Search divided into steps, the first of which processes one node
    call so3_bb_setup(b_step%q, W_step, S_step, X, Y)
    call so3_bb_run_iso(b_step%q, W_step, S_step, X, Y, max_iter=1_IK)

    max_step = 100000_IK  ! limit against an infinite loop
    iter = 0
    do while (.not. so3_bb_is_done(b_step%q, S_step))
      call so3_bb_step(b_step%q, W_step, S_step, 100_IK)
      iter = iter + 1
      if (iter > max_step) then
        call u%assert_true(.false., 'step-wise: exceeded max_step guard')
        exit
      end if
    end do

    ub_step = W_step(so3_bb_INDEX_UPPERBOUND)
    write(msg, '(a,i0)') 'step-wise UB == single UB, nmol=', nmol
    call u%assert_almost_equal(ub_full, ub_step, trim(msg), place=place)

    deallocate (W_full, W_step, S_full, S_step, X, Y)
    call so3_bb_destroy(b_full)
    call so3_bb_destroy(b_step)
  end subroutine test_stepwise_matches_single

  !| Completion of the search divided into steps.
  !
  !  Whether the search is incomplete after the first call is not checked.
  subroutine test_partial_then_done(nmol, max_iter_start)
    integer(IK), intent(in) :: nmol
    !! Number of the molecules.
    integer(IK), intent(in) :: max_iter_start
    !! `max_iter` of the first call.
    type(so3_bb)             :: b
    type(so3_bb_mol_spec)    :: spec(1)
    real(RK),    allocatable :: W(:), X(:), Y(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: iter, max_step

    spec(1)%nmol = nmol; spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b, 1_IK, spec)

    allocate (W(so3_bb_memsize(b%q)))
    allocate (S(so3_bb_statsize(b%q)))
    allocate (X(D * nmol), Y(D * nmol))

    call random_coords(nmol, X, Y)
    call so3_bb_setup(b%q, W, S, X, Y)
    call so3_bb_run_iso(b%q, W, S, X, Y, max_iter=max_iter_start)

    ! Continue until the completion
    max_step = 100000_IK
    iter = 0
    do while (.not. so3_bb_is_done(b%q, S))
      call so3_bb_step(b%q, W, S, 100_IK)
      iter = iter + 1
      if (iter > max_step) then
        call u%assert_true(.false., 'partial_then_done: exceeded max_step guard')
        exit
      end if
    end do

    call u%assert_true(so3_bb_is_done(b%q, S), 'is_done=T after all steps completed')

    deallocate (W, S, X, Y)
    call so3_bb_destroy(b)
  end subroutine test_partial_then_done

  !| Number of the nodes in the search divided into steps of 50 nodes.
  subroutine test_n_nodes_cumulates(nmol)
    integer(IK), intent(in) :: nmol
    !! Number of the molecules.
    type(so3_bb)             :: b
    type(so3_bb_mol_spec)    :: spec(1)
    real(RK),    allocatable :: W(:), X(:), Y(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: iter, max_step, ntot, n_prev, n_cur
    integer(IK) :: s_niter_slot

    spec(1)%nmol = nmol; spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b, 1_IK, spec)

    allocate (W(so3_bb_memsize(b%q)))
    allocate (S(so3_bb_statsize(b%q)))
    allocate (X(D * nmol), Y(D * nmol))

    ntot = so3_bb_total_nmol(b%q)
    s_niter_slot = so3_bb_statsize(b%q)   ! number of the nodes

    call random_coords(nmol, X, Y)
    call so3_bb_setup(b%q, W, S, X, Y)
    call so3_bb_run_iso(b%q, W, S, X, Y, max_iter=1_IK)

    n_prev = S(s_niter_slot)
    max_step = 100000_IK
    iter = 0
    do while (.not. so3_bb_is_done(b%q, S))
      call so3_bb_step(b%q, W, S, 50_IK)
      n_cur = S(s_niter_slot)
      call u%assert_true(n_cur >= n_prev, 'n_nodes non-decreasing')
      n_prev = n_cur
      iter = iter + 1
      if (iter > max_step) then
        call u%assert_true(.false., 'n_nodes: exceeded max_step guard')
        exit
      end if
    end do

    deallocate (W, S, X, Y)
    call so3_bb_destroy(b)
  end subroutine test_n_nodes_cumulates

#endif /* USE_DIM3 */

end program test_so3_bb_step_3ddp
