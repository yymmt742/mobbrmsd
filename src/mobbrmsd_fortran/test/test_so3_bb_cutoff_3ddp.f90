!| Unit tests for so3_bb cutoff / ub_cutoff / difflim termination conditions.
!
!  3D double-precision only (compiled with -DUSE_DIM3 and without USE_REAL32).
!
!  Tests verify:
!   (1) cutoff prunes: running with tight cutoff terminates faster than full run.
!   (2) cutoff result matches full run when cutoff > final RMSD (no pruning effect).
!   (3) ub_cutoff exit: when ub_cutoff < actual RMSD, search exits with is_done.
!   (4) difflim convergence: gap-based termination reaches same UB as full run.
program test_so3_bb_cutoff_3ddp
  use mod_params, only: IK, RK, RZERO
  use mod_dimspec_functions, only: D
  use mod_so3_bb
  use mod_unittest
  implicit none
  type(unittest) :: u
#ifdef USE_REAL32
  integer, parameter :: place = 3
#else
  integer, parameter :: place = 7
#endif

#ifdef USE_DIM3
  call u%init('so3_bb cutoff: tight cutoff terminates (nmol=4)')
  call test_cutoff_terminates(4_IK)

  call u%init('so3_bb cutoff: loose cutoff matches full UB (nmol=3)')
  call test_cutoff_loose_matches(3_IK)

  call u%init('so3_bb ub_cutoff: exits when UB exceeds threshold (nmol=4)')
  call test_ub_cutoff_exits(4_IK)

  call u%init('so3_bb difflim: relative gap termination (nmol=4)')
  call test_difflim_relative(4_IK)

  call u%init('so3_bb difflim_absolute: absolute gap termination (nmol=3)')
  call test_difflim_absolute(3_IK)
#endif /* USE_DIM3 */

  call u%finish_and_terminate()

contains

#ifdef USE_DIM3

  subroutine random_coords(natm, X, Y)
    integer(IK), intent(in)  :: natm
    real(RK),    intent(out) :: X(*), Y(*)
    call random_number(X(1:3*natm))
    call random_number(Y(1:3*natm))
    X(1:3*natm) = X(1:3*natm) * 4.0_RK - 2.0_RK
    Y(1:3*natm) = Y(1:3*natm) * 4.0_RK - 2.0_RK
  end subroutine random_coords

  pure function bb_rmsd(q, W) result(rmsd)
    integer(IK), intent(in) :: q(*)
    real(RK),    intent(in) :: W(*)
    real(RK) :: rmsd, ssd, ac
    ac   = so3_bb_gtotal(q, W)
    ssd  = MAX(RZERO, ac + 2.0_RK * W(so3_bb_INDEX_UPPERBOUND))
    rmsd = SQRT(ssd / real(so3_bb_total_natm(q), kind(rmsd)))
  end function bb_rmsd

  ! When cutoff < final RMSD: search prunes branches; is_done must still be .true.
  subroutine test_cutoff_terminates(nmol)
    integer(IK), intent(in) :: nmol
    type(so3_bb)             :: b_full, b_cut
    type(so3_bb_mol_spec)    :: spec(1)
    real(RK),    allocatable :: W_full(:), W_cut(:), X(:), Y(:)
    integer(IK), allocatable :: S_full(:), S_cut(:)
    real(RK)    :: rmsd_full, tight_cutoff
    integer(IK) :: n_full, n_cut

    spec(1)%nmol = nmol; spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b_full, 1_IK, spec)
    call so3_bb_init(b_cut, 1_IK, spec)
    allocate (W_full(so3_bb_memsize(b_full%q)), W_cut(so3_bb_memsize(b_cut%q)))
    allocate (S_full(so3_bb_statsize(b_full%q)), S_cut(so3_bb_statsize(b_cut%q)))
    allocate (X(D * nmol), Y(D * nmol))
    call random_coords(nmol, X, Y)

    ! Full run
    call so3_bb_setup(b_full%q, W_full, S_full, X, Y)
    call so3_bb_run_iso(b_full%q, W_full, S_full, X, Y)
    rmsd_full = bb_rmsd(b_full%q, W_full)
    n_full = S_full(so3_bb_statsize(b_full%q))

    ! Cutoff = half of full RMSD (tighter than optimal → search terminates early)
    tight_cutoff = rmsd_full * 0.5_RK
    call so3_bb_setup(b_cut%q, W_cut, S_cut, X, Y)
    call so3_bb_run_iso(b_cut%q, W_cut, S_cut, X, Y, cutoff=tight_cutoff)
    n_cut = S_cut(so3_bb_statsize(b_cut%q))

    call u%assert_true(so3_bb_is_done(b_cut%q, S_cut), 'is_done=T with tight cutoff')
    call u%assert_true(n_cut <= n_full, 'tight cutoff expands <= nodes of full run')

    deallocate (W_full, W_cut, S_full, S_cut, X, Y)
    call so3_bb_destroy(b_full); call so3_bb_destroy(b_cut)
  end subroutine test_cutoff_terminates

  ! When cutoff > final RMSD: no pruning; UB matches full run.
  subroutine test_cutoff_loose_matches(nmol)
    integer(IK), intent(in) :: nmol
    type(so3_bb)             :: b_full, b_cut
    type(so3_bb_mol_spec)    :: spec(1)
    real(RK),    allocatable :: W_full(:), W_cut(:), X(:), Y(:)
    integer(IK), allocatable :: S_full(:), S_cut(:)
    real(RK)    :: rmsd_full, loose_cutoff
    character(len=80) :: msg

    spec(1)%nmol = nmol; spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b_full, 1_IK, spec)
    call so3_bb_init(b_cut, 1_IK, spec)
    allocate (W_full(so3_bb_memsize(b_full%q)), W_cut(so3_bb_memsize(b_cut%q)))
    allocate (S_full(so3_bb_statsize(b_full%q)), S_cut(so3_bb_statsize(b_cut%q)))
    allocate (X(D * nmol), Y(D * nmol))
    call random_coords(nmol, X, Y)

    call so3_bb_setup(b_full%q, W_full, S_full, X, Y)
    call so3_bb_run_iso(b_full%q, W_full, S_full, X, Y)
    rmsd_full = bb_rmsd(b_full%q, W_full)
    loose_cutoff = rmsd_full * 2.0_RK + 1.0_RK

    call so3_bb_setup(b_cut%q, W_cut, S_cut, X, Y)
    call so3_bb_run_iso(b_cut%q, W_cut, S_cut, X, Y, cutoff=loose_cutoff)

    write(msg, '(a,i0)') 'loose cutoff UB == full UB, nmol=', nmol
    call u%assert_almost_equal(W_full(so3_bb_INDEX_UPPERBOUND), &
                               W_cut(so3_bb_INDEX_UPPERBOUND), trim(msg), place=place)

    deallocate (W_full, W_cut, S_full, S_cut, X, Y)
    call so3_bb_destroy(b_full); call so3_bb_destroy(b_cut)
  end subroutine test_cutoff_loose_matches

  ! ub_cutoff < actual RMSD: search should exit with is_done=.true.
  subroutine test_ub_cutoff_exits(nmol)
    integer(IK), intent(in) :: nmol
    type(so3_bb)             :: b_full, b_ubc
    type(so3_bb_mol_spec)    :: spec(1)
    real(RK),    allocatable :: W_full(:), W_ubc(:), X(:), Y(:)
    integer(IK), allocatable :: S_full(:), S_ubc(:)
    real(RK)    :: rmsd_full, threshold

    spec(1)%nmol = nmol; spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b_full, 1_IK, spec)
    call so3_bb_init(b_ubc, 1_IK, spec)
    allocate (W_full(so3_bb_memsize(b_full%q)), W_ubc(so3_bb_memsize(b_ubc%q)))
    allocate (S_full(so3_bb_statsize(b_full%q)), S_ubc(so3_bb_statsize(b_ubc%q)))
    allocate (X(D * nmol), Y(D * nmol))
    call random_coords(nmol, X, Y)

    call so3_bb_setup(b_full%q, W_full, S_full, X, Y)
    call so3_bb_run_iso(b_full%q, W_full, S_full, X, Y)
    rmsd_full = bb_rmsd(b_full%q, W_full)

    ! ub_cutoff smaller than actual RMSD: our best is "worse", should stop
    threshold = rmsd_full * 0.5_RK
    call so3_bb_setup(b_ubc%q, W_ubc, S_ubc, X, Y)
    call so3_bb_run_iso(b_ubc%q, W_ubc, S_ubc, X, Y, ub_cutoff=threshold)

    call u%assert_true(so3_bb_is_done(b_ubc%q, S_ubc), 'is_done=T after ub_cutoff exit')

    deallocate (W_full, W_ubc, S_full, S_ubc, X, Y)
    call so3_bb_destroy(b_full); call so3_bb_destroy(b_ubc)
  end subroutine test_ub_cutoff_exits

  ! difflim (relative): UB matches full run within tolerance.
  subroutine test_difflim_relative(nmol)
    integer(IK), intent(in) :: nmol
    type(so3_bb)             :: b_full, b_diff
    type(so3_bb_mol_spec)    :: spec(1)
    real(RK),    allocatable :: W_full(:), W_diff(:), X(:), Y(:)
    integer(IK), allocatable :: S_full(:), S_diff(:)
    character(len=80) :: msg

    spec(1)%nmol = nmol; spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b_full, 1_IK, spec)
    call so3_bb_init(b_diff, 1_IK, spec)
    allocate (W_full(so3_bb_memsize(b_full%q)), W_diff(so3_bb_memsize(b_diff%q)))
    allocate (S_full(so3_bb_statsize(b_full%q)), S_diff(so3_bb_statsize(b_diff%q)))
    allocate (X(D * nmol), Y(D * nmol))
    call random_coords(nmol, X, Y)

    call so3_bb_setup(b_full%q, W_full, S_full, X, Y)
    call so3_bb_run_iso(b_full%q, W_full, S_full, X, Y)

    ! Small relative gap: 1e-8 → near-exact convergence
    call so3_bb_setup(b_diff%q, W_diff, S_diff, X, Y)
    call so3_bb_run_iso(b_diff%q, W_diff, S_diff, X, Y, difflim=1.0e-8_RK)

    write(msg, '(a,i0)') 'difflim UB == full UB, nmol=', nmol
    call u%assert_almost_equal(W_full(so3_bb_INDEX_UPPERBOUND), &
                               W_diff(so3_bb_INDEX_UPPERBOUND), trim(msg), place=place)

    deallocate (W_full, W_diff, S_full, S_diff, X, Y)
    call so3_bb_destroy(b_full); call so3_bb_destroy(b_diff)
  end subroutine test_difflim_relative

  ! difflim_absolute: UB matches full run with small absolute SSD gap.
  subroutine test_difflim_absolute(nmol)
    integer(IK), intent(in) :: nmol
    type(so3_bb)             :: b_full, b_diff
    type(so3_bb_mol_spec)    :: spec(1)
    real(RK),    allocatable :: W_full(:), W_diff(:), X(:), Y(:)
    integer(IK), allocatable :: S_full(:), S_diff(:)
    character(len=80) :: msg

    spec(1)%nmol = nmol; spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b_full, 1_IK, spec)
    call so3_bb_init(b_diff, 1_IK, spec)
    allocate (W_full(so3_bb_memsize(b_full%q)), W_diff(so3_bb_memsize(b_diff%q)))
    allocate (S_full(so3_bb_statsize(b_full%q)), S_diff(so3_bb_statsize(b_diff%q)))
    allocate (X(D * nmol), Y(D * nmol))
    call random_coords(nmol, X, Y)

    call so3_bb_setup(b_full%q, W_full, S_full, X, Y)
    call so3_bb_run_iso(b_full%q, W_full, S_full, X, Y)

    ! Absolute gap = 1e-7 RMSD: near-exact
    call so3_bb_setup(b_diff%q, W_diff, S_diff, X, Y)
    call so3_bb_run_iso(b_diff%q, W_diff, S_diff, X, Y, difflim=1.0e-7_RK, difflim_absolute=.true.)

    write(msg, '(a,i0)') 'difflim_absolute UB == full UB, nmol=', nmol
    call u%assert_almost_equal(W_full(so3_bb_INDEX_UPPERBOUND), &
                               W_diff(so3_bb_INDEX_UPPERBOUND), trim(msg), place=place)

    deallocate (W_full, W_diff, S_full, S_diff, X, Y)
    call so3_bb_destroy(b_full); call so3_bb_destroy(b_diff)
  end subroutine test_difflim_absolute

#endif /* USE_DIM3 */

end program test_so3_bb_cutoff_3ddp
