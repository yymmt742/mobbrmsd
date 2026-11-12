!| Profile SO3 B&B DFS for n=2..10 (napm=1, nsym=1).
!
!  Outputs per-nmol:
!    PROFILE nmol=N n_trials=T avg_cpu_ms=X.X
!  Interleaved with DFS debug lines:
!    [dfs_so3] nodes=N  max_ncs=M   (one per trial)
!  Post-process with:
!    grep PROFILE  → timing table
!    grep nodes=   → node count table
program profile_so3_dfs
  use mod_params, only: IK, RK, RZERO
  use mod_dimspec_functions, only: D
  use mod_bb_list_so3
  implicit none

  integer :: nmol, n_trials

  do nmol = 2, 10
    n_trials = max(3, min(50, 500 / max(1, nmol**2)))
    call profile_nmol(nmol, n_trials)
  end do

contains

  subroutine profile_nmol(nmol_in, n_trials)
    integer, intent(in) :: nmol_in, n_trials
    type(bb_list_so3) :: b
    type(bb_list_so3_mol_spec) :: spec(1)
    real(RK), allocatable :: W(:), X(:), Y(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: natm_total
    real :: cpu0, cpu1, total_cpu
    integer :: itrial

    spec(1)%nmol = int(nmol_in, IK)
    spec(1)%napm = 1_IK
    spec(1)%nsym = 1_IK
    call bb_list_so3_init(b, 1_IK, spec)

    natm_total = D * bb_list_so3_total_natm(b%q)
    allocate(W(bb_list_so3_memsize(b%q)))
    allocate(S(bb_list_so3_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))

    total_cpu = 0.0
    write(*, '(a,i2,a,i3,a)', advance='no') 'PROFILE nmol=', nmol_in, &
      ' n_trials=', n_trials, ' '
    flush(6)

    do itrial = 1, n_trials
      call random_number(X); call random_number(Y)
      X = X * 4.0_RK - 2.0_RK
      Y = Y * 4.0_RK - 2.0_RK
      call cpu_time(cpu0)
      call bb_list_so3_setup(b%q, W, S, X, Y)
      call bb_list_so3_run(b%q, W, S)
      call cpu_time(cpu1)
      total_cpu = total_cpu + (cpu1 - cpu0)
    end do

    write(*, '(a,f10.3)') 'avg_cpu_ms=', total_cpu / n_trials * 1000.0

    deallocate(W, S, X, Y)
    call bb_list_so3_destroy(b)
  end subroutine profile_nmol

end program profile_so3_dfs
