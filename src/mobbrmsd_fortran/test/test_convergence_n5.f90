!| Quick convergence check for nmol=2..5 (1 trial each, napm=1, nsym=1).
!  Runs DFS and reports node count + convergence.
program test_convergence_n5
  use mod_bb_list_so3
  use mod_params, only: IK, RK, RZERO
  use mod_dimspec_functions, only: D
  implicit none

  integer :: nmol
  integer, parameter :: NMAX = 5

  do nmol = 2, NMAX
    call run_one_trial(nmol)
  end do

contains

  subroutine run_one_trial(nmol_in)
    integer, intent(in) :: nmol_in
    type(bb_list_so3) :: b
    type(bb_list_so3_mol_spec) :: spec(1)
    real(RK), allocatable :: W(:), X(:), Y(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: natm_total
    real :: cpu0, cpu1

    spec(1)%nmol = int(nmol_in, IK)
    spec(1)%napm = 1_IK
    spec(1)%nsym = 1_IK
    call bb_list_so3_init(b, 1_IK, spec)

    natm_total = D * bb_list_so3_total_natm(b%q)
    allocate(W(bb_list_so3_memsize(b%q)))
    allocate(S(bb_list_so3_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))

    call random_number(X); call random_number(Y)
    X = X * 4.0_RK - 2.0_RK
    Y = Y * 4.0_RK - 2.0_RK

    write(*, '(a,i2,a)', advance='no') 'nmol=', nmol_in, ' running... '
    flush(6)
    call cpu_time(cpu0)
    call bb_list_so3_setup(b%q, W, S, X, Y)
    call bb_list_so3_run(b%q, W, S)
    call cpu_time(cpu1)
    write(*, '(a,f10.3,a)') 'done  cpu_ms=', (cpu1-cpu0)*1000.0, '   <see [dfs_so3] above>'

    deallocate(W, S, X, Y)
    call bb_list_so3_destroy(b)
  end subroutine run_one_trial

end program test_convergence_n5
