!| Node count distribution study for nmol=3,4,5 (napm=1, nsym=1).
!  Runs N_TRIALS random instances per nmol; records nodes at termination.
!  Trials that hit MAX_NODES are truncated (truncated=1 in output).
!  Output: CSV on stdout → nmol,nodes,truncated
program test_node_distribution
  use mod_bb_list_so3
  use mod_params, only: IK, RK
  use mod_dimspec_functions, only: D
  implicit none

  integer, parameter :: N_TRIALS  = 50
  integer, parameter :: MAX_NODES = 100
  integer, parameter :: NMOLS(3)  = [3, 4, 5]
  integer :: in, nmol

  so3_debug_max_nodes = int(MAX_NODES, IK)

  write(0, '(a)') 'nmol,nodes,truncated'
  flush(0)

  do in = 1, size(NMOLS)
    nmol = NMOLS(in)
    call run_nmol(nmol, N_TRIALS)
  end do

contains

  subroutine run_nmol(nmol_in, ntrials)
    integer, intent(in) :: nmol_in, ntrials
    type(bb_list_so3) :: b
    type(bb_list_so3_mol_spec) :: spec(1)
    real(RK), allocatable :: W(:), X(:), Y(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: natm_total, nodes
    integer :: itrial, trunc

    spec(1)%nmol = int(nmol_in, IK)
    spec(1)%napm = 1_IK
    spec(1)%nsym = 1_IK
    call bb_list_so3_init(b, 1_IK, spec)

    natm_total = D * bb_list_so3_total_natm(b%q)
    allocate(W(bb_list_so3_memsize(b%q)))
    allocate(S(bb_list_so3_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))

    do itrial = 1, ntrials
      call random_number(X); call random_number(Y)
      X = X * 4.0_RK - 2.0_RK
      Y = Y * 4.0_RK - 2.0_RK
      call bb_list_so3_setup(b%q, W, S, X, Y)
      call bb_list_so3_run(b%q, W, S)
      nodes = so3_debug_last_nodes
      trunc = merge(1, 0, nodes >= int(MAX_NODES, IK))
      write(0, '(i0,a,i0,a,i0)') nmol_in, ',', nodes, ',', trunc
      flush(0)
    end do

    deallocate(W, S, X, Y)
    call bb_list_so3_destroy(b)
  end subroutine run_nmol

end program test_node_distribution
