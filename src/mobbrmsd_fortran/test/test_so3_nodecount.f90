!| Count total DFS nodes for seed=18 hard instance (no per-node trace output).
!  Optionally override initial W_UPPERBOUND to simulate oracle UB.
!  Usage: test_so3_nodecount_3ddp.exe [oracle_ub_negated]
!    oracle_ub_negated: if provided, sets W(W_UPPERBOUND) = oracle_ub_negated
!                       e.g. -10.5 means oracle knows best Sigma_tr = 10.5
program test_so3_nodecount
  use mod_bb_list_so3
  use mod_params, only: IK, RK
  use mod_dimspec_functions, only: D
  implicit none

  integer, parameter :: NMOL = 3

  type(bb_list_so3) :: b
  type(bb_list_so3_mol_spec) :: spec(1)
  real(RK), allocatable :: W(:), X(:), Y(:)
  integer(IK), allocatable :: S(:)
  integer(IK) :: natm_total

  real(RK), parameter :: X_seed18(9) = [ &
    0.6014969669583667_RK,  0.02181349493937157_RK, 1.5144058836862078_RK, &
   -1.2726390985138623_RK,  1.4089322746983886_RK,  1.0005451444240427_RK, &
    0.6644066699412905_RK,  1.9515817931038488_RK, -0.9721263095846795_RK]
  real(RK), parameter :: Y_seed18(9) = [ &
   -1.8867762989100076_RK,  0.5428764618440067_RK,  1.3892495499465047_RK, &
    0.9446985004640429_RK, -1.9167715523060385_RK, -1.5535874773398688_RK, &
   -0.8091050325765607_RK,  0.7478807653593749_RK,  1.4465042240065848_RK]

  character(len=64) :: arg
  real(RK) :: oracle_w
  logical :: use_oracle
  integer :: bb_ub_idx

  use_oracle = .false.
  if (command_argument_count() >= 1) then
    call get_command_argument(1, arg)
    read(arg, *) oracle_w
    use_oracle = .true.
  end if

  spec(1)%nmol = int(NMOL, IK)
  spec(1)%napm = 1_IK
  spec(1)%nsym = 1_IK
  call bb_list_so3_init(b, 1_IK, spec)

  natm_total = D * bb_list_so3_total_natm(b%q)
  allocate(W(bb_list_so3_memsize(b%q)))
  allocate(S(bb_list_so3_statsize(b%q)))
  allocate(X(natm_total), Y(natm_total))

  X = X_seed18
  Y = Y_seed18

  so3_debug_max_nodes = 0_IK  ! unlimited
  so3_debug_trace     = 0_IK  ! no per-node output

  call bb_list_so3_setup(b%q, W, S, X, Y)

  if (use_oracle) then
    ! Override W_UPPERBOUND (index 1) to simulate starting with oracle knowledge
    W(bb_list_so3_INDEX_UPPERBOUND) = oracle_w
    write(*, '(a,es20.10)') 'oracle W_UPPERBOUND = ', oracle_w
  else
    write(*, '(a,es20.10)') 'initial W_UPPERBOUND = ', W(bb_list_so3_INDEX_UPPERBOUND)
  end if

  call bb_list_so3_run(b%q, W, S)

  write(*, '(a,i0)')    'total_nodes = ', so3_debug_last_nodes
  write(*, '(a,es20.10)') 'final UB    = ', -W(bb_list_so3_INDEX_UPPERBOUND)

  deallocate(W, S, X, Y)
  call bb_list_so3_destroy(b)

end program test_so3_nodecount
