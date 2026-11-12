!| Run DFS on the seed=18 hard nmol=3 instance and dump per-node trace to stderr.
!  X, Y come from Python seed=18 (numpy.random.seed(18), uniform(-2,2,(3,3))).
!  Trace line format (CSV, unit 0 = stderr):
!    N,{node_id},{depth},{ncs},{c0_w},{c0_x},{c0_y},{c0_z},... (ncs constraints),
!       {LB},{UB},{status},{q_rep_w},{q_rep_x},{q_rep_y},{q_rep_z}
!  status: -9=pruned(CU), -8=pruned(radial), -1=leaf, 0=expanded
program test_dfs_trace
  use mod_bb_list_so3
  use mod_params, only: IK, RK
  use mod_dimspec_functions, only: D
  implicit none

  integer, parameter :: NMOL = 3
  integer, parameter :: MAX_NODES = 0  ! 0 = unlimited

  type(bb_list_so3) :: b
  type(bb_list_so3_mol_spec) :: spec(1)
  real(RK), allocatable :: W(:), X(:), Y(:)
  integer(IK), allocatable :: S(:)
  integer(IK) :: natm_total

  ! Hardcoded from Python: numpy.random.seed(18), X=uniform(-2,2,(3,3)), Y=uniform(-2,2,(3,3))
  ! X rows: molecule 0, 1, 2 (each row is 3D coords)
  real(RK), parameter :: X_seed18(9) = [ &
    0.6014969669583667_RK,  0.02181349493937157_RK, 1.5144058836862078_RK, &
   -1.2726390985138623_RK,  1.4089322746983886_RK,  1.0005451444240427_RK, &
    0.6644066699412905_RK,  1.9515817931038488_RK, -0.9721263095846795_RK]
  real(RK), parameter :: Y_seed18(9) = [ &
   -1.8867762989100076_RK,  0.5428764618440067_RK,  1.3892495499465047_RK, &
    0.9446985004640429_RK, -1.9167715523060385_RK, -1.5535874773398688_RK, &
   -0.8091050325765607_RK,  0.7478807653593749_RK,  1.4465042240065848_RK]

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

  so3_debug_max_nodes = int(MAX_NODES, IK)
  so3_debug_trace     = 1_IK

  write(0, '(a)') '# DFS trace: N,node_id,depth,ncs,<ncs*4 constraint components>,LB,UB,status,qrep_w,qrep_x,qrep_y,qrep_z'
  flush(0)

  call bb_list_so3_setup(b%q, W, S, X, Y)
  call bb_list_so3_run(b%q, W, S)

  write(0, '(a,i0)') '# total_nodes=', so3_debug_last_nodes
  flush(0)

  deallocate(W, S, X, Y)
  call bb_list_so3_destroy(b)

end program test_dfs_trace
