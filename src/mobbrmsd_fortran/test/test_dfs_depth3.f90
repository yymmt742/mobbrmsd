!| Node-depth distribution study for nmol=3 (napm=1, nsym=1).
!
!  Runs N_TRIALS random instances; accumulates per-depth node counts across all trials.
!  Output on stdout: depth,count_total,count_per_trial  (CSV, up to max occupied depth)
program test_dfs_depth3
  use mod_bb_list_so3
  use mod_params, only: IK, RK
  use mod_dimspec_functions, only: D
  implicit none

  integer, parameter :: N_TRIALS  = 50
  integer, parameter :: NMOL      = 3
  integer, parameter :: MAX_NODES = 5000

  type(bb_list_so3)          :: b
  type(bb_list_so3_mol_spec) :: spec(1)
  real(RK), allocatable :: W(:), X(:), Y(:)
  integer(IK), allocatable :: S(:)
  integer(IK) :: natm_total, itrial, id, dmax

  spec(1)%nmol = int(NMOL, IK)
  spec(1)%napm = 1_IK
  spec(1)%nsym = 1_IK
  call bb_list_so3_init(b, 1_IK, spec)

  natm_total = D * bb_list_so3_total_natm(b%q)
  allocate (W(bb_list_so3_memsize(b%q)))
  allocate (S(bb_list_so3_statsize(b%q)))
  allocate (X(natm_total), Y(natm_total))

  so3_debug_depth_hist = 0_IK
  so3_debug_max_nodes  = int(MAX_NODES, IK)

  do itrial = 1, N_TRIALS
    call random_number(X); call random_number(Y)
    X = X * 4.0_RK - 2.0_RK
    Y = Y * 4.0_RK - 2.0_RK
    call bb_list_so3_setup(b%q, W, S, X, Y)
    call bb_list_so3_run(b%q, W, S)
    write(0, '(a,i0,a,i0)') 'trial ', itrial, ' nodes=', so3_debug_last_nodes
    flush(0)
  end do

  dmax = 0
  do id = DEPTH_HIST_SZ - 1, 0, -1
    if (so3_debug_depth_hist(id) > 0_IK) then; dmax = id; exit; end if
  end do

  write(*, '(a)') 'depth,count,count_per_trial'
  do id = 0, dmax
    write(*, '(i0,",",i0,",",f12.4)') &
      id, so3_debug_depth_hist(id), real(so3_debug_depth_hist(id)) / N_TRIALS
  end do

  deallocate (W, S, X, Y)
  call bb_list_so3_destroy(b)
end program test_dfs_depth3
