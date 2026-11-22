!| Empirical K measurement for the combined σ-R B&B design.
!
!  For nmol=3, napm=1, nsym=1 (single species), runs the σ-B&B with
!  maxeval=0 (first greedy descent) and measures K = number of open
!  σ-class subtrees remaining in the factorial tree.
!
!  Theoretical bound: K ≤ n*(n-1)/2 = 3 for nmol=3.
!
!  stdout: K distribution histogram and mean, plus total-evals statistics.
!
program measure_sigma_K
  use mod_bb_block
  use mod_bb_list
  use mod_params, only: IK, RK, RZERO
  use mod_dimspec_functions, only: D, setup_dimension
  implicit none

  integer, parameter :: NMOL    = 3
  integer, parameter :: NAPM    = 1
  integer, parameter :: N_TRIALS = 1000

  type(bb_block)         :: blk(1)
  type(bb_list)          :: b
  real(RK), allocatable  :: W(:), X(:), Y(:)

  integer(IK) :: k_hist(0:NMOL*(NMOL-1)/2), ev_hist(0:NMOL)
  integer(IK) :: k_sum, ev_sum, k_val, ev_val
  integer :: i

  call setup_dimension(3)

  call bb_block_init(blk(1), int(NAPM, IK), int(NMOL, IK))
  call bb_list_init(b, 1, blk)

  allocate(W(bb_list_memsize(b%q)), source=RZERO)
  allocate(X(D * NAPM * NMOL), Y(D * NAPM * NMOL))

  k_hist = 0_IK
  ev_hist = 0_IK
  k_sum = 0_IK
  ev_sum = 0_IK

  do i = 1, N_TRIALS
    call random_number(X)
    call random_number(Y)
    X = X * 4.0_RK - 2.0_RK
    Y = Y * 4.0_RK - 2.0_RK

    ! Use b%s as the state vector (reset by bb_list_setup)
    call bb_list_setup(b%q, b%s, X, Y, W)

    ! One greedy descent to first leaf
    call bb_list_run(b%q, b%s, W, maxeval=0_IK)

    ! Measure K = open σ-classes after first leaf
    k_val = bb_list_count_open(b%q, b%s, W)
    k_hist(min(k_val, int(NMOL*(NMOL-1)/2, IK))) = k_hist(min(k_val, int(NMOL*(NMOL-1)/2, IK))) + 1_IK
    k_sum = k_sum + k_val

    ! Run to completion and measure total evaluations
    call bb_list_run(b%q, b%s, W)
    ev_val = int(W(bb_list_INDEX_TO_N_EVAL), IK)
    ev_hist(min(ev_val, int(NMOL, IK))) = ev_hist(min(ev_val, int(NMOL, IK))) + 1_IK
    ev_sum = ev_sum + ev_val
  end do

  write (*, '(a,i0,a,i0,a)') 'K measurement: nmol=', NMOL, &
    ', theoretical max K=', NMOL*(NMOL-1)/2, ' (n*(n-1)/2)'
  write (*, '(a)') '---'
  write (*, '(a)') 'K histogram (open σ-classes after first descent):'
  do i = 0, NMOL*(NMOL-1)/2
    if (k_hist(i) > 0) write (*, '(a,i0,a,i0,a,f6.1,a)') &
      '  K=', i, ': ', k_hist(i), ' trials (', 100.0*k_hist(i)/N_TRIALS, '%)'
  end do
  write (*, '(a,f6.3)') 'Mean K: ', real(k_sum) / N_TRIALS
  write (*, '(a)') '---'
  write (*, '(a)') 'Total-evals histogram (σ leaves visited per trial):'
  do i = 0, NMOL
    if (ev_hist(i) > 0) write (*, '(a,i0,a,i0,a,f6.1,a)') &
      '  evals=', i, ': ', ev_hist(i), ' trials (', 100.0*ev_hist(i)/N_TRIALS, '%)'
  end do
  write (*, '(a,f6.3)') 'Mean total evals: ', real(ev_sum) / N_TRIALS

end program measure_sigma_K
