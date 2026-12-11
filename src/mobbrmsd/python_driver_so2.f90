module driver_so2
!$ use omp_lib
  use mod_params, only: IK, RK, ONE => RONE, ZERO => RZERO, RHUGE
  use mod_mobbrmsd
  use mod_mobbrmsd_state
  use mod_mobbrmsd_batch_run
  use mod_mobbrmsd_mst
  use mod_so3_bb

  implicit none
  private
  public decode_attributes
  public decode_header
  public setup_dimension_
  public run
  public restart
  public permutation_indices
  public rotate_y
  public batch_run
  public batch_run_tri
  public min_span_tree
  public so3_run_rmsd
  public so3_run
  public so3_get_last_node_counts
  public so3_batch_run
  public so3_batch_run_tri
  public so3_min_span_tree
  public so3_kruskal_mst
  public so3_prim_mst
  public so3_boruvka_mst
  public so2_constrained_ub
  public so2_run_dfs

contains
!   return attributes
!   1 : n_dim
!   2 : n_atom
!   3 : n_header
!   4 : n_int
!   5 : n_float
!   6 : n_rot
!   7 : n_mem
!   8 : n_job
  subroutine decode_attributes(l, seq, dso3, att)
    integer(kind=ik), intent(in)  :: l
    integer(kind=ik), intent(in)  :: seq(l)
    integer(kind=ik), intent(in)  :: dso3
    integer(kind=ik), intent(out) :: att(8)
    type(mobbrmsd_input)          :: inp
    type(mobbrmsd)                :: mobb
    integer                       :: i, n, m, s, ns

    i = 1
    do while (i < l)
      n = MAX(seq(i), 1)
      m = MAX(seq(i + 1), 1)
      s = MAX(seq(i + 2), 1)
      ns = n * (s - 1)
      call mobbrmsd_input_add_molecule(inp, n, m, RESHAPE(seq(i + 3:i + 2 + ns), [n, s - 1]))
      i = i + 3 + ns
    end do
    call mobbrmsd_init(mobb, inp)

    call mobbrmsd_attributes(mobb &
                          &, n_dim=att(1) &
                          &, n_atom=att(2) &
                          &, n_mem=att(7) &
                          &, n_header=att(3) &
                          &, n_int=att(4) &
                          &, n_float=att(5) &
                          & )
    att(6) = att(1) * att(1)
    att(8) = 1
    !$omp parallel
    if (omp_get_thread_num() == 0) att(8) = omp_get_num_threads()
    !$omp end parallel
  end subroutine decode_attributes

  pure subroutine decode_header(l, seq, dso3, n_header, header)
    integer(kind=ik), intent(in)  :: l
    integer(kind=ik), intent(in)  :: seq(l)
    integer(kind=ik), intent(in)  :: dso3
    integer(kind=ik), intent(in)  :: n_header
    integer(kind=ik), intent(out) :: header(n_header)
    type(mobbrmsd)                :: mobb
    type(mobbrmsd_input)          :: inp
    integer                       :: i, n, m, s, ns

    i = 1
    do while (i < l)
      n = MAX(seq(i), 1)
      m = MAX(seq(i + 1), 1)
      s = MAX(seq(i + 2), 1)
      ns = n * (s - 1)
      call mobbrmsd_input_add_molecule(inp, n, m, RESHAPE(seq(i + 3:i + 2 + ns), [n, s - 1]))
      i = i + 3 + ns
    end do
    call mobbrmsd_init(mobb, inp)

    header = mobbrmsd_dump(mobb)

  end subroutine decode_header

  subroutine setup_dimension_(d)
    integer(kind=ik), intent(in) :: d

    call setup_dimension(d)

  end subroutine setup_dimension_

  pure subroutine run(n_header &
                   &, n_int &
                   &, n_float &
                   &, n_rot &
                   &, header &
                   &, X &
                   &, Y &
                   &, W &
                   &, ropts &
                   &, iopts &
                   &, remove_com &
                   &, sort_by_g &
                   &, difflim_absolute &
                   &, rotate_y &
                   &, get_rotation &
                   &, int_states &
                   &, float_states &
                   &, rotation &
                   & )
    integer(kind=ik), intent(in)  :: n_header
    integer(kind=ik), intent(in)  :: n_int
    integer(kind=ik), intent(in)  :: n_float
    integer(kind=ik), intent(in)  :: n_rot
    integer(kind=ik), intent(in)  :: header(n_header)
    real(kind=rk), intent(in)     :: X(*)
    real(kind=rk), intent(inout)  :: Y(*)
    real(kind=rk), intent(inout)  :: W(*)
    real(kind=rk), intent(in)     :: ropts(*) ! 1 cutoff 2 ub_cutoff 3 difflim
    integer(kind=ik), intent(in)  :: iopts(*) ! 1 maxeval
    logical, intent(in)           :: remove_com
    logical, intent(in)           :: sort_by_g
    logical, intent(in)           :: difflim_absolute
    logical, intent(in)           :: rotate_y
    logical, intent(in)           :: get_rotation
    integer(kind=ik), intent(out) :: int_states(n_int)
    real(kind=rk), intent(out)    :: float_states(n_float)
    real(kind=rk), intent(out)    :: rotation(n_rot)
    type(mobbrmsd)                :: h
    type(mobbrmsd_state)          :: s
    call mobbrmsd_load(h, header)
    call mobbrmsd_run(h &
                   &, s &
                   &, X &
                   &, Y &
                   &, w &
                   &, cutoff=ropts(1) &
                   &, ub_cutoff=ropts(2) &
                   &, difflim=ropts(3) &
                   &, maxeval=iopts(1) &
                   &, remove_com=remove_com &
                   &, sort_by_g=sort_by_g &
                   &, difflim_absolute=difflim_absolute &
                   &, get_rotation=(get_rotation .or. rotate_y) &
                   & )
    if (rotate_y) call mobbrmsd_swap_and_rotation(h, s, Y)

    int_states = mobbrmsd_state_dump(s)
    float_states = mobbrmsd_state_dump_real(s)
    if (get_rotation) then
      rotation = mobbrmsd_state_dump_rotation(s)
    else
      rotation = ZERO
    end if
  end subroutine run

  pure subroutine restart(n_header &
                       &, n_int &
                       &, n_float &
                       &, n_rot &
                       &, header &
                       &, int_states &
                       &, float_states &
                       &, W &
                       &, rotation &
                       &, ropts &
                       &, iopts &
                       &, difflim_absolute &
                       &, get_rotation &
                       & )
    integer(kind=ik), intent(in)    :: n_header
    integer(kind=ik), intent(in)    :: n_int
    integer(kind=ik), intent(in)    :: n_float
    integer(kind=ik), intent(in)    :: n_rot
    integer(kind=ik), intent(in)    :: header(n_header)
    integer(kind=ik), intent(inout) :: int_states(n_int)
    real(kind=rk), intent(inout)    :: float_states(n_float)
    real(kind=rk), intent(inout)    :: W(*)
    real(kind=rk), intent(inout)    :: rotation(n_rot)
    real(kind=rk), intent(in)       :: ropts(*) ! 1 cutoff 2 ub_cutoff 3 difflim
    integer(kind=ik), intent(in)    :: iopts(*) ! 1 maxeval
    logical, intent(in)             :: difflim_absolute
    logical, intent(in)             :: get_rotation
    type(mobbrmsd)                  :: h
    type(mobbrmsd_state)            :: s
    call mobbrmsd_load(h, header)
    if (get_rotation) then
      call mobbrmsd_state_load(s, int_states, float_states, rotation)
    else
      call mobbrmsd_state_load(s, int_states, float_states)
    end if
    call mobbrmsd_restart(h &
                       &, s &
                       &, W &
                       &, cutoff=ropts(1) &
                       &, ub_cutoff=ropts(2) &
                       &, difflim=ropts(3) &
                       &, maxeval=iopts(1) &
                       &, difflim_absolute=difflim_absolute &
                       & )
    int_states = mobbrmsd_state_dump(s)
    float_states = mobbrmsd_state_dump_real(s)
    if (get_rotation) rotation = mobbrmsd_state_dump_rotation(s)
  end subroutine restart

  pure subroutine rotate_y(n_header &
                        &, n_int &
                        &, n_float &
                        &, n_rot &
                        &, header &
                        &, int_states &
                        &, float_states &
                        &, rotation &
                        &, Y &
                        & )
    integer(kind=ik), intent(in) :: n_header
    integer(kind=ik), intent(in) :: n_int
    integer(kind=ik), intent(in) :: n_float
    integer(kind=ik), intent(in) :: n_rot
    integer(kind=ik), intent(in) :: header(n_header)
    integer(kind=ik), intent(in) :: int_states(n_int)
    real(kind=rk), intent(in)    :: float_states(n_float)
    real(kind=rk), intent(in)    :: rotation(n_rot)
    real(kind=rk), intent(inout) :: Y(*)
    type(mobbrmsd)               :: h
    type(mobbrmsd_state)         :: s

    call mobbrmsd_load(h, header)
    call mobbrmsd_state_load(s, int_states, z=float_states, r=rotation)
    call mobbrmsd_swap_and_rotation(h, s, Y)

  end subroutine rotate_y

  pure subroutine permutation_indices(n_header &
                                   &, n_int &
                                   &, n_float &
                                   &, header &
                                   &, int_states &
                                   &, float_states &
                                   &, IX &
                                   & )
    integer(kind=ik), intent(in)    :: n_header
    integer(kind=ik), intent(in)    :: n_int
    integer(kind=ik), intent(in)    :: n_float
    integer(kind=ik), intent(in)    :: header(n_header)
    integer(kind=ik), intent(in)    :: int_states(n_int)
    real(kind=rk), intent(in)       :: float_states(n_float)
    integer(kind=ik), intent(inout) :: IX(*)
    type(mobbrmsd)                  :: h
    type(mobbrmsd_state)            :: s

    call mobbrmsd_load(h, header)
    call mobbrmsd_state_load(s, int_states, z=float_states)
    call mobbrmsd_swap_indices(h, s, IX, base=0_IK)

  end subroutine permutation_indices

  subroutine batch_run(n_reference &
                    &, n_target &
                    &, n_chunk &
                    &, n_lower &
                    &, n_header &
                    &, header &
                    &, X &
                    &, Y &
                    &, W &
                    &, ropts &
                    &, iopts &
                    &, remove_com &
                    &, sort_by_g &
                    &, difflim_absolute &
                    &, rmsd &
                    &, log_n_eval &
                    & )
    integer(kind=ik), intent(in)  :: n_reference
    integer(kind=ik), intent(in)  :: n_target
    integer(kind=ik), intent(in)  :: n_chunk
    integer(kind=ik), intent(in)  :: n_lower
    integer(kind=ik), intent(in)  :: n_header
    integer(kind=ik), intent(in)  :: header(n_header)
    real(kind=rk), intent(in)     :: X(*)
    real(kind=rk), intent(inout)  :: Y(*)
    real(kind=rk), intent(inout)  :: W(*)
    real(kind=rk), intent(in)     :: ropts(*) ! 1 cutoff 2 ub_cutoff 3 difflim
    integer(kind=ik), intent(in)  :: iopts(*) ! 1 maxeval
    logical, intent(in)           :: remove_com
    logical, intent(in)           :: sort_by_g
    logical, intent(in)           :: difflim_absolute
    real(kind=rk), intent(out)    :: rmsd(n_chunk)
    real(kind=rk), intent(out)    :: log_n_eval
    type(mobbrmsd)                :: h
    type(mobbrmsd_state)          :: s(n_chunk)
    integer(kind=ik)              :: i
    call mobbrmsd_load(h, header)
    call mobbrmsd_batch_run(n_reference &
                         &, n_target &
                         &, h &
                         &, s &
                         &, X &
                         &, Y &
                         &, W &
                         &, cutoff=ropts(1) &
                         &, ub_cutoff=ropts(2) &
                         &, difflim=ropts(3)&
                         &, maxeval=iopts(1) &
                         &, remove_com=remove_com &
                         &, sort_by_g=sort_by_g &
                         &, difflim_absolute=difflim_absolute &
                         &, n_lower=n_lower &
                         &, n_upper=n_lower + n_chunk - 1 &
                         &     )

    do concurrent(i=1:n_chunk)
      rmsd(i) = mobbrmsd_state_rmsd(s(i))
    end do
    log_n_eval = mobbrmsd_state_log_sum_n_eval(n_chunk, s)
  end subroutine batch_run

  subroutine batch_run_tri(n_target &
                        &, n_chunk &
                        &, n_lower &
                        &, n_header &
                        &, header &
                        &, X &
                        &, W &
                        &, ropts &
                        &, iopts &
                        &, remove_com &
                        &, sort_by_g &
                        &, difflim_absolute &
                        &, rmsd &
                        &, log_n_eval &
                        & )
    integer(kind=ik), intent(in)  :: n_target
    integer(kind=ik), intent(in)  :: n_chunk
    integer(kind=ik), intent(in)  :: n_lower
    integer(kind=ik), intent(in)  :: n_header
    integer(kind=ik), intent(in)  :: header(n_header)
    real(kind=rk), intent(in)     :: X(*)
    real(kind=rk), intent(inout)  :: W(*)
    real(kind=rk), intent(in)     :: ropts(*) ! 1 cutoff 2 ub_cutoff 3 difflim
    integer(kind=ik), intent(in)  :: iopts(*) ! 1 maxeval
    logical, intent(in)           :: remove_com
    logical, intent(in)           :: sort_by_g
    logical, intent(in)           :: difflim_absolute
    real(kind=rk), intent(out)    :: rmsd(n_chunk)
    real(kind=rk), intent(out)    :: log_n_eval
    type(mobbrmsd)                :: h
    type(mobbrmsd_state)          :: s(n_chunk)
    integer(kind=ik)              :: i
    call mobbrmsd_load(h, header)
    call mobbrmsd_batch_tri_run(n_target &
                             &, h &
                             &, s &
                             &, X &
                             &, W &
                             &, cutoff=ropts(1) &
                             &, ub_cutoff=ropts(2) &
                             &, difflim=ropts(3) &
                             &, maxeval=iopts(1) &
                             &, remove_com=remove_com &
                             &, sort_by_g=sort_by_g &
                             &, difflim_absolute=difflim_absolute &
                             &, n_lower=n_lower &
                             &, n_upper=n_lower + n_chunk - 1 &
                             & )
    do concurrent(i=1:SIZE(s))
      rmsd(i) = mobbrmsd_state_rmsd(s(i))
    end do
    log_n_eval = mobbrmsd_state_log_sum_n_eval(n_chunk, s)
  end subroutine batch_run_tri

  subroutine min_span_tree(n_target &
                        &, n_header &
                        &, header &
                        &, X &
                        &, ropts &
                        &, iopts &
                        &, remove_com &
                        &, sort_by_g &
                        &, verbose &
                        &, edges &
                        &, weights &
                        &, log_n_eval &
                        & )
    integer(kind=ik), intent(in)      :: n_target
    integer(kind=ik), intent(in)      :: n_header
    integer(kind=ik), intent(in)      :: header(n_header)
    real(kind=rk), intent(in)         :: X(*)
    real(kind=rk), intent(in)         :: ropts(*) ! 1 cutoff 2 ub_cutoff 3 difflim
    integer(kind=ik), intent(in)      :: iopts(*) ! 1 n_work
    logical, intent(in)               :: remove_com
    logical, intent(in)               :: sort_by_g
    logical, intent(in)               :: verbose
    integer(kind=ik), intent(out)     :: edges(2, n_target - 1)
    real(kind=rk), intent(out)        :: weights(n_target - 1)
    real(kind=rk), intent(out)        :: log_n_eval
    type(mobbrmsd)                    :: h

    call mobbrmsd_load(h, header)
    call mobbrmsd_min_span_tree(n_target &
                             &, h &
                             &, X &
                             &, n_work=iopts(1) &
                             &, remove_com=remove_com &
                             &, sort_by_g=sort_by_g &
                             &, verbose=verbose &
                             &, edges=edges &
                             &, weights=weights &
                             &, log_n_eval=log_n_eval &
                             &)

  end subroutine min_span_tree

!| Compute exact SO3 B&B RMSD from molecule spec seq(l) and coordinates X(*), Y(*).
!  Returns rmsd = sqrt(max(0, (G_total + 2*W(1)) / n_total_atoms)).
  subroutine so3_run_rmsd(l, seq, X, Y, greedy, rmsd)
    integer(IK), intent(in)  :: l
    integer(IK), intent(in)  :: seq(l)
    real(RK), intent(in)     :: X(*)
    real(RK), intent(in)     :: Y(*)
    logical,     intent(in)  :: greedy
    real(RK), intent(out)    :: rmsd

    type(so3_bb) :: solver
    type(so3_bb_mol_spec), allocatable :: spec(:)
    real(RK), allocatable    :: W(:)
    integer(IK), allocatable :: S(:)
    real(RK)    :: g_total
    integer(IK) :: n_total_atoms, n_kinds, k, i, n, m, s_, ns

    n_kinds = 0_IK
    i = 1_IK
    do while (i < l)
      n  = max(seq(i),         1_IK)
      s_ = max(seq(i + 2_IK),  1_IK)
      ns = n * (s_ - 1_IK)
      n_kinds = n_kinds + 1_IK
      i = i + 3_IK + ns
    end do

    allocate(spec(n_kinds))
    k = 0_IK
    i = 1_IK
    do while (i < l)
      k  = k + 1_IK
      n  = max(seq(i),         1_IK)
      m  = max(seq(i + 1_IK),  1_IK)
      s_ = max(seq(i + 2_IK),  1_IK)
      ns = n * (s_ - 1_IK)
      spec(k)%napm = n
      spec(k)%nmol = m
      spec(k)%nsym = s_
      if (s_ > 1_IK .and. ns > 0_IK) then
        allocate(spec(k)%sym(n, s_ - 1_IK))
        spec(k)%sym = RESHAPE(seq(i + 3_IK:i + 2_IK + ns), [n, s_ - 1_IK])
      end if
      i = i + 3_IK + ns
    end do

    call so3_bb_init(solver, n_kinds, spec)
    deallocate(spec)

    allocate(W(so3_bb_memsize(solver%q)))
    allocate(S(so3_bb_statsize(solver%q)))

    call so3_bb_setup(solver%q, W, S, X, Y)
    g_total       = so3_bb_gtotal(solver%q, W)
    n_total_atoms = so3_bb_total_natm(solver%q)

    call so3_bb_run_iso(solver%q, W, S, X, Y, greedy=greedy)

    if (n_total_atoms > 0_IK) then
      rmsd = sqrt(max(ZERO, (g_total + 2.0_RK * so3_bb_upperbound(solver%q, W)) &
                           & / real(n_total_atoms, RK)))
    else
      rmsd = ZERO
    end if

    deallocate(W, S)
    call so3_bb_destroy(solver)

  end subroutine so3_run_rmsd

!| Run SO3 iso_bb for one structural pair and return mobbrmsd_state-compatible arrays.
!  Fills istate(n_int)/rstate(n_float)/rotation(n_rot) with the same index layout used by
!  mobbrmsd_state: RECIPROCAL_OF_N, AUTOCORR, UPPERBOUND, LOWERBOUND, N_EVAL, LOG_RATIO,
!  ROTMAT.  LB equals UB because iso_bb terminates at proof-of-optimality.
!  rotation(1:9) is set only when get_rotation is .true. and n_rot >= 9.
  subroutine so3_run(l, seq, X, Y, greedy, get_rotation, n_int, n_float, n_rot, istate, rstate, rotation, ub_cutoff)
    integer(IK), intent(in)           :: l
    integer(IK), intent(in)           :: seq(l)
    real(RK),    intent(in)           :: X(*)
    real(RK),    intent(in)           :: Y(*)
    logical,     intent(in)           :: greedy
    logical,     intent(in)           :: get_rotation
    integer(IK), intent(in)           :: n_int, n_float, n_rot
    integer(IK), intent(out)          :: istate(n_int)
    real(RK),    intent(out)          :: rstate(n_float)
    real(RK),    intent(out)          :: rotation(n_rot)
    real(RK),    intent(in), optional :: ub_cutoff

    type(so3_bb)                       :: solver
    type(so3_bb_mol_spec), allocatable :: spec(:)
    real(RK),    allocatable                :: W(:)
    integer(IK), allocatable                :: S(:)
    real(RK)    :: g_total, ub, rmsd_val
    integer(IK) :: n_total_atoms, n_kinds, k, i, n, m, s_, ns, RT

    n_kinds = 0_IK; i = 1_IK
    do while (i < l)
      n  = max(seq(i),         1_IK)
      s_ = max(seq(i + 2_IK),  1_IK)
      ns = n * (s_ - 1_IK)
      n_kinds = n_kinds + 1_IK
      i = i + 3_IK + ns
    end do

    allocate(spec(n_kinds))
    k = 0_IK; i = 1_IK
    do while (i < l)
      k  = k + 1_IK
      n  = max(seq(i),         1_IK)
      m  = max(seq(i + 1_IK),  1_IK)
      s_ = max(seq(i + 2_IK),  1_IK)
      ns = n * (s_ - 1_IK)
      spec(k)%napm = n; spec(k)%nmol = m; spec(k)%nsym = s_
      if (s_ > 1_IK .and. ns > 0_IK) then
        allocate(spec(k)%sym(n, s_ - 1_IK))
        spec(k)%sym = RESHAPE(seq(i + 3_IK : i + 2_IK + ns), [n, s_ - 1_IK])
      end if
      i = i + 3_IK + ns
    end do

    call so3_bb_init(solver, n_kinds, spec)
    deallocate(spec)
    allocate(W(so3_bb_memsize(solver%q)))
    allocate(S(so3_bb_statsize(solver%q)))

    call so3_bb_setup(solver%q, W, S, X, Y)
    g_total       = so3_bb_gtotal(solver%q, W)
    n_total_atoms = so3_bb_total_natm(solver%q)
    if (present(ub_cutoff)) then
      call so3_bb_run_iso(solver%q, W, S, X, Y, greedy=greedy, ub_cutoff=ub_cutoff)
    else
      call so3_bb_run_iso(solver%q, W, S, X, Y, greedy=greedy)
    end if
    ub = so3_bb_upperbound(solver%q, W)

    !-- Pack state arrays (mobbrmsd_state layout, 1-indexed)
    rstate = ZERO
    if (n_total_atoms > 0_IK) then
      rstate(mobbrmsd_state_RECIPROCAL_OF_N) = ONE / real(n_total_atoms, RK)
      rmsd_val = sqrt(max(ZERO, (g_total + 2.0_RK * ub) / real(n_total_atoms, RK)))
    else
      rmsd_val = ZERO
    end if
    istate = 0_IK   ! IS_FINISHED_FLAG = 0 (finished)
    if (present(ub_cutoff)) then
      if (rmsd_val >= ub_cutoff) istate(n_int) = 1_IK  ! pruned: not finished
    end if
    rstate(mobbrmsd_state_INDEX_TO_AUTOCORR)   = g_total
    rstate(mobbrmsd_state_INDEX_TO_UPPERBOUND) = ub
    rstate(mobbrmsd_state_INDEX_TO_LOWERBOUND) = ub
    rstate(mobbrmsd_state_INDEX_TO_N_EVAL)     = real(iso_debug_last_nodes, RK)
    rstate(mobbrmsd_state_INDEX_TO_LOG_RATIO)  = ZERO
    RT = mobbrmsd_state_INDEX_TO_ROTMAT
    if (n_float >= RT + 3) rstate(RT : RT + 3) = reshape(iso_best_rot, [4])
    if (get_rotation .and. n_rot >= 4) then
      rotation(1:4) = reshape(iso_best_rot, [4])
    else
      rotation = ZERO
    end if

    deallocate(W, S)
    call so3_bb_destroy(solver)

  end subroutine so3_run

!| Batch SO3 B&B run over n_reference x n_target pairs.
!  Returns rmsd(n_chunk) and log_n_eval (= log(n_chunk)).
  subroutine so3_batch_run(l, seq, n_reference, n_target, n_chunk, n_lower, X, Y, greedy, rmsd, log_n_eval)
    integer(IK), intent(in)  :: l
    integer(IK), intent(in)  :: seq(l)
    integer(IK), intent(in)  :: n_reference
    integer(IK), intent(in)  :: n_target
    integer(IK), intent(in)  :: n_chunk
    integer(IK), intent(in)  :: n_lower
    real(RK), intent(in)     :: X(*)
    real(RK), intent(in)     :: Y(*)
    logical, intent(in)      :: greedy
    real(RK), intent(out)    :: rmsd(n_chunk)
    real(RK), intent(out)    :: log_n_eval

    type(so3_bb)                        :: solver
    type(so3_bb_mol_spec), allocatable  :: spec(:)
    type(mobbrmsd_state), allocatable   :: state(:)
    real(RK), allocatable               :: W(:)
    integer(IK)                         :: n_kinds, k, i, n, m, s_, ns, ldw, nth

    n_kinds = 0_IK; i = 1_IK
    do while (i < l)
      n = max(seq(i), 1_IK); s_ = max(seq(i + 2_IK), 1_IK); ns = n * (s_ - 1_IK)
      n_kinds = n_kinds + 1_IK; i = i + 3_IK + ns
    end do
    allocate (spec(n_kinds))
    k = 0_IK; i = 1_IK
    do while (i < l)
      k = k + 1_IK; n = max(seq(i), 1_IK); m = max(seq(i + 1_IK), 1_IK)
      s_ = max(seq(i + 2_IK), 1_IK); ns = n * (s_ - 1_IK)
      spec(k)%napm = n; spec(k)%nmol = m; spec(k)%nsym = s_
      if (s_ > 1_IK .and. ns > 0_IK) then
        allocate (spec(k)%sym(n, s_ - 1_IK))
        spec(k)%sym = RESHAPE(seq(i + 3_IK:i + 2_IK + ns), [n, s_ - 1_IK])
      end if
      i = i + 3_IK + ns
    end do
    call so3_bb_init(solver, n_kinds, spec)
    deallocate (spec)

    ldw = so3_bb_memsize(solver%q)
    nth = 1_IK
    !$omp parallel
    if (omp_get_thread_num() == 0) nth = omp_get_num_threads()
    !$omp end parallel
    allocate (state(n_chunk))
    allocate (W(ldw * nth))

    call mobbrmsd_so3_batch_run(n_reference, n_target, solver, state, X, Y, W, &
   &                            greedy=greedy, n_lower=n_lower, n_upper=n_lower + n_chunk - 1_IK)
    do k = 1, n_chunk
      rmsd(k) = mobbrmsd_state_rmsd(state(k))
    end do
    log_n_eval = mobbrmsd_state_log_sum_n_eval(n_chunk, state)

    deallocate (state, W)
    call so3_bb_destroy(solver)
  end subroutine so3_batch_run

!| Triangular batch SO3 B&B run over all pairs of n_target structures.
!  Returns rmsd(n_chunk) and log_n_eval (= log of total B&B node evaluations).
  subroutine so3_batch_run_tri(l, seq, n_target, n_chunk, n_lower, X, greedy, rmsd, log_n_eval)
    integer(IK), intent(in)  :: l
    integer(IK), intent(in)  :: seq(l)
    integer(IK), intent(in)  :: n_target
    integer(IK), intent(in)  :: n_chunk
    integer(IK), intent(in)  :: n_lower
    real(RK), intent(in)     :: X(*)
    logical, intent(in)      :: greedy
    real(RK), intent(out)    :: rmsd(n_chunk)
    real(RK), intent(out)    :: log_n_eval

    type(so3_bb)                        :: solver
    type(so3_bb_mol_spec), allocatable  :: spec(:)
    type(mobbrmsd_state), allocatable   :: state(:)
    real(RK), allocatable               :: W(:)
    integer(IK)                         :: n_kinds, k, i, n, m, s_, ns, ldw, nth

    n_kinds = 0_IK; i = 1_IK
    do while (i < l)
      n = max(seq(i), 1_IK); s_ = max(seq(i + 2_IK), 1_IK); ns = n * (s_ - 1_IK)
      n_kinds = n_kinds + 1_IK; i = i + 3_IK + ns
    end do
    allocate (spec(n_kinds))
    k = 0_IK; i = 1_IK
    do while (i < l)
      k = k + 1_IK; n = max(seq(i), 1_IK); m = max(seq(i + 1_IK), 1_IK)
      s_ = max(seq(i + 2_IK), 1_IK); ns = n * (s_ - 1_IK)
      spec(k)%napm = n; spec(k)%nmol = m; spec(k)%nsym = s_
      if (s_ > 1_IK .and. ns > 0_IK) then
        allocate (spec(k)%sym(n, s_ - 1_IK))
        spec(k)%sym = RESHAPE(seq(i + 3_IK:i + 2_IK + ns), [n, s_ - 1_IK])
      end if
      i = i + 3_IK + ns
    end do
    call so3_bb_init(solver, n_kinds, spec)
    deallocate (spec)

    ldw = so3_bb_memsize(solver%q)
    nth = 1_IK
    !$omp parallel
    if (omp_get_thread_num() == 0) nth = omp_get_num_threads()
    !$omp end parallel
    allocate (state(n_chunk))
    allocate (W(ldw * nth))

    call mobbrmsd_so3_batch_tri_run(n_target, solver, state, X, W, &
   &                                greedy=greedy, n_lower=n_lower, n_upper=n_lower + n_chunk - 1_IK)
    do k = 1, n_chunk
      rmsd(k) = mobbrmsd_state_rmsd(state(k))
    end do
    log_n_eval = mobbrmsd_state_log_sum_n_eval(n_chunk, state)

    deallocate (state, W)
    call so3_bb_destroy(solver)
  end subroutine so3_batch_run_tri

!| Exact minimum spanning tree via 2-pass SO3 B&B.
  subroutine so3_min_span_tree(l, seq, n_target, n_tri, X, edges, weights, log_n_eval, n_eval_per_pair)
    integer(IK), intent(in)  :: l
    integer(IK), intent(in)  :: seq(l)
    integer(IK), intent(in)  :: n_target
    integer(IK), intent(in)  :: n_tri
    real(RK), intent(in)     :: X(*)
    integer(IK), intent(out) :: edges(2, n_target - 1)
    real(RK), intent(out)    :: weights(n_target - 1)
    real(RK), intent(out)    :: log_n_eval
    integer(IK), intent(out) :: n_eval_per_pair(n_tri)

    type(so3_bb)                        :: solver
    type(so3_bb_mol_spec), allocatable  :: spec(:)
    integer(IK)                         :: n_kinds, k, i, n, m, s_, ns

    n_kinds = 0_IK; i = 1_IK
    do while (i < l)
      n = max(seq(i), 1_IK); s_ = max(seq(i + 2_IK), 1_IK); ns = n * (s_ - 1_IK)
      n_kinds = n_kinds + 1_IK; i = i + 3_IK + ns
    end do
    allocate (spec(n_kinds))
    k = 0_IK; i = 1_IK
    do while (i < l)
      k = k + 1_IK; n = max(seq(i), 1_IK); m = max(seq(i + 1_IK), 1_IK)
      s_ = max(seq(i + 2_IK), 1_IK); ns = n * (s_ - 1_IK)
      spec(k)%napm = n; spec(k)%nmol = m; spec(k)%nsym = s_
      if (s_ > 1_IK .and. ns > 0_IK) then
        allocate (spec(k)%sym(n, s_ - 1_IK))
        spec(k)%sym = RESHAPE(seq(i + 3_IK:i + 2_IK + ns), [n, s_ - 1_IK])
      end if
      i = i + 3_IK + ns
    end do
    call so3_bb_init(solver, n_kinds, spec)
    deallocate (spec)

    call mobbrmsd_so3_min_span_tree(n_target, solver, X, &
   &                                edges=edges, weights=weights, log_n_eval=log_n_eval, &
   &                                n_eval_per_pair=n_eval_per_pair)

    call so3_bb_destroy(solver)
  end subroutine so3_min_span_tree

!| Exact minimum spanning tree via incremental SO3 B&B (Kruskal variant).
  subroutine so3_kruskal_mst(l, seq, n_target, n_tri, X, edges, weights, log_n_eval, n_eval_per_pair, n_piv)
    integer(IK), intent(in)  :: l
    integer(IK), intent(in)  :: seq(l)
    integer(IK), intent(in)  :: n_target
    integer(IK), intent(in)  :: n_tri
    real(RK), intent(in)     :: X(*)
    integer(IK), intent(out) :: edges(2, n_target - 1)
    real(RK), intent(out)    :: weights(n_target - 1)
    real(RK), intent(out)    :: log_n_eval
    integer(IK), intent(out) :: n_eval_per_pair(n_tri)
    integer(IK), intent(in)  :: n_piv
    !f2py integer intent(in), optional :: n_piv = 0

    type(so3_bb)                        :: solver
    type(so3_bb_mol_spec), allocatable  :: spec(:)
    integer(IK)                         :: n_kinds, k, i, n, m, s_, ns

    n_kinds = 0_IK; i = 1_IK
    do while (i < l)
      n = max(seq(i), 1_IK); s_ = max(seq(i + 2_IK), 1_IK); ns = n * (s_ - 1_IK)
      n_kinds = n_kinds + 1_IK; i = i + 3_IK + ns
    end do
    allocate (spec(n_kinds))
    k = 0_IK; i = 1_IK
    do while (i < l)
      k = k + 1_IK; n = max(seq(i), 1_IK); m = max(seq(i + 1_IK), 1_IK)
      s_ = max(seq(i + 2_IK), 1_IK); ns = n * (s_ - 1_IK)
      spec(k)%napm = n; spec(k)%nmol = m; spec(k)%nsym = s_
      if (s_ > 1_IK .and. ns > 0_IK) then
        allocate (spec(k)%sym(n, s_ - 1_IK))
        spec(k)%sym = RESHAPE(seq(i + 3_IK:i + 2_IK + ns), [n, s_ - 1_IK])
      end if
      i = i + 3_IK + ns
    end do
    call so3_bb_init(solver, n_kinds, spec)
    deallocate (spec)

    call mobbrmsd_so3_kruskal_mst(n_target, solver, X, &
   &                              edges=edges, weights=weights, log_n_eval=log_n_eval, &
   &                              n_eval_per_pair=n_eval_per_pair, n_piv=n_piv)

    call so3_bb_destroy(solver)
  end subroutine so3_kruskal_mst

!| Exact minimum spanning tree via sequential Prim B&B.
  subroutine so3_prim_mst(l, seq, n_target, n_tri, X, edges, weights, log_n_eval, n_eval_per_pair, &
                        & n_piv, use_dyn_piv, use_vpt, use_fps)
    integer(IK), intent(in)  :: l
    integer(IK), intent(in)  :: seq(l)
    integer(IK), intent(in)  :: n_target
    integer(IK), intent(in)  :: n_tri
    real(RK), intent(in)     :: X(*)
    integer(IK), intent(out) :: edges(2, n_target - 1)
    real(RK), intent(out)    :: weights(n_target - 1)
    real(RK), intent(out)    :: log_n_eval
    integer(IK), intent(out) :: n_eval_per_pair(n_tri)
    integer(IK), intent(in)  :: n_piv
    !f2py integer intent(in), optional :: n_piv = 0
    integer(IK), intent(in)  :: use_dyn_piv
    !f2py integer intent(in), optional :: use_dyn_piv = 0
    !! 0 = disabled, 1 = enable dynamic pivot (confirmed RMSDs as adaptive pivots)
    integer(IK), intent(in)  :: use_vpt
    !f2py integer intent(in), optional :: use_vpt = 0
    !! 0 = disabled, 1 = enable 1-level VP-tree group-skip (requires n_piv >= 1)
    integer(IK), intent(in)  :: use_fps
    !f2py integer intent(in), optional :: use_fps = 0
    !! 0 = use first k_piv structures as pivots, 1 = greedy farthest-point sampling

    type(so3_bb)                        :: solver
    type(so3_bb_mol_spec), allocatable  :: spec(:)
    integer(IK)                         :: n_kinds, k, i, n, m, s_, ns

    n_kinds = 0_IK; i = 1_IK
    do while (i < l)
      n = max(seq(i), 1_IK); s_ = max(seq(i + 2_IK), 1_IK); ns = n * (s_ - 1_IK)
      n_kinds = n_kinds + 1_IK; i = i + 3_IK + ns
    end do
    allocate (spec(n_kinds))
    k = 0_IK; i = 1_IK
    do while (i < l)
      k = k + 1_IK; n = max(seq(i), 1_IK); m = max(seq(i + 1_IK), 1_IK)
      s_ = max(seq(i + 2_IK), 1_IK); ns = n * (s_ - 1_IK)
      spec(k)%napm = n; spec(k)%nmol = m; spec(k)%nsym = s_
      if (s_ > 1_IK .and. ns > 0_IK) then
        allocate (spec(k)%sym(n, s_ - 1_IK))
        spec(k)%sym = RESHAPE(seq(i + 3_IK:i + 2_IK + ns), [n, s_ - 1_IK])
      end if
      i = i + 3_IK + ns
    end do
    call so3_bb_init(solver, n_kinds, spec)
    deallocate (spec)

    call mobbrmsd_so3_prim_mst(n_target, solver, X, &
   &                           edges=edges, weights=weights, log_n_eval=log_n_eval, &
   &                           n_eval_per_pair=n_eval_per_pair, n_piv=n_piv, &
   &                           use_dyn_piv=(use_dyn_piv /= 0_IK), &
   &                           use_vpt=(use_vpt /= 0_IK), &
   &                           use_fps=(use_fps /= 0_IK))

    call so3_bb_destroy(solver)
  end subroutine so3_prim_mst

!| Exact minimum spanning tree via Borůvka B&B.
  subroutine so3_boruvka_mst(l, seq, n_target, n_tri, X, edges, weights, log_n_eval, n_eval_per_pair, n_piv)
    integer(IK), intent(in)  :: l
    integer(IK), intent(in)  :: seq(l)
    integer(IK), intent(in)  :: n_target
    integer(IK), intent(in)  :: n_tri
    real(RK), intent(in)     :: X(*)
    integer(IK), intent(out) :: edges(2, n_target - 1)
    real(RK), intent(out)    :: weights(n_target - 1)
    real(RK), intent(out)    :: log_n_eval
    integer(IK), intent(out) :: n_eval_per_pair(n_tri)
    integer(IK), intent(in)  :: n_piv
    !f2py integer intent(in), optional :: n_piv = 0

    type(so3_bb)                        :: solver
    type(so3_bb_mol_spec), allocatable  :: spec(:)
    integer(IK)                         :: n_kinds, k, i, n, m, s_, ns

    n_kinds = 0_IK; i = 1_IK
    do while (i < l)
      n = max(seq(i), 1_IK); s_ = max(seq(i + 2_IK), 1_IK); ns = n * (s_ - 1_IK)
      n_kinds = n_kinds + 1_IK; i = i + 3_IK + ns
    end do
    allocate (spec(n_kinds))
    k = 0_IK; i = 1_IK
    do while (i < l)
      k = k + 1_IK; n = max(seq(i), 1_IK); m = max(seq(i + 1_IK), 1_IK)
      s_ = max(seq(i + 2_IK), 1_IK); ns = n * (s_ - 1_IK)
      spec(k)%napm = n; spec(k)%nmol = m; spec(k)%nsym = s_
      if (s_ > 1_IK .and. ns > 0_IK) then
        allocate (spec(k)%sym(n, s_ - 1_IK))
        spec(k)%sym = RESHAPE(seq(i + 3_IK:i + 2_IK + ns), [n, s_ - 1_IK])
      end if
      i = i + 3_IK + ns
    end do
    call so3_bb_init(solver, n_kinds, spec)
    deallocate (spec)

    call mobbrmsd_so3_boruvka_mst(n_target, solver, X, &
   &                              edges=edges, weights=weights, log_n_eval=log_n_eval, &
   &                              n_eval_per_pair=n_eval_per_pair, n_piv=n_piv)

    call so3_bb_destroy(solver)
  end subroutine so3_boruvka_mst

  !| Return node counts from the last bb_list_so3_run_iso call.
  !  n_iso: nodes visited by IsometryOpt B&B (iso_debug_last_nodes)
  !  n_dfs: always 0 (DFS SO3 removed)
  subroutine so3_get_last_node_counts(n_iso, n_dfs)
    integer(IK), intent(out) :: n_iso
    integer(IK), intent(out) :: n_dfs
    n_iso = iso_debug_last_nodes
    n_dfs = 0_IK
  end subroutine so3_get_last_node_counts

!| Compute the interval upper bound: max_{θ ∈ [theta1,theta2], σ} Σ_i (A_iσ(i) cosθ + B_iσ(i) sinθ).
!  Returns the LAP(F_interval) value: max_σ Σ_i F_interval[i,σ(i)],
!  where F_interval[i,j] = max_{θ ∈ [theta1,theta2]} (A_ij cosθ + B_ij sinθ).
  subroutine so2_constrained_ub(l, seq, X, Y, theta1, theta2, ub_out)
    integer(IK), intent(in)  :: l
    integer(IK), intent(in)  :: seq(l)
    real(RK),    intent(in)  :: X(*), Y(*)
    real(RK),    intent(in)  :: theta1, theta2
    real(RK),    intent(out) :: ub_out

    type(so3_bb)                      :: solver
    type(so3_bb_mol_spec), allocatable :: spec(:)
    real(RK),    allocatable          :: W(:)
    integer(IK), allocatable          :: S(:)
    integer(IK) :: n_kinds, k, i, n, m, s_, ns

    n_kinds = 0_IK; i = 1_IK
    do while (i < l)
      n  = max(seq(i),         1_IK)
      s_ = max(seq(i + 2_IK),  1_IK)
      ns = n * (s_ - 1_IK)
      n_kinds = n_kinds + 1_IK
      i = i + 3_IK + ns
    end do

    allocate(spec(n_kinds))
    k = 0_IK; i = 1_IK
    do while (i < l)
      k  = k + 1_IK
      n  = max(seq(i),         1_IK)
      m  = max(seq(i + 1_IK),  1_IK)
      s_ = max(seq(i + 2_IK),  1_IK)
      ns = n * (s_ - 1_IK)
      spec(k)%napm = n; spec(k)%nmol = m; spec(k)%nsym = s_
      if (s_ > 1_IK .and. ns > 0_IK) then
        allocate(spec(k)%sym(n, s_ - 1_IK))
        spec(k)%sym = RESHAPE(seq(i + 3_IK:i + 2_IK + ns), [n, s_ - 1_IK])
      end if
      i = i + 3_IK + ns
    end do

    call so3_bb_init(solver, n_kinds, spec)
    deallocate(spec)

    allocate(W(so3_bb_memsize(solver%q)))
    allocate(S(so3_bb_statsize(solver%q)))

    call so3_bb_setup(solver%q, W, S, X, Y)
    call so3_bb_constrained_ub(solver%q, W, so3_bb_total_nmol(solver%q), theta1, theta2, ub_out)

    deallocate(W, S)
    call so3_bb_destroy(solver)
  end subroutine so2_constrained_ub

!| Run σ-DFS B&B (so3_bb_run_dfs) for one structural pair; return RMSD.
!  Equivalent to so3_run_rmsd but branches on permutations (σ-DFS) rather
!  than angle intervals.  Uses F_max = √(A²+B²) as UB cost per pair.
  subroutine so2_run_dfs(l, seq, X, Y, greedy, rmsd)
    integer(IK), intent(in)  :: l
    integer(IK), intent(in)  :: seq(l)
    real(RK),    intent(in)  :: X(*)
    real(RK),    intent(in)  :: Y(*)
    logical,     intent(in)  :: greedy
    real(RK),    intent(out) :: rmsd

    type(so3_bb)                        :: solver
    type(so3_bb_mol_spec), allocatable  :: spec(:)
    real(RK),    allocatable            :: W(:)
    integer(IK), allocatable            :: S(:)
    real(RK)    :: g_total
    integer(IK) :: n_total_atoms, n_kinds, k, i, n, m, s_, ns

    n_kinds = 0_IK; i = 1_IK
    do while (i < l)
      n  = max(seq(i),        1_IK)
      s_ = max(seq(i + 2_IK), 1_IK)
      ns = n * (s_ - 1_IK)
      n_kinds = n_kinds + 1_IK
      i = i + 3_IK + ns
    end do

    allocate(spec(n_kinds))
    k = 0_IK; i = 1_IK
    do while (i < l)
      k  = k + 1_IK
      n  = max(seq(i),        1_IK)
      m  = max(seq(i + 1_IK), 1_IK)
      s_ = max(seq(i + 2_IK), 1_IK)
      ns = n * (s_ - 1_IK)
      spec(k)%napm = n; spec(k)%nmol = m; spec(k)%nsym = s_
      if (s_ > 1_IK .and. ns > 0_IK) then
        allocate(spec(k)%sym(n, s_ - 1_IK))
        spec(k)%sym = RESHAPE(seq(i + 3_IK:i + 2_IK + ns), [n, s_ - 1_IK])
      end if
      i = i + 3_IK + ns
    end do

    call so3_bb_init(solver, n_kinds, spec)
    deallocate(spec)

    allocate(W(so3_bb_memsize(solver%q)))
    allocate(S(so3_bb_statsize(solver%q)))

    call so3_bb_setup(solver%q, W, S, X, Y)
    g_total       = so3_bb_gtotal(solver%q, W)
    n_total_atoms = so3_bb_total_natm(solver%q)

    call so3_bb_run_dfs(solver%q, W, S)

    if (n_total_atoms > 0_IK) then
      rmsd = sqrt(max(ZERO, (g_total + 2.0_RK * so3_bb_upperbound(solver%q, W)) &
                           & / real(n_total_atoms, RK)))
    else
      rmsd = ZERO
    end if

    deallocate(W, S)
    call so3_bb_destroy(solver)
  end subroutine so2_run_dfs

end module driver_so2
