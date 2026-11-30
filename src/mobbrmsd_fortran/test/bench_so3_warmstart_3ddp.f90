!| Benchmark: AO warmstart vs greedy warmstart for joint sigma-SO3 B&B.
!
!  Runs both variants for nmol=2..15 (napm=1, nsym=1, 7 trials each).
!  Reports median nodes and median ms (min/max) for each.
program bench_so3_warmstart_3ddp
  use mod_params, only: IK, RK, RZERO
  use mod_dimspec_functions, only: D
  use mod_bb_list_so3
  implicit none

  integer, parameter :: N_SCALE = 7
  integer, parameter :: NM_MAX  = 15

  integer :: nmol
  real    :: nodes_ao(N_SCALE), ms_ao(N_SCALE)
  real    :: nodes_gr(N_SCALE), ms_gr(N_SCALE)

  write(*, '(a4, a14, a10, a10, a10, a14, a10, a10, a10)') &
    'nm', 'nodes_ao', 'ms_ao', 'mn_ao', 'mx_ao', 'nodes_gr', 'ms_gr', 'mn_gr', 'mx_gr'
  write(*, '(a)') repeat('-', 92)

  do nmol = 2, NM_MAX
    call run_scale(nmol, N_SCALE, .false., nodes_ao, ms_ao)
    call run_scale(nmol, N_SCALE, .true.,  nodes_gr, ms_gr)
    call print_row(nmol, N_SCALE, nodes_ao, ms_ao, nodes_gr, ms_gr)
  end do

contains

  subroutine run_scale(nmol_in, n, use_greedy, out_nodes, out_ms)
    integer, intent(in)   :: nmol_in, n
    logical, intent(in)   :: use_greedy
    real,    intent(out)  :: out_nodes(n), out_ms(n)
    type(bb_list_so3)         :: b
    type(bb_list_so3_mol_spec) :: spec(1)
    real(RK), allocatable :: W(:), X(:), Y(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: natm_total, itrial
    real :: t0, t1

    spec(1)%nmol = int(nmol_in, IK); spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call bb_list_so3_init(b, 1_IK, spec)
    natm_total = D * bb_list_so3_total_natm(b%q)
    allocate(W(bb_list_so3_memsize(b%q)), S(bb_list_so3_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))

    do itrial = 1, n
      call fill_coords(nmol_in, itrial * 100 + nmol_in, X, Y)
      call bb_list_so3_setup(b%q, W, S, X, Y)
      call cpu_time(t0)
      if (use_greedy) then
        call bb_list_so3_run(b%q, W, S, greedy=.true.)
      else
        call bb_list_so3_run_iso(b%q, W, S, X, Y)
      end if
      call cpu_time(t1)
      out_nodes(itrial) = real(iso_debug_last_nodes)
      out_ms(itrial)    = (t1 - t0) * 1000.0
    end do

    deallocate(W, S, X, Y)
    call bb_list_so3_destroy(b)
  end subroutine run_scale

  subroutine print_row(nmol_in, n, nd_ao, ms_ao, nd_gr, ms_gr)
    integer, intent(in) :: nmol_in, n
    real,    intent(in) :: nd_ao(n), ms_ao(n), nd_gr(n), ms_gr(n)
    real :: sn_ao(n), sm_ao(n), sn_gr(n), sm_gr(n)
    real :: med_n_ao, med_m_ao, min_m_ao, max_m_ao
    real :: med_n_gr, med_m_gr, min_m_gr, max_m_gr
    sn_ao = nd_ao; sm_ao = ms_ao; sn_gr = nd_gr; sm_gr = ms_gr
    call sortf(n, sn_ao); call sortf(n, sm_ao)
    call sortf(n, sn_gr); call sortf(n, sm_gr)
    med_n_ao = sn_ao((n+1)/2); med_m_ao = sm_ao((n+1)/2)
    min_m_ao = sm_ao(1);       max_m_ao = sm_ao(n)
    med_n_gr = sn_gr((n+1)/2); med_m_gr = sm_gr((n+1)/2)
    min_m_gr = sm_gr(1);       max_m_gr = sm_gr(n)
    write(*, '(i4, f14.0, f10.3, f10.3, f10.3, f14.0, f10.3, f10.3, f10.3)') &
      nmol_in, med_n_ao, med_m_ao, min_m_ao, max_m_ao, &
               med_n_gr, med_m_gr, min_m_gr, max_m_gr
    flush(6)
  end subroutine print_row

  subroutine fill_coords(nmol_in, seed, X, Y)
    integer, intent(in)   :: nmol_in, seed
    real(RK), intent(out) :: X(*), Y(*)
    integer :: i
    real(RK) :: s
    s = real(mod(seed * 1664525 + 1013904223, 2**30), RK)
    do i = 1, 3 * nmol_in
      s = mod(s * 1664525.0_RK + 1013904223.0_RK, 2.0_RK**30)
      X(i) = (s / 2.0_RK**30) * 4.0_RK - 2.0_RK
      s = mod(s * 1664525.0_RK + 1013904223.0_RK, 2.0_RK**30)
      Y(i) = (s / 2.0_RK**30) * 4.0_RK - 2.0_RK
    end do
    s = RZERO; do i = 1, nmol_in; s = s + X(3*i-2); end do; s = s / nmol_in
    do i = 1, nmol_in; X(3*i-2) = X(3*i-2) - s; end do
    s = RZERO; do i = 1, nmol_in; s = s + X(3*i-1); end do; s = s / nmol_in
    do i = 1, nmol_in; X(3*i-1) = X(3*i-1) - s; end do
    s = RZERO; do i = 1, nmol_in; s = s + X(3*i  ); end do; s = s / nmol_in
    do i = 1, nmol_in; X(3*i  ) = X(3*i  ) - s; end do
    s = RZERO; do i = 1, nmol_in; s = s + Y(3*i-2); end do; s = s / nmol_in
    do i = 1, nmol_in; Y(3*i-2) = Y(3*i-2) - s; end do
    s = RZERO; do i = 1, nmol_in; s = s + Y(3*i-1); end do; s = s / nmol_in
    do i = 1, nmol_in; Y(3*i-1) = Y(3*i-1) - s; end do
    s = RZERO; do i = 1, nmol_in; s = s + Y(3*i  ); end do; s = s / nmol_in
    do i = 1, nmol_in; Y(3*i  ) = Y(3*i  ) - s; end do
  end subroutine fill_coords

  subroutine sortf(n, a)
    integer, intent(in) :: n
    real, intent(inout) :: a(n)
    integer :: i, j
    real :: tmp
    do i = 2, n
      tmp = a(i); j = i - 1
      do while (j >= 1)
        if (a(j) <= tmp) exit
        a(j+1) = a(j); j = j - 1
      end do
      a(j+1) = tmp
    end do
  end subroutine sortf

end program bench_so3_warmstart_3ddp
