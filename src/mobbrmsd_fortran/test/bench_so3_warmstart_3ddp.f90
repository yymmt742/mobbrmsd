!| Benchmark: SO3 B&B comparison (iso_bb vs so3_cuf_bb).
!
!  Runs iso_bb and so3_cuf_bb for nmol=NM_MIN..NM_MAX (napm=1, nsym=1).
!  Reports median nodes and median ms (min/max) for each algorithm.
program bench_so3_warmstart_3ddp
  use mod_params, only: IK, RK, RZERO
  use mod_dimspec_functions, only: D
  use mod_so3_bb, only: so3_bb, so3_bb_mol_spec, so3_bb_init, so3_bb_total_natm, &
    so3_bb_memsize, so3_bb_statsize, so3_bb_setup, &
    so3_bb_run_iso, so3_bb_run_cuf, so3_bb_destroy, &
    iso_debug_last_nodes, iso_debug_warmstart_val, iso_debug_sum_sq, &
    iso_debug_ao_count, iso_debug_val_improve
  implicit none

  integer, parameter :: N_SCALE = 3
  integer, parameter :: NM_MAX  = 8
  integer, parameter :: NM_MIN  = 4

  integer :: nmol
  real    :: nodes_iso(N_SCALE), ms_iso(N_SCALE)
  real    :: nodes_cuf(N_SCALE), ms_cuf(N_SCALE)

  write(*, '(a4, a14, a10, a10, a14, a10, a10)') &
    'nm', 'nodes_iso', 'ms_iso', 'mn_iso', 'nodes_cuf', 'ms_cuf', 'mn_cuf'
  write(*, '(a)') repeat('-', 76)

  do nmol = NM_MIN, NM_MAX
    call run_scale(nmol, N_SCALE, nodes_iso, ms_iso, nodes_cuf, ms_cuf)
    call print_row(nmol, N_SCALE, nodes_iso, ms_iso, nodes_cuf, ms_cuf)
  end do

contains

  subroutine run_scale(nmol_in, n, out_nd_iso, out_ms_iso, out_nd_cuf, out_ms_cuf)
    integer, intent(in)   :: nmol_in, n
    real,    intent(out)  :: out_nd_iso(n), out_ms_iso(n)
    real,    intent(out)  :: out_nd_cuf(n), out_ms_cuf(n)
    type(so3_bb)         :: b
    type(so3_bb_mol_spec) :: spec(1)
    real(RK), allocatable :: W(:), X(:), Y(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: natm_total, itrial
    real :: t0, t1
    real(RK) :: val_iso, val_cuf, opt_iso, opt_cuf

    spec(1)%nmol = int(nmol_in, IK); spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b, 1_IK, spec)
    natm_total = D * so3_bb_total_natm(b%q)
    allocate(W(so3_bb_memsize(b%q)), S(so3_bb_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))

    do itrial = 1, n
      call fill_coords(nmol_in, itrial * 100 + nmol_in, X, Y)

      ! --- iso_bb ---
      call so3_bb_setup(b%q, W, S, X, Y)
      call cpu_time(t0)
      call so3_bb_run_iso(b%q, W, S, X, Y)
      call cpu_time(t1)
      out_nd_iso(itrial) = real(iso_debug_last_nodes)
      out_ms_iso(itrial) = (t1 - t0) * 1000.0
      val_iso = iso_debug_warmstart_val
      opt_iso = -W(1)   ! final optimal val = -W(W_UPPERBOUND)
      write(*, '(a,i4,a,f12.7,a,f12.7,a,i8,a,i8)') &
        '  iso seed=', itrial*100+nmol_in, &
        '  ws=', real(val_iso, 8), '  opt=', real(opt_iso, 8), &
        '  ao=', int(iso_debug_ao_count), &
        '  impr=', int(iso_debug_val_improve)

      ! --- so3_cuf_bb ---
      ! Reset W/S so cuf_bb runs independently (same start as iso_bb).
      call so3_bb_setup(b%q, W, S, X, Y)
      call cpu_time(t0)
      call so3_bb_run_cuf(b%q, W, S, X, Y, max_iter=100000_IK)
      call cpu_time(t1)
      out_nd_cuf(itrial) = real(iso_debug_last_nodes)
      out_ms_cuf(itrial) = (t1 - t0) * 1000.0
      val_cuf = iso_debug_warmstart_val
      opt_cuf = -W(1)   ! final optimal val
      write(*, '(a,i4,a,f12.7,a,f12.7,a,i8,a,i8,a,l1)') &
        '  cuf seed=', itrial*100+nmol_in, &
        '  ws=', real(val_cuf, 8), '  opt=', real(opt_cuf, 8), &
        '  ao=', int(iso_debug_ao_count), &
        '  impr=', int(iso_debug_val_improve), &
        '  match=', abs(opt_iso - opt_cuf) < 1.0E-5_RK
    end do

    deallocate(W, S, X, Y)
    call so3_bb_destroy(b)
  end subroutine run_scale

  subroutine print_row(nmol_in, n, nd_iso, ms_iso, nd_cuf, ms_cuf)
    integer, intent(in) :: nmol_in, n
    real,    intent(in) :: nd_iso(n), ms_iso(n), nd_cuf(n), ms_cuf(n)
    real :: sni(n), smi(n), snc(n), smc(n)
    real :: med_ni, med_mi, min_mi, med_nc, med_mc, min_mc
    sni = nd_iso; smi = ms_iso; snc = nd_cuf; smc = ms_cuf
    call sortf(n, sni); call sortf(n, smi)
    call sortf(n, snc); call sortf(n, smc)
    med_ni = sni((n+1)/2); med_mi = smi((n+1)/2); min_mi = smi(1)
    med_nc = snc((n+1)/2); med_mc = smc((n+1)/2); min_mc = smc(1)
    write(*, '(i4, f14.0, f10.3, f10.3, f14.0, f10.3, f10.3)') &
      nmol_in, med_ni, med_mi, min_mi, med_nc, med_mc, min_mc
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
