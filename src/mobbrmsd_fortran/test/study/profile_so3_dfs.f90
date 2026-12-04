!| Sanity + scaling benchmark for joint sigma-SO3 DFS B&B (dfs_so3_joint).
!
!  Phase 1: Correctness (nmol=2..7, napm=1, nsym=1)
!    For each nmol, run N_SANITY trials and compare B&B result to brute-force.
!    Prints SANITY PASS/FAIL per trial, plus a summary line.
!
!  Phase 2: Scaling (nmol=2..15, napm=1, nsym=1)
!    For each nmol, run N_SCALE trials.
!    Prints SCALE nmol=N  med_nodes=M  med_ms=T  min_ms=T  max_ms=T
!
!  Relies on iso_debug_last_nodes (set by dfs_so3_joint after every call).
program profile_so3_dfs
  use mod_params, only: IK, RK, RZERO, RHUGE
  use mod_dimspec_functions, only: D
  use mod_so3_bb
  use mod_constrained_rotation, only: build_K, eigh4
  implicit none

  integer, parameter :: N_SANITY  = 10   ! trials for correctness check
  integer, parameter :: N_SCALE   = 7    ! trials per nmol for timing
  integer, parameter :: BF_MAX    = 7    ! max nmol for brute-force check
  integer, parameter :: NM_MAX    = 15   ! max nmol for scaling

  integer :: nmol, n_fail_total, n_pass_total
  real    :: scale_nodes(N_SCALE), scale_ms(N_SCALE)

  ! 笏笏 Phase 1: Correctness 笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏
  write(*,'(a)') '================================================================'
  write(*,'(a)') ' Phase 1: Correctness (BB vs brute-force, nmol=2..'//trim(itoa(BF_MAX))//')'
  write(*,'(a)') '================================================================'
  n_fail_total = 0; n_pass_total = 0
  do nmol = 2, BF_MAX
    call run_sanity(nmol, N_SANITY, n_pass_total, n_fail_total)
  end do
  write(*,*)
  write(*,'(a,i0,a,i0,a)') 'SANITY TOTAL: PASS=', n_pass_total, &
    '  FAIL=', n_fail_total, &
    merge('  *** CORRECTNESS OK   ***', '  *** CORRECTNESS FAIL ***', n_fail_total == 0)
  write(*,*)

  ! 笏笏 Phase 2: Scaling 笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏
  write(*,'(a)') '================================================================'
  write(*,'(a)') ' Phase 2: Scaling (nmol=2..'//trim(itoa(NM_MAX))//', napm=1)'
  write(*,'(a)') '================================================================'
  write(*,'(a4,a16,a12,a10,a10)') 'nm', 'med_nodes', 'med_ms', 'min_ms', 'max_ms'
  write(*,'(a)') '----------------------------------------------------------------'
  do nmol = 2, NM_MAX
    call run_scale(nmol, N_SCALE, scale_nodes, scale_ms)
    call print_scale_row(nmol, N_SCALE, scale_nodes, scale_ms)
  end do
  write(*,'(a)') '================================================================'

contains

  ! 笏笏 Correctness check for one nmol 笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏
  subroutine run_sanity(nmol_in, n_trials, n_pass, n_fail)
    integer, intent(in)    :: nmol_in, n_trials
    integer, intent(inout) :: n_pass, n_fail
    type(so3_bb)         :: b
    type(so3_bb_mol_spec) :: spec(1)
    real(RK), allocatable :: W(:), X(:), Y(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: natm_total, itrial
    real(RK) :: bb_val, bf_val
    logical  :: ok
    character(1) :: status

    spec(1)%nmol = int(nmol_in, IK); spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b, 1_IK, spec)
    natm_total = D * so3_bb_total_natm(b%q)
    allocate(W(so3_bb_memsize(b%q)), S(so3_bb_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))

    do itrial = 1, n_trials
      call fill_coords(nmol_in, itrial, X, Y)
      call so3_bb_setup(b%q, W, S, X, Y)
      call so3_bb_run_iso(b%q, W, S, X, Y)
      bb_val = -W(so3_bb_INDEX_UPPERBOUND)
      call brute_force_max(nmol_in, X, Y, bf_val)
      ok = (ABS(bf_val - bb_val) <= 1.0E-4_RK)
      status = merge('P', 'F', ok)
      if (ok) then; n_pass = n_pass + 1; else; n_fail = n_fail + 1; end if
      write(*,'(a,i2,a,i3,a,a,a,f10.6,a,f10.6,a,i8)') &
        '  nmol=', nmol_in, ' t=', itrial, ' ', status, &
        '  bb=', bb_val, '  bf=', bf_val, &
        '  nodes=', int(iso_debug_last_nodes)
    end do

    deallocate(W, S, X, Y)
    call so3_bb_destroy(b)
  end subroutine run_sanity

  ! 笏笏 Timing + node count for one nmol 笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏
  subroutine run_scale(nmol_in, n_trials, out_nodes, out_ms)
    integer, intent(in)   :: nmol_in, n_trials
    real,    intent(out)  :: out_nodes(n_trials), out_ms(n_trials)
    type(so3_bb)         :: b
    type(so3_bb_mol_spec) :: spec(1)
    real(RK), allocatable :: W(:), X(:), Y(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: natm_total, itrial
    real :: t0, t1

    spec(1)%nmol = int(nmol_in, IK); spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b, 1_IK, spec)
    natm_total = D * so3_bb_total_natm(b%q)
    allocate(W(so3_bb_memsize(b%q)), S(so3_bb_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))

    do itrial = 1, n_trials
      call fill_coords(nmol_in, itrial * 100 + nmol_in, X, Y)
      call cpu_time(t0)
      call so3_bb_setup(b%q, W, S, X, Y)
      call so3_bb_run_iso(b%q, W, S, X, Y)
      call cpu_time(t1)
      out_nodes(itrial) = real(iso_debug_last_nodes)
      out_ms(itrial)    = (t1 - t0) * 1000.0
    end do

    deallocate(W, S, X, Y)
    call so3_bb_destroy(b)
  end subroutine run_scale

  subroutine print_scale_row(nmol_in, n, nodes, ms)
    integer, intent(in) :: nmol_in, n
    real,    intent(in) :: nodes(n), ms(n)
    real :: s_nodes(n), s_ms(n), med_n, med_t, mn_t, mx_t
    s_nodes = nodes; s_ms = ms
    call sortf(n, s_nodes); call sortf(n, s_ms)
    med_n = s_nodes((n + 1) / 2); med_t = s_ms((n + 1) / 2)
    mn_t = s_ms(1); mx_t = s_ms(n)
    write(*,'(i4,f16.0,f12.3,f10.3,f10.3)') nmol_in, med_n, med_t, mn_t, mx_t
    flush(6)
  end subroutine print_scale_row

  ! 笏笏 Brute-force: enumerate all nmol! permutations 笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏
  subroutine brute_force_max(nmol_in, X, Y, best_lam)
    integer, intent(in)   :: nmol_in
    real(RK), intent(in)  :: X(*), Y(*)
    real(RK), intent(out) :: best_lam
    integer(IK) :: perm(nmol_in), i, tmp, ii, jj
    real(RK)    :: CX(3), CY(3), Cmat(3,3), Kmat(4,4), lam(4), V(4,4)
    real(RK)    :: xi(3), yj(3)
    integer(IK) :: ja, jb

    CX = RZERO; CY = RZERO
    do i = 1, nmol_in
      CX = CX + X(3*i-2:3*i); CY = CY + Y(3*i-2:3*i)
    end do
    CX = CX / real(nmol_in, RK); CY = CY / real(nmol_in, RK)

    best_lam = -RHUGE
    do i = 1, nmol_in; perm(i) = i; end do
    do
      Cmat = RZERO
      do i = 1, nmol_in
        xi = X(3*i-2:3*i) - CX; yj = Y(3*perm(i)-2:3*perm(i)) - CY
        do jb = 1, 3; do ja = 1, 3; Cmat(ja,jb) = Cmat(ja,jb) + xi(ja)*yj(jb); end do; end do
      end do
      call build_K(Cmat, Kmat); call eigh4(Kmat, lam, V)
      if (lam(4) > best_lam) best_lam = lam(4)
      ii = nmol_in - 1
      do while (ii >= 1); if (perm(ii) < perm(ii+1)) exit; ii = ii - 1; end do
      if (ii < 1) exit
      jj = nmol_in
      do while (perm(jj) <= perm(ii)); jj = jj - 1; end do
      tmp = perm(ii); perm(ii) = perm(jj); perm(jj) = tmp
      ii = ii + 1; jj = nmol_in
      do while (ii < jj)
        tmp = perm(ii); perm(ii) = perm(jj); perm(jj) = tmp; ii = ii + 1; jj = jj - 1
      end do
    end do
  end subroutine brute_force_max

  ! 笏笏 Helpers 笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏
  subroutine fill_coords(nmol_in, seed, X, Y)
    integer, intent(in)   :: nmol_in, seed
    real(RK), intent(out) :: X(*), Y(*)
    integer :: i; real(RK) :: s, r
    ! Simple LCG for reproducibility
    s = real(mod(seed * 1664525 + 1013904223, 2**30), RK)
    do i = 1, 3 * nmol_in
      s = mod(s * 1664525.0_RK + 1013904223.0_RK, 2.0_RK**30)
      X(i) = (s / 2.0_RK**30) * 4.0_RK - 2.0_RK
      s = mod(s * 1664525.0_RK + 1013904223.0_RK, 2.0_RK**30)
      Y(i) = (s / 2.0_RK**30) * 4.0_RK - 2.0_RK
    end do
    ! Center
    s = RZERO; do i = 1, nmol_in; s = s + X(3*i-2); end do; s = s/nmol_in
    do i = 1, nmol_in; X(3*i-2) = X(3*i-2) - s; end do
    s = RZERO; do i = 1, nmol_in; s = s + X(3*i-1); end do; s = s/nmol_in
    do i = 1, nmol_in; X(3*i-1) = X(3*i-1) - s; end do
    s = RZERO; do i = 1, nmol_in; s = s + X(3*i  ); end do; s = s/nmol_in
    do i = 1, nmol_in; X(3*i  ) = X(3*i  ) - s; end do
    s = RZERO; do i = 1, nmol_in; s = s + Y(3*i-2); end do; s = s/nmol_in
    do i = 1, nmol_in; Y(3*i-2) = Y(3*i-2) - s; end do
    s = RZERO; do i = 1, nmol_in; s = s + Y(3*i-1); end do; s = s/nmol_in
    do i = 1, nmol_in; Y(3*i-1) = Y(3*i-1) - s; end do
    s = RZERO; do i = 1, nmol_in; s = s + Y(3*i  ); end do; s = s/nmol_in
    do i = 1, nmol_in; Y(3*i  ) = Y(3*i  ) - s; end do
  end subroutine fill_coords

  subroutine sortf(n, a)
    integer, intent(in) :: n; real, intent(inout) :: a(n)
    integer :: i, j; real :: tmp
    do i = 2, n
      tmp = a(i); j = i - 1
      do while (j >= 1)
        if (a(j) <= tmp) exit
        a(j+1) = a(j); j = j - 1
      end do
      a(j+1) = tmp
    end do
  end subroutine sortf

  pure function itoa(n) result(s)
    integer, intent(in) :: n; character(len=12) :: s
    write(s,'(i0)') n; s = adjustl(s)
  end function itoa

end program profile_so3_dfs
