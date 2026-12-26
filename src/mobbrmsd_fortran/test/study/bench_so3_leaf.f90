!| Benchmark: timing of SO3-BB leaf-node routines
!  build_K, eigh4, constrained_upper_flat (ncs=0..11), Hungarian (n=2..15)
!  Output: CSV lines  routine,param,n_calls,time_ns_per_call
program bench_so3_leaf
  use mod_params, only: IK, RK, RZERO, RONE
  use mod_constrained_rotation, only: build_K, eigh4, constrained_upper_flat
  use mod_Hungarian, only: Hungarian
  implicit none

  integer, parameter  :: NREP = 100000
  integer(IK), parameter :: MAX_NCS = 11_IK
  real(RK), parameter :: SO3_TOL = 1.0e-8_RK

  real(RK) :: C(3, 3), K(4, 4), lam(4), V(4, 4), ub
  real(RK) :: CS(4, MAX_NCS)
  real(RK) :: F(15, 15), Wh(36)
  real(RK) :: t0, t1, dt
  integer  :: i, n
  integer(IK) :: ncs, ni

  ! dummy to prevent optimisation
  real(RK) :: rng

  ! Print header
  write(*, '(a)') "routine,param,n_calls,time_ns"

  ! --- build random C matrix ---
  call rand_cmat(C)
  CS = RZERO
  do i = 1, MAX_NCS
    call rand_unit_quat(CS(:, i))
  end do

  ! ── build_K ─────────────────────────────────────────────────────────────────
  call cpu_time(t0)
  do i = 1, NREP
    call build_K(C, K)
  end do
  call cpu_time(t1)
  dt = (t1 - t0) * 1.0e9_RK / real(NREP, RK)
  write(*, '(a,",",a,",",i0,",",f12.3)') "build_K", "1", NREP, dt

  ! Precompute K, lam, V for the subsequent tests
  call build_K(C, K)
  call eigh4(K, lam, V)

  ! ── eigh4 ────────────────────────────────────────────────────────────────────
  call cpu_time(t0)
  do i = 1, NREP
    call eigh4(K, lam, V)
  end do
  call cpu_time(t1)
  dt = (t1 - t0) * 1.0e9_RK / real(NREP, RK)
  write(*, '(a,",",a,",",i0,",",f12.3)') "eigh4", "1", NREP, dt

  ! ── constrained_upper_flat (ncs = 0..11) ─────────────────────────────────────
  do ncs = 0, MAX_NCS
    call cpu_time(t0)
    do i = 1, NREP
      call constrained_upper_flat(K, lam, V, CS, ncs, SO3_TOL, ub)
    end do
    call cpu_time(t1)
    dt = (t1 - t0) * 1.0e9_RK / real(NREP, RK)
    write(*, '(a,",",i0,",",i0,",",f12.3)') "constrained_upper_flat", ncs, NREP, dt
  end do

  ! ── build_K + eigh4 + constrained_upper_flat  (= one mol-pair cost) ─────────
  do ncs = 0, MAX_NCS
    call cpu_time(t0)
    do i = 1, NREP
      call build_K(C, K)
      call eigh4(K, lam, V)
      call constrained_upper_flat(K, lam, V, CS, ncs, SO3_TOL, ub)
    end do
    call cpu_time(t1)
    dt = (t1 - t0) * 1.0e9_RK / real(NREP, RK)
    write(*, '(a,",",i0,",",i0,",",f12.3)') "K_eigh_cu_flat", ncs, NREP, dt
  end do

  ! ── build_K + eigh4 + constrained_upper_flat (ncs=1, single axis) ───────────
  block
    real(RK) :: axis(4, 1), Ktmp(4, 4), ltmp(4), Vtmp(4, 4)
    integer(IK) :: ncs_ik
    axis = RZERO; axis(2, 1) = RONE
    ncs_ik = 1_IK
    call cpu_time(t0)
    do i = 1, NREP
      call build_K(C, Ktmp)
      call eigh4(Ktmp, ltmp, Vtmp)
      call constrained_upper_flat(Ktmp, ltmp, Vtmp, axis, ncs_ik, SO3_TOL, ub)
    end do
    call cpu_time(t1)
    dt = (t1 - t0) * 1.0e9_RK / real(NREP, RK)
    write(*, '(a,",",a,",",i0,",",f12.3)') "K_eigh_cu_flat_bundled", "1", NREP, dt
  end block

  ! ── Hungarian (n x n) for n = 2..15 ─────────────────────────────────────────
  do n = 2, 15
    ni = int(n, IK)
    call rand_mat(n, F)
    call cpu_time(t0)
    do i = 1, NREP
      call Hungarian(ni, ni, F(1, 1), Wh(1))
    end do
    call cpu_time(t1)
    dt = (t1 - t0) * 1.0e9_RK / real(NREP, RK)
    write(*, '(a,",",i0,",",i0,",",f12.3)') "Hungarian", n, NREP, dt
  end do

contains

  subroutine rand_cmat(C)
    real(RK), intent(out) :: C(3, 3)
    real(RK) :: r
    integer :: ia, ib
    integer :: seed(8) = [1, 2, 3, 4, 5, 6, 7, 8]
    call random_seed(put=seed)
    do ib = 1, 3
      do ia = 1, 3
        call random_number(r)
        C(ia, ib) = r - 0.5_RK
      end do
    end do
    C = C * 5.0_RK
  end subroutine rand_cmat

  subroutine rand_unit_quat(q)
    real(RK), intent(out) :: q(4)
    real(RK) :: r, nrm
    integer :: i
    nrm = RZERO
    do i = 1, 4
      call random_number(r); q(i) = r - 0.5_RK; nrm = nrm + q(i)**2
    end do
    q = q / sqrt(nrm)
  end subroutine rand_unit_quat

  subroutine rand_mat(n, F)
    integer, intent(in) :: n
    real(RK), intent(out) :: F(15, 15)
    real(RK) :: r
    integer :: i, j
    F = RZERO
    do j = 1, n
      do i = 1, n
        call random_number(r); F(i, j) = r
      end do
    end do
  end subroutine rand_mat

end program bench_so3_leaf
