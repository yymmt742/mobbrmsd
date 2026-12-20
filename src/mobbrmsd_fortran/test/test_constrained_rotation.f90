!| Correctness and timing test for mod_constrained_rotation.
!
!  Sections:
!    1) eigh4 (Ferrari) correctness    — random traceless 4×4, 10000 trials
!    2) constrained_upper timing  — random K, ncs = 0..11, NREP repeats
!
!  Compile-time tuning knob: set NREP at the top of the file.
program test_constrained_rotation
  use mod_constrained_rotation, only: build_K, eigh4, constrained_upper
  use mod_params, only: IK, RK
  implicit none

  ! ── tuning ──────────────────────────────────────────────────────────────
  integer, parameter :: NREP = 100000
  integer, parameter :: NTRIAL = 10000
#ifdef USE_REAL32
  real(RK), parameter :: TOL = 2.0E-1_RK
#else
  real(RK), parameter :: TOL = 1.0E-8_RK
#endif

  ! ── local ────────────────────────────────────────────────────────────────
  integer  :: trial, i, j, fail4, ncs
  real(RK) :: A4(4, 4), lam4(4), V4(4, 4), W_e4(40)
  real(RK) :: Av4(4), res, ortho, rr
  real(RK) :: s(12)

  ! timing
  real(RK) :: K(4, 4), lam(4), V(4, 4), C(3, 3)
  real(RK) :: constraints(4, 6), cs_pad(4, 6)
  real(RK) :: ub, dt_ns, W_cu(71)
  real     :: cpu0, cpu1

  ! ── 1. eigh4 correctness ────────────────────────────────────────────────
  write (*, '(a)') '=== eigh4 (Ferrari) correctness ==='
  fail4 = 0
  do trial = 1, NTRIAL
    call RANDOM_NUMBER(s)
    s = s * 4.0_RK - 2.0_RK
    A4(1, 1) = s(1); A4(2, 2) = s(2); A4(3, 3) = s(3)
    A4(4, 4) = -(s(1) + s(2) + s(3))
    A4(1, 2) = s(4); A4(2, 1) = s(4)
    A4(1, 3) = s(5); A4(3, 1) = s(5)
    A4(1, 4) = s(6); A4(4, 1) = s(6)
    A4(2, 3) = s(7); A4(3, 2) = s(7)
    A4(2, 4) = s(8); A4(4, 2) = s(8)
    A4(3, 4) = s(9); A4(4, 3) = s(9)
    call eigh4(A4, lam4, V4, W_e4)
    do i = 1, 4
      Av4 = MATMUL(A4, V4(:, i)) - lam4(i) * V4(:, i)
      res = SQRT(DOT_PRODUCT(Av4, Av4))
      if (res > TOL) then
        fail4 = fail4 + 1
        if (fail4 <= 3) write (*, '(2x,a,i6,a,i1,a,es10.3)') &
          'FAIL trial=', trial, ' eig=', i, ' res=', res
      end if
    end do
    do i = 1, 4; do j = i, 4
        ortho = DOT_PRODUCT(V4(:, i), V4(:, j))
        rr = MERGE(1.0_RK, 0.0_RK, i == j)
        if (ABS(ortho - rr) > TOL) then
          fail4 = fail4 + 1
          if (fail4 <= 3) write (*, '(2x,a,i6,a,2i2,a,es10.3)') &
            'ORTHO FAIL trial=', trial, ' (', i, j, ') err=', ABS(ortho - rr)
        end if
      end do; end do
  end do
  if (fail4 == 0) then
    write (*, '(2x,i0,a)') NTRIAL, ' trials PASSED'
  else
    write (*, '(2x,i0,a,i0,a)') fail4, ' failures / ', NTRIAL, ' trials'
    stop 1
  end if

  ! ── 2. constrained_upper timing ────────────────────────────────────
  write (*, '(a)') '=== constrained_upper timing ==='
  write (*, '(a)') 'ncs,n_calls,time_ns_per_call'

  call RANDOM_NUMBER(C)
  C = C * 2.0_RK - 1.0_RK
  call build_K(C, K)
  call eigh4(K, lam, V, W_e4)

  call RANDOM_NUMBER(constraints)
  constraints = constraints * 2.0_RK - 1.0_RK
  do j = 1, 6
    constraints(:, j) = constraints(:, j) / SQRT(SUM(constraints(:, j)**2))
  end do

  do ncs = 0, 6
    cs_pad = 0.0_RK
    cs_pad(:, 1:ncs) = constraints(:, 1:ncs)
    call CPU_TIME(cpu0)
    do trial = 1, NREP
      call constrained_upper(K, lam, V, &
                             cs_pad(:, 1), cs_pad(:, 2), cs_pad(:, 3), cs_pad(:, 4), cs_pad(:, 5), cs_pad(:, 6), &
                             0.0_RK, 1.0_RK, 1.0E-10_RK, ub, W_cu)
    end do
    call CPU_TIME(cpu1)
    dt_ns = real(cpu1 - cpu0, RK) / real(NREP, RK) * 1.0E9_RK
    write (*, '(a,i2,a,i0,a,f12.1)') 'constrained_upper,ncs=', ncs, ',', NREP, ',', dt_ns
  end do

end program test_constrained_rotation
