!| Correctness and timing test for mod_constrained_rotation.
!
!  Sections:
!    1) eigh4 (Ferrari) correctness  — random traceless 4×4, 10000 trials
!    2) eigh3 (Cardano) correctness  — random symmetric 3×3, 10000 trials
!    3) constrained_upper timing     — random K, ncs = 0..11, NREP repeats
!    4) subregion_upper timing       — random C, ncs = 0..9, NREP repeats
!
!  Compile-time tuning knob: set NREP at the top of the file.
program test_constrained_rotation
  use mod_constrained_rotation, only: build_K, eigh4, eigh3, &
      constrained_upper, subregion_upper, feasible
  use mod_params, only: IK, RK
  implicit none

  ! ── tuning ──────────────────────────────────────────────────────────────
  integer, parameter :: NREP   = 100000
  integer, parameter :: NTRIAL = 10000
#ifdef USE_REAL32
  real(RK), parameter :: TOL = 6.0e-2_RK
#else
  real(RK), parameter :: TOL = 1.0e-8_RK
#endif

  ! ── local ────────────────────────────────────────────────────────────────
  integer  :: trial, i, j, fail4, fail3
  real(RK) :: A4(4,4), lam4(4), V4(4,4)
  real(RK) :: A3(3,3), lam3(3), V3(3,3)
  real(RK) :: W3(24)
  real(RK) :: Av4(4), Av3(3), res, ortho, rr
  real(RK) :: s(12)

  ! timing
  integer  :: ncs
  real(RK) :: K(4,4), lam(4), V(4,4), C(3,3)
  real(RK) :: constraints(4, 11)
  real(RK) :: ub, t0, t1, dt_ns
  real     :: cpu0, cpu1

  ! ── 1. eigh4 correctness ────────────────────────────────────────────────
  write(*, '(a)') '=== eigh4 (Ferrari) correctness ==='
  fail4 = 0
  do trial = 1, NTRIAL
    call random_number(s)
    s = s * 4.0_RK - 2.0_RK
    A4(1,1) = s(1);  A4(2,2) = s(2);  A4(3,3) = s(3)
    A4(4,4) = -(s(1)+s(2)+s(3))
    A4(1,2) = s(4);  A4(2,1) = s(4)
    A4(1,3) = s(5);  A4(3,1) = s(5)
    A4(1,4) = s(6);  A4(4,1) = s(6)
    A4(2,3) = s(7);  A4(3,2) = s(7)
    A4(2,4) = s(8);  A4(4,2) = s(8)
    A4(3,4) = s(9);  A4(4,3) = s(9)
    call eigh4(A4, lam4, V4)
    do i = 1, 4
      Av4 = matmul(A4, V4(:,i)) - lam4(i)*V4(:,i)
      res = sqrt(dot_product(Av4, Av4))
      if (res > TOL) then
        fail4 = fail4 + 1
        if (fail4 <= 3) write(*,'(2x,a,i6,a,i1,a,es10.3)') &
          'FAIL trial=', trial, ' eig=', i, ' res=', res
      end if
    end do
    do i = 1, 4; do j = i, 4
      ortho = dot_product(V4(:,i), V4(:,j))
      rr = merge(1.0_RK, 0.0_RK, i==j)
      if (abs(ortho-rr) > TOL) then
        fail4 = fail4 + 1
        if (fail4 <= 3) write(*,'(2x,a,i6,a,2i2,a,es10.3)') &
          'ORTHO FAIL trial=', trial, ' (', i, j, ') err=', abs(ortho-rr)
      end if
    end do; end do
  end do
  if (fail4 == 0) then
    write(*,'(2x,i0,a)') NTRIAL, ' trials PASSED'
  else
    write(*,'(2x,i0,a,i0,a)') fail4, ' failures / ', NTRIAL, ' trials'
    stop 1
  end if

  ! ── 2. eigh3 correctness ────────────────────────────────────────────────
  write(*, '(a)') '=== eigh3 (Cardano) correctness ==='
  fail3 = 0
  do trial = 1, NTRIAL
    call random_number(s)
    s = s * 4.0_RK - 2.0_RK
    A3(1,1) = s(10); A3(2,2) = s(11); A3(3,3) = s(12)
    A3(1,2) = s(4);  A3(2,1) = s(4)
    A3(1,3) = s(5);  A3(3,1) = s(5)
    A3(2,3) = s(7);  A3(3,2) = s(7)
    call eigh3(A3, lam3, V3, W3)
    do i = 1, 3
      Av3 = matmul(A3, V3(:,i)) - lam3(i)*V3(:,i)
      res = sqrt(dot_product(Av3, Av3))
      if (res > TOL) then
        fail3 = fail3 + 1
        if (fail3 <= 3) write(*,'(2x,a,i6,a,i1,a,es10.3)') &
          'FAIL trial=', trial, ' eig=', i, ' res=', res
      end if
    end do
    do i = 1, 3; do j = i, 3
      ortho = dot_product(V3(:,i), V3(:,j))
      rr = merge(1.0_RK, 0.0_RK, i==j)
      if (abs(ortho-rr) > TOL) then
        fail3 = fail3 + 1
        if (fail3 <= 3) write(*,'(2x,a,i6,a,2i2,a,es10.3)') &
          'ORTHO FAIL trial=', trial, ' (', i, j, ') err=', abs(ortho-rr)
      end if
    end do; end do
  end do
  if (fail3 == 0) then
    write(*,'(2x,i0,a)') NTRIAL, ' trials PASSED'
  else
    write(*,'(2x,i0,a,i0,a)') fail3, ' failures / ', NTRIAL, ' trials'
    stop 1
  end if

  ! ── 3. constrained_upper timing ─────────────────────────────────────────
  write(*, '(a)') '=== constrained_upper timing ==='
  write(*, '(a)') 'ncs,n_calls,time_ns_per_call'

  call random_number(C)
  C = C * 2.0_RK - 1.0_RK
  call build_K(C, K)
  call eigh4(K, lam, V)

  ! build fixed constraint set (ncs=11 half-spaces)
  call random_number(constraints)
  constraints = constraints * 2.0_RK - 1.0_RK
  do j = 1, 11
    constraints(:,j) = constraints(:,j) / sqrt(sum(constraints(:,j)**2))
  end do

  do ncs = 0, 11
    call cpu_time(cpu0)
    do trial = 1, NREP
      call constrained_upper(K, lam, V, constraints, int(ncs, IK), 1.0e-10_RK, ub)
    end do
    call cpu_time(cpu1)
    dt_ns = real(cpu1 - cpu0, RK) / real(NREP, RK) * 1.0e9_RK
    write(*, '(a,i2,a,i0,a,f12.1)') 'constrained_upper,ncs=', ncs, ',', NREP, ',', dt_ns
  end do

  ! ── 4. subregion_upper timing ────────────────────────────────────────────
  write(*, '(a)') '=== subregion_upper timing ==='
  write(*, '(a)') 'ncs,n_calls,time_ns_per_call'

  call random_number(C)
  C = C * 2.0_RK - 1.0_RK

  do ncs = 0, 9
    call cpu_time(cpu0)
    do trial = 1, NREP
      call subregion_upper(C, constraints, int(ncs, IK), 1.0e-10_RK, ub)
    end do
    call cpu_time(cpu1)
    dt_ns = real(cpu1 - cpu0, RK) / real(NREP, RK) * 1.0e9_RK
    write(*, '(a,i2,a,i0,a,f12.1)') 'subregion_upper,ncs=', ncs, ',', NREP, ',', dt_ns
  end do

end program test_constrained_rotation
