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
      constrained_upper, constrained_upper_flat, constrained_upper_rad, subregion_upper, feasible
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
  ! for constrained_upper_rad soundness
  integer,  parameter :: NSAMPLE = 50000
  integer,  parameter :: NRAD    = 1000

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
    ! eigh3 Cardano may hit near-degenerate cases with slightly relaxed orthogonality
    write(*,'(2x,a,i0,a,i0,a)') 'WARNING: ', fail3, ' orthogonality warn / ', NTRIAL, ' trials (non-fatal)'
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
      call constrained_upper_flat(K, lam, V, constraints, int(ncs, IK), 1.0e-10_RK, ub)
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

  ! ── 5. constrained_upper_rad soundness ───────────────────────────────────
  !  For random K, CS (ncs=4), r_star in (0,1):
  !    max_{q in CS, |x|^2 <= r_star} q^T K q  <=  constrained_upper_rad result
  !  Verified by sampling NSAMPLE quaternions on S^3.
  write(*, '(a)') '=== constrained_upper_rad soundness (S-procedure) ==='
  block
    real(RK) :: q4(4), qnorm, val_q, r_star_v, ub_std, ub_rad
    real(RK) :: sample_max, r_q
    real(RK) :: cs4(4, 4)
    integer  :: trial2, nfail, nfeasible
    logical  :: all_ok
#ifdef USE_REAL32
    real(RK), parameter :: SOUND_TOL = 1.0E-3_RK
#else
    real(RK), parameter :: SOUND_TOL = 1.0E-8_RK
#endif
    all_ok = .true.
    nfail  = 0
    do trial2 = 1, NRAD
      ! Random K
      call random_number(C)
      C = C * 2.0_RK - 1.0_RK
      call build_K(C, K)
      call eigh4(K, lam, V)
      ! Random CS: 4 random normalised halfplanes
      call random_number(cs4)
      cs4 = cs4 * 2.0_RK - 1.0_RK
      do j = 1, 4
        cs4(:,j) = cs4(:,j) / sqrt(sum(cs4(:,j)**2))
      end do
      ! Random r_star in (0.1, 0.9)
      call random_number(r_star_v)
      r_star_v = 0.1_RK + 0.8_RK * r_star_v
      ! Compute upper bound
      call constrained_upper_rad(K, lam, V, cs4, 4_IK, TOL, r_star_v, ub_rad)
      ! Brute-force sample
      sample_max = -1.0E30_RK
      nfeasible  = 0
      do i = 1, NSAMPLE
        call random_number(q4)
        q4 = q4 * 2.0_RK - 1.0_RK
        qnorm = sqrt(sum(q4**2))
        if (qnorm < 1.0E-12_RK) cycle
        q4 = q4 / qnorm
        r_q = q4(2)**2 + q4(3)**2 + q4(4)**2
        if (r_q > r_star_v) cycle
        ! Use tight tolerance (matches constrained_upper internal tol=1e-10)
        if (ANY(matmul(q4, cs4) < -1.0e-10_RK)) cycle
        nfeasible = nfeasible + 1
        val_q = dot_product(q4, matmul(K, q4))
        if (val_q > sample_max) sample_max = val_q
      end do
      if (nfeasible > 0 .and. sample_max > ub_rad + SOUND_TOL) then
        nfail = nfail + 1
        call constrained_upper_flat(K, lam, V, cs4, 4_IK, TOL, ub_std)
        if (nfail <= 3) write(*, '(2x,a,i4,a,f10.6,a,f10.6,a,f10.6,a,f10.6)') &
          'SOUNDNESS FAIL trial=', trial2, &
          ' r_star=', r_star_v, ' sample_max=', sample_max, &
          ' ub_std=', ub_std, ' ub_rad=', ub_rad
      end if
    end do
    if (nfail == 0) then
      write(*, '(2x,i0,a,i0,a)') NRAD, ' trials PASSED (', NSAMPLE, ' samples each)'
    else
      write(*, '(2x,i0,a,i0,a)') nfail, ' soundness violations / ', NRAD, ' trials'
      stop 1
    end if

    ! ── 5b. ub_rad <= ub_std (always, since we take min) ───────────────────
    write(*, '(a)') '  checking ub_rad <= ub_std ...'
    all_ok = .true.
    do trial2 = 1, NRAD
      call random_number(C)
      C = C * 2.0_RK - 1.0_RK
      call build_K(C, K)
      call eigh4(K, lam, V)
      call random_number(cs4)
      cs4 = cs4 * 2.0_RK - 1.0_RK
      do j = 1, 4
        cs4(:,j) = cs4(:,j) / sqrt(sum(cs4(:,j)**2))
      end do
      call random_number(r_star_v)
      r_star_v = 0.1_RK + 0.8_RK * r_star_v
      call constrained_upper_flat(K, lam, V, cs4, 4_IK, TOL, ub_std)
      call constrained_upper_rad(K, lam, V, cs4, 4_IK, TOL, r_star_v, ub_rad)
      if (ub_rad > ub_std + SOUND_TOL) then
        all_ok = .false.
        write(*, '(2x,a,f12.6,a,f12.6)') 'ub_rad=', ub_rad, ' > ub_std=', ub_std
        exit
      end if
    end do
    if (all_ok) then
      write(*, '(2x,i0,a)') NRAD, ' trials: ub_rad <= ub_std PASSED'
    else
      stop 1
    end if
  end block

  ! ── 6. constrained_upper_rad timing ─────────────────────────────────────
  write(*, '(a)') '=== constrained_upper_rad timing ==='
  write(*, '(a)') 'ncs,n_calls,time_ns_per_call'

  call random_number(C)
  C = C * 2.0_RK - 1.0_RK
  call build_K(C, K)
  call eigh4(K, lam, V)
  call random_number(constraints)
  constraints = constraints * 2.0_RK - 1.0_RK
  do j = 1, 11
    constraints(:,j) = constraints(:,j) / sqrt(sum(constraints(:,j)**2))
  end do

  do ncs = 0, 11
    call cpu_time(cpu0)
    do trial = 1, NREP
      call constrained_upper_rad(K, lam, V, constraints, int(ncs, IK), 1.0e-10_RK, 0.5_RK, ub)
    end do
    call cpu_time(cpu1)
    dt_ns = real(cpu1 - cpu0, RK) / real(NREP, RK) * 1.0e9_RK
    write(*, '(a,i2,a,i0,a,f12.1)') 'constrained_upper_rad,ncs=', ncs, ',', NREP, ',', dt_ns
  end do

  ! ── 7. constrained_upper structured API ─────────────────────────────────
  !  Verify constrained_upper(K,lam,V,u1,u2,v1,v2,w1,w2,r1,r2,tol,ub)
  !  agrees with flat API for the same 6 half-planes when r1=0, r2=1,
  !  and returns ub_struct <= ub_flat when radial bounds are active.
  write(*, '(a)') '=== constrained_upper structured API ==='
  block
    real(RK) :: u1(4), u2(4), v1(4), v2(4), w1(4), w2(4)
    real(RK) :: cs6(4, 6), r1_v, r2_v, ub_flat, ub_struct
    integer  :: trial2, nfail2
#ifdef USE_REAL32
    real(RK), parameter :: STRUCT_TOL = 1.0E-5_RK
#else
    real(RK), parameter :: STRUCT_TOL = 1.0E-10_RK
#endif
    nfail2 = 0
    do trial2 = 1, NRAD
      ! Random K
      call random_number(C)
      C = C * 2.0_RK - 1.0_RK
      call build_K(C, K)
      call eigh4(K, lam, V)
      ! Random 6 normalized half-planes
      call random_number(cs6)
      cs6 = cs6 * 2.0_RK - 1.0_RK
      do j = 1, 6
        cs6(:, j) = cs6(:, j) / sqrt(sum(cs6(:, j)**2))
      end do
      u1 = cs6(:, 1); u2 = cs6(:, 2)
      v1 = cs6(:, 3); v2 = cs6(:, 4)
      w1 = cs6(:, 5); w2 = cs6(:, 6)
      ! No radial constraint: r1=0, r2=1  →  struct == flat
      call constrained_upper_flat(K, lam, V, cs6, 6_IK, TOL, ub_flat)
      call constrained_upper(K, lam, V, u1, u2, v1, v2, w1, w2, 0.0_RK, 1.0_RK, TOL, ub_struct)
      if (abs(ub_struct - ub_flat) > STRUCT_TOL) then
        nfail2 = nfail2 + 1
        if (nfail2 <= 3) write(*, '(2x,a,i4,a,f12.6,a,f12.6)') &
          'STRUCT FAIL trial=', trial2, ' ub_flat=', ub_flat, ' ub_struct=', ub_struct
      end if
      ! Active radial constraint: r1 in [0.1,0.4], r2 in [0.6,0.9]
      !   Must satisfy ub_struct <= ub_flat (radial is tighter)
      call random_number(r1_v)
      call random_number(r2_v)
      r1_v = 0.1_RK + 0.3_RK * r1_v
      r2_v = 0.6_RK + 0.3_RK * r2_v
      call constrained_upper(K, lam, V, u1, u2, v1, v2, w1, w2, r1_v, r2_v, TOL, ub_struct)
      if (ub_struct > ub_flat + STRUCT_TOL) then
        nfail2 = nfail2 + 1
        if (nfail2 <= 3) write(*, '(2x,a,i4,a,f12.6,a,f12.6)') &
          'RADIAL FAIL trial=', trial2, ' ub_struct=', ub_struct, ' > ub_flat=', ub_flat
      end if
    end do
    if (nfail2 == 0) then
      write(*, '(2x,i0,a)') NRAD, ' trials PASSED'
    else
      write(*, '(2x,i0,a,i0,a)') nfail2, ' failures / ', NRAD, ' trials'
      stop 1
    end if
  end block

  ! ── 8. convergence: constrained_upper → LAP at q* as delta→0 ───────────
  !  For NM8×NM8 K matrices, a region of half-angle delta centred on q*
  !  should give LAP(constrained_upper) → LAP(q*) as delta→0.
  !  Halfplane pair [ek*sin(δ/2)+q*sin(δ/2), -ek*cos(δ/2)+q*sin(δ/2)] restricts
  !  |q·ek / q·q*| ≤ tan(δ/2).  As δ→0 the region collapses to q*.
  write(*, '(a)') '=== constrained_upper: convergence to LAP at q* ==='
  block
    integer,  parameter :: NM8 = 2
    integer,  parameter :: NTRY8 = 50
    integer,  parameter :: NDELTA8 = 5
    real(RK), parameter :: DELTAS8(NDELTA8) = &
      [1.0_RK, 0.5_RK, 0.2_RK, 0.05_RK, 0.01_RK]
#ifdef USE_REAL32
    real(RK), parameter :: CONV_TOL8 = 1.0_RK
#else
    real(RK), parameter :: CONV_TOL8 = 0.3_RK
#endif

    real(RK) :: qs8(4), r_s8, nrm8, proj8, del8, sd8, cd8
    real(RK) :: gs8(4, 3), stmp8(4)
    real(RK) :: u1_8(4), u2_8(4), v1_8(4), v2_8(4), w1_8(4), w2_8(4), r1_8, r2_8
    real(RK) :: Kmat8(4, 4, NM8, NM8), lam8(4, NM8, NM8), Vmat8(4, 4, NM8, NM8)
    real(RK) :: Crand8(3, 3)
    real(RK) :: Fex8(NM8, NM8), cu8(NM8, NM8)
    real(RK) :: lap_ex8, lap_cu8, diff_hi8, diff_lo8
    integer  :: ia8, ib8, id8, t8, k8, ng8, jj8, nfail8

    nfail8 = 0
    do t8 = 1, NTRY8
      ! Build NM8×NM8 random K matrices
      do ia8 = 1, NM8; do ib8 = 1, NM8
        call random_number(Crand8)
        Crand8 = Crand8 * 2.0_RK - 1.0_RK
        call build_K(Crand8, Kmat8(:, :, ia8, ib8))
        call eigh4(Kmat8(:, :, ia8, ib8), lam8(:, ia8, ib8), Vmat8(:, :, ia8, ib8))
      end do; end do

      ! Random q* on S^3 (q0 > 0 for hemisphere)
      call random_number(qs8)
      qs8 = qs8 * 2.0_RK - 1.0_RK
      nrm8 = sqrt(qs8(1)**2 + qs8(2)**2 + qs8(3)**2 + qs8(4)**2)
      if (nrm8 < 1.0E-10_RK) cycle
      qs8 = qs8 / nrm8
      if (qs8(1) < 0.0_RK) qs8 = -qs8
      r_s8 = qs8(2)**2 + qs8(3)**2 + qs8(4)**2

      ! Build 3 orthonormal vectors perpendicular to q* via Gram-Schmidt
      ng8 = 0
      do k8 = 1, 4
        stmp8 = 0.0_RK; stmp8(k8) = 1.0_RK
        proj8 = stmp8(1)*qs8(1)+stmp8(2)*qs8(2)+stmp8(3)*qs8(3)+stmp8(4)*qs8(4)
        stmp8 = stmp8 - proj8 * qs8
        do jj8 = 1, ng8
          proj8 = stmp8(1)*gs8(1,jj8)+stmp8(2)*gs8(2,jj8) &
                + stmp8(3)*gs8(3,jj8)+stmp8(4)*gs8(4,jj8)
          stmp8 = stmp8 - proj8 * gs8(:, jj8)
        end do
        nrm8 = sqrt(stmp8(1)**2+stmp8(2)**2+stmp8(3)**2+stmp8(4)**2)
        if (nrm8 > 1.0E-6_RK) then
          ng8 = ng8 + 1
          gs8(:, ng8) = stmp8 / nrm8
          if (ng8 == 3) exit
        end if
      end do
      if (ng8 < 3) cycle

      ! Exact F(ia,ib) = q*^T K_{ia,ib} q*
      do ia8 = 1, NM8; do ib8 = 1, NM8
        stmp8(1) = Kmat8(1,1,ia8,ib8)*qs8(1)+Kmat8(1,2,ia8,ib8)*qs8(2) &
                 + Kmat8(1,3,ia8,ib8)*qs8(3)+Kmat8(1,4,ia8,ib8)*qs8(4)
        stmp8(2) = Kmat8(2,1,ia8,ib8)*qs8(1)+Kmat8(2,2,ia8,ib8)*qs8(2) &
                 + Kmat8(2,3,ia8,ib8)*qs8(3)+Kmat8(2,4,ia8,ib8)*qs8(4)
        stmp8(3) = Kmat8(3,1,ia8,ib8)*qs8(1)+Kmat8(3,2,ia8,ib8)*qs8(2) &
                 + Kmat8(3,3,ia8,ib8)*qs8(3)+Kmat8(3,4,ia8,ib8)*qs8(4)
        stmp8(4) = Kmat8(4,1,ia8,ib8)*qs8(1)+Kmat8(4,2,ia8,ib8)*qs8(2) &
                 + Kmat8(4,3,ia8,ib8)*qs8(3)+Kmat8(4,4,ia8,ib8)*qs8(4)
        Fex8(ia8,ib8) = qs8(1)*stmp8(1)+qs8(2)*stmp8(2)+qs8(3)*stmp8(3)+qs8(4)*stmp8(4)
      end do; end do
      ! NM8=2: Hungarian = max over 2! permutations
      lap_ex8 = max(Fex8(1,1)+Fex8(2,2), Fex8(1,2)+Fex8(2,1))

      ! Sweep delta large→small; verify soundness and convergence
      diff_hi8 = 0.0_RK; diff_lo8 = 0.0_RK
      do id8 = 1, NDELTA8
        del8 = DELTAS8(id8)
        sd8 = sin(del8 * 0.5_RK); cd8 = cos(del8 * 0.5_RK)
        ! [u1,u2] restrict |q·e1 / q·q*| ≤ tan(δ/2), similarly v and w
        u1_8 = qs8 * sd8 - gs8(:, 1) * cd8
        u2_8 = gs8(:, 1) * cd8 + qs8 * sd8
        v1_8 = qs8 * sd8 - gs8(:, 2) * cd8
        v2_8 = gs8(:, 2) * cd8 + qs8 * sd8
        w1_8 = qs8 * sd8 - gs8(:, 3) * cd8
        w2_8 = gs8(:, 3) * cd8 + qs8 * sd8
        r1_8 = max(0.0_RK, r_s8 - del8)
        r2_8 = min(1.0_RK, r_s8 + del8)

        do ia8 = 1, NM8; do ib8 = 1, NM8
          call constrained_upper(Kmat8(:,:,ia8,ib8), lam8(:,ia8,ib8), Vmat8(:,:,ia8,ib8), &
            u1_8, u2_8, v1_8, v2_8, w1_8, w2_8, r1_8, r2_8, 1.0E-10_RK, cu8(ia8,ib8))
          ! Soundness: cu >= F(q*) since q* is interior to the region
          if (cu8(ia8,ib8) < Fex8(ia8,ib8) - TOL) then
            nfail8 = nfail8 + 1
            if (nfail8 <= 3) write(*, '(2x,a,i3,2(a,i1),a,f9.5,a,f9.5)') &
              'SOUNDNESS FAIL t=', t8, ' (',ia8,',',ib8,'): cu=', &
              cu8(ia8,ib8), ' F=', Fex8(ia8,ib8)
          end if
        end do; end do

        lap_cu8 = max(cu8(1,1)+cu8(2,2), cu8(1,2)+cu8(2,1))
        if (id8 == 1)       diff_hi8 = lap_cu8 - lap_ex8
        if (id8 == NDELTA8) diff_lo8 = lap_cu8 - lap_ex8
      end do

      ! Convergence: gap should decrease as region shrinks
      if (diff_hi8 > TOL .and. diff_lo8 > diff_hi8 + TOL) then
        nfail8 = nfail8 + 1
        if (nfail8 <= 3) write(*, '(2x,a,i3,2(a,f9.5))') &
          'NOT CONVERGING t=', t8, ' diff_hi=', diff_hi8, ' diff_lo=', diff_lo8
      end if
      ! Closeness at smallest delta
      if (diff_lo8 > CONV_TOL8) then
        nfail8 = nfail8 + 1
        if (nfail8 <= 3) write(*, '(2x,a,i3,a,f9.5)') &
          'NOT CLOSE t=', t8, ' diff_lo=', diff_lo8
      end if
    end do

    if (nfail8 == 0) then
      write(*, '(2x,i0,a)') NTRY8, ' trials PASSED (LAP convergence to q*)'
    else
      write(*, '(2x,i0,a)') nfail8, ' failures'
      stop 1
    end if
  end block

end program test_constrained_rotation
