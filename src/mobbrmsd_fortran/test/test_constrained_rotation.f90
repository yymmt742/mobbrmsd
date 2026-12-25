!| Correctness and timing test for mod_constrained_rotation.
!
!  Sections:
!    1) eigh4 (Ferrari) correctness         — random traceless 4×4, 10000 trials
!    1b) find_a_cubic_root correctness      — spot checks + 10000 random trials
!    2) constrained_upper_flat timing       — random K, ncs = 0..6, NREP repeats
!    3) build_K correctness                 — q^T K q == tr[R(q)C], 10000 trials
!    4) constrained_upper_flat correctness  — UB property vs brute-force, ncs=1..6, 600 trials
!       (a) ncs=0 exact: ub == lam(4)
!       (b) monotone:    ub <= lam(4) + TOL
!       (c) flat == nc:  |ub_flat - ub_nc| <= TOL
!       (d) UB valid:    ub >= brute-force max over feasible S^3 samples
!
!  Compile-time tuning knob: set NREP at the top of the file.
program test_constrained_rotation
  use mod_constrained_rotation, only: build_K, eigh4, qtKq, constrained_upper_flat, constrained_upper_nc, &
      find_a_cubic_root
  use mod_params, only: IK, RK
  implicit none

  ! ── tuning ──────────────────────────────────────────────────────────────
  integer, parameter :: NREP   = 100000
  integer, parameter :: NTRIAL = 10000
#ifdef USE_REAL32
  real(RK), parameter :: TOL    = 2.0e-1_RK
  real(RK), parameter :: TOL_CU = 1.0e-4_RK   ! tol passed to constrained_upper: >= sqrt(eps_sp)~3.5e-4
#else
  real(RK), parameter :: TOL    = 1.0e-8_RK
  real(RK), parameter :: TOL_CU = 1.0e-10_RK
#endif

  ! ── local ────────────────────────────────────────────────────────────────
  integer  :: trial, i, j, fail4, ncs
  real(RK) :: A4(4, 4), A4_packed(10), lam4(4), V4(4, 4), W_e4(40)
  real(RK) :: Av4(4), res, ortho, rr
  real(RK) :: s(12)

  ! timing
  real(RK) :: K(10), lam(4), V(4, 4), C(3, 3)
  real(RK) :: constraints(4, 6), cs_pad(4, 6)
  real(RK) :: ub, dt_ns, W_cu(95)
  real     :: cpu0, cpu1

  ! ── 1. eigh4 correctness ────────────────────────────────────────────────
  write(*, '(a)') '=== eigh4 (Ferrari) correctness ==='
  fail4 = 0
  do trial = 1, NTRIAL
    call random_number(s)
    s = s * 4.0_RK - 2.0_RK
    A4(1, 1) = s(1);  A4(2, 2) = s(2);  A4(3, 3) = s(3)
    A4(4, 4) = -(s(1) + s(2) + s(3))
    A4(1, 2) = s(4);  A4(2, 1) = s(4)
    A4(1, 3) = s(5);  A4(3, 1) = s(5)
    A4(1, 4) = s(6);  A4(4, 1) = s(6)
    A4(2, 3) = s(7);  A4(3, 2) = s(7)
    A4(2, 4) = s(8);  A4(4, 2) = s(8)
    A4(3, 4) = s(9);  A4(4, 3) = s(9)
    A4_packed(1)=A4(1,1); A4_packed(2)=A4(1,2); A4_packed(3)=A4(1,3); A4_packed(4)=A4(1,4)
    A4_packed(5)=A4(2,2); A4_packed(6)=A4(2,3); A4_packed(7)=A4(2,4)
    A4_packed(8)=A4(3,3); A4_packed(9)=A4(3,4); A4_packed(10)=A4(4,4)
    call eigh4(A4_packed, lam4, V4, W_e4)
    do i = 1, 4
      Av4 = matmul(A4, V4(:, i)) - lam4(i) * V4(:, i)
      res = sqrt(dot_product(Av4, Av4))
      if (res > TOL) then
        fail4 = fail4 + 1
        if (fail4 <= 3) write(*, '(2x,a,i6,a,i1,a,es10.3)') &
          'FAIL trial=', trial, ' eig=', i, ' res=', res
      end if
    end do
    do i = 1, 4; do j = i, 4
      ortho = dot_product(V4(:, i), V4(:, j))
      rr = merge(1.0_RK, 0.0_RK, i == j)
      if (abs(ortho - rr) > TOL) then
        fail4 = fail4 + 1
        if (fail4 <= 3) write(*, '(2x,a,i6,a,2i2,a,es10.3)') &
          'ORTHO FAIL trial=', trial, ' (', i, j, ') err=', abs(ortho - rr)
      end if
    end do; end do
  end do
  if (fail4 == 0) then
    write(*, '(2x,i0,a)') NTRIAL, ' trials PASSED'
  else
    write(*, '(2x,i0,a,i0,a)') fail4, ' failures / ', NTRIAL, ' trials'
    stop 1
  end if

  ! ── 1b. find_a_cubic_root correctness ────────────────────────────────────
  !  Verifies x^3 + p*x + q ≈ 0 for every branch:
  !    invcbrt (p≈0), sqrt (q≈0), trig (p<0, 2ρ³≥|q|),
  !    cosh (p<0, 2ρ³<|q|), sinh (p>0).
  !
  !  Precision characteristics:
  !    invcbrt: ~1e-8 residual (2 NR steps from R4 bit-hack, by design)
  !    cosh_acosh: machine precision (convergence-tested NR loop)
  !    cos_acos: machine precision except near double roots (φ→0 or π),
  !              where Newton diverges due to f'(t*)≈0; residual up to ~1e-6.
  !    sinh_asinh: ~1e-7 residual (2 fixed NR steps, no convergence test).
  !                The comment "Two steps suffice for double precision" is
  !                incorrect for inputs |w| ≈ 1.3; actual accuracy ~8 sig. digits.
  write(*, '(a)') '=== find_a_cubic_root correctness ==='
  block
    integer, parameter :: N_CR = 10000
    ! Branch-specific tolerances reflecting actual achievable precision:
    !   TOL_EXACT : branches with Newton convergence check → ~machine epsilon
    !   TOL_INVCB : invcbrt (R4 bit-hack + 2 NR steps, by design ~1e-8 relative)
    !   TOL_DROOT : cos_acos at exact double root (f'=0 → linear Newton, ~1e-6)
    !   TOL_RAND  : random trials (includes near-double-root cos_acos cases)
#ifdef USE_REAL32
    real(RK), parameter :: TOL_EXACT = 1.0E-4_RK
    real(RK), parameter :: TOL_INVCB = 1.0E-3_RK
    real(RK), parameter :: TOL_DROOT = 1.0E-3_RK
    real(RK), parameter :: TOL_RAND  = 1.0E-3_RK
#else
    real(RK), parameter :: TOL_EXACT = 1.0E-10_RK
    real(RK), parameter :: TOL_INVCB = 1.0E-7_RK
    real(RK), parameter :: TOL_DROOT = 1.0E-5_RK
    real(RK), parameter :: TOL_RAND  = 1.0E-5_RK
#endif
    real(RK) :: p_cr, q_cr, x_cr, w_cr(4), res_cr, s_cr(2)
    integer  :: fail_cr, itrial

    fail_cr = 0

    ! invcbrt branch: p≈0, q=±8  → x=∓2
    ! Precision limited by invcbrt design (~1e-8 relative from R4 bit-hack + 2 NR steps)
    call find_a_cubic_root(0.0_RK, 8.0_RK, x_cr, w_cr(1),w_cr(2),w_cr(3),w_cr(4))
    res_cr = abs(x_cr**3 + 8.0_RK)
    if (res_cr > TOL_INVCB) then; fail_cr = fail_cr + 1
      write(*,'(2x,a,2es12.4)') 'FAIL invcbrt (p=0,q=8) x,res=',x_cr,res_cr; end if

    call find_a_cubic_root(0.0_RK, -8.0_RK, x_cr, w_cr(1),w_cr(2),w_cr(3),w_cr(4))
    res_cr = abs(x_cr**3 - 8.0_RK)
    if (res_cr > TOL_INVCB) then; fail_cr = fail_cr + 1
      write(*,'(2x,a,2es12.4)') 'FAIL invcbrt (p=0,q=-8) x,res=',x_cr,res_cr; end if

    ! sqrt branch: q≈0, p=-4  → t³-4t=0, x=2
    call find_a_cubic_root(-4.0_RK, 0.0_RK, x_cr, w_cr(1),w_cr(2),w_cr(3),w_cr(4))
    res_cr = abs(x_cr**3 - 4.0_RK*x_cr)
    if (res_cr > TOL_EXACT) then; fail_cr = fail_cr + 1
      write(*,'(2x,a,2es12.4)') 'FAIL sqrt (p=-4,q=0) x,res=',x_cr,res_cr; end if

    ! trig branch: (t-1)²(t+2)=0  → p=-3, q=2, largest root x=1
    ! Double root at x=1: cos_acos Newton diverges (f'=0); linear convergence only
    call find_a_cubic_root(-3.0_RK, 2.0_RK, x_cr, w_cr(1),w_cr(2),w_cr(3),w_cr(4))
    res_cr = abs(x_cr**3 - 3.0_RK*x_cr + 2.0_RK)
    if (res_cr > TOL_DROOT) then; fail_cr = fail_cr + 1
      write(*,'(2x,a,2es12.4)') 'FAIL trig double root (p=-3,q=2) x,res=',x_cr,res_cr; end if

    ! trig branch: (t+1)²(t-2)=0  → p=-3, q=-2, largest root x=2 (simple root, full prec)
    call find_a_cubic_root(-3.0_RK, -2.0_RK, x_cr, w_cr(1),w_cr(2),w_cr(3),w_cr(4))
    res_cr = abs(x_cr**3 - 3.0_RK*x_cr - 2.0_RK)
    if (res_cr > TOL_EXACT) then; fail_cr = fail_cr + 1
      write(*,'(2x,a,2es12.4)') 'FAIL trig simple root (p=-3,q=-2) x,res=',x_cr,res_cr; end if

    ! cosh branch: p=-1, q=-5 (2ρ³≈0.385 < |q|=5), unique real root ≈1.904
    call find_a_cubic_root(-1.0_RK, -5.0_RK, x_cr, w_cr(1),w_cr(2),w_cr(3),w_cr(4))
    res_cr = abs(x_cr**3 - x_cr - 5.0_RK)
    if (res_cr > TOL_EXACT) then; fail_cr = fail_cr + 1
      write(*,'(2x,a,2es12.4)') 'FAIL cosh (p=-1,q=-5) x,res=',x_cr,res_cr; end if

    ! cosh branch: p=-1, q=5 (q>0, root is negative ≈-1.904)
    call find_a_cubic_root(-1.0_RK, 5.0_RK, x_cr, w_cr(1),w_cr(2),w_cr(3),w_cr(4))
    res_cr = abs(x_cr**3 - x_cr + 5.0_RK)
    if (res_cr > TOL_EXACT) then; fail_cr = fail_cr + 1
      write(*,'(2x,a,2es12.4)') 'FAIL cosh (p=-1,q=5) x,res=',x_cr,res_cr; end if

    ! sinh branch: p=3, q=-2  (one real root ≈0.596) — machine precision after conv. fix
    call find_a_cubic_root(3.0_RK, -2.0_RK, x_cr, w_cr(1),w_cr(2),w_cr(3),w_cr(4))
    res_cr = abs(x_cr**3 + 3.0_RK*x_cr - 2.0_RK)
    if (res_cr > TOL_EXACT) then; fail_cr = fail_cr + 1
      write(*,'(2x,a,2es12.4)') 'FAIL sinh (p=3,q=-2) x,res=',x_cr,res_cr; end if

    ! sinh branch: p=3, q=2  (one real root ≈-0.596) — machine precision after conv. fix
    call find_a_cubic_root(3.0_RK, 2.0_RK, x_cr, w_cr(1),w_cr(2),w_cr(3),w_cr(4))
    res_cr = abs(x_cr**3 + 3.0_RK*x_cr + 2.0_RK)
    if (res_cr > TOL_EXACT) then; fail_cr = fail_cr + 1
      write(*,'(2x,a,2es12.4)') 'FAIL sinh (p=3,q=2) x,res=',x_cr,res_cr; end if

    ! Random trials over p∈[-2,2], q∈[-2,2] — exercises all branches stochastically
    ! TOL_RAND covers near-double-root cos_acos cases (~1e-6 residual at discriminant≈0)
    do itrial = 1, N_CR
      call random_number(s_cr)
      p_cr = (s_cr(1) - 0.5_RK) * 4.0_RK
      q_cr = (s_cr(2) - 0.5_RK) * 4.0_RK
      call find_a_cubic_root(p_cr, q_cr, x_cr, w_cr(1),w_cr(2),w_cr(3),w_cr(4))
      res_cr = abs(x_cr**3 + p_cr*x_cr + q_cr)
      if (res_cr > TOL_RAND) then
        fail_cr = fail_cr + 1
        if (fail_cr <= 3) write(*,'(2x,a,i6,a,4es12.4)') &
          'FAIL random itrial=',itrial,' p,q,x,res=',p_cr,q_cr,x_cr,res_cr
      end if
    end do

    if (fail_cr == 0) then
      write(*, '(2x,i0,a)') N_CR, ' trials PASSED'
    else
      write(*, '(2x,i0,a)') fail_cr, ' failures'
      stop 1
    end if
  end block

  ! ── 2. constrained_upper_flat timing ────────────────────────────────────
  write(*, '(a)') '=== constrained_upper_flat timing ==='
  write(*, '(a)') 'ncs,n_calls,time_ns_per_call'

  call random_number(C)
  C = C * 2.0_RK - 1.0_RK
  call build_K(C, K)
  call eigh4(K, lam, V, W_e4)

  call random_number(constraints)
  constraints = constraints * 2.0_RK - 1.0_RK
  do j = 1, 6
    constraints(:, j) = constraints(:, j) / sqrt(sum(constraints(:, j)**2))
  end do

  do ncs = 0, 6
    cs_pad = 0.0_RK
    cs_pad(:, 1:ncs) = constraints(:, 1:ncs)
    call cpu_time(cpu0)
    do trial = 1, NREP
      call constrained_upper_flat(K, lam, V, &
          cs_pad(:,1), cs_pad(:,2), cs_pad(:,3), cs_pad(:,4), cs_pad(:,5), cs_pad(:,6), &
          0.0_RK, 1.0_RK, TOL_CU, ub, W_cu)
    end do
    call cpu_time(cpu1)
    dt_ns = real(cpu1 - cpu0, RK) / real(NREP, RK) * 1.0e9_RK
    write(*, '(a,i2,a,i0,a,f12.1)') 'constrained_upper_flat,ncs=', ncs, ',', NREP, ',', dt_ns
  end do

  ! ── 3. build_K correctness ────────────────────────────────────────────────
  !  Verify: q^T K(C) q  ==  tr[ R(q) C ]
  !  R(q) is the rotation matrix for unit quaternion q = (q0,q1,q2,q3).
  write(*, '(a)') '=== build_K correctness ==='
  block
    integer, parameter :: N_BK = 10000
    real(RK) :: q4(4), Cbk(3,3), Kbk(10), Rbk(3,3), RCbk(3,3)
    real(RK) :: qtKq_val, trRC, err_bk
    integer  :: fail_bk

    fail_bk = 0
    do trial = 1, N_BK
      call random_number(q4)
      q4 = q4 * 2.0_RK - 1.0_RK
      q4 = q4 / sqrt(sum(q4**2))

      call random_number(Cbk)
      Cbk = Cbk * 2.0_RK - 1.0_RK

      call build_K(Cbk, Kbk)
      qtKq_val = qtKq(Kbk, q4)

      Rbk(1,1) = q4(1)**2 + q4(2)**2 - q4(3)**2 - q4(4)**2
      Rbk(2,1) = 2.0_RK*(q4(2)*q4(3) + q4(1)*q4(4))
      Rbk(3,1) = 2.0_RK*(q4(2)*q4(4) - q4(1)*q4(3))
      Rbk(1,2) = 2.0_RK*(q4(2)*q4(3) - q4(1)*q4(4))
      Rbk(2,2) = q4(1)**2 - q4(2)**2 + q4(3)**2 - q4(4)**2
      Rbk(3,2) = 2.0_RK*(q4(3)*q4(4) + q4(1)*q4(2))
      Rbk(1,3) = 2.0_RK*(q4(2)*q4(4) + q4(1)*q4(3))
      Rbk(2,3) = 2.0_RK*(q4(3)*q4(4) - q4(1)*q4(2))
      Rbk(3,3) = q4(1)**2 - q4(2)**2 - q4(3)**2 + q4(4)**2

      RCbk = matmul(Rbk, Cbk)
      trRC = RCbk(1,1) + RCbk(2,2) + RCbk(3,3)

      err_bk = abs(qtKq_val - trRC)
      if (err_bk > TOL) then
        fail_bk = fail_bk + 1
        if (fail_bk <= 3) write(*, '(2x,a,i6,a,es10.3)') &
          'FAIL trial=', trial, '  |q^T K q - tr[RC]|=', err_bk
      end if
    end do
    if (fail_bk == 0) then
      write(*, '(2x,i0,a)') N_BK, ' trials PASSED'
    else
      write(*, '(2x,i0,a,i0,a)') fail_bk, ' failures / ', N_BK, ' trials'
      stop 1
    end if
  end block

  ! ── 4. constrained_upper_flat correctness ─────────────────────────────────
  !  (a) ncs=0 exact:  ub == lam(4)
  !  (b) monotone:     ub <= lam(4) + TOL  (constraints reduce the maximum)
  !  (c) flat == nc:   |ub_flat - ub_nc| <= TOL  (two impls agree)
  !  (d) UB valid:     ub >= brute-force max over feasible S^3 samples
  !  ncs cycles 1..6 so each constraint count gets 100 trials.
  write(*, '(a)') '=== constrained_upper_flat correctness ==='
  block
    integer, parameter :: N_CU = 600
    integer, parameter :: N_BF = 50000
    real(RK) :: Ccu(3,3), Kcu(10), lamcu(4), Vcu(4,4), W_e4cu(40), W_cu_cu(95)
    real(RK) :: cscu(4,6), qsample(4), val_s, bf_max, ub_cu, bf_q(4)
    real(RK) :: cs_zero(4), ub_nc, W_nc(400)
    integer  :: fail_cu, fail_mono, fail_agree, fail_ub, ncs_cu, kk, bf
    logical  :: feas, feas_pos, feas_neg

    fail_cu = 0; fail_mono = 0; fail_agree = 0; fail_ub = 0
    cs_zero = 0.0_RK
    block
      integer :: seed_sz, kk2
      integer, allocatable :: seed_arr(:)
      call random_seed(size=seed_sz)
      allocate(seed_arr(seed_sz))
      do kk2 = 1, seed_sz; seed_arr(kk2) = 42 + kk2*17; end do
      call random_seed(put=seed_arr)
      deallocate(seed_arr)
    end block
    do trial = 1, N_CU
      call random_number(Ccu)
      Ccu = Ccu * 2.0_RK - 1.0_RK
      call build_K(Ccu, Kcu)
      call eigh4(Kcu, lamcu, Vcu, W_e4cu)

      ! (a) ncs=0 exact: ub == lam(4)
      call constrained_upper_flat(Kcu, lamcu, Vcu, &
          cs_zero, cs_zero, cs_zero, cs_zero, cs_zero, cs_zero, &
          0.0_RK, 1.0_RK, TOL_CU, ub_cu, W_cu_cu)
      if (abs(ub_cu - lamcu(4)) > TOL) then
        fail_cu = fail_cu + 1
        if (fail_cu <= 3) write(*, '(2x,a,i5,a,2es12.4)') &
          'ncs=0 FAIL trial=', trial, '  ub,lam4=', ub_cu, lamcu(4)
      end if

      ! Build random unit constraints; cycle ncs = 1..6
      call random_number(cscu)
      cscu = cscu * 2.0_RK - 1.0_RK
      ncs_cu = 1 + mod(trial - 1, 6)   ! 1..6 active constraints
      do kk = 1, ncs_cu
        cscu(:,kk) = cscu(:,kk) / sqrt(sum(cscu(:,kk)**2))
      end do
      do kk = ncs_cu+1, 6
        cscu(:,kk) = 0.0_RK
      end do

      call constrained_upper_flat(Kcu, lamcu, Vcu, &
          cscu(:,1), cscu(:,2), cscu(:,3), cscu(:,4), cscu(:,5), cscu(:,6), &
          0.0_RK, 1.0_RK, TOL_CU, ub_cu, W_cu_cu)

      ! (b) monotone: ub <= lam(4) (constraints cannot increase the maximum)
      if (ub_cu > lamcu(4) + TOL) then
        fail_mono = fail_mono + 1
        if (fail_mono <= 3) write(*, '(2x,a,i5,a,i0,a,2es12.4)') &
          'monotone FAIL trial=', trial, '  ncs=', ncs_cu, '  ub,lam4=', ub_cu, lamcu(4)
      end if

      ! (c) flat == nc: both implementations must agree
      call constrained_upper_nc(Kcu, lamcu, Vcu, cscu, ncs_cu, &
          0.0_RK, 1.0_RK, TOL_CU, ub_nc, W_nc)
      if (abs(ub_cu - ub_nc) > TOL) then
        fail_agree = fail_agree + 1
        if (fail_agree <= 3) write(*, '(2x,a,i5,a,i0,a,2es12.4)') &
          'flat/nc disagree FAIL trial=', trial, '  ncs=', ncs_cu, '  ub_flat,ub_nc=', ub_cu, ub_nc
      end if

      ! (d) UB valid: ub >= brute-force max over feasible samples on S^3
      bf_max = -huge(0.0_RK); bf_q = 0.0_RK
      do bf = 1, N_BF
        call random_number(qsample)
        qsample = qsample * 2.0_RK - 1.0_RK
        qsample = qsample / sqrt(sum(qsample**2))
        feas_pos = .true.
        do kk = 1, ncs_cu
          if (dot_product(cscu(:,kk), qsample) < 0.0_RK) then; feas_pos = .false.; exit; end if
        end do
        feas_neg = .true.
        do kk = 1, ncs_cu
          if (dot_product(cscu(:,kk), qsample) > 0.0_RK) then; feas_neg = .false.; exit; end if
        end do
        feas = feas_pos .or. feas_neg
        if (feas) then
          val_s = qtKq(Kcu, qsample)
          if (val_s > bf_max) then; bf_max = val_s; bf_q = qsample; end if
        end if
      end do
      if (bf_max > -huge(0.0_RK) * 0.5_RK .and. ub_cu < bf_max - TOL) then
        fail_ub = fail_ub + 1
        if (fail_ub <= 3) then
          write(*, '(2x,a,i5,a,i0,a,3es12.4)') &
            'UB-below-bf FAIL trial=', trial, '  ncs=', ncs_cu, '  ub,ub_nc,bf_max=', ub_cu, ub_nc, bf_max
          write(*, '(4x,a,4es11.4)') 'bf_q=', bf_q
          write(*, '(4x,a,4es11.4)') 'lamcu=', lamcu
        end if
      end if
    end do
    if (fail_cu == 0 .and. fail_mono == 0 .and. fail_agree == 0 .and. fail_ub == 0) then
      write(*, '(2x,i0,a)') N_CU, ' trials PASSED'
    else
      if (fail_cu    > 0) write(*, '(2x,i0,a,i0,a)') fail_cu,    ' ncs=0-exact failures / ',     N_CU, ' trials'
      if (fail_mono  > 0) write(*, '(2x,i0,a,i0,a)') fail_mono,  ' monotone failures / ',        N_CU, ' trials'
      if (fail_agree > 0) write(*, '(2x,i0,a,i0,a)') fail_agree, ' flat/nc-disagree failures / ', N_CU, ' trials'
      if (fail_ub    > 0) write(*, '(2x,i0,a,i0,a)') fail_ub,    ' UB-below-bf failures / ',     N_CU, ' trials'
      stop 1
    end if
  end block

end program test_constrained_rotation
