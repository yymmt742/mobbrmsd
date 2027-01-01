!| Correctness and timing test for mod_constrained_rotation.
!
!  Sections:
!    1) eigh4 (Ferrari) correctness         — random traceless 4×4, 10000 trials
!    2) constrained_upper timing       — random K, ncs = 0..6, NREP repeats
!    3) build_K correctness                 — q^T K q == tr[R(q)C], 10000 trials
!    4) constrained_upper correctness  — UB property vs brute-force, ncs=1..6, 600 trials
!       (a) ncs=0 exact: ub == lam(4)
!       (b) monotone:    ub <= lam(4) + TOL
!       (c) flat == nc:  |ub - ub_nc| <= TOL, where nc is given the halfplane q(1) >= 0 explicitly
!       (d) UB valid:    ub >= brute-force max over feasible S^3 samples with q(1) >= 0
!    5) radial constraint r1 <= |v|^2 <= r2, for random halfplanes and for the regions of mod_so3_cs
!       (a) ub >= maximum found by random ascents in the region
!       (b) ub is attained by q_out, which is in the region. ub is therefore exact with (a)
!       (c) degenerate matrices: 0, K of an atom on the x axis, and K = diag(1, 1, -1, -1)
!
!  Compile-time tuning knob: set NREP at the top of the file.
program test_constrained_rotation
  use mod_constrained_rotation, only: build_K, qtKq, constrained_upper, constrained_upper_worksize, &
                                      constrained_upper_nc
  use mod_eigh4, only: eigh4
  use mod_params, only: IK, RK
  implicit none

  ! ── tuning ──────────────────────────────────────────────────────────────
  integer, parameter :: NREP = 100000
  integer, parameter :: NTRIAL = 10000
#ifdef USE_REAL32
  real(RK), parameter :: TOL = 2.0E-1_RK
  real(RK), parameter :: TOL_CU = 1.0E-4_RK   ! tol passed to constrained_upper: >= sqrt(eps_sp)~3.5e-4
#else
  real(RK), parameter :: TOL = 1.0E-8_RK
  real(RK), parameter :: TOL_CU = 1.0E-10_RK
#endif

  ! ── local ────────────────────────────────────────────────────────────────
  integer  :: trial, i, j, fail4, ncs
  real(RK) :: A4(4, 4), A4_packed(10), lam4(4), V4(4, 4), W_e4(40)
  real(RK) :: Av4(4), res, ortho, rr
  real(RK) :: s(12)

  ! timing
  real(RK) :: K(10), lam(4), V(4, 4), C(3, 3)
  real(RK) :: constraints(4, 6), cs_pad(4, 6)
  real(RK) :: ub, dt_ns
  real(RK), allocatable :: W_cu(:)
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
    A4_packed(1) = A4(1, 1); A4_packed(2) = A4(1, 2); A4_packed(3) = A4(1, 3); A4_packed(4) = A4(1, 4)
    A4_packed(5) = A4(2, 2); A4_packed(6) = A4(2, 3); A4_packed(7) = A4(2, 4)
    A4_packed(8) = A4(3, 3); A4_packed(9) = A4(3, 4); A4_packed(10) = A4(4, 4)
    call eigh4(A4_packed, lam4, V4, W_e4)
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
  allocate (W_cu(constrained_upper_worksize()))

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
                             0.0_RK, 1.0_RK, TOL_CU, ub, W_cu)
    end do
    call CPU_TIME(cpu1)
    dt_ns = real(cpu1 - cpu0, RK) / real(NREP, RK) * 1.0E9_RK
    write (*, '(a,i2,a,i0,a,f12.1)') 'constrained_upper,ncs=', ncs, ',', NREP, ',', dt_ns
  end do

  ! ── 3. build_K correctness ────────────────────────────────────────────────
  !  Verify: q^T K(C) q  ==  tr[ R(q) C ]
  !  R(q) is the rotation matrix for unit quaternion q = (q0,q1,q2,q3).
  write (*, '(a)') '=== build_K correctness ==='
  block
    integer, parameter :: N_BK = 10000
    real(RK) :: q4(4), Cbk(3, 3), Kbk(10), Rbk(3, 3), RCbk(3, 3)
    real(RK) :: qtKq_val, trRC, err_bk
    integer  :: fail_bk

    fail_bk = 0
    do trial = 1, N_BK
      call RANDOM_NUMBER(q4)
      q4 = q4 * 2.0_RK - 1.0_RK
      q4 = q4 / SQRT(SUM(q4**2))

      call RANDOM_NUMBER(Cbk)
      Cbk = Cbk * 2.0_RK - 1.0_RK

      call build_K(Cbk, Kbk)
      qtKq_val = qtKq(Kbk, q4)

      Rbk(1, 1) = q4(1)**2 + q4(2)**2 - q4(3)**2 - q4(4)**2
      Rbk(2, 1) = 2.0_RK * (q4(2) * q4(3) + q4(1) * q4(4))
      Rbk(3, 1) = 2.0_RK * (q4(2) * q4(4) - q4(1) * q4(3))
      Rbk(1, 2) = 2.0_RK * (q4(2) * q4(3) - q4(1) * q4(4))
      Rbk(2, 2) = q4(1)**2 - q4(2)**2 + q4(3)**2 - q4(4)**2
      Rbk(3, 2) = 2.0_RK * (q4(3) * q4(4) + q4(1) * q4(2))
      Rbk(1, 3) = 2.0_RK * (q4(2) * q4(4) + q4(1) * q4(3))
      Rbk(2, 3) = 2.0_RK * (q4(3) * q4(4) - q4(1) * q4(2))
      Rbk(3, 3) = q4(1)**2 - q4(2)**2 - q4(3)**2 + q4(4)**2

      RCbk = MATMUL(Rbk, Cbk)
      trRC = RCbk(1, 1) + RCbk(2, 2) + RCbk(3, 3)

      err_bk = ABS(qtKq_val - trRC)
      if (err_bk > TOL) then
        fail_bk = fail_bk + 1
        if (fail_bk <= 3) write (*, '(2x,a,i6,a,es10.3)') &
          'FAIL trial=', trial, '  |q^T K q - tr[RC]|=', err_bk
      end if
    end do
    if (fail_bk == 0) then
      write (*, '(2x,i0,a)') N_BK, ' trials PASSED'
    else
      write (*, '(2x,i0,a,i0,a)') fail_bk, ' failures / ', N_BK, ' trials'
      stop 1
    end if
  end block

  ! ── 4. constrained_upper correctness ─────────────────────────────────
  !  (a) ncs=0 exact:  ub == lam(4)
  !  (b) monotone:     ub <= lam(4) + TOL  (constraints reduce the maximum)
  !  (c) flat == nc:   |ub - ub_nc| <= TOL  (nc is given q(1) >= 0 explicitly)
  !  (d) UB valid:     ub >= brute-force max over feasible S^3 samples with q(1) >= 0
  !  ncs cycles 1..6 so each constraint count gets 100 trials.
  write (*, '(a)') '=== constrained_upper correctness ==='
  block
    integer, parameter :: N_CU = 600
    integer, parameter :: N_BF = 50000
    real(RK) :: Ccu(3, 3), Kcu(10), lamcu(4), Vcu(4, 4), W_e4cu(40), W_cu_cu(constrained_upper_worksize())
    real(RK) :: cscu(4, 7), qsample(4), val_s, bf_max, ub_cu, bf_q(4)
    real(RK) :: cs_zero(4), ub_nc, W_nc(400)
    integer  :: fail_cu, fail_mono, fail_agree, fail_ub, ncs_cu, kk, bf
    logical  :: feas

    fail_cu = 0; fail_mono = 0; fail_agree = 0; fail_ub = 0
    cs_zero = 0.0_RK
    block
      integer :: seed_sz, kk2
      integer, allocatable :: seed_arr(:)
      call RANDOM_SEED(size=seed_sz)
      allocate (seed_arr(seed_sz))
      do kk2 = 1, seed_sz; seed_arr(kk2) = 42 + kk2 * 17; end do
      call RANDOM_SEED(put=seed_arr)
      deallocate (seed_arr)
    end block
    do trial = 1, N_CU
      call RANDOM_NUMBER(Ccu)
      Ccu = Ccu * 2.0_RK - 1.0_RK
      call build_K(Ccu, Kcu)
      call eigh4(Kcu, lamcu, Vcu, W_e4cu)

      ! (a) ncs=0 exact: ub == lam(4)
      call constrained_upper(Kcu, lamcu, Vcu, &
                             cs_zero, cs_zero, cs_zero, cs_zero, cs_zero, cs_zero, &
                             0.0_RK, 1.0_RK, TOL_CU, ub_cu, W_cu_cu)
      if (ABS(ub_cu - lamcu(4)) > TOL) then
        fail_cu = fail_cu + 1
        if (fail_cu <= 3) write (*, '(2x,a,i5,a,2es12.4)') &
          'ncs=0 FAIL trial=', trial, '  ub,lam4=', ub_cu, lamcu(4)
      end if

      ! Build random unit constraints; cycle ncs = 1..6
      call RANDOM_NUMBER(cscu)
      cscu = cscu * 2.0_RK - 1.0_RK
      ncs_cu = 1 + MOD(trial - 1, 6)   ! 1..6 active constraints
      do kk = 1, ncs_cu
        cscu(:, kk) = cscu(:, kk) / SQRT(SUM(cscu(:, kk)**2))
      end do
      do kk = ncs_cu + 1, 7
        cscu(:, kk) = 0.0_RK
      end do

      call constrained_upper(Kcu, lamcu, Vcu, &
                             cscu(:, 1), cscu(:, 2), cscu(:, 3), cscu(:, 4), cscu(:, 5), cscu(:, 6), &
                             0.0_RK, 1.0_RK, TOL_CU, ub_cu, W_cu_cu)

      ! (b) monotone: ub <= lam(4) (constraints cannot increase the maximum)
      if (ub_cu > lamcu(4) + TOL) then
        fail_mono = fail_mono + 1
        if (fail_mono <= 3) write (*, '(2x,a,i5,a,i0,a,2es12.4)') &
          'monotone FAIL trial=', trial, '  ncs=', ncs_cu, '  ub,lam4=', ub_cu, lamcu(4)
      end if

      ! (c) flat == nc: both implementations must agree
      cscu(1, ncs_cu + 1) = 1.0_RK
      call constrained_upper_nc(Kcu, lamcu, Vcu, cscu, ncs_cu + 1, &
                                0.0_RK, 1.0_RK, TOL_CU, ub_nc, W_nc)
      if (ABS(ub_cu - ub_nc) > TOL) then
        fail_agree = fail_agree + 1
        if (fail_agree <= 3) write (*, '(2x,a,i5,a,i0,a,2es12.4)') &
          'flat/nc disagree FAIL trial=', trial, '  ncs=', ncs_cu, '  ub,ub_nc=', ub_cu, ub_nc
      end if

      ! (d) UB valid: ub >= brute-force max over feasible samples on S^3
      bf_max = -HUGE(0.0_RK); bf_q = 0.0_RK
      do bf = 1, N_BF
        call RANDOM_NUMBER(qsample)
        qsample = qsample * 2.0_RK - 1.0_RK
        qsample = qsample / SQRT(SUM(qsample**2))
        qsample = SIGN(1.0_RK, qsample(1)) * qsample
        feas = .true.
        do kk = 1, ncs_cu
          if (DOT_PRODUCT(cscu(:, kk), qsample) < 0.0_RK) then; feas = .false.; exit; end if
        end do
        if (feas) then
          val_s = qtKq(Kcu, qsample)
          if (val_s > bf_max) then; bf_max = val_s; bf_q = qsample; end if
        end if
      end do
      if (bf_max > -HUGE(0.0_RK) * 0.5_RK .and. ub_cu < bf_max - TOL) then
        fail_ub = fail_ub + 1
        if (fail_ub <= 3) then
          write (*, '(2x,a,i5,a,i0,a,3es12.4)') &
            'UB-below-bf FAIL trial=', trial, '  ncs=', ncs_cu, '  ub,ub_nc,bf_max=', ub_cu, ub_nc, bf_max
          write (*, '(4x,a,4es11.4)') 'bf_q=', bf_q
          write (*, '(4x,a,4es11.4)') 'lamcu=', lamcu
        end if
      end if
    end do
    if (fail_cu == 0 .and. fail_mono == 0 .and. fail_agree == 0 .and. fail_ub == 0) then
      write (*, '(2x,i0,a)') N_CU, ' trials PASSED'
    else
      if (fail_cu > 0) write (*, '(2x,i0,a,i0,a)') fail_cu, ' ncs=0-exact failures / ', N_CU, ' trials'
      if (fail_mono > 0) write (*, '(2x,i0,a,i0,a)') fail_mono, ' monotone failures / ', N_CU, ' trials'
      if (fail_agree > 0) write (*, '(2x,i0,a,i0,a)') fail_agree, ' flat/nc-disagree failures / ', N_CU, ' trials'
      if (fail_ub > 0) write (*, '(2x,i0,a,i0,a)') fail_ub, ' UB-below-bf failures / ', N_CU, ' trials'
      stop 1
    end if
  end block

  ! -- 5. radial constraint -------------------------------------------------
  write (*, '(a)') '=== constrained_upper radial constraint ==='
  block
    integer, parameter :: N_RAD = 3000, N_ASC = 3, N_STEP = 1000
#ifdef USE_REAL32
    real(RK), parameter :: TOL_RAD = 2.0E-3_RK
#else
    real(RK), parameter :: TOL_RAD = 1.0E-8_RK
#endif
    real(RK) :: Cr(3, 3), Kr(10), lamr(4), Vr(4, 4), Wr(constrained_upper_worksize()), h(4, 7), q0(4), q1(4), q2(4), qo(4), x(4)
    real(RK) :: r1, r2, width, best, scale, step, al(2), a, val, gap_sum
    integer  :: n_h, k, ia, is, fail_low, fail_att, n_act, sgn(3)
    integer, parameter :: PAIR(2, 3) = RESHAPE([2, 3, 2, 4, 3, 4], [2, 3])
    fail_low = 0; fail_att = 0; n_act = 0; gap_sum = 0.0_RK
    do trial = 1, N_RAD
      call RANDOM_NUMBER(Cr)
      Cr = Cr * 2.0_RK - 1.0_RK
      if (MOD(trial, 10) == 1) Cr(:, 2:3) = 0.0_RK                 ! degenerate
      if (MOD(trial, 30) == 1) Cr(2:3, 1) = 0.0_RK
      call build_K(Cr, Kr)
      if (MOD(trial, 50) == 2) Kr = [1., 0., 0., 0., 1., 0., 0., -1., 0., -1.]
      if (MOD(trial, 100) == 3) Kr = 0.0_RK
      scale = MAXVAL(ABS(Kr))
      call eigh4(Kr, lamr, Vr, W_e4)
      ! The region contains q0 with q0(1) >= 0
      call RANDOM_NUMBER(q0)
      q0 = q0 * 2.0_RK - 1.0_RK
      q0(1) = ABS(q0(1))
      q0 = q0 / SQRT(SUM(q0**2))
      width = 0.5_RK**MOD(trial, 7)
      call RANDOM_NUMBER(al)
      a = ASIN(MIN(1.0_RK, SQRT(SUM(q0(2:4)**2))))
      r1 = SIN(MAX(0.0_RK, a - al(1) * width))**2
      r2 = SIN(MIN(2.0_RK * ATAN(1.0_RK), a + al(2) * width))**2
      if (MOD(trial, 11) == 0) r1 = 0.0_RK
      if (MOD(trial, 13) == 0) r2 = 1.0_RK
      h = 0.0_RK
      if (MOD(trial, 2) == 0) then
        ! Region of mod_so3_cs
        n_h = 6
        sgn = MERGE(1, -1, q0(2:4) >= 0.0_RK)
        do k = 1, 3
          a = ATAN2(ABS(q0(PAIR(1, k))), ABS(q0(PAIR(2, k))))
          call RANDOM_NUMBER(al)
          al = [MAX(0.0_RK, a - al(1) * width), MIN(2.0_RK * ATAN(1.0_RK), a + al(2) * width)]
          h(PAIR(1, k), 2 * k - 1) = COS(al(1)) * sgn(PAIR(1, k) - 1)
          h(PAIR(2, k), 2 * k - 1) = -SIN(al(1)) * sgn(PAIR(2, k) - 1)
          h(PAIR(1, k), 2 * k) = -COS(al(2)) * sgn(PAIR(1, k) - 1)
          h(PAIR(2, k), 2 * k) = SIN(al(2)) * sgn(PAIR(2, k) - 1)
        end do
      else
        ! Random halfplanes
        n_h = MOD(trial / 2, 7)
        do k = 1, n_h
          call RANDOM_NUMBER(h(:, k))
          h(:, k) = h(:, k) * 2.0_RK - 1.0_RK
          h(:, k) = h(:, k) / SQRT(SUM(h(:, k)**2))
          if (DOT_PRODUCT(h(:, k), q0) < 0.0_RK) h(:, k) = -h(:, k)
        end do
      end if
      call constrained_upper(Kr, lamr, Vr, h(:, 1), h(:, 2), h(:, 3), h(:, 4), h(:, 5), h(:, 6), &
                             r1, r2, TOL_CU, ub, Wr, qo)
      n_h = n_h + 1
      h(:, n_h) = [1.0_RK, 0.0_RK, 0.0_RK, 0.0_RK]   ! added by constrained_upper
      ! (a) random ascents. The first step length is different among them
      best = -HUGE(best)
      do ia = 1, N_ASC
        q1 = q0; val = qtKq(Kr, q1)
        step = 2.0_RK / 4.0_RK**(ia - 1)
        do is = 1, N_STEP
          call RANDOM_NUMBER(x)
          q2 = q1 + step * (x - 0.5_RK)
          q2 = q2 / SQRT(SUM(q2**2))
          if (.not. in_region(q2, h, n_h, r1, r2, 0.0_RK)) cycle
          if (qtKq(Kr, q2) > val) then
            q1 = q2; val = qtKq(Kr, q1)
          else
            step = MAX(step * 0.98_RK, 1.0E-4_RK)
          end if
        end do
        best = MAX(best, val)
      end do
      if (ub < best - TOL_RAD) then
        fail_low = fail_low + 1
        if (fail_low <= 3) write (*, '(2x,a,i5,a,i2,3es14.6)') 'too low: trial=', trial, ' n=', n_h, ub, best, ub - best
      end if
      if (scale > 0.0_RK) gap_sum = gap_sum + (ub - best) / scale
      ! (b) the maximum is attained in the region
      if (.not. in_region(qo, h, n_h, r1, r2, 2 * TOL_CU) .or. ABS(qtKq(Kr, qo) - ub) > TOL_RAD) then
        fail_att = fail_att + 1
        if (fail_att <= 3) write (*, '(2x,a,i5,a,i2,2es14.6)') &
          'not attained: trial=', trial, ' n=', n_h, ub, qtKq(Kr, qo)
      end if
      a = SUM(qo(2:4)**2)
      if ((r1 > 0.0_RK .and. ABS(a - r1) < TOL_RAD) .or. (r2 < 1.0_RK .and. ABS(a - r2) < TOL_RAD)) n_act = n_act + 1
    end do
    write (*, '(2x,a,es10.2)') 'average of ub - (maximum of the samples), relative to K: ', gap_sum / N_RAD
    write (*, '(2x,a,i0)') 'maxima on the radial boundaries: ', n_act
    if (fail_low == 0 .and. fail_att == 0 .and. n_act > N_RAD / 10) then
      write (*, '(2x,i0,a)') N_RAD, ' trials PASSED'
    else
      write (*, '(2x,3(i0,a))') fail_low, ' too low, ', fail_att, ' not attained / ', N_RAD, ' trials'
      stop 1
    end if
  end block

contains

  !| True if a quaternion satisfies all the constraints within the tolerance.
  pure function in_region(q, h, n_h, r1, r2, tol) result(res)
    real(RK), intent(in) :: q(4)
    !! Unit quaternion.
    real(RK), intent(in) :: h(4, *)
    !! Normals of the halfplanes.
    integer, intent(in) :: n_h
    !! Number of the halfplanes.
    real(RK), intent(in) :: r1
    !! Lower bound of the squared norm of the vector part.
    real(RK), intent(in) :: r2
    !! Upper bound of the squared norm of the vector part.
    real(RK), intent(in) :: tol
    !! Tolerance.
    logical :: res
    !! True if `q` is in the region.
    integer :: k
    res = SUM(q(2:4)**2) >= r1 - tol .and. SUM(q(2:4)**2) <= r2 + tol
    do k = 1, n_h
      res = res .and. DOT_PRODUCT(h(:, k), q) >= -tol
    end do
  end function in_region

end program test_constrained_rotation
