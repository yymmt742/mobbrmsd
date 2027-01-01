program main
  use mod_dimspec_functions, only: D, setup_dimension
  use mod_params, only: R8, RK, IK, ONE => RONE, ZERO => RZERO
#ifdef USE_REAL32
  use mod_mobbrmsd_lapack, only: SGESVD, SGETRF
#else
  use mod_mobbrmsd_lapack, only: DGESVD, DGETRF
#endif
  use mod_rotation
  use mod_testutil
  use mod_unittest
  implicit none
  type(unittest) :: z
#ifdef USE_REAL32
  integer, parameter :: place = 1
#else
  integer, parameter :: place = 6
#endif
!
  call setup_dimension(4) ! for xd
  call z%init('test rotation')
!
  call test1(1, 100)
  call test1(2, 100)
  call test1(3, 100)
  call test1(10, 100)
  call test1(20, 100)
  call test1(100, 100)
  if (D == 3) call test_half_turn()
  if (D == 3) call test_degenerate()
  if (D == 3) call test_collinear()
!
  call z%finish_and_terminate(passing_score=0.99_R8)
!
contains
  subroutine test1(n, n_test)
    integer, intent(in)   :: n, n_test
    real(RK)              :: Y(D, n), X(D, n)
    real(RK)              :: cov(D, D), g
    real(RK)              :: rot(D, D), krot(D, D), nrm, sd, kd, rd, sm, inxy
    real(RK), allocatable :: w(:)
    character(4)          :: cn, ct
    integer               :: i
!
    allocate (w(MAX(rotation_worksize(), sdmin_worksize())))
!
    nrm = ONE / n
    X = sample(n)
    write (cn, '(I0)') n
!
    do i = 1, N_TEST
      write (ct, '(I0)') i
      rot = SO()
      Y = MATMUL(rot, X)
      g = SUM(X * X) + SUM(Y * Y)
      cov = MATMUL(X, TRANSPOSE(Y))
!
      call estimate_rotation(g, cov, krot, w)
      inxy = inner(D * n, X, MATMUL(krot, Y))
      call z%assert_almost_equal(inxy, 1.0_RK, 'X = YR '//cn//ct, place=place)
      !call z%assert_almost_equal([X], [MATMUL(krot, Y)], 'X = YR '//cn//ct, place=place)
!
      if (D <= n) call z%assert_is_eye(MATMUL(rot, krot), 'S@RT = I '//cn//ct, place=place)
      call z%assert_is_eye(MATMUL(krot, TRANSPOSE(krot)), 'R@RT = I '//cn//ct, place=place)
      call estimate_sdmin(g, cov, w)
      call z%assert_is_zero(nrm * w(1), 'sdmin = 0 '//cn//ct, place=place)
    end do
!
    do i = 1, N_TEST
      Y = 0.8 * X + 0.2 * sample(n)
      cov = MATMUL(X, TRANSPOSE(Y))
      g = SUM(X**2) + SUM(Y**2)
      call estimate_sdmin(g, cov, w)
      call Kabsch(cov, krot)
      sm = nrm * w(1)
      sd = nrm * SUM((X - MATMUL(krot, Y))**2)
      call z%assert_almost_equal(sm, sd, 'vs Kabsch', place=place)
      call estimate_rotation(g, cov, krot, w)
      rd = nrm * SUM((X - MATMUL(krot, Y))**2)
      kd = nrm * (g - SUM(cov * krot) * 2.0_RK)
      call z%assert_greater_equal(SUM(cov * krot), SUM(cov * SO()), 'CR >= CQ ')
      call z%assert_almost_equal(rd, kd, 'rd vs kd ', place=place)
      call z%assert_almost_equal(sd, rd, 'sd vs rd ', place=place)
      call z%assert_almost_equal(sm, rd, 'sdmin-sd ', place=place)
      call z%assert_is_eye(MATMUL(krot, TRANSPOSE(krot)), 'R@RT = I ', place=place)
    end do
!
  end subroutine test1
!
!| Two identical structures on a line. The covariance matrix has rank one, and the largest root is double.
!
!  The minimum is zero. The error must be the order of the rounding error, not its square root.
!  It stops at any failure, because a few failures are accepted by the passing score of the other tests.
  subroutine test_collinear()
    integer, parameter  :: NTRIAL = 20000
    !! Number of trials.
    real(RK), parameter :: TOL = 100.0_RK * EPSILON(ONE)
    real(RK) :: X(3, 2), C(3, 3), g, w(9)
    integer  :: i, nfail
    nfail = 0
    do i = 1, NTRIAL
      call RANDOM_NUMBER(X(:, 1))
      X(:, 1) = X(:, 1) + 0.1_RK
      X(:, 2) = -X(:, 1)
      C = MATMUL(X, TRANSPOSE(X))
      g = 2 * SUM(X**2)
      call estimate_sdmin(g, C, w)
      if (.not. ABS(w(1)) <= TOL * g) nfail = nfail + 1
    end do
    if (nfail > 0) then
      print '(A,I0)', 'collinear structures, number of failures: ', nfail
      error stop 'test_collinear'
    end if
  end subroutine test_collinear
!
!| Rotations by about 180 degrees around the coordinate axes, for the selection of the pivot.
!
!  The covariance matrix is \(C=R\,\mathrm{diag}(s)\) with \(s_i>0\), so the maximum of
!  \(\sum_{ij}C_{ij}R_{ij}\) is \(s_1+s_2+s_3\). It stops at any failure, because a few failures are accepted by
!  the passing score of the other tests.
  subroutine test_half_turn()
    integer, parameter  :: NTRIAL = 20000
    !! Number of trials.
#ifdef USE_REAL32
    real(RK), parameter :: TOL = 1.0E-4_RK
#else
    real(RK), parameter :: TOL = 1.0E-10_RK
#endif
    real(RK) :: q(4), s(3), C(3, 3), R(3, 3), w(17)
    integer  :: i, j, nfail
    nfail = 0
    do i = 1, NTRIAL
      q = ZERO
      q(2 + MOD(i, 3)) = ONE
      if (MOD(i, 2) == 0) q(1) = 10.0_RK**(-2 - MOD(i / 2, 14))
      q = q / SQRT(SUM(q**2))
      R(1, :) = [q(1)**2 + q(2)**2 - q(3)**2 - q(4)**2, 2 * (q(2) * q(3) - q(1) * q(4)), 2 * (q(2) * q(4) + q(1) * q(3))]
      R(2, :) = [2 * (q(2) * q(3) + q(1) * q(4)), q(1)**2 - q(2)**2 + q(3)**2 - q(4)**2, 2 * (q(3) * q(4) - q(1) * q(2))]
      R(3, :) = [2 * (q(2) * q(4) - q(1) * q(3)), 2 * (q(3) * q(4) + q(1) * q(2)), q(1)**2 - q(2)**2 - q(3)**2 + q(4)**2]
      call RANDOM_NUMBER(s)
      s = s + 0.1_RK
      do j = 1, 3
        C(:, j) = R(:, j) * s(j)
      end do
      call estimate_rotation(2 * SUM(s), C, R, w)
      if (.not. ABS(SUM(C * R) - SUM(s)) <= TOL) nfail = nfail + 1
    end do
    if (nfail > 0) then
      write (*, '(a, i0, a, i0)') "test_half_turn: failures ", nfail, " / ", NTRIAL
      error stop "test_half_turn FAILED"
    end if
  end subroutine test_half_turn
!
!| Covariance matrices with the degenerated largest eigenvalue, for both of the eigenvalue and the rotation.
!
!  The covariance matrix is \(C=R\,\mathrm{diag}(s_1,-s_2,s_3)\) with \(s_i>0\), and the exact maximum of
!  \(\sum_{ij}C_{ij}R_{ij}\) is \(s_1+s_2+s_3-2\min_i s_i\). The cases are
!
!  1. \(s_2=s_3\), where the largest eigenvalue is double if \(s_1>s_2\).
!  2. \(s_2=s_3(1+\epsilon)\) with \(\epsilon=10^{-1},\dots,10^{-12}\).
!  3. \(s_1=s_2=s_3\), where it is triple.
!
!  The eigenvalue is ill-conditioned around the triple root, so its tolerance is larger than that of the rotation.
!  It stops at any failure, in the same way as `test_half_turn`.
  subroutine test_degenerate()
    integer, parameter  :: NTRIAL = 20000
    !! Number of trials for each case.
#ifdef USE_REAL32
    real(RK), parameter :: TOL_LAMBDA = 3.0E-2_RK
    real(RK), parameter :: TOL_ROT = 1.0E-2_RK
#else
    real(RK), parameter :: TOL_LAMBDA = 1.0E-3_RK
    real(RK), parameter :: TOL_ROT = 1.0E-4_RK
#endif
    real(RK) :: s(3), C(3, 3), R(3, 3), w(17), g, lambda
    integer  :: i, j, icase, nlam, nrot, ntotal
    ntotal = 0
    do icase = 1, 3
      nlam = 0
      nrot = 0
      do i = 1, NTRIAL
        call RANDOM_NUMBER(s)
        s = s + 0.1_RK
        s(2) = s(3)
        if (icase == 2) s(2) = s(3) * (ONE + 10.0_RK**(-1 - MOD(i, 12)))
        if (icase == 3) s(1) = s(3)
        g = 2 * SUM(s)
        lambda = SUM(s) - 2 * MINVAL(s)
        s(2) = -s(2)
        C(:D, :D) = SO() ! D == 3, but this should be compiled for the other dimensions.
        do j = 1, 3
          C(:, j) = C(:, j) * s(j)
        end do
        call estimate_rcmax(g, C, w)
        if (.not. ABS(w(1) - lambda) <= TOL_LAMBDA) nlam = nlam + 1
        call estimate_rotation(g, C, R, w)
        if (.not. ABS(SUM(C * R) - lambda) <= TOL_ROT) nrot = nrot + 1
      end do
      if (nlam + nrot > 0) write (*, '(a, i0, 2(a, i0), a, i0)') &
        & "test_degenerate: case ", icase, " failures lambda ", nlam, " rotation ", nrot, " / ", NTRIAL
      ntotal = ntotal + nlam + nrot
    end do
    if (ntotal > 0) error stop "test_degenerate FAILED"
  end subroutine test_degenerate
!
  pure function inner(n, X, Y) result(res)
    integer(IK), intent(in) :: n
    real(RK), intent(in)    :: X(n), Y(n)
    real(RK)                :: res
    res = DOT_PRODUCT(X, Y) / SQRT(DOT_PRODUCT(X, X) * DOT_PRODUCT(Y, Y))
  end function inner
!
end program main

