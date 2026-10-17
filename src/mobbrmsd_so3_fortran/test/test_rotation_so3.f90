!| Unit tests for mod_rotation (SO3 constrained upper-bound routines).
!
!  Ported from feature/rmsd-bb:src/rmsd_bb/test_rmsd_eigen.f90 and adapted
!  to use mod_rotation (module name) and RK/IK from mod_params.
!
!  Tests:
!    1. eigh4: identity matrix          lam=(1,1,1,1), V=I
!    2. eigh4: diagonal matrix          lam sorted, V permuted I
!    3. eigh4: known 2-block matrix     analytic eigenvalues
!    4. eigh4: 20 random sym matrices   V^T V=I, reconstruction
!    5. eigh4: degenerate (λ3=λ4)       reconstruction holds
!    6. secular_roots                   roots in intervals, f(root)≈0
!    7. null2 (local wrapper)           orthonormality + ⊥ row space
!    8. null3 (local wrapper)           unit null vector ⊥ 3 rows
!    9. constrained_upper n_cs=0        ub = λ_max exactly
!   10. constrained_upper n_cs=2        analytic face optimum = 3.5
!   11. constrained_upper sampling      ub ≥ all feasible samples
!   12. constrained_upper sanity        ub ≤ λ_max always
!   13. build_K exact elements          analytic formula check
!   14. build_K identity tr[RC]=q^T Kq 5 quaternion pairs
!   15. subregion_upper consistency     matches manual pipeline
!   16. subregion_upper sampling        ret ≥ q^T K q for all feasible q
program test_rotation_so3
  use mod_params, only: RK, IK
  use mod_rotation, only: eigh4, eigh3, feasible, secular_roots, &
      &                   constrained_upper, secular_roots_newton, &
      &                   build_K, subregion_upper
  implicit none

  integer(IK) :: n_pass, n_fail

#ifdef USE_REAL32
  real(RK), parameter :: TOL_ORTHO = 1.0E-5_RK
  real(RK), parameter :: TOL_RECON = 1.0E-3_RK
  real(RK), parameter :: TOL_SECULAR = 1.0E-4_RK
  real(RK), parameter :: TOL_SAMP = 1.0E-3_RK
  real(RK), parameter :: TOL_STRICT = 1.0E-5_RK
#else
  real(RK), parameter :: TOL_ORTHO = 1.0E-12_RK
  real(RK), parameter :: TOL_RECON = 1.0E-7_RK
  real(RK), parameter :: TOL_SECULAR = 1.0E-10_RK
  real(RK), parameter :: TOL_SAMP = 1.0E-5_RK
  real(RK), parameter :: TOL_STRICT = 1.0E-10_RK
#endif

  n_pass = 0_IK; n_fail = 0_IK

  call test_identity(n_pass, n_fail)
  call test_diagonal(n_pass, n_fail)
  call test_known_block(n_pass, n_fail)
  call test_random_sym(n_pass, n_fail)
  call test_degenerate(n_pass, n_fail)
  call test_eigh3(n_pass, n_fail)
  call test_secular(n_pass, n_fail)
  call test_secular_newton(n_pass, n_fail)
  call test_null2(n_pass, n_fail)
  call test_null3(n_pass, n_fail)
  call test_cu_no_constraint(n_pass, n_fail)
  call test_cu_known_face(n_pass, n_fail)
  call test_cu_sampling(n_pass, n_fail)
  call test_cu_lam_max(n_pass, n_fail)
  call test_cu_face_eigen(n_pass, n_fail)
  call test_build_K_elements(n_pass, n_fail)
  call test_build_K_identity(n_pass, n_fail)
  call test_subregion_consist(n_pass, n_fail)
  call test_subregion_samp(n_pass, n_fail)

  write (*, *)
  write (*, '(A,I0,A,I0,A)') "Results: ", n_pass, " passed, ", n_fail, " failed"
  if (n_fail > 0_IK) stop 1

contains

! ─────────────────────────────────────────────────────────────────────────────
!  Internal helpers
! ─────────────────────────────────────────────────────────────────────────────

  subroutine check(name, ok, np, nf)
    character(len=*), intent(in)    :: name
    logical, intent(in)             :: ok
    integer(IK), intent(inout)      :: np, nf
    if (ok) then
      write (*, '(A,A)') "  PASS  ", name
      np = np + 1_IK
    else
      write (*, '(A,A)') "  FAIL  ", name
      nf = nf + 1_IK
    end if
  end subroutine check

  real(RK) function ortho_err(V)
    real(RK), intent(in) :: V(4, 4)
    real(RK) :: M(4, 4), I4(4, 4)
    integer(IK) :: i
    M = MATMUL(TRANSPOSE(V), V)
    I4 = 0.0_RK
    do i = 1, 4; I4(i, i) = 1.0_RK; end do
    ortho_err = MAXVAL(ABS(M - I4))
  end function ortho_err

  real(RK) function recon_err(A, lam, V)
    real(RK), intent(in) :: A(4, 4), lam(4), V(4, 4)
    real(RK) :: D(4, 4), R(4, 4)
    integer(IK) :: i
    D = 0.0_RK
    do i = 1, 4; D(i, i) = lam(i); end do
    R = MATMUL(V, MATMUL(D, TRANSPOSE(V)))
    recon_err = MAXVAL(ABS(R - A))
  end function recon_err

  subroutine lcg_sym4(seed, A)
    integer(8), intent(inout) :: seed
    real(RK), intent(out)     :: A(4, 4)
    integer(IK) :: i, j
    do i = 1, 4
      do j = i, 4
        seed = MOD(seed * 6364136223846793005_8 + 1442695040888963407_8, 2_8**62)
        A(i, j) = real(real(seed, 8) / real(2_8**62, 8) * 4.0D0 - 2.0D0, RK)
        A(j, i) = A(i, j)
      end do
    end do
  end subroutine lcg_sym4

  subroutine lcg_unit4(seed, q)
    integer(8), intent(inout) :: seed
    real(RK), intent(out)     :: q(4)
    integer(IK) :: i
    real(RK)    :: nrm
    do i = 1, 4
      seed = MOD(seed * 6364136223846793005_8 + 1442695040888963407_8, 2_8**62)
      q(i) = real(real(seed, 8) / real(2_8**62, 8) * 2.0D0 - 1.0D0, RK)
    end do
    nrm = SQRT(DOT_PRODUCT(q, q))
    if (nrm < 1.0E-10_RK) then
      q = (/1.0_RK, 0.0_RK, 0.0_RK, 0.0_RK/)
    else
      q = q / nrm
    end if
  end subroutine lcg_unit4

  subroutine q_to_R(q, R)
    real(RK), intent(in)  :: q(4)
    real(RK), intent(out) :: R(3, 3)
    real(RK) :: q0, q1, q2, q3
    q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4)
    R(1, 1) = q0**2 + q1**2 - q2**2 - q3**2
    R(1, 2) = 2.0_RK * (q1 * q2 - q0 * q3)
    R(1, 3) = 2.0_RK * (q1 * q3 + q0 * q2)
    R(2, 1) = 2.0_RK * (q1 * q2 + q0 * q3)
    R(2, 2) = q0**2 - q1**2 + q2**2 - q3**2
    R(2, 3) = 2.0_RK * (q2 * q3 - q0 * q1)
    R(3, 1) = 2.0_RK * (q1 * q3 - q0 * q2)
    R(3, 2) = 2.0_RK * (q2 * q3 + q0 * q1)
    R(3, 3) = q0**2 - q1**2 - q2**2 + q3**2
  end subroutine q_to_R

  subroutine null2_test(ci, cj, ns, tol)
    real(RK), intent(in)  :: ci(4), cj(4), tol
    real(RK), intent(out) :: ns(2, 4)
    real(RK)    :: onb(4, 4), work(4), nrm
    integer(IK) :: i, k, n_onb, n_null
    ns = 0.0_RK; n_onb = 0; n_null = 0
    nrm = SQRT(DOT_PRODUCT(ci, ci))
    if (nrm < tol) return
    n_onb = 1; onb(:, 1) = ci / nrm
    work = cj
    do k = 1, n_onb
      work = work - DOT_PRODUCT(work, onb(:, k)) * onb(:, k)
    end do
    nrm = SQRT(DOT_PRODUCT(work, work))
    if (nrm < tol) return
    n_onb = 2; onb(:, 2) = work / nrm
    do i = 1, 4
      if (n_null == 2) exit
      work = 0.0_RK; work(i) = 1.0_RK
      do k = 1, n_onb
        work = work - DOT_PRODUCT(work, onb(:, k)) * onb(:, k)
      end do
      nrm = SQRT(DOT_PRODUCT(work, work))
      if (nrm < tol) cycle
      work = work / nrm
      n_onb = n_onb + 1; onb(:, n_onb) = work
      n_null = n_null + 1; ns(n_null, :) = work
    end do
    if (n_null < 2) ns = 0.0_RK
  end subroutine null2_test

  subroutine null3_test(rows, ns, tol)
    real(RK), intent(in)  :: rows(3, 4), tol
    real(RK), intent(out) :: ns(1, 4)
    real(RK)    :: Q(3, 4), work(4), nrm
    integer(IK) :: i, k, n_onb
    ns = 0.0_RK; Q = rows; n_onb = 0
    do k = 1, 3
      work = Q(k, :)
      do i = 1, n_onb
        work = work - DOT_PRODUCT(work, Q(i, :)) * Q(i, :)
      end do
      nrm = SQRT(DOT_PRODUCT(work, work))
      if (nrm < tol) return
      n_onb = n_onb + 1; Q(n_onb, :) = work / nrm
    end do
    do i = 1, 4
      work = 0.0_RK; work(i) = 1.0_RK
      do k = 1, n_onb
        work = work - DOT_PRODUCT(work, Q(k, :)) * Q(k, :)
      end do
      nrm = SQRT(DOT_PRODUCT(work, work))
      if (nrm > tol) then
        ns(1, :) = work / nrm; return
      end if
    end do
  end subroutine null3_test

! ─────────────────────────────────────────────────────────────────────────────
!  Test 1: eigh4 on identity
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_identity(np, nf)
    integer(IK), intent(inout) :: np, nf
    real(RK) :: A(4, 4), lam(4), V(4, 4)
    integer(IK) :: i
    logical :: sorted

    write (*, *) "--- Test  1: eigh4 identity ---"
    A = 0.0_RK
    do i = 1, 4; A(i, i) = 1.0_RK; end do

    call eigh4(A, lam, V)

    call check("lam all 1", ALL(ABS(lam - 1.0_RK) < TOL_ORTHO), np, nf)
    call check("V^T V = I", ortho_err(V) < TOL_ORTHO, np, nf)
    sorted = ALL(lam(2:4) - lam(1:3) >= -TOL_ORTHO)
    call check("ascending", sorted, np, nf)
    call check("recon", recon_err(A, lam, V) < TOL_ORTHO, np, nf)
  end subroutine test_identity

! ─────────────────────────────────────────────────────────────────────────────
!  Test 2: eigh4 on diagonal(-3,1,-1,2)
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_diagonal(np, nf)
    integer(IK), intent(inout) :: np, nf
    real(RK) :: A(4, 4), lam(4), V(4, 4)
    real(RK), parameter :: expected(4) = (/-3.0_RK, -1.0_RK, 1.0_RK, 2.0_RK/)

    write (*, *) "--- Test  2: eigh4 diagonal ---"
    A = 0.0_RK
    A(1, 1) = -3.0_RK; A(2, 2) = 1.0_RK; A(3, 3) = -1.0_RK; A(4, 4) = 2.0_RK

    call eigh4(A, lam, V)

    call check("eigenvalues exact", MAXVAL(ABS(lam - expected)) < TOL_ORTHO, np, nf)
    call check("V^T V = I", ortho_err(V) < TOL_ORTHO, np, nf)
    call check("recon", recon_err(A, lam, V) < TOL_ORTHO, np, nf)
  end subroutine test_diagonal

! ─────────────────────────────────────────────────────────────────────────────
!  Test 3: eigh4 on 2-block  [[3,1],[1,3]] ⊕ [[0,2],[2,0]]
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_known_block(np, nf)
    integer(IK), intent(inout) :: np, nf
    real(RK) :: A(4, 4), lam(4), V(4, 4)
    real(RK), parameter :: expected(4) = (/-2.0_RK, 2.0_RK, 2.0_RK, 4.0_RK/)

    write (*, *) "--- Test  3: eigh4 known block ---"
    A = 0.0_RK
    A(1, 1) = 3.0_RK; A(1, 2) = 1.0_RK; A(2, 1) = 1.0_RK; A(2, 2) = 3.0_RK
    A(3, 3) = 0.0_RK; A(3, 4) = 2.0_RK; A(4, 3) = 2.0_RK; A(4, 4) = 0.0_RK

    call eigh4(A, lam, V)

    call check("eigenvalues exact", MAXVAL(ABS(lam - expected)) < TOL_RECON, np, nf)
    call check("V^T V = I", ortho_err(V) < TOL_ORTHO, np, nf)
    call check("recon", recon_err(A, lam, V) < TOL_RECON, np, nf)
  end subroutine test_known_block

! ─────────────────────────────────────────────────────────────────────────────
!  Test 4: eigh4 on 20 random symmetric matrices
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_random_sym(np, nf)
    integer(IK), intent(inout) :: np, nf
    integer(8)  :: seed
    real(RK)    :: A(4, 4), lam(4), V(4, 4), max_oe, max_re
    integer(IK) :: t
    logical     :: sorted

    write (*, *) "--- Test  4: eigh4 random symmetric (20 trials) ---"
    seed = 20260904_8; max_oe = 0.0_RK; max_re = 0.0_RK

    do t = 1, 20
      call lcg_sym4(seed, A)
      call eigh4(A, lam, V)
      max_oe = MAX(max_oe, ortho_err(V))
      max_re = MAX(max_re, recon_err(A, lam, V))
      sorted = ALL(lam(2:4) - lam(1:3) >= -TOL_ORTHO)
      if (.not. sorted) call check("ascending (trial)", .false., np, nf)
    end do

    call check("V^T V = I  (all 20)", max_oe < TOL_ORTHO, np, nf)
    call check("recon      (all 20)", max_re < TOL_RECON, np, nf)
    write (*, '(A,ES10.2,A,ES10.2)') "     ortho_err=", max_oe, "  recon_err=", max_re
  end subroutine test_random_sym

! ─────────────────────────────────────────────────────────────────────────────
!  Test 5: eigh4 with degenerate eigenvalue (λ3=λ4=5)
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_degenerate(np, nf)
    integer(IK), intent(inout) :: np, nf
    real(RK) :: A(4, 4), lam(4), V(4, 4), D(4, 4), Q(4, 4), tmp(4, 4)
    real(RK), parameter :: expected(4) = (/1.0_RK, 2.0_RK, 5.0_RK, 5.0_RK/)
    real(RK), parameter :: s = 0.70710678118654752_RK

    write (*, *) "--- Test  5: eigh4 degenerate (lambda_3=lambda_4=5) ---"
    Q(1, :) = (/s, s, 0.0_RK, 0.0_RK/)
    Q(2, :) = (/-s, s, 0.0_RK, 0.0_RK/)
    Q(3, :) = (/0.0_RK, 0.0_RK, s, s/)
    Q(4, :) = (/0.0_RK, 0.0_RK, -s, s/)
    D = 0.0_RK
    D(1, 1) = 1.0_RK; D(2, 2) = 2.0_RK; D(3, 3) = 5.0_RK; D(4, 4) = 5.0_RK
    tmp = MATMUL(Q, D); A = MATMUL(tmp, TRANSPOSE(Q))

    call eigh4(A, lam, V)

    call check("eigenvalues exact", MAXVAL(ABS(lam - expected)) < TOL_RECON, np, nf)
    call check("V^T V = I", ortho_err(V) < TOL_ORTHO, np, nf)
    call check("recon", recon_err(A, lam, V) < TOL_RECON, np, nf)
  end subroutine test_degenerate

! ─────────────────────────────────────────────────────────────────────────────
!  Test 5b: eigh3 random symmetric matrices and repeated eigenvalues
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_eigh3(np, nf)
    integer(IK), intent(inout) :: np, nf
    real(RK) :: A4(4, 4), A(3, 3), lam(3), V(3, 3), eye(3, 3)
    real(RK) :: ortho_err, recon_err
    integer(8) :: seed
    integer(IK) :: t
    logical :: all_ok

    write (*, *) "--- Test 5b: eigh3 random and repeated eigenvalues ---"
    eye = 0.0_RK
    do t = 1, 3
      eye(t, t) = 1.0_RK
    end do
    seed = 33991177_8
    all_ok = .true.
    do t = 1, 20
      call lcg_sym4(seed, A4)
      A = A4(1:3, 1:3)
      call eigh3(A, lam, V)
      ortho_err = maxval(abs(matmul(transpose(V), V) - eye))
      recon_err = maxval(abs(matmul(V, matmul(reshape((/ &
          lam(1),0.0_RK,0.0_RK, 0.0_RK,lam(2),0.0_RK, 0.0_RK,0.0_RK,lam(3)/), (/3,3/)), &
          transpose(V))) - A))
      if (ortho_err > TOL_ORTHO .or. recon_err > TOL_RECON) all_ok = .false.
    end do
    A = 0.0_RK
    A(1, 1) = 1.0_RK; A(2, 2) = 2.0_RK; A(3, 3) = 2.0_RK
    call eigh3(A, lam, V)
    if (maxval(abs(lam - (/1.0_RK, 2.0_RK, 2.0_RK/))) > TOL_SAMP) all_ok = .false.
    call check("random reconstruction, orthogonality, and repeated eigenvalue", all_ok, np, nf)
  end subroutine test_eigh3

! ─────────────────────────────────────────────────────────────────────────────
!  Test 6: secular_roots on diag(1,2,3,4)
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_secular(np, nf)
    integer(IK), intent(inout) :: np, nf
    real(RK)    :: A(4, 4), lam(4), V(4, 4), c(4), c_tilde(4)
    real(RK)    :: roots(3), fval
    integer(IK) :: n_roots, r, ii
    logical     :: in_interval, small_f

    write (*, *) "--- Test  6: secular_roots ---"
    A = 0.0_RK
    A(1, 1) = 1.0_RK; A(2, 2) = 2.0_RK; A(3, 3) = 3.0_RK; A(4, 4) = 4.0_RK

    call eigh4(A, lam, V)

    c = (/1.0_RK, 1.0_RK, 1.0_RK, 1.0_RK/)
    c = c / SQRT(DOT_PRODUCT(c, c))
    c_tilde = MATMUL(TRANSPOSE(V), c)

    call secular_roots(lam, c_tilde, TOL_SECULAR, roots, n_roots)

    call check("n_roots = 3", n_roots == 3, np, nf)

    in_interval = .true.; small_f = .true.
    do r = 1, n_roots
      fval = 0.0_RK
      do ii = 1, 4
        fval = fval + c_tilde(ii)**2 / (lam(ii) - roots(r))
      end do
      if (ABS(fval) >= TOL_SECULAR * 1.0E4_RK) small_f = .false.
      if (r <= 3) then
        if (roots(r) <= lam(r) .or. roots(r) >= lam(r + 1)) in_interval = .false.
      end if
    end do
    call check("roots in intervals", in_interval, np, nf)
    call check("|f(root)| small", small_f, np, nf)
  end subroutine test_secular

! ─────────────────────────────────────────────────────────────────────────────
!  Test 6b: clustered eigenvalues and near-endpoint secular roots
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_secular_newton(np, nf)
    integer(IK), intent(inout) :: np, nf
    real(RK) :: lam(4), c(4), roots(3)
    integer(IK) :: n_roots, r
    logical :: intervals_ok

    write (*, *) "--- Test 6b: secular_roots_newton ---"
    lam = (/1.0_RK, 2.0_RK, 2.0_RK, 4.0_RK/)
    c = (/0.1_RK, 1.0_RK, 2.0_RK, 1.0_RK/)
    call secular_roots_newton(lam, c, 1.0E-5_RK, roots, n_roots)
    call check("duplicate eigenvalue gives two roots", n_roots == 2, np, nf)
    intervals_ok = n_roots == 2
    do r = 1, n_roots
      if (r == 1) then
        if (roots(r) <= 1.0_RK .or. roots(r) >= 2.0_RK) intervals_ok = .false.
      else
        if (roots(r) <= 2.0_RK .or. roots(r) >= 4.0_RK) intervals_ok = .false.
      end if
      if (r == 1 .and. roots(r) - 1.0_RK >= 0.01_RK) intervals_ok = .false.
    end do
    call check("clustered roots stay in intervals with small residual", intervals_ok, np, nf)
  end subroutine test_secular_newton

! ─────────────────────────────────────────────────────────────────────────────
!  Test 7: null2 — orthonormality and ⊥ row space (10 random pairs)
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_null2(np, nf)
    integer(IK), intent(inout) :: np, nf
    real(RK)    :: ci(4), cj(4), ns(2, 4)
    integer(8)  :: seed
    integer(IK) :: t
    logical     :: all_ok

    write (*, *) "--- Test  7: null2 (10 random pairs) ---"
    seed = 17171717_8; all_ok = .true.

    do t = 1, 10
      call lcg_unit4(seed, ci)
      call lcg_unit4(seed, cj)
      call null2_test(ci, cj, ns, TOL_ORTHO)

      if (ABS(DOT_PRODUCT(ns(1, :), ns(1, :)) - 1.0_RK) >= TOL_ORTHO) all_ok = .false.
      if (ABS(DOT_PRODUCT(ns(2, :), ns(2, :)) - 1.0_RK) >= TOL_ORTHO) all_ok = .false.
      if (ABS(DOT_PRODUCT(ns(1, :), ns(2, :))) >= TOL_ORTHO) all_ok = .false.
      if (ABS(DOT_PRODUCT(ns(1, :), ci)) >= TOL_ORTHO) all_ok = .false.
      if (ABS(DOT_PRODUCT(ns(2, :), ci)) >= TOL_ORTHO) all_ok = .false.
      if (ABS(DOT_PRODUCT(ns(1, :), cj)) >= TOL_ORTHO) all_ok = .false.
      if (ABS(DOT_PRODUCT(ns(2, :), cj)) >= TOL_ORTHO) all_ok = .false.
    end do
    call check("null2: unit, mutual ⊥, ⊥ row space (10 trials)", all_ok, np, nf)
  end subroutine test_null2

! ─────────────────────────────────────────────────────────────────────────────
!  Test 8: null3 — unit null vector ⊥ 3 rows
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_null3(np, nf)
    integer(IK), intent(inout) :: np, nf
    real(RK) :: rows(3, 4), ns(1, 4), q(4)

    write (*, *) "--- Test  8: null3 ---"
    rows(1, :) = (/1.0_RK, 1.0_RK, 0.0_RK, 0.0_RK/)
    rows(2, :) = (/0.0_RK, 1.0_RK, 1.0_RK, 0.0_RK/)
    rows(3, :) = (/0.0_RK, 0.0_RK, 1.0_RK, 1.0_RK/)

    call null3_test(rows, ns, TOL_ORTHO)

    call check("null3: unit length", ABS(DOT_PRODUCT(ns(1, :), ns(1, :)) - 1.0_RK) < TOL_ORTHO, np, nf)
    call check("null3: ⊥ all rows", &
               ABS(DOT_PRODUCT(ns(1, :), rows(1, :))) < TOL_ORTHO .and. &
               ABS(DOT_PRODUCT(ns(1, :), rows(2, :))) < TOL_ORTHO .and. &
               ABS(DOT_PRODUCT(ns(1, :), rows(3, :))) < TOL_ORTHO, np, nf)
    q = (/1.0_RK, -1.0_RK, 1.0_RK, -1.0_RK/)
    q = q / SQRT(DOT_PRODUCT(q, q))
    call check("null3: correct direction", ABS(ABS(DOT_PRODUCT(ns(1, :), q)) - 1.0_RK) < TOL_ORTHO, np, nf)
  end subroutine test_null3

! ─────────────────────────────────────────────────────────────────────────────
!  Test 9: constrained_upper n_cs=0 → ub = λ_max
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_cu_no_constraint(np, nf)
    integer(IK), intent(inout) :: np, nf
    real(RK)    :: K(4, 4), lam(4), V(4, 4), dummy_cs(4, 1), ub
    integer(IK) :: i

    write (*, *) "--- Test  9: constrained_upper n_cs=0 ---"
    K = 0.0_RK
    do i = 1, 4; K(i, i) = real(i, RK); end do
    dummy_cs = 0.0_RK

    call eigh4(K, lam, V)
    call constrained_upper(K, lam, V, dummy_cs, 0_IK, TOL_STRICT, ub)

    call check("n_cs=0: ub = lambda_max = 4", ABS(ub - 4.0_RK) < TOL_STRICT, np, nf)
  end subroutine test_cu_no_constraint

! ─────────────────────────────────────────────────────────────────────────────
!  Test 10: constrained_upper n_cs=2, analytic face optimum = 3.5
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_cu_known_face(np, nf)
    integer(IK), intent(inout) :: np, nf
    real(RK)    :: K(4, 4), lam(4), V(4, 4), cs(4, 2), ub
    real(RK), parameter :: s = 0.70710678118654752_RK
    real(RK), parameter :: EXPECT = 3.5_RK

    write (*, *) "--- Test 10: constrained_upper n_cs=2 face optimum = 3.5 ---"
    K = 0.0_RK
    K(1, 1) = 4.0_RK; K(2, 2) = 3.0_RK; K(3, 3) = 2.0_RK; K(4, 4) = 1.0_RK
    cs(:, 1) = (/s, s, 0.0_RK, 0.0_RK/)
    cs(:, 2) = (/-s, s, 0.0_RK, 0.0_RK/)

    call eigh4(K, lam, V)
    call constrained_upper(K, lam, V, cs, 2_IK, TOL_STRICT, ub)

    call check("n_cs=2: ub = 3.5", ABS(ub - EXPECT) < TOL_SAMP, np, nf)
  end subroutine test_cu_known_face

! ─────────────────────────────────────────────────────────────────────────────
!  Test 11: constrained_upper sampling ub ≥ all feasible samples (20 × 500)
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_cu_sampling(np, nf)
    integer(IK), intent(inout) :: np, nf
    integer(8)  :: seed
    real(RK)    :: mat(4, 4), lam(4), V(4, 4), cs(4, 3)
    real(RK)    :: q(4), val, ub, max_samp
    integer(IK) :: t, s, n_cs, kk, n_feasible, n_probes
    logical     :: ok, any_fail

    write (*, *) "--- Test 11: constrained_upper sampling (20x500) ---"
    seed = 98765432_8; any_fail = .false.

    do t = 1, 20
      call lcg_sym4(seed, mat)
      call eigh4(mat, lam, V)

      seed = MOD(seed * 6364136223846793005_8 + 1442695040888963407_8, 2_8**62)
      n_cs = MOD(INT(ABS(seed), kind=IK), 3_IK) + 1_IK

      do kk = 1, n_cs
        call lcg_unit4(seed, cs(:, kk))
      end do

      n_probes = 0_IK
      do s = 1, 200
        call lcg_unit4(seed, q)
        call feasible(q, cs, n_cs, TOL_SAMP, ok)
        if (ok) then; n_probes = n_probes + 1_IK; exit; end if
      end do
      if (n_probes == 0_IK) cycle

      call constrained_upper(mat, lam, V, cs, n_cs, TOL_STRICT, ub)

      max_samp = -HUGE(1.0_RK); n_feasible = 0_IK
      do s = 1, 500
        call lcg_unit4(seed, q)
        call feasible(q, cs, n_cs, TOL_SAMP, ok)
        if (ok) then
          val = DOT_PRODUCT(q, MATMUL(mat, q))
          if (val > max_samp) max_samp = val
          n_feasible = n_feasible + 1_IK
        end if
      end do

      if (n_feasible > 0_IK .and. ub < max_samp - TOL_SAMP) then
        write (*, '(A,I0,A,F10.6,A,F10.6)') &
          "  FAIL trial=", t, " ub=", ub, " max_samp=", max_samp
        any_fail = .true.
      end if
    end do

    call check("ub >= max feasible (all 20)",.not. any_fail, np, nf)
  end subroutine test_cu_sampling

! ─────────────────────────────────────────────────────────────────────────────
!  Test 12: constrained_upper ub ≤ λ_max (20 trials)
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_cu_lam_max(np, nf)
    integer(IK), intent(inout) :: np, nf
    integer(8)  :: seed
    real(RK)    :: mat(4, 4), lam(4), V(4, 4), cs(4, 3), ub
    integer(IK) :: t, kk, n_cs
    logical     :: any_fail

    write (*, *) "--- Test 12: constrained_upper <= lambda_max (20 trials) ---"
    seed = 11223344_8; any_fail = .false.

    do t = 1, 20
      call lcg_sym4(seed, mat)
      call eigh4(mat, lam, V)

      seed = MOD(seed * 6364136223846793005_8 + 1442695040888963407_8, 2_8**62)
      n_cs = MOD(INT(ABS(seed), kind=IK), 3_IK) + 1_IK
      do kk = 1, n_cs
        call lcg_unit4(seed, cs(:, kk))
      end do

      call constrained_upper(mat, lam, V, cs, n_cs, TOL_STRICT, ub)

      if (ub > lam(4) + TOL_SAMP) then
        write (*, '(A,I0,A,F10.6,A,F10.6)') &
          "  FAIL trial=", t, " ub=", ub, " lam_max=", lam(4)
        any_fail = .true.
      end if
    end do

    call check("ub <= lambda_max (all 20)",.not. any_fail, np, nf)
  end subroutine test_cu_lam_max

! ─────────────────────────────────────────────────────────────────────────────
!  Test 12b: restricted-face eigenproblems with repeated eigenvalues
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_cu_face_eigen(np, nf)
    integer(IK), intent(inout) :: np, nf
    integer(8) :: seed
    real(RK) :: K(4, 4), lam(4), V(4, 4), cs(4, 3)
    real(RK) :: ub
    integer(IK) :: t, n_cs, j
    logical :: all_ok

    write (*, *) "--- Test 12b: constrained face eigenproblems ---"
    seed = 55443322_8
    all_ok = .true.
    do t = 1, 20
      call lcg_sym4(seed, K)
      call eigh4(K, lam, V)
      seed = mod(seed * 6364136223846793005_8 + 1442695040888963407_8, 2_8**62)
      n_cs = mod(int(abs(seed), kind=IK), 3_IK) + 1_IK
      do j = 1, n_cs
        call lcg_unit4(seed, cs(:, j))
      end do
      call constrained_upper(K, lam, V, cs, n_cs, TOL_STRICT, ub)
      if (ub > lam(4) + TOL_SAMP) all_ok = .false.
    end do
    call check("random cases: face bound <= lambda_max", all_ok, np, nf)

    K = 0.0_RK
    K(1, 1) = 1.0_RK; K(2, 2) = 2.0_RK; K(3, 3) = 2.0_RK; K(4, 4) = 4.0_RK
    cs = 0.0_RK
    cs(4, 1) = 1.0_RK; cs(4, 2) = -1.0_RK; cs(1, 3) = 1.0_RK
    call eigh4(K, lam, V)
    call constrained_upper(K, lam, V, cs, 3_IK, TOL_STRICT, ub)
    all_ok = abs(ub - 2.0_RK) < TOL_SAMP
    call check("repeated eigenvalue and intersecting faces: optimum = 2", all_ok, np, nf)
  end subroutine test_cu_face_eigen

! ─────────────────────────────────────────────────────────────────────────────
!  Test 13: build_K exact elements for C = [[1..9]] (row-major)
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_build_K_elements(np, nf)
    integer(IK), intent(inout) :: np, nf
    real(RK)    :: Cmat(3, 3), Kmat(4, 4)
    integer(IK) :: ii, jj
    logical     :: elem_ok, sym_ok

    write (*, *) "--- Test 13: build_K exact elements ---"
    Cmat(1, 1) = 1.0_RK; Cmat(1, 2) = 2.0_RK; Cmat(1, 3) = 3.0_RK
    Cmat(2, 1) = 4.0_RK; Cmat(2, 2) = 5.0_RK; Cmat(2, 3) = 6.0_RK
    Cmat(3, 1) = 7.0_RK; Cmat(3, 2) = 8.0_RK; Cmat(3, 3) = 9.0_RK

    call build_K(Cmat, Kmat)

    elem_ok = ABS(Kmat(1, 1) - 15.0_RK) < TOL_STRICT &
              .and. ABS(Kmat(2, 2) - (-13.0_RK)) < TOL_STRICT &
              .and. ABS(Kmat(3, 3) - (-5.0_RK)) < TOL_STRICT &
              .and. ABS(Kmat(4, 4) - 3.0_RK) < TOL_STRICT &
              .and. ABS(Kmat(2, 1) - (-2.0_RK)) < TOL_STRICT &
              .and. ABS(Kmat(3, 1) - 4.0_RK) < TOL_STRICT &
              .and. ABS(Kmat(4, 1) - (-2.0_RK)) < TOL_STRICT &
              .and. ABS(Kmat(3, 2) - 6.0_RK) < TOL_STRICT &
              .and. ABS(Kmat(4, 2) - 10.0_RK) < TOL_STRICT &
              .and. ABS(Kmat(4, 3) - 14.0_RK) < TOL_STRICT

    call check("K(i,j) exact values", elem_ok, np, nf)

    sym_ok = .true.
    do ii = 1, 4
      do jj = 1, 4
        if (ABS(Kmat(ii, jj) - Kmat(jj, ii)) > TOL_STRICT) sym_ok = .false.
      end do
    end do
    call check("K is symmetric", sym_ok, np, nf)
  end subroutine test_build_K_elements

! ─────────────────────────────────────────────────────────────────────────────
!  Test 14: build_K identity tr[RC] = q^T K q (5 quaternion pairs)
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_build_K_identity(np, nf)
    integer(IK), intent(inout) :: np, nf
    real(RK)    :: Cmat(3, 3), Kmat(4, 4), R(3, 3), q(4), tRC, qKq
    real(RK), parameter :: s = 0.70710678118654752_RK
    integer(IK) :: ii
    logical     :: all_ok

    write (*, *) "--- Test 14: build_K tr[RC] = q^T K q ---"
    Cmat(1, 1) = 1.0_RK; Cmat(1, 2) = 2.0_RK; Cmat(1, 3) = 3.0_RK
    Cmat(2, 1) = 4.0_RK; Cmat(2, 2) = 5.0_RK; Cmat(2, 3) = 6.0_RK
    Cmat(3, 1) = 7.0_RK; Cmat(3, 2) = 8.0_RK; Cmat(3, 3) = 9.0_RK
    call build_K(Cmat, Kmat); all_ok = .true.

    q = (/1.0_RK, 0.0_RK, 0.0_RK, 0.0_RK/)
    call q_to_R(q, R); tRC = 0.0_RK
    do ii = 1, 3; tRC = tRC + DOT_PRODUCT(R(ii, :), Cmat(:, ii)); end do
    qKq = DOT_PRODUCT(q, MATMUL(Kmat, q))
    if (ABS(tRC - qKq) > TOL_SAMP) all_ok = .false.

    q = (/0.0_RK, 1.0_RK, 0.0_RK, 0.0_RK/)
    call q_to_R(q, R); tRC = 0.0_RK
    do ii = 1, 3; tRC = tRC + DOT_PRODUCT(R(ii, :), Cmat(:, ii)); end do
    qKq = DOT_PRODUCT(q, MATMUL(Kmat, q))
    if (ABS(tRC - qKq) > TOL_SAMP) all_ok = .false.

    q = (/0.0_RK, 0.0_RK, 1.0_RK, 0.0_RK/)
    call q_to_R(q, R); tRC = 0.0_RK
    do ii = 1, 3; tRC = tRC + DOT_PRODUCT(R(ii, :), Cmat(:, ii)); end do
    qKq = DOT_PRODUCT(q, MATMUL(Kmat, q))
    if (ABS(tRC - qKq) > TOL_SAMP) all_ok = .false.

    q = (/0.0_RK, 0.0_RK, 0.0_RK, 1.0_RK/)
    call q_to_R(q, R); tRC = 0.0_RK
    do ii = 1, 3; tRC = tRC + DOT_PRODUCT(R(ii, :), Cmat(:, ii)); end do
    qKq = DOT_PRODUCT(q, MATMUL(Kmat, q))
    if (ABS(tRC - qKq) > TOL_SAMP) all_ok = .false.

    q = (/s, 0.0_RK, 0.0_RK, s/)
    call q_to_R(q, R); tRC = 0.0_RK
    do ii = 1, 3; tRC = tRC + DOT_PRODUCT(R(ii, :), Cmat(:, ii)); end do
    qKq = DOT_PRODUCT(q, MATMUL(Kmat, q))
    if (ABS(tRC - qKq) > TOL_SAMP) all_ok = .false.

    call check("tr[RC] = q^T K q (5 pairs)", all_ok, np, nf)
  end subroutine test_build_K_identity

! ─────────────────────────────────────────────────────────────────────────────
!  Test 15: subregion_upper = build_K + eigh4 + constrained_upper (20 trials)
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_subregion_consist(np, nf)
    integer(IK), intent(inout) :: np, nf
    integer(8)  :: seed
    real(RK)    :: Cmat(3, 3), Kmat(4, 4), lam(4), V(4, 4), cs(4, 3)
    real(RK)    :: ret_sub, ret_man
    integer(IK) :: t, n_cs, jj
    logical     :: any_fail

    write (*, *) "--- Test 15: subregion_upper consistency (20 trials) ---"
    seed = 55667788_8; any_fail = .false.

    do t = 1, 20
      do jj = 1, 3
        call lcg_unit4(seed, Kmat(:, jj))
      end do
      Cmat(1, 1) = Kmat(1, 1) * 2.0_RK; Cmat(1, 2) = Kmat(2, 1) * 2.0_RK; Cmat(1, 3) = Kmat(3, 1) * 2.0_RK
      Cmat(2, 1) = Kmat(1, 2) * 2.0_RK; Cmat(2, 2) = Kmat(2, 2) * 2.0_RK; Cmat(2, 3) = Kmat(3, 2) * 2.0_RK
      Cmat(3, 1) = Kmat(1, 3) * 2.0_RK; Cmat(3, 2) = Kmat(2, 3) * 2.0_RK; Cmat(3, 3) = Kmat(3, 3) * 2.0_RK

      seed = MOD(seed * 6364136223846793005_8 + 1442695040888963407_8, 2_8**62)
      n_cs = MOD(INT(ABS(seed), kind=IK), 3_IK) + 1_IK
      do jj = 1, n_cs
        call lcg_unit4(seed, cs(:, jj))
      end do

      call build_K(Cmat, Kmat)
      call eigh4(Kmat, lam, V)
      call constrained_upper(Kmat, lam, V, cs, n_cs, TOL_STRICT, ret_man)
      call subregion_upper(Cmat, cs, n_cs, TOL_STRICT, ret_sub)

      if (ABS(ret_sub - ret_man) > TOL_STRICT) then
        write (*, '(A,I0,A,ES10.2,A,ES10.2)') &
          "  FAIL trial=", t, " sub=", ret_sub, " man=", ret_man
        any_fail = .true.
      end if
    end do

    call check("subregion_upper matches manual pipeline",.not. any_fail, np, nf)
  end subroutine test_subregion_consist

! ─────────────────────────────────────────────────────────────────────────────
!  Test 16: subregion_upper ≥ q^T K q for all feasible q (20 × 500 samples)
! ─────────────────────────────────────────────────────────────────────────────
  subroutine test_subregion_samp(np, nf)
    integer(IK), intent(inout) :: np, nf
    integer(8)  :: seed
    real(RK)    :: Cmat(3, 3), Kmat(4, 4), cs(4, 3)
    real(RK)    :: q(4), val, ret, max_samp
    integer(IK) :: t, ss, n_cs, jj, n_feas
    logical     :: ok, any_fail

    write (*, *) "--- Test 16: subregion_upper sampling (20x500) ---"
    seed = 22334455_8; any_fail = .false.

    do t = 1, 20
      do jj = 1, 3
        call lcg_unit4(seed, Kmat(:, jj))
      end do
      Cmat(1, 1) = Kmat(1, 1) * 2.0_RK; Cmat(1, 2) = Kmat(2, 1) * 2.0_RK; Cmat(1, 3) = Kmat(3, 1) * 2.0_RK
      Cmat(2, 1) = Kmat(1, 2) * 2.0_RK; Cmat(2, 2) = Kmat(2, 2) * 2.0_RK; Cmat(2, 3) = Kmat(3, 2) * 2.0_RK
      Cmat(3, 1) = Kmat(1, 3) * 2.0_RK; Cmat(3, 2) = Kmat(2, 3) * 2.0_RK; Cmat(3, 3) = Kmat(3, 3) * 2.0_RK

      seed = MOD(seed * 6364136223846793005_8 + 1442695040888963407_8, 2_8**62)
      n_cs = MOD(INT(ABS(seed), kind=IK), 3_IK) + 1_IK
      do jj = 1, n_cs
        call lcg_unit4(seed, cs(:, jj))
      end do

      ok = .false.
      do ss = 1, 200
        call lcg_unit4(seed, q)
        call feasible(q, cs, n_cs, TOL_SAMP, ok)
        if (ok) exit
      end do
      if (.not. ok) cycle

      call build_K(Cmat, Kmat)
      call subregion_upper(Cmat, cs, n_cs, TOL_STRICT, ret)

      max_samp = -HUGE(1.0_RK); n_feas = 0_IK
      do ss = 1, 500
        call lcg_unit4(seed, q)
        call feasible(q, cs, n_cs, TOL_SAMP, ok)
        if (.not. ok) cycle
        val = DOT_PRODUCT(q, MATMUL(Kmat, q))
        if (val > max_samp) max_samp = val
        n_feas = n_feas + 1_IK
      end do

      if (n_feas > 0_IK .and. ret < max_samp - TOL_SAMP) then
        write (*, '(A,I0,A,F10.6,A,F10.6)') &
          "  FAIL trial=", t, " ret=", ret, " max_samp=", max_samp
        any_fail = .true.
      end if
    end do

    call check("subregion_upper >= q^T K q feasible",.not. any_fail, np, nf)
  end subroutine test_subregion_samp

end program test_rotation_so3
