program test_so3_bb
  use mod_params, only: IK, RK, RZERO, RHUGE
  use mod_dimspec_functions, only: D
  use mod_so3_bb
  use mod_bb_list, only: bb_list, bb_list_init, bb_list_memsize, bb_list_setup, bb_list_run, &
                         bb_list_destroy, bb_list_INDEX_TO_AUTOCORR, bb_list_INDEX_TO_UPPERBOUND
  use mod_bb_block, only: bb_block, bb_block_init, bb_block_destroy
  use mod_unittest
  implicit none
  type(unittest) :: u
#ifdef USE_REAL32
  integer, parameter :: place = 3
#else
  integer, parameter :: place = 7
#endif

  ! single kind, no symmetry
  call u%init('so3_bb: single kind nsym=1, nmol=4, napm=3')
  call test_single(4_IK, 3_IK, 1_IK)

  ! single kind, with symmetry
  call u%init('so3_bb: single kind nsym=2, nmol=3, napm=4')
  call test_single_sym(3_IK, 4_IK)

  ! two kinds
  call u%init('so3_bb: two kinds {(5,3,1),(4,2,1)}')
  call test_two_kinds(5_IK, 3_IK, 1_IK, 4_IK, 2_IK, 1_IK)

  ! three kinds with symmetry in one
  call u%init('so3_bb: three kinds {(2,3,1),(3,4,2),(1,2,1)}')
  call test_three_kinds()

  ! memsize >= 1 and worksize >= 0 for all configs
  call u%init('so3_bb: memsize/worksize/statsize contract')
  call test_workspace_contract()

  ! setup zeros W; run is no-op; upperbound == 0
  call u%init('so3_bb: setup/run/upperbound dummy contract')
  call test_setup_run_upperbound()

#ifdef USE_DIM2
  call u%init('so3_bb: so2_interval_max formula')
  call test_so2_interval_max()

  call u%init('so3_bb_run_iso 2D: correctness vs brute-force (nmol=2..5, napm=1)')
  call test_so2_correctness_brute_force()

  call u%init('so3_bb_run_iso 2D: 1-kind napm=2 nmol=3 vs brute-force')
  call test_so2_correctness_napm2()
#endif

#ifdef USE_DIM3
  call u%init('so3_bb_run_iso: correctness vs brute-force (nmol=3,4,5, napm=1)')
  call test_correctness_vs_brute_force()

  call u%init('so3_bb_run_iso: 2-kind napm=1 (nm1=3,nm2=2) vs brute-force')
  call test_correctness_two_kinds()

  call u%init('so3_bb_run_iso: 1-kind napm=2 nmol=3 vs brute-force')
  call test_correctness_napm2()

  call u%init('iso_bb vs sigma_bb: H2O-like 1-kind nmol=3 napm=3')
  call test_iso_vs_sigma_water()

  call u%init('iso_bb vs sigma_bb: HF(nm=2,na=2)+H2O(nm=3,na=3) 2-kind')
  call test_iso_vs_sigma_hf_water()
#endif

  call u%finish_and_terminate()

contains

  ! 笏笏 helpers 笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏

  subroutine make_spec_nosym(nmol, napm, nsym, s)
    integer(IK), intent(in)             :: nmol, napm, nsym
    type(so3_bb_mol_spec), intent(out) :: s
    s%nmol = nmol; s%napm = napm; s%nsym = nsym
  end subroutine make_spec_nosym

  ! 笏笏 test cases 笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏

  subroutine test_single(nmol, napm, nsym)
    integer(IK), intent(in) :: nmol, napm, nsym
    type(so3_bb) :: b
    type(so3_bb_mol_spec) :: spec(1)

    call make_spec_nosym(nmol, napm, nsym, spec(1))
    call so3_bb_init(b, 1_IK, spec)

    call u%assert_true(allocated(b%q), 'q allocated after init')
    call u%assert_true(so3_bb_blocksize(b) > 0_IK, 'blocksize > 0')
    call u%assert_true(so3_bb_statsize(b%q) >= 0_IK, 'statsize >= 0')
    call u%assert_true(so3_bb_statsize(b%q) >= nmol, 'statsize >= nmol')
    call u%assert_equal(1_IK, so3_bb_n_kinds(b%q), 'n_kinds = 1')
    call u%assert_equal(nmol, so3_bb_total_nmol(b%q), 'total_nmol')
    call u%assert_equal(nmol * napm, so3_bb_total_natm(b%q), 'total_natm')

    call so3_bb_destroy(b)
    call u%assert_false(allocated(b%q), 'q freed after destroy')
  end subroutine test_single

  subroutine test_single_sym(nmol, napm)
    integer(IK), intent(in) :: nmol, napm
    type(so3_bb) :: b
    type(so3_bb_mol_spec) :: spec(1)

    spec(1)%nmol = nmol; spec(1)%napm = napm; spec(1)%nsym = 2
    allocate (spec(1)%sym(napm, 1))
    block
      integer(IK) :: ii
      do ii = 1, napm
        spec(1)%sym(ii, 1) = napm - ii + 1
      end do
    end block

    call so3_bb_init(b, 1_IK, spec)
    call u%assert_true(allocated(b%q), 'q allocated (sym)')
    call u%assert_true(so3_bb_statsize(b%q) >= nmol, 'statsize >= nmol (sym)')
    call u%assert_equal(1_IK, so3_bb_n_kinds(b%q), 'n_kinds = 1 (sym)')
    call u%assert_equal(nmol, so3_bb_total_nmol(b%q), 'total_nmol (sym)')

    call so3_bb_destroy(b)
    deallocate (spec(1)%sym)
  end subroutine test_single_sym

  subroutine test_two_kinds(nm1, na1, ns1, nm2, na2, ns2)
    integer(IK), intent(in) :: nm1, na1, ns1, nm2, na2, ns2
    type(so3_bb) :: b
    type(so3_bb_mol_spec) :: spec(2)

    call make_spec_nosym(nm1, na1, ns1, spec(1))
    call make_spec_nosym(nm2, na2, ns2, spec(2))
    call so3_bb_init(b, 2_IK, spec)

    call u%assert_true(allocated(b%q), 'q allocated (2 kinds)')
    call u%assert_equal(2_IK, so3_bb_n_kinds(b%q), 'n_kinds = 2')
    call u%assert_equal(nm1 + nm2, so3_bb_total_nmol(b%q), 'total_nmol (2 kinds)')
    call u%assert_equal(nm1*na1 + nm2*na2, so3_bb_total_natm(b%q), 'total_natm (2 kinds)')
    call u%assert_true(so3_bb_statsize(b%q) >= nm1 + nm2, 'statsize >= total_nmol (2 kinds)')

    call so3_bb_destroy(b)
  end subroutine test_two_kinds

  subroutine test_three_kinds()
    type(so3_bb) :: b
    type(so3_bb_mol_spec) :: spec(3)
    ! kind 1: nmol=2, napm=3, nsym=1
    call make_spec_nosym(2_IK, 3_IK, 1_IK, spec(1))
    ! kind 2: nmol=3, napm=4, nsym=2 (with sym)
    spec(2)%nmol = 3; spec(2)%napm = 4; spec(2)%nsym = 2
    allocate (spec(2)%sym(4, 1))
    spec(2)%sym(:, 1) = [2_IK, 1_IK, 4_IK, 3_IK]
    ! kind 3: nmol=1, napm=2, nsym=1
    call make_spec_nosym(1_IK, 2_IK, 1_IK, spec(3))

    call so3_bb_init(b, 3_IK, spec)
    call u%assert_true(allocated(b%q), 'q allocated (3 kinds)')
    call u%assert_equal(3_IK, so3_bb_n_kinds(b%q), 'n_kinds = 3')
    call u%assert_equal(6_IK, so3_bb_total_nmol(b%q), 'total_nmol (3 kinds)')  ! 2+3+1
    call u%assert_equal(20_IK, so3_bb_total_natm(b%q), 'total_natm (3 kinds)') ! 2*3+3*4+1*2=20
    call u%assert_true(so3_bb_statsize(b%q) >= 6_IK, 'statsize >= 6 (3 kinds)')

    call so3_bb_destroy(b)
    deallocate (spec(2)%sym)
  end subroutine test_three_kinds

  subroutine test_workspace_contract()
    type(so3_bb) :: b
    type(so3_bb_mol_spec) :: spec(1)
    integer(IK) :: ms, ws, ss

    call make_spec_nosym(5_IK, 3_IK, 1_IK, spec(1))
    call so3_bb_init(b, 1_IK, spec)
    ms = so3_bb_memsize(b%q)
    ws = so3_bb_worksize(b%q)
    ss = so3_bb_statsize(b%q)
    call u%assert_true(ms >= 1_IK, 'memsize >= 1')
    call u%assert_true(ws >= 0_IK, 'worksize >= 0')
    call u%assert_true(ss >= 0_IK, 'statsize >= 0')
    call u%assert_true(ss >= 5_IK, 'statsize >= nmol')
    call so3_bb_destroy(b)
  end subroutine test_workspace_contract

  subroutine test_setup_run_upperbound()
    type(so3_bb) :: b
    type(so3_bb_mol_spec) :: spec(1)
    real(RK), allocatable :: W(:), X_dummy(:), Y_dummy(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: natm_total

    call make_spec_nosym(3_IK, 2_IK, 1_IK, spec(1))
    call so3_bb_init(b, 1_IK, spec)

    natm_total = D * so3_bb_total_natm(b%q)
    allocate (W(so3_bb_memsize(b%q)))
    allocate (S(so3_bb_statsize(b%q)))
    allocate (X_dummy(natm_total), Y_dummy(natm_total))
    W = -1.0_RK
    S = -1_IK
    X_dummy = RZERO; Y_dummy = RZERO

    call so3_bb_setup(b%q, W, S, X_dummy, Y_dummy)
    call u%assert_almost_equal(RZERO, W(so3_bb_INDEX_UPPERBOUND), &
      &                        'W(UB) = 0 after setup', place=place)

    call so3_bb_run_iso(b%q, W, S, X_dummy, Y_dummy)
    call u%assert_almost_equal(RZERO, so3_bb_upperbound(b%q, W), &
      &                        'upperbound = 0 after run (dummy)', place=place)

    deallocate (W, S, X_dummy, Y_dummy)
    call so3_bb_destroy(b)
  end subroutine test_setup_run_upperbound

#ifdef USE_DIM2
  ! -- SO2 interval-max formula test -------------------------------------------------------

  subroutine test_so2_interval_max()
    real(RK), parameter :: PI = 3.14159265358979323846_RK
    real(RK) :: A, B, R, got, expected
    real(RK) :: theta1, theta2
    integer(IK) :: i

    A = 3.0_RK; B = 4.0_RK; R = 5.0_RK
    theta1 = 0.0_RK; theta2 = 2.0_RK * PI
    got = so2_interval_max(theta1, theta2, A, B)
    call u%assert_almost_equal(R, got, 'full interval = R', place=place)

    ! Interval [2, 4] does NOT contain atan2(4,3) ~ 0.927
    theta1 = 2.0_RK; theta2 = 4.0_RK
    got = so2_interval_max(theta1, theta2, A, B)
    expected = MAX(A*COS(theta1)+B*SIN(theta1), A*COS(theta2)+B*SIN(theta2))
    call u%assert_almost_equal(expected, got, 'restricted interval: endpoint max', place=place)

    ! [0.5, 1.5] contains atan2(4,3) ~ 0.927
    theta1 = 0.5_RK; theta2 = 1.5_RK
    got = so2_interval_max(theta1, theta2, A, B)
    call u%assert_almost_equal(R, got, 'interval containing theta*: = R', place=place)

    ! A=0, B=0: zero
    got = so2_interval_max(0.0_RK, PI, 0.0_RK, 0.0_RK)
    call u%assert_almost_equal(RZERO, got, 'A=B=0 -> 0', place=place)

    ! Scan octant intervals; result >= endpoint max always
    A = 1.5_RK; B = -2.3_RK
    do i = 0, 7
      theta1 = real(i, RK) * PI / 4.0_RK
      theta2 = theta1 + PI / 4.0_RK
      got = so2_interval_max(theta1, theta2, A, B)
      expected = MAX(A*COS(theta1)+B*SIN(theta1), A*COS(theta2)+B*SIN(theta2))
      call u%assert_true(got >= expected - 1.0E-10_RK, 'so2_interval_max >= endpoint max')
    end do
  end subroutine test_so2_interval_max

  ! -- Brute-force helpers for 2D ----------------------------------------------------------

  !| max_{sigma} sqrt((sumA)^2 + (sumB)^2) over all n! permutations
  subroutine brute_force_2d(nmol, napm, X, Y, bf_val)
    integer(IK), intent(in) :: nmol, napm
    real(RK),    intent(in) :: X(*), Y(*)
    real(RK),    intent(out) :: bf_val
    integer(IK) :: perm(nmol), i, j, ii, jj, tmp, at
    real(RK)    :: CX(2), CY(2), A_ij, B_ij, C(4), xi(2), yj(2)
    real(RK)    :: total_A, total_B, val

    CX = RZERO; CY = RZERO
    do i = 1, nmol * napm
      CX(1) = CX(1) + X(1 + 2*(i-1)); CX(2) = CX(2) + X(2 + 2*(i-1))
      CY(1) = CY(1) + Y(1 + 2*(i-1)); CY(2) = CY(2) + Y(2 + 2*(i-1))
    end do
    CX = CX / real(nmol * napm, RK); CY = CY / real(nmol * napm, RK)

    do i = 1, nmol; perm(i) = i; end do
    bf_val = -RHUGE
    do
      total_A = RZERO; total_B = RZERO
      do i = 1, nmol
        j = perm(i); C = RZERO
        do at = 1, napm
          xi(1) = X(1 + 2*(at-1) + 2*napm*(i-1)) - CX(1)
          xi(2) = X(2 + 2*(at-1) + 2*napm*(i-1)) - CX(2)
          yj(1) = Y(1 + 2*(at-1) + 2*napm*(j-1)) - CY(1)
          yj(2) = Y(2 + 2*(at-1) + 2*napm*(j-1)) - CY(2)
          C(1) = C(1) + yj(1)*xi(1); C(2) = C(2) + yj(2)*xi(1)
          C(3) = C(3) + yj(1)*xi(2); C(4) = C(4) + yj(2)*xi(2)
        end do
        A_ij = C(1) + C(4); B_ij = C(2) - C(3)
        total_A = total_A + A_ij; total_B = total_B + B_ij
      end do
      val = SQRT(total_A*total_A + total_B*total_B)
      if (val > bf_val) bf_val = val
      ii = nmol - 1
      do while (ii >= 1); if (perm(ii) < perm(ii+1)) exit; ii = ii - 1; end do
      if (ii < 1) exit
      jj = nmol
      do while (perm(jj) <= perm(ii)); jj = jj - 1; end do
      tmp = perm(ii); perm(ii) = perm(jj); perm(jj) = tmp
      ii = ii + 1; jj = nmol
      do while (ii < jj)
        tmp = perm(ii); perm(ii) = perm(jj); perm(jj) = tmp; ii = ii + 1; jj = jj - 1
      end do
    end do
  end subroutine brute_force_2d

  subroutine test_so2_correctness_brute_force()
    integer(IK) :: nmol
    do nmol = 2, 5
      call test_so2_one_size(nmol, 1_IK)
    end do
  end subroutine test_so2_correctness_brute_force

  subroutine test_so2_correctness_napm2()
    call test_so2_one_size(3_IK, 2_IK)
    call test_so2_one_size(4_IK, 2_IK)
  end subroutine test_so2_correctness_napm2

  subroutine test_so2_one_size(nmol, napm)
    integer(IK), intent(in) :: nmol, napm
    type(so3_bb)        :: b
    type(so3_bb_mol_spec) :: spec(1)
    real(RK), allocatable    :: W(:), X(:), Y(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: i_trial
    real(RK)    :: bb_val, bf_val
    character(len=80) :: msg

    spec(1)%nmol = nmol; spec(1)%napm = napm; spec(1)%nsym = 1_IK
    call so3_bb_init(b, 1_IK, spec)
    allocate(W(so3_bb_memsize(b%q)), S(so3_bb_statsize(b%q)))
    allocate(X(2 * nmol * napm), Y(2 * nmol * napm))

    do i_trial = 1, 8
      call random_number(X); call random_number(Y)
      X = X - 0.5_RK; Y = Y - 0.5_RK
      call so3_bb_setup(b%q, W, S, X, Y)
      call so3_bb_run_iso(b%q, W, S, X, Y)
      bb_val = -W(so3_bb_INDEX_UPPERBOUND)
      call brute_force_2d(nmol, napm, X, Y, bf_val)
      write(msg,'(a,i0,a,i0,a,i0)') 'BB=BF nmol=',nmol,' napm=',napm,' trial=',i_trial
      call u%assert_almost_equal(bf_val, bb_val, trim(msg), place=place)
    end do

    deallocate(W, S, X, Y)
    call so3_bb_destroy(b)
  end subroutine test_so2_one_size

#endif

#ifdef USE_DIM3
  ! 笏笏 correctness test: compare B&B result to brute-force over all n! perms (3D only) 笏笏

  subroutine test_correctness_vs_brute_force()
    integer(IK) :: nmol
    do nmol = 3, 5
      call test_one_size(nmol)
    end do
  end subroutine test_correctness_vs_brute_force

  subroutine test_one_size(nmol)
    integer(IK), intent(in) :: nmol
    type(so3_bb)        :: b
    type(so3_bb_mol_spec) :: spec(1)
    real(RK), allocatable    :: W(:), X(:), Y(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: natm_total, i_trial, n_trials
    real(RK)    :: bb_ub, bf_ub
    character(len=64) :: msg

    spec(1)%nmol = nmol; spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b, 1_IK, spec)

    natm_total = D * so3_bb_total_natm(b%q)
    allocate(W(so3_bb_memsize(b%q)))
    allocate(S(so3_bb_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))

    n_trials = 5
    do i_trial = 1, n_trials
      call random_coords(nmol, X, Y)
      call so3_bb_setup(b%q, W, S, X, Y)
      call so3_bb_run_iso(b%q, W, S, X, Y)
      bb_ub = -W(so3_bb_INDEX_UPPERBOUND)   ! = max_sigma lambda_max(K_sigma) per B&B
      call brute_force_max(nmol, X, Y, bf_ub)
      if (ABS(bf_ub - bb_ub) > 1.0E-4_RK) then
        call debug_failure(nmol, X, Y, S, bb_ub, bf_ub)
      end if
      write(msg, '(a,i0,a,i0)') 'BB=brute_force nmol=', nmol, ' trial=', i_trial
      call u%assert_almost_equal(bf_ub, bb_ub, trim(msg), place=place)
    end do

    deallocate(W, S, X, Y)
    call so3_bb_destroy(b)
  end subroutine test_one_size

  subroutine debug_failure(nmol, X, Y, S, bb_ub, bf_ub)
    use mod_constrained_rotation, only: build_K, eigh4_K10, constrained_upper_flat
    integer(IK), intent(in) :: nmol, S(*)
    real(RK),    intent(in) :: X(*), Y(*), bb_ub, bf_ub
    integer(IK) :: perm(nmol), i, tmp, ii, jj
    real(RK)    :: CX(3), CY(3), Kmat(10), lam(4), V(4,4), val, lam_S
    real(RK)    :: Cmat(3,3), xi(3), yj(3), W_e4(40), W_cu(95)
    integer(IK) :: a, b, j
    real(RK)    :: root_CS(4,1), ub_root, best_lam_overall
    integer(IK) :: best_perm(nmol)

    write(*,'(a,f12.8,a,f12.8)') '  DEBUG: bb_ub=', bb_ub, '  bf_ub=', bf_ub
    write(*,'(a,*(i3))') '  B&B perm S=', (S(i), i=1, nmol)

    CX = 0.0_RK; CY = 0.0_RK
    do i = 1, nmol
      CX = CX + X(3*i-2:3*i)
      CY = CY + Y(3*i-2:3*i)
    end do
    CX = CX / real(nmol, RK)
    CY = CY / real(nmol, RK)

    ! Compute max_eig for B&B's chosen perm S
    Cmat = 0.0_RK
    do i = 1, nmol
      j = S(i)
      xi = X(3*i-2:3*i) - CX
      yj = Y(3*j-2:3*j) - CY
      do b = 1, 3; do a = 1, 3
        Cmat(a, b) = Cmat(a, b) + xi(a) * yj(b)
      end do; end do
    end do
    call build_K(Cmat, Kmat)
    call eigh4_K10(Kmat, lam, V, W_e4)
    lam_S = lam(4)
    write(*,'(a,f12.8,a,f12.8)') '  max_eig(K_{S})=', lam_S, '  vs bb_ub=', bb_ub

    ! Print all permutations and their max_eig
    do i = 1, nmol; perm(i) = i; end do
    write(*,'(a)') '  All permutations:'
    do
      Cmat = 0.0_RK
      do i = 1, nmol
        j = perm(i)
        xi = X(3*i-2:3*i) - CX
        yj = Y(3*j-2:3*j) - CY
        do b = 1, 3; do a = 1, 3
          Cmat(a, b) = Cmat(a, b) + xi(a) * yj(b)
        end do; end do
      end do
      call build_K(Cmat, Kmat)
      call eigh4_K10(Kmat, lam, V, W_e4)
      write(*,'(a,*(i2))', advance='no') '    perm=', (perm(i), i=1,nmol)
      write(*,'(a,f12.8)') '  max_eig=', lam(4)
      ! next_permutation
      ii = nmol - 1
      do while (ii >= 1)
        if (perm(ii) < perm(ii+1)) exit
        ii = ii - 1
      end do
      if (ii < 1) exit
      jj = nmol
      do while (perm(jj) <= perm(ii)); jj = jj - 1; end do
      tmp = perm(ii); perm(ii) = perm(jj); perm(jj) = tmp
      ii = ii + 1; jj = nmol
      do while (ii < jj)
        tmp = perm(ii); perm(ii) = perm(jj); perm(jj) = tmp
        ii = ii + 1; jj = jj - 1
      end do
    end do

    ! Find the best permutation and test constrained_upper over root CS
    best_lam_overall = -1.0E30_RK
    do i = 1, nmol; perm(i) = i; end do
    do
      Cmat = 0.0_RK
      do i = 1, nmol
        j = perm(i)
        xi = X(3*i-2:3*i) - CX
        yj = Y(3*j-2:3*j) - CY
        do b = 1, 3; do a = 1, 3
          Cmat(a, b) = Cmat(a, b) + xi(a) * yj(b)
        end do; end do
      end do
      call build_K(Cmat, Kmat)
      call eigh4_K10(Kmat, lam, V, W_e4)
      if (lam(4) > best_lam_overall) then
        best_lam_overall = lam(4)
        best_perm(1:nmol) = perm(1:nmol)
      end if
      ii = nmol - 1
      do while (ii >= 1)
        if (perm(ii) < perm(ii+1)) exit
        ii = ii - 1
      end do
      if (ii < 1) exit
      jj = nmol
      do while (perm(jj) <= perm(ii)); jj = jj - 1; end do
      tmp = perm(ii); perm(ii) = perm(jj); perm(jj) = tmp
      ii = ii + 1; jj = nmol
      do while (ii < jj)
        tmp = perm(ii); perm(ii) = perm(jj); perm(jj) = tmp
        ii = ii + 1; jj = jj - 1
      end do
    end do

    ! Compute constrained_upper for the globally best perm over root CS (q0>=0)
    Cmat = 0.0_RK
    do i = 1, nmol
      j = best_perm(i)
      xi = X(3*i-2:3*i) - CX
      yj = Y(3*j-2:3*j) - CY
      do b = 1, 3; do a = 1, 3
        Cmat(a, b) = Cmat(a, b) + xi(a) * yj(b)
      end do; end do
    end do
    call build_K(Cmat, Kmat)
    call eigh4_K10(Kmat, lam, V, W_e4)
    root_CS(:,1) = [1.0_RK, 0.0_RK, 0.0_RK, 0.0_RK]
    call constrained_upper_flat(Kmat, lam, V, root_CS(:,1), &
        [0.0_RK,0.0_RK,0.0_RK,0.0_RK], [0.0_RK,0.0_RK,0.0_RK,0.0_RK], &
        [0.0_RK,0.0_RK,0.0_RK,0.0_RK], [0.0_RK,0.0_RK,0.0_RK,0.0_RK], &
        [0.0_RK,0.0_RK,0.0_RK,0.0_RK], &
        0.0_RK, 1.0_RK, 1.0E-8_RK, ub_root, W_cu)
    write(*,'(a,*(i3))') '  Best perm (bf)=', (best_perm(i), i=1,nmol)
    write(*,'(a,f12.8)') '  lam_max(K_best)=', lam(4)
    write(*,'(a,f12.8)') '  constrained_upper_flat(K_best, root_CS)=', ub_root
  end subroutine debug_failure

  ! Fill X(3,nmol) and Y(3,nmol) with reproducible pseudo-random values.
  subroutine random_coords(nmol, X, Y)
    integer(IK), intent(in)  :: nmol
    real(RK),    intent(out) :: X(*), Y(*)
    call random_number(X(1:3*nmol))
    call random_number(Y(1:3*nmol))
    X(1:3*nmol) = X(1:3*nmol) * 4.0_RK - 2.0_RK
    Y(1:3*nmol) = Y(1:3*nmol) * 4.0_RK - 2.0_RK
  end subroutine random_coords

  ! Compute max over all nmol! permutations of max_eigenvalue(K(C_sigma)).
  subroutine brute_force_max(nmol, X, Y, best_lam)
    integer(IK), intent(in)  :: nmol
    real(RK),    intent(in)  :: X(*), Y(*)    ! (3, nmol) each
    real(RK),    intent(out) :: best_lam
    integer(IK) :: perm(nmol), i, tmp, ii, jj
    real(RK)    :: CX(3), CY(3), Kmat(10), lam(4), V(4,4)

    ! Compute centers of mass
    CX = 0.0_RK; CY = 0.0_RK
    do i = 1, nmol
      CX = CX + X(3*i-2:3*i)
      CY = CY + Y(3*i-2:3*i)
    end do
    CX = CX / real(nmol, RK)
    CY = CY / real(nmol, RK)

    best_lam = -RHUGE
    ! Start with identity permutation; iterate all permutations via next_permutation
    do i = 1, nmol; perm(i) = i; end do
    do
      call eval_perm(nmol, X, Y, CX, CY, perm, Kmat, lam, V, best_lam)
      ! next_permutation (lexicographic): find rightmost ascent
      ! Note: avoid .and. with array access -- Fortran does not guarantee short-circuit
      ii = nmol - 1
      do while (ii >= 1)
        if (perm(ii) < perm(ii+1)) exit
        ii = ii - 1
      end do
      if (ii < 1) exit   ! all permutations done
      jj = nmol
      do while (perm(jj) <= perm(ii))
        jj = jj - 1
      end do
      tmp = perm(ii); perm(ii) = perm(jj); perm(jj) = tmp
      ! reverse perm(ii+1..nmol)
      ii = ii + 1; jj = nmol
      do while (ii < jj)
        tmp = perm(ii); perm(ii) = perm(jj); perm(jj) = tmp
        ii = ii + 1; jj = jj - 1
      end do
    end do
  end subroutine brute_force_max

  subroutine eval_perm(nmol, X, Y, CX, CY, perm, Kmat, lam, V, best_lam)
    use mod_constrained_rotation, only: build_K, eigh4_K10
    integer(IK), intent(in)    :: nmol, perm(nmol)
    real(RK),    intent(in)    :: X(*), Y(*), CX(3), CY(3)
    real(RK),    intent(inout) :: Kmat(10), lam(4), V(4,4), best_lam
    real(RK)    :: Cmat(3,3), xi(3), yj(3), W_e4(40)
    integer(IK) :: i, j, a, b
    Cmat = 0.0_RK
    do i = 1, nmol
      j = perm(i)
      xi = X(3*i-2:3*i) - CX
      yj = Y(3*j-2:3*j) - CY
      do b = 1, 3; do a = 1, 3
        Cmat(a, b) = Cmat(a, b) + xi(a) * yj(b)
      end do; end do
    end do
    call build_K(Cmat, Kmat)
    call eigh4_K10(Kmat, lam, V, W_e4)
    if (lam(4) > best_lam) best_lam = lam(4)
  end subroutine eval_perm

  ! 笏笏 2-kind napm=1 correctness test 笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏

  subroutine test_correctness_two_kinds()
    integer(IK), parameter :: nm1 = 3_IK, nm2 = 2_IK
    type(so3_bb)        :: b
    type(so3_bb_mol_spec) :: spec(2)
    real(RK), allocatable    :: W(:), X(:), Y(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: i_trial, natm_total
    real(RK)    :: bb_ub, bf_ub
    character(len=80) :: msg

    call make_spec_nosym(nm1, 1_IK, 1_IK, spec(1))
    call make_spec_nosym(nm2, 1_IK, 1_IK, spec(2))
    call so3_bb_init(b, 2_IK, spec)

    natm_total = D * so3_bb_total_natm(b%q)
    allocate(W(so3_bb_memsize(b%q)))
    allocate(S(so3_bb_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))

    do i_trial = 1, 5
      call random_coords(nm1 + nm2, X, Y)
      call so3_bb_setup(b%q, W, S, X, Y)
      call so3_bb_run_iso(b%q, W, S, X, Y)
      bb_ub = -W(so3_bb_INDEX_UPPERBOUND)
      call brute_force_two_kinds(nm1, nm2, X, Y, bf_ub)
      write(msg, '(a,i0)') '2-kind BB=BF trial=', i_trial
      call u%assert_almost_equal(bf_ub, bb_ub, trim(msg), place=place)
    end do

    deallocate(W, S, X, Y)
    call so3_bb_destroy(b)
  end subroutine test_correctness_two_kinds

  subroutine brute_force_two_kinds(nm1, nm2, X, Y, best_lam)
    use mod_constrained_rotation, only: build_K, eigh4_K10
    integer(IK), intent(in)  :: nm1, nm2
    real(RK),    intent(in)  :: X(*), Y(*)   ! (3,nm1) kind1 then (3,nm2) kind2
    real(RK),    intent(out) :: best_lam
    integer(IK) :: perm1(nm1), perm2(nm2), i, j, tmp, ii, jj, nat_total
    real(RK)    :: CX(3), CY(3)
    real(RK)    :: Cmat(3,3), Ktot(10), lam(4), V(4,4), W_e4(40)
    integer(IK) :: a, bc

    ! Global centroid of all nm1+nm2 atoms (napm=1 for both kinds)
    nat_total = nm1 + nm2
    CX = 0.0_RK; CY = 0.0_RK
    do i = 1, nat_total
      CX = CX + X(3*i-2:3*i)
      CY = CY + Y(3*i-2:3*i)
    end do
    CX = CX / real(nat_total, RK); CY = CY / real(nat_total, RK)

    best_lam = -RHUGE
    do i = 1, nm1; perm1(i) = i; end do
    do  ! enumerate perm1
      do i = 1, nm2; perm2(i) = i; end do
      do  ! enumerate perm2
        Cmat = 0.0_RK
        do i = 1, nm1
          j = perm1(i)
          do bc = 1, 3; do a = 1, 3
            Cmat(a, bc) = Cmat(a, bc) + (X(3*i-2+a-1)-CX(a)) * (Y(3*j-2+bc-1)-CY(bc))
          end do; end do
        end do
        do i = 1, nm2
          j = perm2(i)
          do bc = 1, 3; do a = 1, 3
            Cmat(a, bc) = Cmat(a, bc) + &
              (X(3*nm1+3*i-2+a-1)-CX(a)) * (Y(3*nm1+3*j-2+bc-1)-CY(bc))
          end do; end do
        end do
        call build_K(Cmat, Ktot); call eigh4_K10(Ktot, lam, V, W_e4)
        if (lam(4) > best_lam) best_lam = lam(4)
        ! next perm2
        ii = nm2 - 1
        do while (ii >= 1); if (perm2(ii) < perm2(ii+1)) exit; ii = ii - 1; end do
        if (ii < 1) exit
        jj = nm2; do while (perm2(jj) <= perm2(ii)); jj = jj - 1; end do
        tmp = perm2(ii); perm2(ii) = perm2(jj); perm2(jj) = tmp
        ii = ii + 1; jj = nm2
        do while (ii < jj)
          tmp = perm2(ii); perm2(ii) = perm2(jj); perm2(jj) = tmp; ii = ii+1; jj = jj-1
        end do
      end do
      ! next perm1
      ii = nm1 - 1
      do while (ii >= 1); if (perm1(ii) < perm1(ii+1)) exit; ii = ii - 1; end do
      if (ii < 1) exit
      jj = nm1; do while (perm1(jj) <= perm1(ii)); jj = jj - 1; end do
      tmp = perm1(ii); perm1(ii) = perm1(jj); perm1(jj) = tmp
      ii = ii + 1; jj = nm1
      do while (ii < jj)
        tmp = perm1(ii); perm1(ii) = perm1(jj); perm1(jj) = tmp; ii = ii+1; jj = jj-1
      end do
    end do
  end subroutine brute_force_two_kinds

  ! 笏笏 1-kind napm=2 correctness test 笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏

  subroutine test_correctness_napm2()
    integer(IK), parameter :: nmol = 3_IK, napm = 2_IK
    type(so3_bb)        :: b
    type(so3_bb_mol_spec) :: spec(1)
    real(RK), allocatable    :: W(:), X(:), Y(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: i_trial, natm_total
    real(RK)    :: bb_ub, bf_ub
    character(len=80) :: msg

    spec(1)%nmol = nmol; spec(1)%napm = napm; spec(1)%nsym = 1_IK
    call so3_bb_init(b, 1_IK, spec)

    natm_total = D * so3_bb_total_natm(b%q)
    allocate(W(so3_bb_memsize(b%q)))
    allocate(S(so3_bb_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))

    do i_trial = 1, 5
      call random_coords(nmol * napm, X, Y)
      call so3_bb_setup(b%q, W, S, X, Y)
      call so3_bb_run_iso(b%q, W, S, X, Y)
      bb_ub = -W(so3_bb_INDEX_UPPERBOUND)
      call brute_force_max_napm(nmol, napm, X, Y, bf_ub)
      write(msg, '(a,i0)') 'napm=2 BB=BF trial=', i_trial
      call u%assert_almost_equal(bf_ub, bb_ub, trim(msg), place=place)
    end do

    deallocate(W, S, X, Y)
    call so3_bb_destroy(b)
  end subroutine test_correctness_napm2

  subroutine brute_force_max_napm(nmol, napm, X, Y, best_lam)
    use mod_constrained_rotation, only: build_K, eigh4_K10
    integer(IK), intent(in)  :: nmol, napm
    real(RK),    intent(in)  :: X(*), Y(*)   ! layout: (D*napm) per mol, nmol mols
    real(RK),    intent(out) :: best_lam
    integer(IK) :: perm(nmol), i, j, t, tmp, ii, jj
    real(RK)    :: CX(3), CY(3), Cmat(3,3), Kmat(10), lam(4), V(4,4), W_e4(40)
    integer(IK) :: a, bc, nat

    nat = nmol * napm
    CX = 0.0_RK; CY = 0.0_RK
    do i = 1, nat
      CX = CX + X(3*i-2:3*i)
      CY = CY + Y(3*i-2:3*i)
    end do
    CX = CX / real(nat, RK); CY = CY / real(nat, RK)

    best_lam = -RHUGE
    do i = 1, nmol; perm(i) = i; end do
    do
      Cmat = 0.0_RK
      do i = 1, nmol
        j = perm(i)
        do t = 1, napm
          ! atom t of mol i in X: X(a + 3*(t-1) + 3*napm*(i-1)), a=1..3
          do bc = 1, 3; do a = 1, 3
            Cmat(a, bc) = Cmat(a, bc) + &
              (X(3*(t-1) + 3*napm*(i-1) + a) - CX(a)) * &
              (Y(3*(t-1) + 3*napm*(j-1) + bc) - CY(bc))
          end do; end do
        end do
      end do
      call build_K(Cmat, Kmat); call eigh4_K10(Kmat, lam, V, W_e4)
      if (lam(4) > best_lam) best_lam = lam(4)
      ! next_permutation
      ii = nmol - 1
      do while (ii >= 1); if (perm(ii) < perm(ii+1)) exit; ii = ii - 1; end do
      if (ii < 1) exit
      jj = nmol; do while (perm(jj) <= perm(ii)); jj = jj - 1; end do
      tmp = perm(ii); perm(ii) = perm(jj); perm(jj) = tmp
      ii = ii + 1; jj = nmol
      do while (ii < jj)
        tmp = perm(ii); perm(ii) = perm(jj); perm(jj) = tmp; ii = ii+1; jj = jj-1
      end do
    end do
  end subroutine brute_force_max_napm

  ! 笏笏 iso_bb vs sigma_bb: single-kind napm=3 (H2O-like) 笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏笏

  subroutine test_iso_vs_sigma_water()
    integer(IK), parameter :: nmol = 3_IK, napm = 3_IK
    type(so3_bb)        :: b_iso
    type(so3_bb_mol_spec) :: spec(1)
    type(bb_list)            :: b_sig
    type(bb_block)           :: blk
    real(RK), allocatable    :: W_iso(:), W_sig(:), X(:), Y(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: i_trial, natm_total
    real(RK)    :: lam_iso, lam_sig, lam_bf
    character(len=80) :: msg

    spec(1)%nmol = nmol; spec(1)%napm = napm; spec(1)%nsym = 1_IK
    call so3_bb_init(b_iso, 1_IK, spec)
    call bb_block_init(blk, napm, nmol)
    call bb_list_init(b_sig, 1, [blk])

    natm_total = D * so3_bb_total_natm(b_iso%q)
    allocate(W_iso(so3_bb_memsize(b_iso%q)))
    allocate(W_sig(bb_list_memsize(b_sig%q)))
    allocate(S(so3_bb_statsize(b_iso%q)))
    allocate(X(natm_total), Y(natm_total))

    do i_trial = 1, 5
      call random_coords(nmol * napm, X, Y)
      call so3_bb_setup(b_iso%q, W_iso, S, X, Y)
      call so3_bb_run_iso(b_iso%q, W_iso, S, X, Y)
      lam_iso = -W_iso(so3_bb_INDEX_UPPERBOUND)
      call bb_list_setup(b_sig%q, b_sig%s, X, Y, W_sig)
      call bb_list_run(b_sig%q, b_sig%s, W_sig)
      lam_sig = -W_sig(bb_list_INDEX_TO_UPPERBOUND)
      call brute_force_max_napm(nmol, napm, X, Y, lam_bf)
      write(msg, '(a,i0)') 'H2O BF=iso trial=', i_trial
      call u%assert_almost_equal(lam_bf, lam_iso, trim(msg), place=place)
      write(msg, '(a,i0)') 'H2O BF=sig trial=', i_trial
      call u%assert_almost_equal(lam_bf, lam_sig, trim(msg), place=place)
    end do

    deallocate(W_iso, W_sig, S, X, Y)
    call so3_bb_destroy(b_iso)
    call bb_list_destroy(b_sig)
    call bb_block_destroy(blk)
  end subroutine test_iso_vs_sigma_water

  ! 笏笏 iso_bb vs sigma_bb: HF(nm=2,na=2)+H2O(nm=3,na=3) 2-kind 笏笏笏笏笏笏笏笏笏笏笏笏

  subroutine test_iso_vs_sigma_hf_water()
    integer(IK), parameter :: nm1 = 2_IK, na1 = 2_IK  ! HF: 2 mol, 2 atoms/mol
    integer(IK), parameter :: nm2 = 3_IK, na2 = 3_IK  ! H2O: 3 mol, 3 atoms/mol
    type(so3_bb)        :: b_iso
    type(so3_bb_mol_spec) :: spec(2)
    type(bb_list)            :: b_sig
    type(bb_block)           :: blk1, blk2
    real(RK), allocatable    :: W_iso(:), W_sig(:), X(:), Y(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: i_trial, natm_total
    real(RK)    :: lam_iso, lam_sig
    character(len=80) :: msg

    call make_spec_nosym(nm1, na1, 1_IK, spec(1))
    call make_spec_nosym(nm2, na2, 1_IK, spec(2))
    call so3_bb_init(b_iso, 2_IK, spec)
    call bb_block_init(blk1, na1, nm1)
    call bb_block_init(blk2, na2, nm2)
    call bb_list_init(b_sig, 2, [blk1, blk2])

    natm_total = D * so3_bb_total_natm(b_iso%q)
    allocate(W_iso(so3_bb_memsize(b_iso%q)))
    allocate(W_sig(bb_list_memsize(b_sig%q)))
    allocate(S(so3_bb_statsize(b_iso%q)))
    allocate(X(natm_total), Y(natm_total))

    do i_trial = 1, 5
      call random_coords(nm1*na1 + nm2*na2, X, Y)
      call so3_bb_setup(b_iso%q, W_iso, S, X, Y)
      call so3_bb_run_iso(b_iso%q, W_iso, S, X, Y)
      lam_iso = -W_iso(so3_bb_INDEX_UPPERBOUND)
      call bb_list_setup(b_sig%q, b_sig%s, X, Y, W_sig)
      call bb_list_run(b_sig%q, b_sig%s, W_sig)
      lam_sig = -W_sig(bb_list_INDEX_TO_UPPERBOUND)
      write(msg, '(a,i0)') 'HF+H2O iso=sigma trial=', i_trial
      call u%assert_almost_equal(lam_sig, lam_iso, trim(msg), place=place)
    end do

    deallocate(W_iso, W_sig, S, X, Y)
    call so3_bb_destroy(b_iso)
    call bb_list_destroy(b_sig)
    call bb_block_destroy(blk1)
    call bb_block_destroy(blk2)
  end subroutine test_iso_vs_sigma_hf_water

#endif /* USE_DIM3 */

end program test_so3_bb
