!| Unit tests for `mod_so3_ao`.
!
!  The objective function for a rotation \( \mathbf{R} \) and an assignment \( \sigma \) of
!  molecules to positions is
!
!  \[ f(\mathbf{R}, \sigma) = \sum_{i} \mathrm{tr}\left[ \mathbf{R} \mathbf{C}_{i,\sigma(i)} \right]
!     = \sum_{i} \mathbf{q}^\top \mathbf{K}(\mathbf{C}_{i,\sigma(i)}) \mathbf{q} \]
!
!  where \( \mathbf{q} \) is the unit quaternion (scalar first) of \( \mathbf{R} \).
!
!### Small problems with known solutions
!
!  Two covariance matrices are used, \( \mathbf{I} \) and
!  \( \mathbf{H} = \mathrm{diag}(1/2, 0, 0) \). The former gives
!  \( \mathbf{K}(\mathbf{I}) = \mathrm{diag}(3, -1, -1, -1) \), whose largest eigenvalue is 3
!  at \( \mathbf{q} = (1, 0, 0, 0)^\top \), and the latter never gives a value above 1/2.
!
!  - `test_one_mol` : one molecule.
!  - `test_two_mol_identity`, `test_two_mol_swap` : two molecules, for which the identity
!    and the exchange are optimal, respectively.
!  - `test_two_kinds` : two kinds with one molecule each.
!  - `test_one_mol_nsym2` : one molecule with two symmetry operations.
!
!### Properties of the starting points and the iteration
!
!  - `test_start_points` : the starting points form a group, are evenly spaced, and leave no
!    rotation farther than the known covering radius.
!  - `test_monotonicity` : an iteration does not decrease the objective function.
!  - `test_starts_random`, `test_starts_rotated` : comparison of the sets of starting points
!    with the global optimum obtained by enumerating all the permutations.
!
!### Layout of the working array
!
!  As in `mod_so3_bb`, the cross-covariance block begins at `W(W_XCOV_BASE)`, and `W(1)` is
!  reserved for the upper bound, which is not used here.
!  See `mod_so3_ao` for the layout of the block.
!
program test_so3_ao
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_dimspec_functions, only: DD
  use mod_so3_ao, only: so3_ao_run, so3_ao_memsize_r, so3_ao_memsize_i, &
    &                   so3_ao_num_starts, so3_ao_start_quat, &
    &                   SO3_AO_START_SINGLE, SO3_AO_START_TETRAHEDRAL, &
    &                   SO3_AO_START_OCTAHEDRAL, SO3_AO_START_ICOSAHEDRAL
  use mod_constrained_rotation, only: build_K
  use mod_eigh4, only: eigh4
  use mod_unittest
  implicit none

  type(unittest) :: u
#ifdef USE_REAL32
  integer, parameter :: place = 3
  !! Number of decimal places to be compared.
#else
  integer, parameter :: place = 7
  !! Number of decimal places to be compared.
#endif
  real(RK), parameter :: TOL = 10.0_RK**(-place)
  !! Absolute tolerance corresponding to `place`.
  integer(IK), parameter :: W_XCOV_BASE = 2_IK
  !! Start of the cross-covariance block in `W`; the same value as in `mod_so3_bb`.
  integer(IK), parameter :: MAX_AO = 50_IK
  !! Maximum number of AO iterations; the same value as in `mod_so3_bb`.
  integer(IK), parameter :: NTRIAL = 200_IK
  !! Number of pseudo-random problems in each statistical test.
  integer(IK), parameter :: STARTS(0:3) = [SO3_AO_START_SINGLE, SO3_AO_START_TETRAHEDRAL, &
                                           SO3_AO_START_OCTAHEDRAL, SO3_AO_START_ICOSAHEDRAL]
  !! All the sets of starting points.
  real(RK), parameter :: C_I(3, 3) = RESHAPE([RONE, RZERO, RZERO, &
                                              RZERO, RONE, RZERO, &
                                              RZERO, RZERO, RONE], [3, 3])
  !! Covariance matrix \( \mathbf{I} \).
  real(RK), parameter :: C_H(3, 3) = RESHAPE([0.5_RK, RZERO, RZERO, &
                                              RZERO, RZERO, RZERO, &
                                              RZERO, RZERO, RZERO], [3, 3])
  !! Covariance matrix \( \mathbf{H} = \mathrm{diag}(1/2, 0, 0) \).

  call u%init('so3_ao_run: 1-kind 1-mol nsym=1 (C=I)')
  call test_one_mol()

  call u%init('so3_ao_run: 1-kind 2-mol nsym=1 identity-optimal')
  call test_two_mol_identity()

  call u%init('so3_ao_run: 1-kind 2-mol nsym=1 swap-optimal')
  call test_two_mol_swap()

  call u%init('so3_ao_run: 2-kind 1-mol-each nsym=1 (both C=I)')
  call test_two_kinds()

  call u%init('so3_ao_run: 1-kind 1-mol nsym=2 (s=1=I is best)')
  call test_one_mol_nsym2()

  call u%init('so3_ao_start_quat: rotation groups')
  call test_start_points()

  call u%init('so3_ao_run: 1-kind 5-mol nsym=1 (monotonicity)')
  call test_monotonicity()

  call u%init('so3_ao_run: 1-kind 5-mol nsym=1 (starts, random C)')
  call test_starts_random()

  call u%init('so3_ao_run: 1-kind 5-mol nsym=1 (starts, rotated molecules)')
  call test_starts_rotated()

  call u%finish_and_terminate()

contains

  !---------------------------------------------------------------------
  ! Small problems with known solutions
  !---------------------------------------------------------------------

  !| One molecule with \( \mathbf{C} = \mathbf{I} \).
  !
  !  The solution is \( f = 3 \) at \( \mathbf{q} = (1, 0, 0, 0)^\top \).
  !
  subroutine test_one_mol()
    real(RK)    :: W(W_XCOV_BASE - 1 + 1 + DD), q(4), val
    integer(IK) :: perm(1)

    W = RZERO
    call place_cov(0_IK, 1_IK, 1_IK, 1_IK, 1_IK, 1_IK, C_I, W)
    call run_one_kind(1_IK, 1_IK, W, MAX_AO, q, perm, val)

    call u%assert_almost_equal(val, 3.0_RK, 'val_best = 3', place=place)
    call u%assert_almost_equal(q(1), RONE, 'q0 = 1', place=place)
    call u%assert_almost_equal(q(2), RZERO, 'q1 = 0', place=place)
    call u%assert_almost_equal(q(3), RZERO, 'q2 = 0', place=place)
    call u%assert_almost_equal(q(4), RZERO, 'q3 = 0', place=place)
    call u%assert_equal(perm(1), 1_IK, 'perm(1) = 1')
  end subroutine test_one_mol

  !| Two molecules for which the identity permutation is optimal.
  !
  !  \[ \mathbf{C}_{11} = \mathbf{C}_{22} = \mathbf{I}, \qquad
  !     \mathbf{C}_{12} = \mathbf{C}_{21} = \mathbf{H} \]
  !
  !  The solution is \( f = 3 + 3 = 6 \) with \( \sigma = (1, 2) \).
  !
  subroutine test_two_mol_identity()
    real(RK)    :: W(W_XCOV_BASE - 1 + 2**2 * (1 + DD)), q(4), val
    integer(IK) :: perm(2)

    W = RZERO
    call place_cov(0_IK, 2_IK, 1_IK, 1_IK, 1_IK, 1_IK, C_I, W)
    call place_cov(0_IK, 2_IK, 1_IK, 2_IK, 1_IK, 1_IK, C_H, W)
    call place_cov(0_IK, 2_IK, 1_IK, 1_IK, 2_IK, 1_IK, C_H, W)
    call place_cov(0_IK, 2_IK, 1_IK, 2_IK, 2_IK, 1_IK, C_I, W)
    call run_one_kind(2_IK, 1_IK, W, MAX_AO, q, perm, val)

    call u%assert_almost_equal(val, 6.0_RK, 'val_best = 6', place=place)
    call u%assert_equal(perm(1), 1_IK, 'perm(1) = 1')
    call u%assert_equal(perm(2), 2_IK, 'perm(2) = 2')
  end subroutine test_two_mol_identity

  !| Two molecules for which the exchange is optimal.
  !
  !  \[ \mathbf{C}_{12} = \mathbf{C}_{21} = \mathbf{I}, \qquad
  !     \mathbf{C}_{11} = \mathbf{C}_{22} = \mathbf{H} \]
  !
  !  The solution is \( f = 3 + 3 = 6 \) with \( \sigma = (2, 1) \).
  !
  subroutine test_two_mol_swap()
    real(RK)    :: W(W_XCOV_BASE - 1 + 2**2 * (1 + DD)), q(4), val
    integer(IK) :: perm(2)

    W = RZERO
    call place_cov(0_IK, 2_IK, 1_IK, 1_IK, 1_IK, 1_IK, C_H, W)
    call place_cov(0_IK, 2_IK, 1_IK, 2_IK, 1_IK, 1_IK, C_I, W)
    call place_cov(0_IK, 2_IK, 1_IK, 1_IK, 2_IK, 1_IK, C_I, W)
    call place_cov(0_IK, 2_IK, 1_IK, 2_IK, 2_IK, 1_IK, C_H, W)
    call run_one_kind(2_IK, 1_IK, W, MAX_AO, q, perm, val)

    call u%assert_almost_equal(val, 6.0_RK, 'val_best = 6', place=place)
    call u%assert_equal(perm(1), 2_IK, 'perm(1) = 2')
    call u%assert_equal(perm(2), 1_IK, 'perm(2) = 1')
  end subroutine test_two_mol_swap

  !| Two kinds with one molecule each, both with \( \mathbf{C} = \mathbf{I} \).
  !
  !  This checks the offsets of the second kind and the accumulation of
  !  \( \mathbf{K}_\mathrm{tot} \) over the kinds. The solution is \( f = 3 + 3 = 6 \).
  !  The permutation is 1-based within each kind, so both of its elements are 1.
  !
  subroutine test_two_kinds()
    integer(IK), parameter :: CB = 1_IK + DD
    real(RK)    :: W(W_XCOV_BASE - 1 + 2 * CB), Wr(so3_ao_memsize_r(1_IK)), q(4), val
    integer(IK) :: Wi(so3_ao_memsize_i(1_IK, 2_IK)), perm(2)

    W = RZERO; Wr = RZERO; Wi = 0_IK
    call place_cov(0_IK, 1_IK, 1_IK, 1_IK, 1_IK, 1_IK, C_I, W)
    call place_cov(CB, 1_IK, 1_IK, 1_IK, 1_IK, 1_IK, C_I, W)
    call so3_ao_run(2_IK, 2_IK, [0_IK, 1_IK], [1_IK, 1_IK], [1_IK, 1_IK], &
                    [CB, CB], [CB, CB], W(W_XCOV_BASE), &
                    MAX_AO, q, perm, val, 1_IK, Wr, Wi)

    call u%assert_almost_equal(val, 6.0_RK, 'val_best = 6 (2 kinds)', place=place)
    call u%assert_equal(perm(1), 1_IK, 'kind1: perm(1) = 1')
    call u%assert_equal(perm(2), 1_IK, 'kind2: perm(1) = 1')
  end subroutine test_two_kinds

  !| One molecule with two symmetry operations.
  !
  !  \[ \mathbf{C}_{11,s=1} = \mathbf{I}, \qquad \mathbf{C}_{11,s=2} = \mathbf{H} \]
  !
  !  The operation \( s = 1 \) is the better one and is also the one used to accumulate
  !  \( \mathbf{K}_\mathrm{tot} \), so the solution is \( f = 3 \).
  !  The case where another operation is better is not covered.
  !
  subroutine test_one_mol_nsym2()
    real(RK)    :: W(W_XCOV_BASE - 1 + 1 + DD * 2), q(4), val
    integer(IK) :: perm(1)

    W = RZERO
    call place_cov(0_IK, 1_IK, 2_IK, 1_IK, 1_IK, 1_IK, C_I, W)
    call place_cov(0_IK, 1_IK, 2_IK, 1_IK, 1_IK, 2_IK, C_H, W)
    call run_one_kind(1_IK, 2_IK, W, MAX_AO, q, perm, val)

    call u%assert_almost_equal(val, 3.0_RK, 'val_best = 3 (best sym=I)', place=place)
    call u%assert_equal(perm(1), 1_IK, 'perm(1) = 1')
    call u%assert_almost_equal(ABS(q(1)), RONE, '|q0| = 1', place=place)
  end subroutine test_one_mol_nsym2

  !---------------------------------------------------------------------
  ! Properties of the starting points and the iteration
  !---------------------------------------------------------------------

  !| Geometry of the starting points.
  !
  !  The rotation angle \( \theta \) between two rotations is given by
  !
  !  \[ \cos\frac{\theta}{2} = \left| \mathbf{q}_1 \cdot \mathbf{q}_2 \right| \]
  !
  !  For the tetrahedral, octahedral and icosahedral groups, with
  !  \( \varphi = (1 + \sqrt{5}) / 2 \), this test checks that
  !
  !  - the elements are unit quaternions, and the first one is the identity,
  !  - the product of any two elements is also an element,
  !  - the angle to the nearest neighbor is the same for all the elements, with
  !    \( \cos(\theta/2) = 1/2,\, 1/\sqrt{2},\, \varphi/2 \)
  !    (\( \theta = 120^\circ, 90^\circ, 72^\circ \)),
  !  - no pseudo-random rotation is farther from its nearest element than the covering radius,
  !    \( \cos(\theta/2) = 1/\sqrt{2},\, (2 + \sqrt{2})/4,\, \varphi^2/(2\sqrt{2}) \)
  !    (\( \theta \approx 90^\circ, 62.8^\circ, 44.5^\circ \)).
  !
  subroutine test_start_points()
    real(RK), parameter     :: SQRT2 = SQRT(2.0_RK), PHI = (RONE + SQRT(5.0_RK)) / 2
    integer(IK), parameter  :: NUM(3) = [12_IK, 24_IK, 60_IK]
    real(RK), parameter     :: SPACING(3) = [0.5_RK, RONE / SQRT2, PHI / 2]
    real(RK), parameter     :: COVERING(3) = [RONE / SQRT2, (2 + SQRT2) / 4, PHI**2 / (2 * SQRT2)]
    character(*), parameter :: NAME(3) = ['tetrahedral', 'octahedral ', 'icosahedral']
    integer(IK), parameter  :: NSAMPLE = 10000_IK
    real(RK)                :: q(4, 60), r(4), d, d_near
    integer(IK)             :: g, n, i, j, seed
    integer(IK)             :: n_norm, n_open, n_space, n_far

    call u%assert_equal(so3_ao_num_starts(SO3_AO_START_SINGLE), 1_IK, 'single: number of points')
    q(:, 1) = so3_ao_start_quat(SO3_AO_START_SINGLE, 1_IK)
    call u%assert_almost_equal(q(1, 1), RONE, 'single: identity', place=place)

    do g = 1, 3
      n = so3_ao_num_starts(STARTS(g))
      call u%assert_equal(n, NUM(g), NAME(g)//': number of points')
      do i = 1, n
        q(:, i) = so3_ao_start_quat(STARTS(g), i)
      end do
      call u%assert_almost_equal(q(1, 1), RONE, NAME(g)//': the first is the identity', place=place)

      n_norm = 0; n_open = 0; n_space = 0; n_far = 0
      do i = 1, n
        if (ABS(SUM(q(:, i)**2) - RONE) > TOL) n_norm = n_norm + 1
        ! Closure under multiplication.
        do j = 1, n
          r = quat_mul(q(:, i), q(:, j))
          if (closeness(r, q(:, 1:n)) < RONE - TOL) n_open = n_open + 1
        end do
        ! Nearest neighbor, excluding the element itself.
        d_near = RZERO
        do j = 1, n
          d = ABS(DOT_PRODUCT(q(:, i), q(:, j)))
          if (j /= i) d_near = MAX(d_near, d)
        end do
        if (ABS(d_near - SPACING(g)) > TOL) n_space = n_space + 1
      end do
      seed = 1_IK
      do i = 1, NSAMPLE
        call random_quat(seed, r)
        if (closeness(r, q(:, 1:n)) < COVERING(g) - TOL) n_far = n_far + 1
      end do

      call u%assert_equal(n_norm, 0_IK, NAME(g)//': unit quaternions')
      call u%assert_equal(n_open, 0_IK, NAME(g)//': closed under multiplication')
      call u%assert_equal(n_space, 0_IK, NAME(g)//': evenly spaced')
      call u%assert_equal(n_far, 0_IK, NAME(g)//': within the covering radius')
    end do
  end subroutine test_start_points

  !| Monotonicity of the iteration.
  !
  !  Let \( (\mathbf{q}_1, \sigma_1) \) be the result of the first iteration from the identity
  !  rotation. The second iteration solves the LAP at \( \mathbf{q}_1 \) and then maximizes
  !  over \( \mathbf{q} \), hence
  !
  !  \[ f(\mathbf{q}_2, \sigma_2) \ge \max_{\sigma} f(\mathbf{q}_1, \sigma) \]
  !
  !  The right-hand side is evaluated over \( \sigma_1 \) and its pair exchanges.
  !  This test fails if the cost of the LAP is evaluated at a rotation other than
  !  \( \mathbf{q}_1 \), e.g. at its conjugate.
  !
  subroutine test_monotonicity()
    integer(IK), parameter :: n = 5_IK
    real(RK)    :: W(W_XCOV_BASE - 1 + n**2 * (1 + DD)), C(3, 3, n, n)
    real(RK)    :: q1(4), q2(4), val1, val2, val, val_swap
    integer(IK) :: perm1(n), perm2(n), t, i, j
    integer(IK) :: n_unattained, n_decrease

    n_unattained = 0
    n_decrease = 0
    do t = 1, NTRIAL
      call make_random_cov(n, t, C)
      call place_all(n, C, W)
      call run_one_kind(n, 1_IK, W, 1_IK, q1, perm1, val1, start=SO3_AO_START_SINGLE)
      call run_one_kind(n, 1_IK, W, 2_IK, q2, perm2, val2, start=SO3_AO_START_SINGLE)

      val = objective(n, q1, perm1, C)
      if (ABS(val1 - val) > TOL) n_unattained = n_unattained + 1

      ! Largest value at q1 among perm1 and its pair exchanges.
      val_swap = val
      do j = 2, n
        do i = 1, j - 1
          val_swap = MAX(val_swap, val &
                     + trace_rc(q1, C(:, :, i, perm1(j)) - C(:, :, i, perm1(i))) &
                     + trace_rc(q1, C(:, :, j, perm1(i)) - C(:, :, j, perm1(j))))
        end do
      end do
      if (val2 < val_swap - TOL) n_decrease = n_decrease + 1
    end do
    call u%assert_equal(n_unattained, 0_IK, 'val_best is attained by (q_best, perm_best)')
    call u%assert_equal(n_decrease, 0_IK, 'iteration 2 >= pair exchanges at q of iteration 1')
  end subroutine test_monotonicity

  !| Comparison of the sets of starting points for random covariance matrices.
  !
  subroutine test_starts_random()
    integer(IK), parameter :: n = 5_IK
    real(RK), allocatable  :: C(:, :, :, :, :)
    integer(IK) :: t
    allocate (C(3, 3, n, n, NTRIAL))
    do t = 1, NTRIAL
      call make_random_cov(n, t, C(:, :, :, :, t))
    end do
    call compare_starts(n, C)
  end subroutine test_starts_random

  !| Comparison of the sets of starting points for rotated and permuted molecules with noise.
  !
  subroutine test_starts_rotated()
    integer(IK), parameter :: n = 5_IK
    real(RK), allocatable  :: C(:, :, :, :, :)
    integer(IK) :: t
    allocate (C(3, 3, n, n, NTRIAL))
    do t = 1, NTRIAL
      call make_rotated_cov(n, t, C(:, :, :, :, t))
    end do
    call compare_starts(n, C)
  end subroutine test_starts_rotated

  !| Compare the sets of starting points with each other and with the global optimum.
  !
  !  Checks the following for each problem:
  !
  !  - the default is `SO3_AO_START_OCTAHEDRAL`,
  !  - the returned value is attained by the returned rotation and permutation,
  !  - a set is not worse than its subset. The identity is an element of every group, and the
  !    tetrahedral group is a subgroup of the other two,
  !  - the value does not exceed the global optimum.
  !
  !  AO is a local search, so reaching the global optimum is checked only statistically.
  !  The threshold of 95 % is an empirical value for five molecules.
  !
  subroutine compare_starts(n, C)
    integer(IK), intent(in) :: n
    !! Number of molecules.
    real(RK), intent(in)    :: C(3, 3, n, n, NTRIAL)
    !! Covariance matrices of the problems.
    real(RK)    :: W(W_XCOV_BASE - 1 + n**2 * (1 + DD)), K(10, n, n)
    real(RK)    :: q(4), val(0:3), val_def, val_opt
    integer(IK) :: perm(n), t, is, ia, ib
    integer(IK) :: n_default, n_unattained, n_worse, n_above, n_opt(0:3)

    n_default = 0; n_unattained = 0; n_worse = 0; n_above = 0; n_opt = 0
    do t = 1, NTRIAL
      call place_all(n, C(:, :, :, :, t), W)
      do ib = 1, n
        do ia = 1, n
          call build_K(C(:, :, ia, ib, t), K(:, ia, ib))
        end do
      end do
      perm = [(ia, ia=1, n)]
      val_opt = -RHUGE
      call enumerate_perm(1_IK, n, K, perm, val_opt)

      call run_one_kind(n, 1_IK, W, MAX_AO, q, perm, val_def)
      do is = 0, 3
        call run_one_kind(n, 1_IK, W, MAX_AO, q, perm, val(is), start=STARTS(is))
        if (ABS(val(is) - objective(n, q, perm, C(:, :, :, :, t))) > TOL) n_unattained = n_unattained + 1
        if (val(is) > val_opt + TOL) n_above = n_above + 1
        if (val(is) > val_opt - TOL) n_opt(is) = n_opt(is) + 1
      end do
      if (ABS(val(2) - val_def) > TOL) n_default = n_default + 1
      if (val(1) < val(0) - TOL .or. MIN(val(2), val(3)) < val(1) - TOL) n_worse = n_worse + 1
    end do

    print '(A,4(1X,I0),A,I0)', '# optimum reached (1, 12, 24, 60 starts):', n_opt, ' / ', NTRIAL
    call u%assert_equal(n_default, 0_IK, 'default is SO3_AO_START_OCTAHEDRAL')
    call u%assert_equal(n_unattained, 0_IK, 'val_best is attained by (q_best, perm_best)')
    call u%assert_equal(n_worse, 0_IK, 'not worse than the subset of starts')
    call u%assert_equal(n_above, 0_IK, 'not above the global optimum')
    call u%assert(n_opt(1) > n_opt(0), 'tetrahedral group reaches the optimum more often')
    call u%assert(100 * MIN(n_opt(2), n_opt(3)) >= 95 * NTRIAL, 'larger groups reach the optimum in 95% or more')
  end subroutine compare_starts

  !---------------------------------------------------------------------
  ! Helpers: calling so3_ao_run
  !---------------------------------------------------------------------

  !| Store a covariance matrix in the working array.
  !
  subroutine place_cov(koff, nmol, nsym, ia, ib, s, C, W)
    integer(IK), intent(in) :: koff
    !! 0-based offset of the kind in the cross-covariance block.
    integer(IK), intent(in) :: nmol
    !! Number of molecules of the kind.
    integer(IK), intent(in) :: nsym
    !! Number of symmetry operations of the kind.
    integer(IK), intent(in) :: ia
    !! Index of the molecule.
    integer(IK), intent(in) :: ib
    !! Index of the position.
    integer(IK), intent(in) :: s
    !! Index of the symmetry operation.
    real(RK), intent(in)    :: C(3, 3)
    !! Covariance matrix.
    real(RK), intent(inout) :: W(*)
    !! Working array.
    integer(IK)             :: cb, cl, a
    cb = 1_IK + DD * nsym
    cl = nmol * cb
    ! The first element of each molecule-position block is the autocorrelation, hence "+ 1".
    a = W_XCOV_BASE + koff + (ib - 1) * cl + (ia - 1) * cb + (s - 1) * DD + 1
    W(a:a + DD - 1) = RESHAPE(C, [DD])
  end subroutine place_cov

  !| Store all the covariance matrices of a problem with one kind and without symmetry.
  !
  subroutine place_all(n, C, W)
    integer(IK), intent(in) :: n
    !! Number of molecules.
    real(RK), intent(in)    :: C(3, 3, n, n)
    !! Covariance matrices, `C(:, :, molecule, position)`.
    real(RK), intent(out)   :: W(W_XCOV_BASE - 1 + n**2 * (1 + DD))
    !! Working array.
    integer(IK)             :: ia, ib
    W = RZERO
    do ib = 1, n
      do ia = 1, n
        call place_cov(0_IK, n, 1_IK, ia, ib, 1_IK, C(:, :, ia, ib), W)
      end do
    end do
  end subroutine place_all

  !| Call `so3_ao_run` for a problem with one kind.
  !
  subroutine run_one_kind(nmol, nsym, W, max_iter, q, perm, val, start)
    integer(IK), intent(in)  :: nmol
    !! Number of molecules.
    integer(IK), intent(in)  :: nsym
    !! Number of symmetry operations.
    real(RK), intent(in)     :: W(*)
    !! Working array that stores the covariance matrices.
    integer(IK), intent(in)  :: max_iter
    !! Maximum number of AO iterations.
    real(RK), intent(out)    :: q(4)
    !! Best quaternion.
    integer(IK), intent(out) :: perm(nmol)
    !! Best permutation.
    real(RK), intent(out)    :: val
    !! Best value.
    integer(IK), intent(in), optional :: start
    !! Set of starting points. If absent, the default of `so3_ao_run` is used.
    real(RK)                 :: Wr(so3_ao_memsize_r(nmol))
    integer(IK)              :: Wi(so3_ao_memsize_i(nmol, nmol)), cb
    Wr = RZERO; Wi = 0_IK
    cb = 1_IK + DD * nsym
    call so3_ao_run(1_IK, nmol, [0_IK], [nmol], [nsym], [cb], [nmol * cb], W(W_XCOV_BASE), &
                    max_iter, q, perm, val, nmol, Wr, Wi, start)
  end subroutine run_one_kind

  !---------------------------------------------------------------------
  ! Helpers: reference values
  !---------------------------------------------------------------------

  !| Objective function \( \sum_i \mathrm{tr}[ \mathbf{R}(\mathbf{q}) \mathbf{C}_{i,\sigma(i)} ] \).
  !
  pure function objective(n, q, perm, C) result(res)
    integer(IK), intent(in) :: n
    !! Number of molecules.
    real(RK), intent(in)    :: q(4)
    !! Unit quaternion, scalar first.
    integer(IK), intent(in) :: perm(n)
    !! Permutation \( \sigma \).
    real(RK), intent(in)    :: C(3, 3, n, n)
    !! Covariance matrices, `C(:, :, molecule, position)`.
    real(RK)                :: res
    !! Value of the objective function.
    integer(IK)             :: i
    res = RZERO
    do i = 1, n
      res = res + trace_rc(q, C(:, :, i, perm(i)))
    end do
  end function objective

  !| Evaluate \( \mathrm{tr}[ \mathbf{R}(\mathbf{q}) \mathbf{C} ] \) without using `build_K`.
  !
  pure function trace_rc(q, C) result(res)
    real(RK), intent(in) :: q(4)
    !! Unit quaternion, scalar first.
    real(RK), intent(in) :: C(3, 3)
    !! Covariance matrix.
    real(RK)             :: res
    !! Value of the trace.
    res = SUM(rotation_matrix(q) * TRANSPOSE(C))
  end function trace_rc

  !| Global optimum of a problem with one kind and without symmetry.
  !
  !  Enumerates all the permutations recursively and takes the maximum of
  !  \( \lambda_{\max}\left( \sum_i \mathbf{K}(\mathbf{C}_{i,\sigma(i)}) \right) \).
  !
  pure recursive subroutine enumerate_perm(l, n, K, perm, val_opt)
    integer(IK), intent(in)    :: l
    !! Depth of the recursion; `perm(1:l-1)` is fixed. Must be 1 in the first call.
    integer(IK), intent(in)    :: n
    !! Number of molecules.
    real(RK), intent(in)       :: K(10, n, n)
    !! Packed \( \mathbf{K} \) matrices, `K(:, molecule, position)`.
    integer(IK), intent(inout) :: perm(n)
    !! Permutation; restored on exit.
    real(RK), intent(inout)    :: val_opt
    !! Largest value found. Must be initialized by the caller.
    real(RK)                   :: K_tot(10), lam(4), V(4, 4), We(40)
    integer(IK)                :: i, tmp
    if (l > n) then
      K_tot = RZERO
      do i = 1, n
        K_tot = K_tot + K(:, i, perm(i))
      end do
      call eigh4(K_tot, lam, V, We)
      val_opt = MAX(val_opt, lam(4))
      return
    end if
    do i = l, n
      tmp = perm(l); perm(l) = perm(i); perm(i) = tmp
      call enumerate_perm(l + 1_IK, n, K, perm, val_opt)
      tmp = perm(l); perm(l) = perm(i); perm(i) = tmp
    end do
  end subroutine enumerate_perm

  !---------------------------------------------------------------------
  ! Helpers: quaternions
  !---------------------------------------------------------------------

  !| Rotation matrix \( \mathbf{R}(\mathbf{q}) \) of a unit quaternion.
  !
  pure function rotation_matrix(q) result(R)
    real(RK), intent(in) :: q(4)
    !! Unit quaternion, scalar first.
    real(RK)             :: R(3, 3)
    !! Rotation matrix.
    R(:, 1) = [RONE - 2 * (q(3)**2 + q(4)**2), 2 * (q(2) * q(3) + q(1) * q(4)), 2 * (q(2) * q(4) - q(1) * q(3))]
    R(:, 2) = [2 * (q(2) * q(3) - q(1) * q(4)), RONE - 2 * (q(2)**2 + q(4)**2), 2 * (q(3) * q(4) + q(1) * q(2))]
    R(:, 3) = [2 * (q(2) * q(4) + q(1) * q(3)), 2 * (q(3) * q(4) - q(1) * q(2)), RONE - 2 * (q(2)**2 + q(3)**2)]
  end function rotation_matrix

  !| Product of two quaternions, \( \mathbf{a} \mathbf{b} \).
  !
  pure function quat_mul(a, b) result(res)
    real(RK), intent(in) :: a(4)
    !! Left factor, scalar first.
    real(RK), intent(in) :: b(4)
    !! Right factor, scalar first.
    real(RK)             :: res(4)
    !! Product.
    res(1) = a(1) * b(1) - a(2) * b(2) - a(3) * b(3) - a(4) * b(4)
    res(2) = a(1) * b(2) + a(2) * b(1) + a(3) * b(4) - a(4) * b(3)
    res(3) = a(1) * b(3) - a(2) * b(4) + a(3) * b(1) + a(4) * b(2)
    res(4) = a(1) * b(4) + a(2) * b(3) - a(3) * b(2) + a(4) * b(1)
  end function quat_mul

  !| Closeness to the nearest rotation, \( \max_i | \mathbf{r} \cdot \mathbf{q}_i | \).
  !
  !  The absolute value identifies \( \mathbf{q} \) with \( -\mathbf{q} \), which represent the
  !  same rotation. The result is 1 if and only if \( \mathbf{r} \) is one of the rotations.
  !
  pure function closeness(r, q) result(res)
    real(RK), intent(in) :: r(4)
    !! Unit quaternion.
    real(RK), intent(in) :: q(:, :)
    !! Set of unit quaternions, `q(4, *)`.
    real(RK)             :: res
    !! Cosine of half the angle to the nearest rotation.
    res = MAXVAL(ABS(MATMUL(r, q)))
  end function closeness

  !---------------------------------------------------------------------
  ! Helpers: reproducible pseudo-random problems
  !---------------------------------------------------------------------

  !| Random covariance matrices with independent elements in \( [-1, 1] \).
  !
  !  These have no underlying molecular structure.
  !
  subroutine make_random_cov(n, seed, C)
    integer(IK), intent(in) :: n
    !! Number of molecules.
    integer(IK), intent(in) :: seed
    !! Index of the problem.
    real(RK), intent(out)   :: C(3, 3, n, n)
    !! Covariance matrices, `C(:, :, molecule, position)`.
    integer(IK)             :: i, j, ia, ib
    do ib = 1, n
      do ia = 1, n
        do j = 1, 3
          do i = 1, 3
            C(i, j, ia, ib) = SIN(REAL(MOD(37 * (i + 3 * (j - 1) + 9 * (ia - 1) + 9 * n * (ib - 1)) &
                                           + 101 * seed, 1009), RK)**2)
          end do
        end do
      end do
    end do
  end subroutine make_random_cov

  !| Covariance matrices of rotated and permuted molecules with noise.
  !
  !  Four-atom molecules \( \mathbf{X}_i \in \mathbb{R}^{3 \times 4} \) are placed at random, and
  !  the target coordinates are generated with a random rotation \( \mathbf{R}_0 \), a cyclic
  !  permutation \( \pi \) and uniform noise \( \mathbf{E}_i \) as
  !
  !  \[ \mathbf{Y}_{\pi(i)} = \mathbf{R}_0 \mathbf{X}_i + \mathbf{E}_i, \qquad
  !     \mathbf{C}_{ij} = \mathbf{Y}_j \mathbf{X}_i^\top \]
  !
  subroutine make_rotated_cov(n, seed, C)
    integer(IK), intent(in) :: n
    !! Number of molecules.
    integer(IK), intent(in) :: seed
    !! Index of the problem.
    real(RK), intent(out)   :: C(3, 3, n, n)
    !! Covariance matrices, `C(:, :, molecule, position)`.
    integer(IK), parameter  :: NATOM = 4_IK
    real(RK)                :: X(3, NATOM, n), Y(3, NATOM, n), R0(3, 3), q(4), center(3)
    integer(IK)             :: state, i, j, a, b
    state = 1000_IK + seed
    call random_quat(state, q)
    R0 = rotation_matrix(q)
    do i = 1, n
      do a = 1, 3
        center(a) = 3 * uniform(state)
      end do
      do b = 1, NATOM
        do a = 1, 3
          X(a, b, i) = center(a) + uniform(state)
        end do
      end do
    end do
    do i = 1, n
      j = MOD(i, n) + 1
      Y(:, :, j) = MATMUL(R0, X(:, :, i))
      do b = 1, NATOM
        do a = 1, 3
          Y(a, b, j) = Y(a, b, j) + 0.6_RK * uniform(state)
        end do
      end do
    end do
    do j = 1, n
      do i = 1, n
        C(:, :, i, j) = MATMUL(Y(:, :, j), TRANSPOSE(X(:, :, i)))
      end do
    end do
  end subroutine make_rotated_cov

  !| Uniformly distributed random rotation.
  !
  !  A point distributed uniformly in the four-dimensional unit ball is obtained by rejection
  !  and projected onto the unit sphere \( S^3 \).
  !
  subroutine random_quat(state, q)
    integer(IK), intent(inout) :: state
    !! State of the generator.
    real(RK), intent(out)      :: q(4)
    !! Unit quaternion.
    real(RK)                   :: r2
    integer(IK)                :: i
    do
      do i = 1, 4
        q(i) = 2 * uniform(state)
      end do
      r2 = SUM(q**2)
      if (r2 > 0.01_RK .and. r2 <= RONE) exit
    end do
    q = q / SQRT(r2)
  end subroutine random_quat

  !| Pseudo-random number distributed uniformly in \( (-1/2, 1/2) \).
  !
  !  Uses the Lehmer generator \( x \leftarrow 16807\, x \bmod (2^{31} - 1) \), so that the
  !  problems do not depend on the compiler.
  !
  function uniform(state) result(res)
    integer(IK), intent(inout) :: state
    !! State of the generator, a positive integer.
    real(RK)                   :: res
    !! Pseudo-random number.
    integer, parameter         :: LK = SELECTED_INT_KIND(18)
    integer(LK), parameter     :: M = 2147483647_LK
    state = INT(MOD(16807_LK * INT(state, LK), M), IK)
    res = REAL(state, RK) / REAL(M, RK) - 0.5_RK
  end function uniform

end program test_so3_ao
