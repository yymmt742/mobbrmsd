!| Tests and timing of `so3_bb_run_joint` for larger systems.
!
!  The molecules have one atom, and the coordinates are random.
!
!  1. For 6, 7 and 8 molecules, the best value agrees with the enumeration of all the permutations.
!  2. For 10 and 15 molecules, for which the enumeration is not practical, two runs for the same
!     coordinates give the same best value. This checks the reproducibility but not the optimality.
!
!  The CPU time of each trial is printed. The tests are skipped unless `USE_DIM3` is defined.
!
!@note
!    This program cannot be compiled at present. `brute_force_max` uses `build_K` and `eigh4` with the
!    old interfaces, i.e. `K(4,4)` and no working memory.
!@endnote
!
program test_so3_bb_joint_large
  use mod_params, only: IK, RK, RZERO, RHUGE
  use mod_dimspec_functions, only: D
  use mod_so3_bb
  use mod_unittest
  implicit none
  type(unittest) :: u
  !! Test manager.
#ifdef USE_REAL32
  integer, parameter :: place = 3
  !! Number of the decimal places to be compared.
#else
  integer, parameter :: place = 6
  !! Number of the decimal places to be compared.
#endif

#ifndef USE_DIM3
  call u%init('so3_bb_joint_large: skip (not D=3)')
  call u%finish_and_terminate()
#else

  call u%init('so3_bb_joint_large: nmol=6,7,8 vs brute-force')
  call test_bf_range(6_IK, 5_IK)
  call test_bf_range(7_IK, 4_IK)
  call test_bf_range(8_IK, 3_IK)

  call u%init('so3_bb_joint_large: nmol=10,15 self-consistency + timing')
  call test_self_consistent(10_IK, 3_IK)
  call test_self_consistent(15_IK, 3_IK)

  call u%finish_and_terminate()

contains

  !| Random coordinates, uniformly distributed between -2 and 2.
  subroutine random_coords(nmol, X, Y)
    integer(IK), intent(in) :: nmol
    !! Number of the molecules.
    real(RK), intent(out) :: X(*)
    !! Reference coordinates.
    real(RK), intent(out) :: Y(*)
    !! Target coordinates.
    call random_number(X(1:3*nmol))
    call random_number(Y(1:3*nmol))
    X(1:3*nmol) = X(1:3*nmol) * 4.0_RK - 2.0_RK
    Y(1:3*nmol) = Y(1:3*nmol) * 4.0_RK - 2.0_RK
  end subroutine random_coords

  !| Maximum of \( f \) over all the permutations, by enumeration.
  !
  !  For each permutation, \( f \) is the largest eigenvalue of \( K \) made from
  !
  !  \[ C_\sigma = \sum_i ( \mathbf{x}_i - \bar{\mathbf{x}} )
  !     ( \mathbf{y}_{\sigma(i)} - \bar{\mathbf{y}} )^\top \]
  !
  !  This is the transpose of the matrix in `mod_so3_bb`, which does not change the eigenvalues.
  subroutine brute_force_max(nmol, X, Y, best_lam, best_perm)
    use mod_constrained_rotation, only: build_K, eigh4
    integer(IK), intent(in) :: nmol
    !! Number of the molecules.
    real(RK),    intent(in) :: X(*)
    !! Reference coordinates.
    real(RK),    intent(in) :: Y(*)
    !! Target coordinates.
    real(RK),    intent(out) :: best_lam
    !! Maximum of \( \lambda_\mathrm{max} \).
    integer(IK), intent(out) :: best_perm(nmol)
    !! Best permutation.
    integer(IK) :: perm(nmol), i, tmp, ii, jj, j
    real(RK)    :: CX(3), CY(3), Kmat(4,4), lam(4), V(4,4), Cmat(3,3)
    real(RK)    :: xi(3), yj(3)
    integer(IK) :: a, b
    CX = 0.0_RK; CY = 0.0_RK
    do i = 1, nmol
      CX = CX + X(3*i-2:3*i); CY = CY + Y(3*i-2:3*i)
    end do
    CX = CX / real(nmol, RK); CY = CY / real(nmol, RK)
    best_lam = -RHUGE
    do i = 1, nmol; perm(i) = i; end do
    do
      Cmat = 0.0_RK
      do i = 1, nmol
        j = perm(i); xi = X(3*i-2:3*i) - CX; yj = Y(3*j-2:3*j) - CY
        do b = 1, 3; do a = 1, 3
          Cmat(a, b) = Cmat(a, b) + xi(a) * yj(b)
        end do; end do
      end do
      call build_K(Cmat, Kmat); call eigh4(Kmat, lam, V)
      if (lam(4) > best_lam) then
        best_lam = lam(4); best_perm = perm
      end if
      ii = nmol - 1
      do while (ii >= 1)
        if (perm(ii) < perm(ii+1)) exit; ii = ii - 1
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
  end subroutine brute_force_max

  !| Comparison with the enumeration, with the CPU times of both.
  subroutine test_bf_range(nmol, n_trials)
    integer(IK), intent(in) :: nmol
    !! Number of the molecules.
    integer(IK), intent(in) :: n_trials
    !! Number of the trials.
    type(so3_bb)         :: b
    type(so3_bb_mol_spec) :: spec(1)
    real(RK),    allocatable  :: W(:), X(:), Y(:)
    integer(IK), allocatable  :: S(:)
    integer(IK) :: natm_total, i_trial
    integer(IK) :: bf_perm(nmol)
    real(RK)    :: joint_ub, bf_ub
    real(RK)    :: t0, t1, t_joint, t_bf
    character(len=80) :: msg

    spec(1)%nmol = nmol; spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b, 1_IK, spec)
    natm_total = D * so3_bb_total_natm(b%q)
    allocate(W(so3_bb_memsize(b%q)), S(so3_bb_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))

    write(*, '(a,i0,a,i0,a)') '--- nmol=', nmol, '  (brute-force, ', n_trials, ' trials) ---'
    do i_trial = 1, n_trials
      call random_coords(nmol, X, Y)

      call cpu_time(t0)
      call so3_bb_setup(b%q, W, S, X, Y)
      call so3_bb_run_joint(b%q, W, S)
      call cpu_time(t1)
      t_joint = t1 - t0
      joint_ub = -W(so3_bb_INDEX_UPPERBOUND)

      call cpu_time(t0)
      call brute_force_max(nmol, X, Y, bf_ub, bf_perm)
      call cpu_time(t1)
      t_bf = t1 - t0

      write(msg, '(a,i0,a,i0)') 'joint==bf nmol=', nmol, ' trial=', i_trial
      call u%assert_almost_equal(bf_ub, joint_ub, trim(msg), place=place)
      write(*, '(a,i0,a,f8.4,a,a,f8.4,a,a,es12.5,a,es12.5)') &
        '  trial=', i_trial, &
        '  t_joint=', t_joint, 's', &
        '  t_bf=', t_bf, 's', &
        '  joint=', joint_ub, &
        '  bf=', bf_ub
    end do

    deallocate(W, S, X, Y)
    call so3_bb_destroy(b)
  end subroutine test_bf_range

  !| Comparison of two runs for the same coordinates, with the CPU time of the first one.
  subroutine test_self_consistent(nmol, n_trials)
    integer(IK), intent(in) :: nmol
    !! Number of the molecules.
    integer(IK), intent(in) :: n_trials
    !! Number of the trials.
    type(so3_bb)         :: b
    type(so3_bb_mol_spec) :: spec(1)
    real(RK),    allocatable  :: W1(:), W2(:), X(:), Y(:)
    integer(IK), allocatable  :: S1(:), S2(:)
    integer(IK) :: natm_total, i_trial
    real(RK)    :: ub1, ub2
    real(RK)    :: t0, t1, t_joint
    character(len=80) :: msg

    spec(1)%nmol = nmol; spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b, 1_IK, spec)
    natm_total = D * so3_bb_total_natm(b%q)
    allocate(W1(so3_bb_memsize(b%q)), W2(so3_bb_memsize(b%q)))
    allocate(S1(so3_bb_statsize(b%q)), S2(so3_bb_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))

    write(*, '(a,i0,a,i0,a)') '--- nmol=', nmol, '  (self-consistency, ', n_trials, ' trials) ---'
    do i_trial = 1, n_trials
      call random_coords(nmol, X, Y)

      call cpu_time(t0)
      call so3_bb_setup(b%q, W1, S1, X, Y)
      call so3_bb_run_joint(b%q, W1, S1)
      call cpu_time(t1)
      t_joint = t1 - t0
      ub1 = -W1(so3_bb_INDEX_UPPERBOUND)

      call so3_bb_setup(b%q, W2, S2, X, Y)
      call so3_bb_run_joint(b%q, W2, S2)
      ub2 = -W2(so3_bb_INDEX_UPPERBOUND)

      write(msg, '(a,i0,a,i0)') 'self-consistent nmol=', nmol, ' trial=', i_trial
      call u%assert_almost_equal(ub1, ub2, trim(msg), place=place)
      write(*, '(a,i0,a,f8.4,a,es12.5)') &
        '  trial=', i_trial, '  t_joint=', t_joint, 's  val=', ub1
    end do

    deallocate(W1, W2, S1, S2, X, Y)
    call so3_bb_destroy(b)
  end subroutine test_self_consistent

#endif
end program test_so3_bb_joint_large
