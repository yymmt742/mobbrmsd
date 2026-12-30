!| Unit tests for `so3_bb_run_joint`.
!
!  The molecules have one atom, and the coordinates are random.
!
!  1. For one molecule, the best value agrees with the enumeration and the permutation is 1.
!  2. For two molecules, the best value agrees with `so3_bb_run` and the enumeration. Since both drivers
!     call the same procedure with the same parameters, the former checks only the reproducibility.
!  3. For three to five molecules, the best value agrees with the enumeration.
!
!  The tests are skipped unless `USE_DIM3` is defined.
!
program test_so3_bb_joint_3ddp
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
  integer, parameter :: place = 7
  !! Number of the decimal places to be compared.
#endif

#ifndef USE_DIM3
  call u%init('so3_bb_joint: skip (not D=3)')
  call u%finish_and_terminate()
#else

  call u%init('so3_bb_joint: nmol=1 exact in root')
  call test_nmol1_exact()

  call u%init('so3_bb_joint: nmol=2 matches standard B&B')
  call test_nmol2_matches()

  call u%init('so3_bb_joint: correctness vs brute-force (nmol=3,4,5)')
  call test_correctness_vs_brute_force()

  call u%finish_and_terminate()

contains

  !---------------------------------------------------------------------
  ! Helpers
  !---------------------------------------------------------------------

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
  subroutine brute_force_max(nmol, X, Y, best_lam)
    use mod_constrained_rotation, only: build_K, eigh4
    integer(IK), intent(in) :: nmol
    !! Number of the molecules.
    real(RK),    intent(in) :: X(*)
    !! Reference coordinates.
    real(RK),    intent(in) :: Y(*)
    !! Target coordinates.
    real(RK),    intent(out) :: best_lam
    !! Maximum of \( \lambda_\mathrm{max} \).
    integer(IK) :: perm(nmol), i, tmp, ii, jj
    real(RK)    :: CX(3), CY(3), Kmat(10), lam(4), V(4,4), Cmat(3,3)
    real(RK)    :: xi(3), yj(3), W_e4(40)
    integer(IK) :: j, a, b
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
      call build_K(Cmat, Kmat); call eigh4(Kmat, lam, V, W_e4)
      if (lam(4) > best_lam) best_lam = lam(4)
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

  !---------------------------------------------------------------------
  ! Tests
  !---------------------------------------------------------------------

  !| One molecule.
  !
  !  The centroid is the molecule itself, so the centered coordinates and the best value are zero.
  subroutine test_nmol1_exact()
    use mod_constrained_rotation, only: build_K, eigh4
    type(so3_bb)        :: b
    type(so3_bb_mol_spec) :: spec(1)
    real(RK), allocatable    :: W(:), X(:), Y(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: natm_total, i_trial
    real(RK)    :: joint_ub, bf_ub
    character(len=64) :: msg

    spec(1)%nmol = 1_IK; spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b, 1_IK, spec)
    natm_total = D * so3_bb_total_natm(b%q)
    allocate(W(so3_bb_memsize(b%q)), S(so3_bb_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))

    do i_trial = 1, 5
      call random_coords(1_IK, X, Y)
      call so3_bb_setup(b%q, W, S, X, Y)
      call so3_bb_run_joint(b%q, W, S)
      joint_ub = -W(so3_bb_INDEX_UPPERBOUND)
      call brute_force_max(1_IK, X, Y, bf_ub)
      write(msg, '(a,i0)') 'joint nmol=1 trial=', i_trial
      call u%assert_almost_equal(bf_ub, joint_ub, trim(msg), place=place)
      call u%assert_equal(1_IK, S(1), 'S(1)=1 for nmol=1')
    end do

    deallocate(W, S, X, Y)
    call so3_bb_destroy(b)
  end subroutine test_nmol1_exact

  !| Two molecules, with 10 sets of random coordinates.
  subroutine test_nmol2_matches()
    type(so3_bb)        :: b
    type(so3_bb_mol_spec) :: spec(1)
    real(RK), allocatable    :: W(:), W2(:), X(:), Y(:)
    integer(IK), allocatable :: S(:), S2(:)
    integer(IK) :: natm_total, i_trial
    real(RK)    :: ub_joint, ub_std, bf_ub
    character(len=64) :: msg

    spec(1)%nmol = 2_IK; spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b, 1_IK, spec)
    natm_total = D * so3_bb_total_natm(b%q)
    allocate(W(so3_bb_memsize(b%q)), W2(so3_bb_memsize(b%q)))
    allocate(S(so3_bb_statsize(b%q)), S2(so3_bb_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))

    do i_trial = 1, 10
      call random_coords(2_IK, X, Y)

      call so3_bb_setup(b%q, W, S, X, Y)
      call so3_bb_run(b%q, W, S)
      ub_std = -W(so3_bb_INDEX_UPPERBOUND)

      call so3_bb_setup(b%q, W2, S2, X, Y)
      call so3_bb_run_joint(b%q, W2, S2)
      ub_joint = -W2(so3_bb_INDEX_UPPERBOUND)

      call brute_force_max(2_IK, X, Y, bf_ub)

      write(msg, '(a,i0)') 'joint==std nmol=2 trial=', i_trial
      call u%assert_almost_equal(ub_std, ub_joint, trim(msg), place=place)
      write(msg, '(a,i0)') 'joint==bf nmol=2 trial=', i_trial
      call u%assert_almost_equal(bf_ub, ub_joint, trim(msg), place=place)
    end do

    deallocate(W, W2, S, S2, X, Y)
    call so3_bb_destroy(b)
  end subroutine test_nmol2_matches

  !| Three to five molecules.
  subroutine test_correctness_vs_brute_force()
    integer(IK) :: nmol
    do nmol = 3_IK, 5_IK
      call test_one_size(nmol)
    end do
  end subroutine test_correctness_vs_brute_force

  !| Comparison with `brute_force_max` for 15 sets of random coordinates.
  subroutine test_one_size(nmol)
    integer(IK), intent(in) :: nmol
    !! Number of the molecules.
    type(so3_bb)        :: b
    type(so3_bb_mol_spec) :: spec(1)
    real(RK), allocatable    :: W(:), X(:), Y(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: natm_total, i_trial, n_trials
    real(RK)    :: joint_ub, bf_ub
    character(len=64) :: msg

    spec(1)%nmol = nmol; spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b, 1_IK, spec)
    natm_total = D * so3_bb_total_natm(b%q)
    allocate(W(so3_bb_memsize(b%q)), S(so3_bb_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))

    n_trials = 15
    do i_trial = 1, n_trials
      call random_coords(nmol, X, Y)
      call so3_bb_setup(b%q, W, S, X, Y)
      call so3_bb_run_joint(b%q, W, S)
      joint_ub = -W(so3_bb_INDEX_UPPERBOUND)
      call brute_force_max(nmol, X, Y, bf_ub)
      write(msg, '(a,i0,a,i0)') 'joint==bf nmol=', nmol, ' trial=', i_trial
      call u%assert_almost_equal(bf_ub, joint_ub, trim(msg), place=place)
    end do

    deallocate(W, S, X, Y)
    call so3_bb_destroy(b)
  end subroutine test_one_size

#endif
end program test_so3_bb_joint_3ddp
