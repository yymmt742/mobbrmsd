!| Real-system test for dfs_so3_joint: larger nmol + timing.
!
!  Protocol:
!    nmol=6,7,8   : assert joint == brute-force (3-5 random trials each)
!    nmol=10,15   : assert joint result is self-consistent (run twice, same W)
!    Reports wall-clock time per trial for each nmol.
program test_bb_list_so3_joint_large
  use mod_params, only: IK, RK, RZERO, RHUGE
  use mod_dimspec_functions, only: D
  use mod_bb_list_so3
  use mod_unittest
  implicit none
  type(unittest) :: u
#ifdef USE_REAL32
  integer, parameter :: place = 3
#else
  integer, parameter :: place = 6
#endif

#ifndef USE_DIM3
  call u%init('bb_list_so3_joint_large: skip (not D=3)')
  call u%finish_and_terminate()
#else

  call u%init('bb_list_so3_joint_large: nmol=6,7,8 vs brute-force')
  call test_bf_range(6_IK, 5_IK)
  call test_bf_range(7_IK, 4_IK)
  call test_bf_range(8_IK, 3_IK)

  call u%init('bb_list_so3_joint_large: nmol=10,15 self-consistency + timing')
  call test_self_consistent(10_IK, 3_IK)
  call test_self_consistent(15_IK, 3_IK)

  call u%finish_and_terminate()

contains

  subroutine random_coords(nmol, X, Y)
    integer(IK), intent(in) :: nmol
    real(RK), intent(out)   :: X(*), Y(*)
    call random_number(X(1:3*nmol))
    call random_number(Y(1:3*nmol))
    X(1:3*nmol) = X(1:3*nmol) * 4.0_RK - 2.0_RK
    Y(1:3*nmol) = Y(1:3*nmol) * 4.0_RK - 2.0_RK
  end subroutine random_coords

  subroutine brute_force_max(nmol, X, Y, best_lam, best_perm)
    use mod_constrained_rotation, only: build_K, eigh4
    integer(IK), intent(in)  :: nmol
    real(RK),    intent(in)  :: X(*), Y(*)
    real(RK),    intent(out) :: best_lam
    integer(IK), intent(out) :: best_perm(nmol)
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

  subroutine test_bf_range(nmol, n_trials)
    integer(IK), intent(in) :: nmol, n_trials
    type(bb_list_so3)         :: b
    type(bb_list_so3_mol_spec) :: spec(1)
    real(RK),    allocatable  :: W(:), X(:), Y(:)
    integer(IK), allocatable  :: S(:)
    integer(IK) :: natm_total, i_trial
    integer(IK) :: bf_perm(nmol)
    real(RK)    :: joint_ub, bf_ub
    real(RK)    :: t0, t1, t_joint, t_bf
    character(len=80) :: msg

    spec(1)%nmol = nmol; spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call bb_list_so3_init(b, 1_IK, spec)
    natm_total = D * bb_list_so3_total_natm(b%q)
    allocate(W(bb_list_so3_memsize(b%q)), S(bb_list_so3_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))

    write(*, '(a,i0,a,i0,a)') '--- nmol=', nmol, '  (brute-force, ', n_trials, ' trials) ---'
    do i_trial = 1, n_trials
      call random_coords(nmol, X, Y)

      call cpu_time(t0)
      call bb_list_so3_setup(b%q, W, S, X, Y)
      call bb_list_so3_run_joint(b%q, W, S)
      call cpu_time(t1)
      t_joint = t1 - t0
      joint_ub = -W(bb_list_so3_INDEX_UPPERBOUND)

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
    call bb_list_so3_destroy(b)
  end subroutine test_bf_range

  subroutine test_self_consistent(nmol, n_trials)
    integer(IK), intent(in) :: nmol, n_trials
    type(bb_list_so3)         :: b
    type(bb_list_so3_mol_spec) :: spec(1)
    real(RK),    allocatable  :: W1(:), W2(:), X(:), Y(:)
    integer(IK), allocatable  :: S1(:), S2(:)
    integer(IK) :: natm_total, i_trial
    real(RK)    :: ub1, ub2
    real(RK)    :: t0, t1, t_joint
    character(len=80) :: msg

    spec(1)%nmol = nmol; spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call bb_list_so3_init(b, 1_IK, spec)
    natm_total = D * bb_list_so3_total_natm(b%q)
    allocate(W1(bb_list_so3_memsize(b%q)), W2(bb_list_so3_memsize(b%q)))
    allocate(S1(bb_list_so3_statsize(b%q)), S2(bb_list_so3_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))

    write(*, '(a,i0,a,i0,a)') '--- nmol=', nmol, '  (self-consistency, ', n_trials, ' trials) ---'
    do i_trial = 1, n_trials
      call random_coords(nmol, X, Y)

      call cpu_time(t0)
      call bb_list_so3_setup(b%q, W1, S1, X, Y)
      call bb_list_so3_run_joint(b%q, W1, S1)
      call cpu_time(t1)
      t_joint = t1 - t0
      ub1 = -W1(bb_list_so3_INDEX_UPPERBOUND)

      call bb_list_so3_setup(b%q, W2, S2, X, Y)
      call bb_list_so3_run_joint(b%q, W2, S2)
      ub2 = -W2(bb_list_so3_INDEX_UPPERBOUND)

      write(msg, '(a,i0,a,i0)') 'self-consistent nmol=', nmol, ' trial=', i_trial
      call u%assert_almost_equal(ub1, ub2, trim(msg), place=place)
      write(*, '(a,i0,a,f8.4,a,es12.5)') &
        '  trial=', i_trial, '  t_joint=', t_joint, 's  val=', ub1
    end do

    deallocate(W1, W2, S1, S2, X, Y)
    call bb_list_so3_destroy(b)
  end subroutine test_self_consistent

#endif
end program test_bb_list_so3_joint_large
