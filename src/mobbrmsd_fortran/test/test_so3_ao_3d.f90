!| Unit tests for mod_so3_ao: so3_ao_run
!
!  Test 1: 1-kind, 1-molecule, nsym=1
!    C[1,1] = I_3x3 → K = diag(3,-1,-1,-1) → val_best = 3, q = [1,0,0,0], perm = [1]
!
!  Test 2: 1-kind, 2-molecule, nsym=1
!    C[1,1]=C[2,2]=I, C[1,2]=C[2,1]=diag(0.5,0,0)
!    → optimal perm=[1,2] with val_best=6, q=[1,0,0,0]
!
!  Test 3: 1-kind, 2-molecule, nsym=1, swapped optimal
!    C[1,2]=C[2,1]=I, C[1,1]=C[2,2]=diag(0.5,0,0)
!    → optimal perm=[2,1] with val_best=6
program test_so3_ao
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_dimspec_functions, only: DD
  use mod_so3_ao, only: so3_ao_run
  use mod_unittest
  implicit none

  type(unittest) :: u
#ifdef USE_REAL32
  integer, parameter :: place = 3
#else
  integer, parameter :: place = 7
#endif
  real(RK), parameter :: TOL = 1.0E-6_RK

  call u%init('so3_ao_run: 1-kind 1-mol nsym=1 (C=I)')
  call test_one_mol()

  call u%init('so3_ao_run: 1-kind 2-mol nsym=1 identity-optimal')
  call test_two_mol_identity()

  call u%init('so3_ao_run: 1-kind 2-mol nsym=1 swap-optimal')
  call test_two_mol_swap()

  call u%finish_and_terminate()

contains

  ! Build W for 1-kind, nmol molecules, nsym=1 and place covariance blocks.
  ! W layout: W(1) = dummy, then xcov blocks starting at W_XCOV_BASE=2.
  ! cb = 1 + DD*nsym = 1 + 9 = 10, cl = nmol * cb
  ! addr(ia,ib,s=1) = woff + cl*(ib-1) + cb*(ia-1) + DD*(s-1) + 1
  !   where woff = 2 (W_XCOV_BASE)
  subroutine place_cov(nmol, ia, ib, C33, W)
    integer(IK), intent(in) :: nmol, ia, ib
    real(RK), intent(in) :: C33(3, 3)
    real(RK), intent(inout) :: W(*)
    integer(IK) :: woff, cb, cl, addr
    woff = 2_IK
    cb   = 1_IK + DD * 1_IK     ! nsym=1: cb = 10
    cl   = nmol * cb
    addr = woff + cl*(ib - 1) + cb*(ia - 1) + 1
    W(addr:addr + 8) = RESHAPE(C33, [9])
  end subroutine place_cov

  subroutine test_one_mol()
    real(RK), allocatable :: W(:)
    real(RK) :: q_best(4), val_best
    integer(IK) :: perm(1)
    integer(IK) :: kind_off(1), kind_nmol(1), kind_woff(1), kind_cb(1), kind_cl(1), kind_nsym(1)
    real(RK) :: C33(3, 3)

    ! W size: 1(dummy) + 1(G) + 9(C) = 11
    allocate(W(20)); W = RZERO

    ! C[1,1] = identity
    C33 = RESHAPE([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])
    call place_cov(1_IK, 1_IK, 1_IK, C33, W)

    kind_off(1)  = 0_IK
    kind_nmol(1) = 1_IK
    kind_woff(1) = 2_IK
    kind_cb(1)   = 1_IK + DD * 1_IK   ! = 10
    kind_cl(1)   = 1_IK * kind_cb(1)  ! = 10
    kind_nsym(1) = 1_IK

    call so3_ao_run(W, 1_IK, 1_IK, kind_off, kind_nmol, &
                    kind_woff, kind_cb, kind_cl, kind_nsym, &
                    50_IK, q_best, perm, val_best)

    ! K(I) = diag(3,-1,-1,-1), max eig = 3 at q=[1,0,0,0]
    call u%assert_almost_equal(val_best, 3.0_RK, 'val_best = 3', place=place)
    call u%assert_almost_equal(q_best(1), RONE,  'q0 = 1', place=place)
    call u%assert_almost_equal(q_best(2), RZERO, 'q1 = 0', place=place)
    call u%assert_almost_equal(q_best(3), RZERO, 'q2 = 0', place=place)
    call u%assert_almost_equal(q_best(4), RZERO, 'q3 = 0', place=place)
    call u%assert_equal(perm(1), 1_IK, 'perm(1) = 1')

    deallocate(W)
  end subroutine test_one_mol

  subroutine test_two_mol_identity()
    ! C[1,1]=C[2,2]=I, C[1,2]=C[2,1]=diag(0.5,0,0)
    ! Optimal perm=[1,2], val=6
    real(RK), allocatable :: W(:)
    real(RK) :: q_best(4), val_best
    integer(IK) :: perm(2)
    integer(IK) :: kind_off(1), kind_nmol(1), kind_woff(1), kind_cb(1), kind_cl(1), kind_nsym(1)
    real(RK) :: CI(3, 3), CH(3, 3)

    ! W size: 1(dummy) + 2*2*(1+9) = 41, allocate 50
    allocate(W(60)); W = RZERO

    CI = RESHAPE([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])
    CH = RZERO; CH(1, 1) = 0.5_RK

    call place_cov(2_IK, 1_IK, 1_IK, CI, W)   ! C[1,1]=I
    call place_cov(2_IK, 2_IK, 1_IK, CH, W)   ! C[2,1]=0.5*e1e1^T
    call place_cov(2_IK, 1_IK, 2_IK, CH, W)   ! C[1,2]=0.5*e1e1^T
    call place_cov(2_IK, 2_IK, 2_IK, CI, W)   ! C[2,2]=I

    kind_off(1)  = 0_IK
    kind_nmol(1) = 2_IK
    kind_woff(1) = 2_IK
    kind_cb(1)   = 1_IK + DD * 1_IK   ! = 10
    kind_cl(1)   = 2_IK * kind_cb(1)  ! = 20
    kind_nsym(1) = 1_IK

    call so3_ao_run(W, 1_IK, 2_IK, kind_off, kind_nmol, &
                    kind_woff, kind_cb, kind_cl, kind_nsym, &
                    50_IK, q_best, perm, val_best)

    ! K(I)+K(I) = diag(6,-2,-2,-2), max eig = 6
    call u%assert_almost_equal(val_best, 6.0_RK, 'val_best = 6', place=place)
    call u%assert_equal(perm(1), 1_IK, 'perm(1) = 1')
    call u%assert_equal(perm(2), 2_IK, 'perm(2) = 2')

    deallocate(W)
  end subroutine test_two_mol_identity

  subroutine test_two_mol_swap()
    ! C[1,2]=C[2,1]=I, C[1,1]=C[2,2]=diag(0.5,0,0)
    ! Optimal perm=[2,1], val=6
    real(RK), allocatable :: W(:)
    real(RK) :: q_best(4), val_best
    integer(IK) :: perm(2)
    integer(IK) :: kind_off(1), kind_nmol(1), kind_woff(1), kind_cb(1), kind_cl(1), kind_nsym(1)
    real(RK) :: CI(3, 3), CH(3, 3)

    allocate(W(60)); W = RZERO

    CI = RESHAPE([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])
    CH = RZERO; CH(1, 1) = 0.5_RK

    call place_cov(2_IK, 1_IK, 1_IK, CH, W)   ! C[1,1]=0.5*e1e1^T
    call place_cov(2_IK, 2_IK, 1_IK, CI, W)   ! C[2,1]=I
    call place_cov(2_IK, 1_IK, 2_IK, CI, W)   ! C[1,2]=I
    call place_cov(2_IK, 2_IK, 2_IK, CH, W)   ! C[2,2]=0.5*e1e1^T

    kind_off(1)  = 0_IK
    kind_nmol(1) = 2_IK
    kind_woff(1) = 2_IK
    kind_cb(1)   = 1_IK + DD * 1_IK
    kind_cl(1)   = 2_IK * kind_cb(1)
    kind_nsym(1) = 1_IK

    call so3_ao_run(W, 1_IK, 2_IK, kind_off, kind_nmol, &
                    kind_woff, kind_cb, kind_cl, kind_nsym, &
                    50_IK, q_best, perm, val_best)

    ! perm=[2,1]: K(C[1,2])+K(C[2,1]) = K(I)+K(I) = diag(6,-2,-2,-2), val=6
    call u%assert_almost_equal(val_best, 6.0_RK, 'val_best = 6', place=place)
    call u%assert_equal(perm(1), 2_IK, 'perm(1) = 2')
    call u%assert_equal(perm(2), 1_IK, 'perm(2) = 1')

    deallocate(W)
  end subroutine test_two_mol_swap

end program test_so3_ao
