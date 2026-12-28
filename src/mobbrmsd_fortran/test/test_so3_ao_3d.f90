!| Unit tests for mod_so3_ao: so3_ao_run (refactored API)
!
!  Caller convention: so3_ao_run receives Cxcov(*) = W(W_XCOV_BASE) where
!  W_XCOV_BASE = 2 (slot 1 is the best upper-bound, unused here).
!
!  Cxcov address for kind k, (mol ia, pos ib, sym s):
!    koff_k      = sum_{j<k} kind_cl(j)*kind_nmol(j)   (0 for k=1)
!    addr_cxcov  = koff_k + (ib-1)*cl_k + (ia-1)*cb_k + (s-1)*DD + 2
!                  (slot 1 of each mol-pos block is G, unused here)
!  In W: addr_W = W_XCOV_BASE + addr_cxcov - 1 = 1 + addr_cxcov.
!
!  Test 1: 1-kind, 1-mol, nsym=1
!    C[1,1] = I_3x3
!    K = diag(3,-1,-1,-1)
!    val_best = 3, q = [1,0,0,0]
!
!  Test 2: 1-kind, 2-mol, nsym=1
!    C[1,1]=C[2,2]=I
!    C[1,2]=C[2,1]=diag(0.5,0,0)
!    perm=[1,2], val=6
!
!  Test 3: 1-kind, 2-mol, nsym=1, swapped optimal
!    C[1,2]=C[2,1]=I
!    C[1,1]=C[2,2]=diag(0.5,0,0)
!    perm=[2,1], val=6
!
!  Test 4: 2-kind, 1-mol each, nsym=1 (C=I for both)
!    K_tot = K(I)+K(I) = diag(6,-2,-2,-2)
!    val_best = 6
!
!  Test 5: 1-kind, 1-mol, nsym=2
!    s=1: C = I_3x3 (val=3, better)
!    s=2: C = diag(0.5,0,0) (val=1.5)
!    ao_fa_eval selects s=1
!    perm=[1]
!    K accumulation uses s=1
!    val_best=3
program test_so3_ao
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_dimspec_functions, only: DD
  use mod_so3_ao, only: so3_ao_run, so3_ao_memsize_r, so3_ao_memsize_i
  use mod_unittest
  implicit none

  type(unittest) :: u
#ifdef USE_REAL32
  integer, parameter :: place = 3
#else
  integer, parameter :: place = 7
#endif

  integer(IK), parameter :: W_XCOV_BASE = 2_IK   ! matches mod_so3_bb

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

  call u%finish_and_terminate()

contains

  ! Place C33 at (koff_cxcov, nmol, nsym, ia, ib, s) in W.
  !   koff_cxcov  : xcov offset within Cxcov for this kind (0 for kind 1)
  !   cb = 1 + DD*nsym, cl = nmol*cb
  !   addr_W = W_XCOV_BASE + koff_cxcov + (ib-1)*cl + (ia-1)*cb + (s-1)*DD + 2 - 1
  !          = 1 + koff_cxcov + (ib-1)*cl + (ia-1)*cb + (s-1)*DD + 2
  subroutine place_cov(koff_cxcov, nmol, nsym, ia, ib, s, C33, W)
    integer(IK), intent(in)    :: koff_cxcov, nmol, nsym, ia, ib, s
    real(RK), intent(in)    :: C33(3, 3)
    real(RK), intent(inout) :: W(*)
    integer(IK) :: cb, cl, addr_W
    cb = 1_IK + DD * nsym
    cl = nmol * cb
    addr_W = W_XCOV_BASE + koff_cxcov + (ib - 1) * cl + (ia - 1) * cb + (s - 1) * DD + 2 - 1
    W(addr_W:addr_W + 8) = RESHAPE(C33, [9])
  end subroutine place_cov

  !---------------------------------------------------------------------

  subroutine test_one_mol()
    real(RK), allocatable :: W(:), Wr(:)
    integer(IK), allocatable :: Wi(:)
    real(RK) :: q_best(4), val_best
    integer(IK) :: perm(1)
    integer(IK) :: kind_off(1), kind_nmol(1), kind_nsym(1), kind_cb(1), kind_cl(1)
    integer(IK) :: max_nmol_k
    real(RK) :: CI(3, 3)

    allocate (W(20)); W = RZERO

    CI = RESHAPE([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])
    call place_cov(0_IK, 1_IK, 1_IK, 1_IK, 1_IK, 1_IK, CI, W)

    kind_off(1) = 0_IK
    kind_nmol(1) = 1_IK
    kind_nsym(1) = 1_IK
    kind_cb(1) = 1_IK + DD * 1_IK   ! = 10
    kind_cl(1) = 1_IK * kind_cb(1)  ! = 10

    max_nmol_k = 1_IK
    allocate (Wr(so3_ao_memsize_r(max_nmol_k))); Wr = RZERO
    allocate (Wi(so3_ao_memsize_i(max_nmol_k, 1_IK))); Wi = 0_IK

    call so3_ao_run(1_IK, 1_IK, kind_off, kind_nmol, kind_nsym, &
                    kind_cb, kind_cl, W(W_XCOV_BASE), &
                    50_IK, q_best, perm, val_best, max_nmol_k, Wr, Wi)

    ! K(I) = diag(3,-1,-1,-1), max eig = 3 at q=[1,0,0,0]
    call u%assert_almost_equal(val_best, 3.0_RK, 'val_best = 3', place=place)
    call u%assert_almost_equal(q_best(1), RONE, 'q0 = 1', place=place)
    call u%assert_almost_equal(q_best(2), RZERO, 'q1 = 0', place=place)
    call u%assert_almost_equal(q_best(3), RZERO, 'q2 = 0', place=place)
    call u%assert_almost_equal(q_best(4), RZERO, 'q3 = 0', place=place)
    call u%assert_equal(perm(1), 1_IK, 'perm(1) = 1')

    deallocate (W, Wr, Wi)
  end subroutine test_one_mol

  !---------------------------------------------------------------------

  subroutine test_two_mol_identity()
    ! C[1,1]=C[2,2]=I, C[1,2]=C[2,1]=diag(0.5,0,0)
    ! Optimal perm=[1,2]: K(I)+K(I)=diag(6,-2,-2,-2), val=6
    real(RK), allocatable :: W(:), Wr(:)
    integer(IK), allocatable :: Wi(:)
    real(RK) :: q_best(4), val_best
    integer(IK) :: perm(2)
    integer(IK) :: kind_off(1), kind_nmol(1), kind_nsym(1), kind_cb(1), kind_cl(1)
    integer(IK) :: max_nmol_k
    real(RK) :: CI(3, 3), CH(3, 3)

    allocate (W(60)); W = RZERO

    CI = RESHAPE([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])
    CH = RZERO; CH(1, 1) = 0.5_RK

    call place_cov(0_IK, 2_IK, 1_IK, 1_IK, 1_IK, 1_IK, CI, W)   ! C[ia=1,ib=1]=I
    call place_cov(0_IK, 2_IK, 1_IK, 2_IK, 1_IK, 1_IK, CH, W)   ! C[ia=2,ib=1]=0.5*e1e1
    call place_cov(0_IK, 2_IK, 1_IK, 1_IK, 2_IK, 1_IK, CH, W)   ! C[ia=1,ib=2]=0.5*e1e1
    call place_cov(0_IK, 2_IK, 1_IK, 2_IK, 2_IK, 1_IK, CI, W)   ! C[ia=2,ib=2]=I

    kind_off(1) = 0_IK
    kind_nmol(1) = 2_IK
    kind_nsym(1) = 1_IK
    kind_cb(1) = 1_IK + DD * 1_IK   ! = 10
    kind_cl(1) = 2_IK * kind_cb(1)  ! = 20

    max_nmol_k = 2_IK
    allocate (Wr(so3_ao_memsize_r(max_nmol_k))); Wr = RZERO
    allocate (Wi(so3_ao_memsize_i(max_nmol_k, 2_IK))); Wi = 0_IK

    call so3_ao_run(1_IK, 2_IK, kind_off, kind_nmol, kind_nsym, &
                    kind_cb, kind_cl, W(W_XCOV_BASE), &
                    50_IK, q_best, perm, val_best, max_nmol_k, Wr, Wi)

    call u%assert_almost_equal(val_best, 6.0_RK, 'val_best = 6', place=place)
    call u%assert_equal(perm(1), 1_IK, 'perm(1) = 1')
    call u%assert_equal(perm(2), 2_IK, 'perm(2) = 2')

    deallocate (W, Wr, Wi)
  end subroutine test_two_mol_identity

  !---------------------------------------------------------------------

  subroutine test_two_mol_swap()
    ! C[1,2]=C[2,1]=I, C[1,1]=C[2,2]=diag(0.5,0,0)
    ! Optimal perm=[2,1]: K(I)+K(I)=diag(6,-2,-2,-2), val=6
    real(RK), allocatable :: W(:), Wr(:)
    integer(IK), allocatable :: Wi(:)
    real(RK) :: q_best(4), val_best
    integer(IK) :: perm(2)
    integer(IK) :: kind_off(1), kind_nmol(1), kind_nsym(1), kind_cb(1), kind_cl(1)
    integer(IK) :: max_nmol_k
    real(RK) :: CI(3, 3), CH(3, 3)

    allocate (W(60)); W = RZERO

    CI = RESHAPE([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])
    CH = RZERO; CH(1, 1) = 0.5_RK

    call place_cov(0_IK, 2_IK, 1_IK, 1_IK, 1_IK, 1_IK, CH, W)   ! C[ia=1,ib=1]=0.5*e1e1
    call place_cov(0_IK, 2_IK, 1_IK, 2_IK, 1_IK, 1_IK, CI, W)   ! C[ia=2,ib=1]=I
    call place_cov(0_IK, 2_IK, 1_IK, 1_IK, 2_IK, 1_IK, CI, W)   ! C[ia=1,ib=2]=I
    call place_cov(0_IK, 2_IK, 1_IK, 2_IK, 2_IK, 1_IK, CH, W)   ! C[ia=2,ib=2]=0.5*e1e1

    kind_off(1) = 0_IK
    kind_nmol(1) = 2_IK
    kind_nsym(1) = 1_IK
    kind_cb(1) = 1_IK + DD * 1_IK
    kind_cl(1) = 2_IK * kind_cb(1)

    max_nmol_k = 2_IK
    allocate (Wr(so3_ao_memsize_r(max_nmol_k))); Wr = RZERO
    allocate (Wi(so3_ao_memsize_i(max_nmol_k, 2_IK))); Wi = 0_IK

    call so3_ao_run(1_IK, 2_IK, kind_off, kind_nmol, kind_nsym, &
                    kind_cb, kind_cl, W(W_XCOV_BASE), &
                    50_IK, q_best, perm, val_best, max_nmol_k, Wr, Wi)

    call u%assert_almost_equal(val_best, 6.0_RK, 'val_best = 6', place=place)
    call u%assert_equal(perm(1), 2_IK, 'perm(1) = 2')
    call u%assert_equal(perm(2), 1_IK, 'perm(2) = 1')

    deallocate (W, Wr, Wi)
  end subroutine test_two_mol_swap

  !---------------------------------------------------------------------

  subroutine test_two_kinds()
    ! Kind 1: 1 mol, nsym=1, C=I. cb1=10, cl1=10. koff_cxcov=0.
    ! Kind 2: 1 mol, nsym=1, C=I. cb2=10, cl2=10. koff_cxcov=10.
    ! K_tot = K(I)+K(I) = diag(6,-2,-2,-2) 竊・val_best = 6
    real(RK), allocatable :: W(:), Wr(:)
    integer(IK), allocatable :: Wi(:)
    real(RK) :: q_best(4), val_best
    integer(IK) :: perm(2)
    integer(IK) :: kind_off(2), kind_nmol(2), kind_nsym(2), kind_cb(2), kind_cl(2)
    integer(IK) :: max_nmol_k
    real(RK) :: CI(3, 3)
    integer(IK) :: koff2

    allocate (W(60)); W = RZERO

    CI = RESHAPE([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])

    ! Kind 1 (koff_cxcov=0): C[ia=1,ib=1,s=1]=I
    call place_cov(0_IK, 1_IK, 1_IK, 1_IK, 1_IK, 1_IK, CI, W)

    ! Kind 2 (koff_cxcov = kind_cl(1)*kind_nmol(1) = 10): C[ia=1,ib=1,s=1]=I
    koff2 = (1_IK + DD * 1_IK) * 1_IK   ! = 10
    call place_cov(koff2, 1_IK, 1_IK, 1_IK, 1_IK, 1_IK, CI, W)

    kind_off(1) = 0_IK; kind_off(2) = 1_IK
    kind_nmol(1) = 1_IK; kind_nmol(2) = 1_IK
    kind_nsym(1) = 1_IK; kind_nsym(2) = 1_IK
    kind_cb(1) = 1_IK + DD * 1_IK; kind_cb(2) = 1_IK + DD * 1_IK
    kind_cl(1) = kind_cb(1); kind_cl(2) = kind_cb(2)   ! nmol=1 竊・cl=cb

    max_nmol_k = 1_IK
    allocate (Wr(so3_ao_memsize_r(max_nmol_k))); Wr = RZERO
    allocate (Wi(so3_ao_memsize_i(max_nmol_k, 2_IK))); Wi = 0_IK

    call so3_ao_run(2_IK, 2_IK, kind_off, kind_nmol, kind_nsym, &
                    kind_cb, kind_cl, W(W_XCOV_BASE), &
                    50_IK, q_best, perm, val_best, max_nmol_k, Wr, Wi)

    ! K(I)+K(I) = diag(6,-2,-2,-2), val = 6; each kind maps its single mol to pos 1
    call u%assert_almost_equal(val_best, 6.0_RK, 'val_best = 6 (2 kinds)', place=place)
    call u%assert_equal(perm(1), 1_IK, 'kind1: perm(1) = 1')
    call u%assert_equal(perm(2), 1_IK, 'kind2: perm(1) = 1')

    deallocate (W, Wr, Wi)
  end subroutine test_two_kinds

  !---------------------------------------------------------------------

  subroutine test_one_mol_nsym2()
    ! 1-kind, 1-mol, nsym=2:
    !   s=1: C = I_3x3  (K top eig = 3, better)
    !   s=2: C = diag(0.5,0,0)  (K top eig 竕・1.5, worse)
    ! ao_fa_eval must choose s=1 竊・Fa(1,1) = -3 竊・perm=[1]
    ! K accumulation uses s=1 (Cxcov at koff+2) = I 竊・val_best = 3
    real(RK), allocatable :: W(:), Wr(:)
    integer(IK), allocatable :: Wi(:)
    real(RK) :: q_best(4), val_best
    integer(IK) :: perm(1)
    integer(IK) :: kind_off(1), kind_nmol(1), kind_nsym(1), kind_cb(1), kind_cl(1)
    integer(IK) :: max_nmol_k
    real(RK) :: CI(3, 3), CH(3, 3)

    allocate (W(40)); W = RZERO

    CI = RESHAPE([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])
    CH = RZERO; CH(1, 1) = 0.5_RK

    ! cb = 1 + DD*2 = 19; for 1 mol, cl = 19
    call place_cov(0_IK, 1_IK, 2_IK, 1_IK, 1_IK, 1_IK, CI, W)   ! s=1: C=I (better)
    call place_cov(0_IK, 1_IK, 2_IK, 1_IK, 1_IK, 2_IK, CH, W)   ! s=2: C=0.5*e1e1 (worse)

    kind_off(1) = 0_IK
    kind_nmol(1) = 1_IK
    kind_nsym(1) = 2_IK
    kind_cb(1) = 1_IK + DD * 2_IK   ! = 19
    kind_cl(1) = 1_IK * kind_cb(1)  ! = 19

    max_nmol_k = 1_IK
    allocate (Wr(so3_ao_memsize_r(max_nmol_k))); Wr = RZERO
    allocate (Wi(so3_ao_memsize_i(max_nmol_k, 1_IK))); Wi = 0_IK

    call so3_ao_run(1_IK, 1_IK, kind_off, kind_nmol, kind_nsym, &
                    kind_cb, kind_cl, W(W_XCOV_BASE), &
                    50_IK, q_best, perm, val_best, max_nmol_k, Wr, Wi)

    ! ao_fa_eval selects s=1 (C=I, val=3 > 1.5); K accumulation uses s=1 竊・val_best=3
    call u%assert_almost_equal(val_best, 3.0_RK, 'val_best = 3 (best sym=I)', place=place)
    call u%assert_equal(perm(1), 1_IK, 'perm(1) = 1')
    call u%assert_almost_equal(ABS(q_best(1)), RONE, '|q0| = 1', place=place)

    deallocate (W, Wr, Wi)
  end subroutine test_one_mol_nsym2

end program test_so3_ao
