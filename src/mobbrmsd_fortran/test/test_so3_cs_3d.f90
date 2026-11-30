!| Unit tests for mod_so3_cs: so3_cs_build_fa
!
!  Test 1: 1-kind, 2-mol, nsym=1, hemisphere CS = {q: q0 >= 0}
!    C[1,1]=C[2,2]=I, C[1,2]=C[2,1]=diag(0.5,0,0)
!    For the hemisphere, constrained_upper = max eigenvalue of K (top eigvec [1,0,0,0] is in CS).
!    Expected: Fa = [[3, 0.5], [0.5, 3]]
!
!  Test 2: 1-kind, 2-mol, nsym=1, full CS (no constraints, n_cs=0)
!    With no constraints constrained_upper = max eigenvalue of K.
!    Should give same result as Test 1.
!
!  Test 3: 2-kind system, cross-kind Fa entries must be zero.
program test_so3_cs
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_dimspec_functions, only: DD
  use mod_so3_cs, only: so3_cs_build_fa, so3_cs_halfplane_nrm, so3_cs_radial_nrm
  use mod_unittest
  implicit none

  type(unittest) :: u
#ifdef USE_REAL32
  integer, parameter :: place = 3
#else
  integer, parameter :: place = 7
#endif
  real(RK), parameter :: TOL = 1.0E-6_RK

  call u%init('so3_cs_build_fa: 2-mol hemisphere CS')
  call test_hemisphere()

  call u%init('so3_cs_build_fa: 2-kind cross-kind zero')
  call test_two_kind()

  call u%init('so3_cs_halfplane_nrm: axis-aligned normals')
  call test_halfplane_nrm()

  call u%init('so3_cs_radial_nrm: normalized, sign-consistent')
  call test_radial_nrm()

  call u%finish_and_terminate()

contains

  ! Place C[ia,ib] into W using the xcov layout (woff=2, cb=10, cl=nmol*10, nsym=1).
  subroutine place_cov(nmol, ia, ib, C33, W)
    integer(IK), intent(in) :: nmol, ia, ib
    real(RK), intent(in) :: C33(3, 3)
    real(RK), intent(inout) :: W(*)
    integer(IK) :: woff, cb, cl, addr
    woff = 2_IK; cb = 1_IK + DD; cl = nmol * cb
    addr = woff + cl*(ib - 1) + cb*(ia - 1) + 1
    W(addr:addr + 8) = RESHAPE(C33, [9])
  end subroutine place_cov

  subroutine test_hemisphere()
    real(RK), allocatable :: W(:)
    real(RK) :: fa_out(2, 2)
    real(RK) :: norm_hem(4, 1)
    integer(IK) :: flat_kind(2), flat_local(2)
    integer(IK) :: kind_woff(1), kind_cb(1), kind_cl(1), kind_nsym(1)
    real(RK) :: CI(3, 3), CH(3, 3)

    allocate(W(60)); W = RZERO

    CI = RESHAPE([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])
    CH = RZERO; CH(1, 1) = 0.5_RK

    call place_cov(2_IK, 1_IK, 1_IK, CI, W)
    call place_cov(2_IK, 2_IK, 1_IK, CH, W)
    call place_cov(2_IK, 1_IK, 2_IK, CH, W)
    call place_cov(2_IK, 2_IK, 2_IK, CI, W)

    flat_kind  = [1, 1]; flat_local = [1, 2]
    kind_woff(1) = 2_IK; kind_cb(1) = 10_IK; kind_cl(1) = 20_IK; kind_nsym(1) = 1_IK

    ! Hemisphere: q0 >= 0, normal = [1,0,0,0]
    norm_hem(:, 1) = [RONE, RZERO, RZERO, RZERO]

    call so3_cs_build_fa(2_IK, 2_IK, [1_IK, 2_IK], [1_IK, 2_IK], norm_hem, 1_IK, &
                          flat_kind, flat_local, 1_IK, &
                          kind_woff, kind_cb, kind_cl, kind_nsym, &
                          W, 1.0E-10_RK, fa_out)

    ! K(I) max eig = 3, eigvec [1,0,0,0] ∈ hemisphere → constrained_upper = 3
    call u%assert_almost_equal(fa_out(1, 1), 3.0_RK, 'Fa[1,1]=3',   place=place)
    call u%assert_almost_equal(fa_out(2, 2), 3.0_RK, 'Fa[2,2]=3',   place=place)
    ! K(diag(0.5,0,0)) max eig = 0.5 at [1,0,0,0] ∈ hemisphere
    call u%assert_almost_equal(fa_out(1, 2), 0.5_RK, 'Fa[1,2]=0.5', place=place)
    call u%assert_almost_equal(fa_out(2, 1), 0.5_RK, 'Fa[2,1]=0.5', place=place)

    deallocate(W)
  end subroutine test_hemisphere

  subroutine test_two_kind()
    ! 2 kinds: kind1 has mol 1, kind2 has mol 2.
    ! Cross-kind entries (1,2) and (2,1) must be zero.
    real(RK), allocatable :: W(:)
    real(RK) :: fa_out(2, 2)
    real(RK) :: norm_hem(4, 1)
    integer(IK) :: flat_kind(2), flat_local(2)
    integer(IK) :: kind_woff(2), kind_cb(2), kind_cl(2), kind_nsym(2)
    real(RK) :: CI(3, 3)

    allocate(W(80)); W = RZERO

    CI = RESHAPE([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])

    ! Kind 1: nmol=1, woff=2, cb=10, cl=10
    ! addr(ia=1,ib=1,s=1) = 2 + 10*0 + 10*0 + 1 = 3
    W(3:11) = RESHAPE(CI, [9])
    ! Kind 2: nmol=1, woff=2+10=12, cb=10, cl=10
    ! addr(ia=1,ib=1,s=1) = 12 + 10*0 + 10*0 + 1 = 13
    W(13:21) = RESHAPE(CI, [9])

    ! flat_kind: mol1→kind1, mol2→kind2
    flat_kind  = [1, 2]; flat_local = [1, 1]
    kind_woff  = [2_IK, 12_IK]
    kind_cb    = [10_IK, 10_IK]
    kind_cl    = [10_IK, 10_IK]
    kind_nsym  = [1_IK, 1_IK]

    norm_hem(:, 1) = [RONE, RZERO, RZERO, RZERO]

    call so3_cs_build_fa(2_IK, 2_IK, [1_IK, 2_IK], [1_IK, 2_IK], norm_hem, 1_IK, &
                          flat_kind, flat_local, 2_IK, &
                          kind_woff, kind_cb, kind_cl, kind_nsym, &
                          W, 1.0E-10_RK, fa_out)

    call u%assert_almost_equal(fa_out(1, 1), 3.0_RK, 'Fa[1,1]=3 (kind1→kind1)', place=place)
    call u%assert_almost_equal(fa_out(2, 2), 3.0_RK, 'Fa[2,2]=3 (kind2→kind2)', place=place)
    call u%assert_almost_equal(fa_out(1, 2), RZERO,  'Fa[1,2]=0 (cross-kind)',   place=place)
    call u%assert_almost_equal(fa_out(2, 1), RZERO,  'Fa[2,1]=0 (cross-kind)',   place=place)

    deallocate(W)
  end subroutine test_two_kind

  subroutine test_halfplane_nrm()
    real(RK) :: nrm(4)

    ! Positive halfspace: +e_2
    call so3_cs_halfplane_nrm(2_IK, .true., nrm)
    call u%assert_almost_equal(nrm(2),  RONE,  'hp_nrm +e2: nrm(2)=1',  place=place)
    call u%assert_almost_equal(nrm(1),  RZERO, 'hp_nrm +e2: nrm(1)=0',  place=place)
    call u%assert_almost_equal(SUM(nrm**2), RONE, 'hp_nrm +e2: unit', place=place)

    ! Negative halfspace: -e_3
    call so3_cs_halfplane_nrm(3_IK, .false., nrm)
    call u%assert_almost_equal(nrm(3), -RONE,  'hp_nrm -e3: nrm(3)=-1', place=place)
    call u%assert_almost_equal(nrm(2),  RZERO, 'hp_nrm -e3: nrm(2)=0',  place=place)
    call u%assert_almost_equal(SUM(nrm**2), RONE, 'hp_nrm -e3: unit', place=place)

    ! Positive halfspace: +e_4
    call so3_cs_halfplane_nrm(4_IK, .true., nrm)
    call u%assert_almost_equal(nrm(4),  RONE,  'hp_nrm +e4: nrm(4)=1',  place=place)
    call u%assert_almost_equal(SUM(nrm**2), RONE, 'hp_nrm +e4: unit', place=place)
  end subroutine test_halfplane_nrm

  subroutine test_radial_nrm()
    real(RK) :: nrm_p(4), nrm_m(4), qdir(4), qdir_neg(4)

    qdir = [2.0_RK, 1.0_RK, 0.5_RK, 0.3_RK]  ! non-unit, q0 > 0
    call so3_cs_radial_nrm(qdir, .true.,  nrm_p)
    call so3_cs_radial_nrm(qdir, .false., nrm_m)

    ! Unit length
    call u%assert_almost_equal(SUM(nrm_p**2), RONE,  'rad_nrm unit +', place=place)
    call u%assert_almost_equal(SUM(nrm_m**2), RONE,  'rad_nrm unit -', place=place)
    ! Positive first component
    call u%assert_almost_equal(nrm_p(1), ABS(nrm_p(1)), 'rad_nrm q0>=0 +', place=place)
    ! Opposite signs
    call u%assert_almost_equal(nrm_p(1) + nrm_m(1), RZERO, 'rad_nrm sum=0 q0', place=place)
    call u%assert_almost_equal(nrm_p(2) + nrm_m(2), RZERO, 'rad_nrm sum=0 q1', place=place)

    ! Negating qdir must give same result (since q and -q are antipodal, same rotation)
    qdir_neg = -qdir
    call so3_cs_radial_nrm(qdir_neg, .true., nrm_p)
    call so3_cs_radial_nrm(qdir, .true., nrm_m)
    call u%assert_almost_equal(nrm_p(1), nrm_m(1), 'rad_nrm flip-invariant q0', place=place)
    call u%assert_almost_equal(nrm_p(2), nrm_m(2), 'rad_nrm flip-invariant q1', place=place)
  end subroutine test_radial_nrm

end program test_so3_cs
