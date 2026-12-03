!| Unit tests for mod_so3_cs.
!
!  Test groups:
!
!  1. `so3_cs_normals_size` – returns `4 * max_n_cs`.
!
!  2. `so3_cs_build_fa` – hemisphere CS (n_cs=1, nsym=1, 2 mols, 1 kind):
!     - Fa(1,1) = Fa(2,2) = 3  (identity covmat, max eig of K)
!     - Fa(1,2) = Fa(2,1) = 0.5  (covmat diag(0.5,0,0))
!
!  3. `so3_cs_build_fa` – unconstrained (n_cs=0, same covmats):
!     - constrained_upper falls back to max eigenvalue → same values as test 2.
!
!  4. `so3_cs_build_fa` – nsym=2, take max over symmetry ops:
!     - s=1: diag(0.1,0,0) → max eig ≈ 0.3; s=2: identity → max eig = 3.
!     - Expected Fa = 3.
!
!  5. `so3_cs_build_fa` – 2-kind system, cross-kind entries must be zero.
!
!  6. `so3_cs_halfplane_nrm` – axis-aligned normals (±e_2, ±e_3, ±e_4).
!
!  7. `so3_cs_radial_nrm` – normalised, sign-consistent, flip-invariant.
program test_so3_cs
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_dimspec_functions, only: DD
  use mod_so3_cs, only: so3_cs_build_fa, so3_cs_halfplane_nrm, &
                         so3_cs_radial_nrm, so3_cs_normals_size
  use mod_unittest
  implicit none

  type(unittest) :: u
#ifdef USE_REAL32
  integer, parameter :: place = 3
#else
  integer, parameter :: place = 7
#endif
  real(RK), parameter :: TOL = 1.0E-6_RK

  call u%init('so3_cs_normals_size')
  call test_normals_size()

  call u%init('so3_cs_build_fa: 2-mol hemisphere CS (n_cs=1, nsym=1)')
  call test_hemisphere()

  call u%init('so3_cs_build_fa: unconstrained (n_cs=0)')
  call test_no_constraint()

  call u%init('so3_cs_build_fa: nsym=2, take max over symmetry ops')
  call test_nsym2()

  call u%init('so3_cs_build_fa: 2-kind cross-kind entries are zero')
  call test_two_kind()

  call u%init('so3_cs_halfplane_nrm: axis-aligned normals')
  call test_halfplane_nrm()

  call u%init('so3_cs_radial_nrm: normalised, sign-consistent, flip-invariant')
  call test_radial_nrm()

  call u%finish_and_terminate()

contains

  ! Place C[ia,ib,s] into W at the xcov address.
  ! Layout: woff=2 (W-relative), cb=1+DD*nsym, cl=nmol*cb, s-th sym at DD*(s-1)+1.
  subroutine place_cov(nmol, ia, ib, s_idx, nsym, C33, W)
    integer(IK), intent(in) :: nmol, ia, ib, s_idx, nsym
    real(RK), intent(in)    :: C33(3, 3)
    real(RK), intent(inout) :: W(*)
    integer(IK) :: woff, cb, cl, addr
    woff = 2_IK
    cb   = 1_IK + DD * nsym
    cl   = nmol * cb
    addr = woff + cl*(ib - 1) + cb*(ia - 1) + DD*(s_idx - 1) + 1
    W(addr : addr + 8) = RESHAPE(C33, [9])
  end subroutine place_cov

  ! ------------------------------------------------------------------ !

  subroutine test_normals_size()
    call u%assert_equal(so3_cs_normals_size(0_IK),  0_IK,  'normals_size(0)=0')
    call u%assert_equal(so3_cs_normals_size(1_IK),  4_IK,  'normals_size(1)=4')
    call u%assert_equal(so3_cs_normals_size(3_IK),  12_IK, 'normals_size(3)=12')
    call u%assert_equal(so3_cs_normals_size(10_IK), 40_IK, 'normals_size(10)=40')
  end subroutine test_normals_size

  ! ------------------------------------------------------------------ !

  subroutine test_hemisphere()
    ! 1 kind, 2 mols, nsym=1; hemisphere CS q0 >= 0.
    ! C[1,1] = C[2,2] = I,  C[1,2] = C[2,1] = diag(0.5,0,0).
    ! K(I)   has max eig 3  with eigvec [1,0,0,0] ∈ hemisphere.
    ! K(H)   has max eig 0.5 with the same eigvec.
    real(RK), allocatable :: W(:)
    real(RK) :: fa_out(2, 2), norm_hem(4, 1)
    integer(IK) :: flat_kind(2), flat_local(2)
    integer(IK) :: kind_woff(1), kind_cb(1), kind_cl(1), kind_nsym(1)
    real(RK) :: CI(3, 3), CH(3, 3)

    allocate(W(60)); W = RZERO
    CI = RESHAPE([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])
    CH = RZERO; CH(1, 1) = 0.5_RK

    call place_cov(2_IK, 1_IK, 1_IK, 1_IK, 1_IK, CI, W)
    call place_cov(2_IK, 2_IK, 1_IK, 1_IK, 1_IK, CH, W)
    call place_cov(2_IK, 1_IK, 2_IK, 1_IK, 1_IK, CH, W)
    call place_cov(2_IK, 2_IK, 2_IK, 1_IK, 1_IK, CI, W)

    flat_kind  = [1, 1]; flat_local = [1, 2]
    kind_woff(1) = 2_IK; kind_cb(1) = 1_IK + DD; kind_cl(1) = 2_IK * (1_IK + DD)
    kind_nsym(1) = 1_IK

    norm_hem(:, 1) = [RONE, RZERO, RZERO, RZERO]  ! q0 >= 0

    call so3_cs_build_fa(2_IK, 2_IK, [1_IK, 2_IK], [1_IK, 2_IK], norm_hem, 1_IK, &
                          flat_kind, flat_local, 1_IK, &
                          kind_woff, kind_cb, kind_cl, kind_nsym, &
                          W, TOL, fa_out)

    call u%assert_almost_equal(fa_out(1, 1), 3.0_RK, 'Fa[1,1]=3',   place=place)
    call u%assert_almost_equal(fa_out(2, 2), 3.0_RK, 'Fa[2,2]=3',   place=place)
    call u%assert_almost_equal(fa_out(1, 2), 0.5_RK, 'Fa[1,2]=0.5', place=place)
    call u%assert_almost_equal(fa_out(2, 1), 0.5_RK, 'Fa[2,1]=0.5', place=place)

    deallocate(W)
  end subroutine test_hemisphere

  ! ------------------------------------------------------------------ !

  subroutine test_no_constraint()
    ! n_cs=0: constrained_upper returns max eigenvalue unconditionally.
    ! Same covmats as test_hemisphere → same expected values.
    real(RK), allocatable :: W(:)
    real(RK) :: fa_out(2, 2), dummy_nrm(4, 1)
    integer(IK) :: flat_kind(2), flat_local(2)
    integer(IK) :: kind_woff(1), kind_cb(1), kind_cl(1), kind_nsym(1)
    real(RK) :: CI(3, 3), CH(3, 3)

    allocate(W(60)); W = RZERO
    CI = RESHAPE([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])
    CH = RZERO; CH(1, 1) = 0.5_RK

    call place_cov(2_IK, 1_IK, 1_IK, 1_IK, 1_IK, CI, W)
    call place_cov(2_IK, 2_IK, 1_IK, 1_IK, 1_IK, CH, W)
    call place_cov(2_IK, 1_IK, 2_IK, 1_IK, 1_IK, CH, W)
    call place_cov(2_IK, 2_IK, 2_IK, 1_IK, 1_IK, CI, W)

    flat_kind  = [1, 1]; flat_local = [1, 2]
    kind_woff(1) = 2_IK; kind_cb(1) = 1_IK + DD; kind_cl(1) = 2_IK * (1_IK + DD)
    kind_nsym(1) = 1_IK

    dummy_nrm = RZERO  ! not accessed when n_cs=0

    call so3_cs_build_fa(2_IK, 2_IK, [1_IK, 2_IK], [1_IK, 2_IK], dummy_nrm, 0_IK, &
                          flat_kind, flat_local, 1_IK, &
                          kind_woff, kind_cb, kind_cl, kind_nsym, &
                          W, TOL, fa_out)

    ! Without constraints, constrained_upper = max eigenvalue.
    call u%assert_almost_equal(fa_out(1, 1), 3.0_RK, 'Fa[1,1]=3 (unconstrained)',   place=place)
    call u%assert_almost_equal(fa_out(2, 2), 3.0_RK, 'Fa[2,2]=3 (unconstrained)',   place=place)
    call u%assert_almost_equal(fa_out(1, 2), 0.5_RK, 'Fa[1,2]=0.5 (unconstrained)', place=place)
    call u%assert_almost_equal(fa_out(2, 1), 0.5_RK, 'Fa[2,1]=0.5 (unconstrained)', place=place)

    deallocate(W)
  end subroutine test_no_constraint

  ! ------------------------------------------------------------------ !

  subroutine test_nsym2()
    ! 1 kind, 1 mol, nsym=2; Fa(1,1) = max over s=1,2.
    ! s=1: C = diag(0.1, 0, 0) → max eig ≈ 0.3  (q = [1,0,0,0])
    ! s=2: C = I                → max eig = 3
    ! Hemisphere CS q0 >= 0: eigvec [1,0,0,0] ∈ hemisphere for both.
    ! Expected Fa(1,1) = 3.
    real(RK), allocatable :: W(:)
    real(RK) :: fa_out(1, 1), norm_hem(4, 1)
    integer(IK) :: flat_kind(1), flat_local(1)
    integer(IK) :: kind_woff(1), kind_cb(1), kind_cl(1), kind_nsym(1)
    real(RK) :: CS(3, 3), CI(3, 3)

    allocate(W(100)); W = RZERO
    CS = RZERO; CS(1, 1) = 0.1_RK  ! small diagonal
    CI = RESHAPE([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])

    ! nsym=2: cb = 1 + 9*2 = 19, cl = 1*19 = 19
    call place_cov(1_IK, 1_IK, 1_IK, 1_IK, 2_IK, CS, W)  ! s=1
    call place_cov(1_IK, 1_IK, 1_IK, 2_IK, 2_IK, CI, W)  ! s=2

    flat_kind(1)  = 1; flat_local(1) = 1
    kind_woff(1)  = 2_IK
    kind_cb(1)    = 1_IK + DD * 2_IK   ! 19
    kind_cl(1)    = 1_IK * kind_cb(1)  ! 19
    kind_nsym(1)  = 2_IK

    norm_hem(:, 1) = [RONE, RZERO, RZERO, RZERO]  ! q0 >= 0

    call so3_cs_build_fa(1_IK, 1_IK, [1_IK], [1_IK], norm_hem, 1_IK, &
                          flat_kind, flat_local, 1_IK, &
                          kind_woff, kind_cb, kind_cl, kind_nsym, &
                          W, TOL, fa_out)

    call u%assert_almost_equal(fa_out(1, 1), 3.0_RK, 'Fa[1,1]=max(0.3,3)=3', place=place)

    deallocate(W)
  end subroutine test_nsym2

  ! ------------------------------------------------------------------ !

  subroutine test_two_kind()
    ! 2 kinds: kind1 has mol 1, kind2 has mol 2.
    ! Cross-kind entries (1,2) and (2,1) must be zero.
    real(RK), allocatable :: W(:)
    real(RK) :: fa_out(2, 2), norm_hem(4, 1)
    integer(IK) :: flat_kind(2), flat_local(2)
    integer(IK) :: kind_woff(2), kind_cb(2), kind_cl(2), kind_nsym(2)
    real(RK) :: CI(3, 3)

    allocate(W(80)); W = RZERO
    CI = RESHAPE([RONE, RZERO, RZERO, RZERO, RONE, RZERO, RZERO, RZERO, RONE], [3, 3])

    ! Kind 1: nmol=1, woff=2, cb=10, cl=10; slot at W(3:11)
    W(3:11) = RESHAPE(CI, [9])
    ! Kind 2: nmol=1, woff=12, cb=10, cl=10; slot at W(13:21)
    W(13:21) = RESHAPE(CI, [9])

    flat_kind  = [1, 2]; flat_local = [1, 1]
    kind_woff  = [2_IK, 12_IK]
    kind_cb    = [1_IK + DD, 1_IK + DD]
    kind_cl    = [1_IK * (1_IK + DD), 1_IK * (1_IK + DD)]
    kind_nsym  = [1_IK, 1_IK]

    norm_hem(:, 1) = [RONE, RZERO, RZERO, RZERO]

    call so3_cs_build_fa(2_IK, 2_IK, [1_IK, 2_IK], [1_IK, 2_IK], norm_hem, 1_IK, &
                          flat_kind, flat_local, 2_IK, &
                          kind_woff, kind_cb, kind_cl, kind_nsym, &
                          W, TOL, fa_out)

    call u%assert_almost_equal(fa_out(1, 1), 3.0_RK, 'Fa[1,1]=3 (kind1→kind1)', place=place)
    call u%assert_almost_equal(fa_out(2, 2), 3.0_RK, 'Fa[2,2]=3 (kind2→kind2)', place=place)
    call u%assert_almost_equal(fa_out(1, 2), RZERO,  'Fa[1,2]=0 (cross-kind)',   place=place)
    call u%assert_almost_equal(fa_out(2, 1), RZERO,  'Fa[2,1]=0 (cross-kind)',   place=place)

    deallocate(W)
  end subroutine test_two_kind

  ! ------------------------------------------------------------------ !

  subroutine test_halfplane_nrm()
    real(RK) :: nrm(4)

    ! Positive halfspace: +e_2
    call so3_cs_halfplane_nrm(2_IK, .true., nrm)
    call u%assert_almost_equal(nrm(2),  RONE,  'hp_nrm +e2: nrm(2)=1',  place=place)
    call u%assert_almost_equal(nrm(1),  RZERO, 'hp_nrm +e2: nrm(1)=0',  place=place)
    call u%assert_almost_equal(SUM(nrm**2), RONE, 'hp_nrm +e2: unit',    place=place)

    ! Negative halfspace: -e_3
    call so3_cs_halfplane_nrm(3_IK, .false., nrm)
    call u%assert_almost_equal(nrm(3), -RONE,  'hp_nrm -e3: nrm(3)=-1', place=place)
    call u%assert_almost_equal(nrm(2),  RZERO, 'hp_nrm -e3: nrm(2)=0',  place=place)
    call u%assert_almost_equal(SUM(nrm**2), RONE, 'hp_nrm -e3: unit',    place=place)

    ! Positive halfspace: +e_4
    call so3_cs_halfplane_nrm(4_IK, .true., nrm)
    call u%assert_almost_equal(nrm(4),  RONE,  'hp_nrm +e4: nrm(4)=1',  place=place)
    call u%assert_almost_equal(SUM(nrm**2), RONE, 'hp_nrm +e4: unit',    place=place)
  end subroutine test_halfplane_nrm

  ! ------------------------------------------------------------------ !

  subroutine test_radial_nrm()
    real(RK) :: nrm_p(4), nrm_m(4), qdir(4), qdir_neg(4)

    qdir = [2.0_RK, 1.0_RK, 0.5_RK, 0.3_RK]  ! non-unit, q0 > 0
    call so3_cs_radial_nrm(qdir, .true.,  nrm_p)
    call so3_cs_radial_nrm(qdir, .false., nrm_m)

    ! Unit length
    call u%assert_almost_equal(SUM(nrm_p**2), RONE,  'rad_nrm unit +', place=place)
    call u%assert_almost_equal(SUM(nrm_m**2), RONE,  'rad_nrm unit -', place=place)
    ! Non-negative first component
    call u%assert_almost_equal(nrm_p(1), ABS(nrm_p(1)), 'rad_nrm q0>=0 +', place=place)
    ! Opposite signs
    call u%assert_almost_equal(nrm_p(1) + nrm_m(1), RZERO, 'rad_nrm sum=0 q0', place=place)
    call u%assert_almost_equal(nrm_p(2) + nrm_m(2), RZERO, 'rad_nrm sum=0 q1', place=place)

    ! Negating qdir must give the same normalised result (q ~ -q on S^3)
    qdir_neg = -qdir
    call so3_cs_radial_nrm(qdir_neg, .true., nrm_p)
    call so3_cs_radial_nrm(qdir, .true., nrm_m)
    call u%assert_almost_equal(nrm_p(1), nrm_m(1), 'rad_nrm flip-invariant q0', place=place)
    call u%assert_almost_equal(nrm_p(2), nrm_m(2), 'rad_nrm flip-invariant q1', place=place)
  end subroutine test_radial_nrm

end program test_so3_cs
