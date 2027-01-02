!| Unit tests for mobbrmsd_3d primitive subroutines:
!  invcbrt, cos_acos, cosh_acosh, sinh_asinh, find_a_cubic_root, eigh3, eigh4,
!  null2, null3, det3.
!
!  Each subroutine is included directly so it can be tested in isolation,
!  without going through mod_constrained_rotation. Only eigh4 is tested through mod_eigh4.
module mod_prim_test
  implicit none
  private
  public :: cos_acos, cosh_acosh, sinh_asinh, invcbrt, find_a_cubic_root, eigh3, null2, null3, det3
contains
#include "../mobbrmsd_3d/invcbrt.f90"
#include "../mobbrmsd_3d/cos_acos.f90"
#include "../mobbrmsd_3d/cosh_acosh.f90"
#include "../mobbrmsd_3d/sinh_asinh.f90"
#include "../mobbrmsd_3d/find_cubic_root.f90"
#include "../mobbrmsd_3d/eigh3.f90"
#include "../mobbrmsd_3d/null2.f90"
#include "../mobbrmsd_3d/null3.f90"
#include "../mobbrmsd_3d/det3.f90"
end module mod_prim_test

program main
  use mod_kinds
  use mod_params, only: RK, IK
  use mod_prim_test
  use mod_eigh4, only: eigh4, eigh4_worksize
  implicit none
#ifdef USE_REAL32
  real(RK), parameter :: TOL_TRIG = 1.0E-4_RK
  real(RK), parameter :: TOL_INVCB = 1.0E-3_RK
#else
  real(RK), parameter :: TOL_TRIG = 1.0E-10_RK
  real(RK), parameter :: TOL_INVCB = 1.0E-7_RK
#endif
  real(RK), parameter :: TOL_EIG = 100 * EPSILON(1.0_RK)
  !! Tolerance for eigh3 and eigh4, relative to the scale of the matrix, and for null2 and null3.
  integer :: nfail_total
  nfail_total = 0
  call test_invcbrt(TOL_INVCB, nfail_total)
  call test_cos_acos(TOL_TRIG, nfail_total)
  call test_cosh_acosh(TOL_TRIG, nfail_total)
  call test_sinh_asinh(TOL_TRIG, nfail_total)
  call test_find_a_cubic_root(TOL_TRIG, TOL_INVCB, nfail_total)
  call test_out_of_range(nfail_total)
  call test_eigh3(TOL_EIG, nfail_total)
  call test_eigh4(TOL_EIG, nfail_total)
  call test_null_space(TOL_EIG, nfail_total)
  call test_det3(TOL_EIG, nfail_total)
  if (nfail_total > 0) error stop "Some tests FAILED"
contains

  subroutine test_invcbrt(tol, nfail_total)
    real(RK), intent(in)   :: tol
    integer, intent(inout):: nfail_total
    integer, parameter     :: NTRIAL = 10000
    real(RK) :: x, yy, c, ref, err
    integer  :: i, nfail
    nfail = 0
    write (*, '(a)') "=== invcbrt correctness ==="
    do i = 1, NTRIAL
      call RANDOM_NUMBER(x)
      x = x * 999.0_RK + 1.0E-3_RK  ! x ∈ [1e-3, 1000]
      yy = 0.0_RK; c = 0.0_RK
      call invcbrt(x, yy, c)
      ref = x**(-1.0_RK / 3.0_RK)
      err = ABS(yy - ref) / ref
      if (err > tol) then
        if (nfail == 0) write (*, '(2x, a)') "FAIL:"
        write (*, '(4x, a, i6, 3es12.4)') "itrial=", i, x, yy, err
        nfail = nfail + 1
      end if
    end do
    if (nfail == 0) then
      write (*, '(2x, i6, a)') NTRIAL, " trials PASSED"
    else
      write (*, '(2x, i6, a)') nfail, " failures"
    end if
    write (*, *)
    nfail_total = nfail_total + nfail
  end subroutine test_invcbrt

  subroutine test_cos_acos(tol, nfail_total)
    real(RK), intent(in)   :: tol
    integer, intent(inout):: nfail_total
    integer, parameter     :: NTRIAL = 10000
    real(RK) :: x, res, yy, df, residual
    integer  :: i, nfail
    nfail = 0
    write (*, '(a)') "=== cos_acos correctness ==="
    ! x=1: double root t=1, 4*1-3*1=1
    res = 0.0_RK; yy = 0.0_RK; df = 0.0_RK
    call cos_acos(1.0_RK, res, yy, df)
    residual = ABS(4.0_RK * res**3 - 3.0_RK * res - 1.0_RK)
    if (residual > tol) then
      write (*, '(2x, a, es12.4)') "FAIL x= 1, residual=", residual; nfail = nfail + 1
    end if
    ! x=-1: double root t=0.5, 4*(1/8)-3*(1/2)=-1
    res = 0.0_RK; yy = 0.0_RK; df = 0.0_RK
    call cos_acos(-1.0_RK, res, yy, df)
    residual = ABS(4.0_RK * res**3 - 3.0_RK * res + 1.0_RK)
    if (residual > tol) then
      write (*, '(2x, a, es12.4)') "FAIL x=-1, residual=", residual; nfail = nfail + 1
    end if
    ! x=0: simple root t=sqrt(3)/2
    res = 0.0_RK; yy = 0.0_RK; df = 0.0_RK
    call cos_acos(0.0_RK, res, yy, df)
    residual = ABS(4.0_RK * res**3 - 3.0_RK * res)
    if (residual > tol) then
      write (*, '(2x, a, es12.4)') "FAIL x= 0, residual=", residual; nfail = nfail + 1
    end if
    ! random x ∈ [-1, 1]
    do i = 1, NTRIAL
      call RANDOM_NUMBER(x)
      x = 2.0_RK * x - 1.0_RK
      res = 0.0_RK; yy = 0.0_RK; df = 0.0_RK
      call cos_acos(x, res, yy, df)
      residual = ABS(4.0_RK * res**3 - 3.0_RK * res - x)
      if (residual > tol) then
        if (nfail == 3) write (*, '(2x, a)') "FAIL random:"
        write (*, '(4x, a, i6, 2es12.4)') "itrial=", i, x, residual
        nfail = nfail + 1
      end if
    end do
    if (nfail == 0) then
      write (*, '(2x, i6, a)') NTRIAL + 3, " trials PASSED"
    else
      write (*, '(2x, i6, a)') nfail, " failures"
    end if
    write (*, *)
    nfail_total = nfail_total + nfail
  end subroutine test_cos_acos

  subroutine test_cosh_acosh(tol, nfail_total)
    real(RK), intent(in)   :: tol
    integer, intent(inout):: nfail_total
    integer, parameter     :: NTRIAL = 10000
    real(RK) :: x, res, yy, df, residual
    integer  :: i, nfail
    nfail = 0
    write (*, '(a)') "=== cosh_acosh correctness ==="
    ! x=1: t=cosh(0)=1, 4*1-3*1=1=1/1 ✓
    res = 0.0_RK; yy = 0.0_RK; df = 0.0_RK
    call cosh_acosh(1.0_RK, res, yy, df)
    residual = ABS(4.0_RK * res**3 - 3.0_RK * res - 1.0_RK)
    if (residual > tol) then
      write (*, '(2x, a, es12.4)') "FAIL x=1, residual=", residual; nfail = nfail + 1
    end if
    ! x=0.5: 4t³-3t=2
    res = 0.0_RK; yy = 0.0_RK; df = 0.0_RK
    call cosh_acosh(0.5_RK, res, yy, df)
    residual = ABS(4.0_RK * res**3 - 3.0_RK * res - 2.0_RK)
    if (residual > tol) then
      write (*, '(2x, a, es12.4)') "FAIL x=0.5, residual=", residual; nfail = nfail + 1
    end if
    ! small x (large 1/x): x=1e-3, 4t³-3t=1000
    res = 0.0_RK; yy = 0.0_RK; df = 0.0_RK
    call cosh_acosh(1.0E-3_RK, res, yy, df)
    residual = ABS(4.0_RK * res**3 - 3.0_RK * res - 1.0E3_RK)
    if (residual > tol * 1.0E3_RK) then  ! scale tol with 1/x magnitude
      write (*, '(2x, a, es12.4)') "FAIL x=1e-3, residual=", residual; nfail = nfail + 1
    end if
    ! random x ∈ [1e-4, 1]; check residual relative to 1/x
    do i = 1, NTRIAL
      call RANDOM_NUMBER(x)
      x = x * (1.0_RK - 1.0E-4_RK) + 1.0E-4_RK  ! x ∈ [1e-4, 1]
      res = 0.0_RK; yy = 0.0_RK; df = 0.0_RK
      call cosh_acosh(x, res, yy, df)
      residual = ABS(4.0_RK * res**3 - 3.0_RK * res - 1.0_RK / x) / (1.0_RK / x)
      if (residual > tol) then
        if (nfail == 3) write (*, '(2x, a)') "FAIL random:"
        write (*, '(4x, a, i6, 2es12.4)') "itrial=", i, x, residual
        nfail = nfail + 1
      end if
    end do
    if (nfail == 0) then
      write (*, '(2x, i6, a)') NTRIAL + 3, " trials PASSED"
    else
      write (*, '(2x, i6, a)') nfail, " failures"
    end if
    write (*, *)
    nfail_total = nfail_total + nfail
  end subroutine test_cosh_acosh

  subroutine test_sinh_asinh(tol, nfail_total)
    real(RK), intent(in)   :: tol
    integer, intent(inout):: nfail_total
    integer, parameter     :: NTRIAL = 10000
    real(RK) :: x, res, yy, residual, r
    integer  :: i, nfail
    nfail = 0
    write (*, '(a)') "=== sinh_asinh correctness ==="
    ! x=0: t=0, 4*0+3*0=0 ✓
    res = 0.0_RK; yy = 0.0_RK
    call sinh_asinh(0.0_RK, res, yy)
    residual = ABS(4.0_RK * res**3 + 3.0_RK * res)
    if (residual > tol) then
      write (*, '(2x, a, es12.4)') "FAIL x=0, residual=", residual; nfail = nfail + 1
    end if
    ! x=2: 4t³+3t=2 → t=sinh(asinh(2)/3)
    res = 0.0_RK; yy = 0.0_RK
    call sinh_asinh(2.0_RK, res, yy)
    residual = ABS(4.0_RK * res**3 + 3.0_RK * res - 2.0_RK)
    if (residual > tol) then
      write (*, '(2x, a, es12.4)') "FAIL x=2, residual=", residual; nfail = nfail + 1
    end if
    ! x=-2 (antisymmetry)
    res = 0.0_RK; yy = 0.0_RK
    call sinh_asinh(-2.0_RK, res, yy)
    residual = ABS(4.0_RK * res**3 + 3.0_RK * res + 2.0_RK)
    if (residual > tol) then
      write (*, '(2x, a, es12.4)') "FAIL x=-2, residual=", residual; nfail = nfail + 1
    end if
    ! random x over wide range (log-uniform ±[1e-4, 1e4])
    do i = 1, NTRIAL
      call RANDOM_NUMBER(r)
      x = SIGN(1.0_RK, r - 0.5_RK) * EXP((ABS(r - 0.5_RK) * 2.0_RK) * 9.2_RK - 4.6_RK)
      res = 0.0_RK; yy = 0.0_RK
      call sinh_asinh(x, res, yy)
      residual = ABS(4.0_RK * res**3 + 3.0_RK * res - x) / MAX(ABS(x), 1.0_RK)
      if (residual > tol) then
        if (nfail == 3) write (*, '(2x, a)') "FAIL random:"
        write (*, '(4x, a, i6, 2es12.4)') "itrial=", i, x, residual
        nfail = nfail + 1
      end if
    end do
    if (nfail == 0) then
      write (*, '(2x, i6, a)') NTRIAL + 3, " trials PASSED"
    else
      write (*, '(2x, i6, a)') nfail, " failures"
    end if
    write (*, *)
    nfail_total = nfail_total + nfail
  end subroutine test_sinh_asinh

  subroutine test_find_a_cubic_root(tol_exact, tol_invcb, nfail_total)
    real(RK), intent(in)   :: tol_exact, tol_invcb
    integer, intent(inout):: nfail_total
    integer, parameter :: NTRIAL = 10000
#ifdef USE_REAL32
    real(RK), parameter :: TOL_RAND = 1.0E-3_RK
#else
    real(RK), parameter :: TOL_RAND = 1.0E-10_RK
#endif
    real(RK) :: p, q, x, w(4), res, s(2)
    integer  :: i, nfail
    nfail = 0
    write (*, '(a)') "=== find_a_cubic_root correctness ==="
    ! invcbrt branch: p≈0, q=±8 → x=∓2
    call find_a_cubic_root(0.0_RK, 8.0_RK, x, w(1), w(2), w(3), w(4))
    res = ABS(x**3 + 8.0_RK)
    if (res > tol_invcb) then
      write (*, '(2x,a,2es12.4)') 'FAIL invcbrt (p=0,q=8) x,res=', x, res; nfail = nfail + 1
    end if
    call find_a_cubic_root(0.0_RK, -8.0_RK, x, w(1), w(2), w(3), w(4))
    res = ABS(x**3 - 8.0_RK)
    if (res > tol_invcb) then
      write (*, '(2x,a,2es12.4)') 'FAIL invcbrt (p=0,q=-8) x,res=', x, res; nfail = nfail + 1
    end if
    ! sqrt branch: q≈0, p=-4 → x=2
    call find_a_cubic_root(-4.0_RK, 0.0_RK, x, w(1), w(2), w(3), w(4))
    res = ABS(x**3 - 4.0_RK * x)
    if (res > tol_exact) then
      write (*, '(2x,a,2es12.4)') 'FAIL sqrt (p=-4,q=0) x,res=', x, res; nfail = nfail + 1
    end if
    ! trig branch: double root (t-1)²(t+2)=0 → p=-3, q=2
    call find_a_cubic_root(-3.0_RK, 2.0_RK, x, w(1), w(2), w(3), w(4))
    res = ABS(x**3 - 3.0_RK * x + 2.0_RK)
    if (res > tol_exact) then
      write (*, '(2x,a,2es12.4)') 'FAIL trig double root (p=-3,q=2) x,res=', x, res; nfail = nfail + 1
    end if
    ! trig branch: simple root (t+1)²(t-2)=0 → p=-3, q=-2
    call find_a_cubic_root(-3.0_RK, -2.0_RK, x, w(1), w(2), w(3), w(4))
    res = ABS(x**3 - 3.0_RK * x - 2.0_RK)
    if (res > tol_exact) then
      write (*, '(2x,a,2es12.4)') 'FAIL trig simple root (p=-3,q=-2) x,res=', x, res; nfail = nfail + 1
    end if
    ! cosh branch: p=-1, q=-5
    call find_a_cubic_root(-1.0_RK, -5.0_RK, x, w(1), w(2), w(3), w(4))
    res = ABS(x**3 - x - 5.0_RK)
    if (res > tol_exact) then
      write (*, '(2x,a,2es12.4)') 'FAIL cosh (p=-1,q=-5) x,res=', x, res; nfail = nfail + 1
    end if
    ! cosh branch: p=-1, q=5
    call find_a_cubic_root(-1.0_RK, 5.0_RK, x, w(1), w(2), w(3), w(4))
    res = ABS(x**3 - x + 5.0_RK)
    if (res > tol_exact) then
      write (*, '(2x,a,2es12.4)') 'FAIL cosh (p=-1,q=5) x,res=', x, res; nfail = nfail + 1
    end if
    ! sinh branch: p=3, q=-2
    call find_a_cubic_root(3.0_RK, -2.0_RK, x, w(1), w(2), w(3), w(4))
    res = ABS(x**3 + 3.0_RK * x - 2.0_RK)
    if (res > tol_exact) then
      write (*, '(2x,a,2es12.4)') 'FAIL sinh (p=3,q=-2) x,res=', x, res; nfail = nfail + 1
    end if
    ! sinh branch: p=3, q=2
    call find_a_cubic_root(3.0_RK, 2.0_RK, x, w(1), w(2), w(3), w(4))
    res = ABS(x**3 + 3.0_RK * x + 2.0_RK)
    if (res > tol_exact) then
      write (*, '(2x,a,2es12.4)') 'FAIL sinh (p=3,q=2) x,res=', x, res; nfail = nfail + 1
    end if
    ! sinh branch: p=4 and q is 0 or tiny, where the only real root is about -q/p
    do i = -1, 1
      q = i * EPSILON(1.0_RK)
      call find_a_cubic_root(4.0_RK, q, x, w(1), w(2), w(3), w(4))
      if (.not. ABS(x + q / 4.0_RK) <= EPSILON(1.0_RK)) then
        write (*, '(2x,a,3es12.4)') 'FAIL sinh (p=4,q~0) q,x,ref=', q, x, -q / 4.0_RK; nfail = nfail + 1
      end if
    end do
    ! random p∈[-2,2], q∈[-2,2]
    do i = 1, NTRIAL
      call RANDOM_NUMBER(s)
      p = (s(1) - 0.5_RK) * 4.0_RK
      q = (s(2) - 0.5_RK) * 4.0_RK
      call find_a_cubic_root(p, q, x, w(1), w(2), w(3), w(4))
      res = ABS(x**3 + p * x + q)
      if (res > TOL_RAND) then
        if (nfail < 3) write (*, '(2x,a,i6,a,4es12.4)') &
          'FAIL random itrial=', i, ' p,q,x,res=', p, q, x, res
        nfail = nfail + 1
      end if
    end do
    if (nfail == 0) then
      write (*, '(2x, i6, a)') NTRIAL + 12, " trials PASSED"
    else
      write (*, '(2x, i6, a)') nfail, " failures"
    end if
    write (*, *)
    nfail_total = nfail_total + nfail
  end subroutine test_find_a_cubic_root

  subroutine test_out_of_range(nfail_total)
    !! NaN must be propagated, and cos_acos must give the value at the nearest end outside [-1, 1].
    use, intrinsic :: ieee_arithmetic, only: IEEE_VALUE, IEEE_QUIET_NAN, IEEE_IS_NAN
    integer, intent(inout) :: nfail_total
    real(RK) :: nan, r(9), w(4)
    logical  :: ok(9)
    integer  :: i, nfail
    write (*, '(a)') "=== NaN and out of range ==="
    nan = IEEE_VALUE(nan, IEEE_QUIET_NAN)
    r = 0.0_RK
    w = 0.0_RK
    call cos_acos(nan, r(1), w(1), w(2))
    call cosh_acosh(nan, r(2), w(1), w(2))
    call sinh_asinh(nan, r(3), w(1))
    call find_a_cubic_root(-3.0_RK, nan, r(4), w(1), w(2), w(3), w(4))
    call find_a_cubic_root(3.0_RK, nan, r(5), w(1), w(2), w(3), w(4))
    call find_a_cubic_root(0.0_RK, nan, r(6), w(1), w(2), w(3), w(4))
    call find_a_cubic_root(nan, 1.0_RK, r(7), w(1), w(2), w(3), w(4))
    call cos_acos(-1.1_RK, r(8), w(1), w(2))
    call cos_acos(1.1_RK, r(9), w(1), w(2))
    ok(:7) = IEEE_IS_NAN(r(:7))
    ok(8:) = ABS(r(8:) - [0.5_RK, 1.0_RK]) <= EPSILON(1.0_RK)
    nfail = COUNT(.not. ok)
    do i = 1, SIZE(ok)
      if (.not. ok(i)) write (*, '(2x, a, i2, es12.4)') "FAIL case", i, r(i)
    end do
    if (nfail == 0) then
      write (*, '(2x, i6, a)') SIZE(ok), " trials PASSED"
    else
      write (*, '(2x, i6, a)') nfail, " failures"
    end if
    write (*, *)
    nfail_total = nfail_total + nfail
  end subroutine test_out_of_range

  !| Test of eigh3 with known eigenvalues, including degenerate and nearly degenerate ones.
  !
  !  The matrix is \(T=\sum_i\lambda_i v_iv_i^\top\) with random orthonormal \(v_i\).
  subroutine test_eigh3(tol, nfail_total)
    real(RK), intent(in)   :: tol
    !! Tolerance relative to the largest absolute eigenvalue.
    integer, intent(inout) :: nfail_total
    !! Number of failures, accumulated.
    integer, parameter     :: NTRIAL = 2000
    !! Number of trials of each spectrum.
    real(RK), parameter    :: SCL(4) = [1.0_RK, 1.0E-6_RK, 1.0E+6_RK, 1.0E-25_RK]
    !! Scales of the matrix. The squares underflow for the last one in single precision.
    real(RK) :: r(3), a, b, c, d, g
    integer  :: i, j, n
    n = 0
    write (*, '(a)') "=== eigh3 correctness ==="
    ! Exact cases
    call check_eigh3("zero", [0.0_RK, 0.0_RK, 0.0_RK], .false., tol, n, nfail_total)
    call check_eigh3("diagonal", [-3.0_RK, 1.0_RK, 2.0_RK], .false., tol, n, nfail_total)
    call check_eigh3("diagonal, double", [-1.0_RK, -1.0_RK, 2.0_RK], .false., tol, n, nfail_total)
    call check_eigh3("diagonal, triple", [2.0_RK, 2.0_RK, 2.0_RK], .false., tol, n, nfail_total)
    do i = 1, NTRIAL
      do j = 1, SIZE(SCL)
        call RANDOM_NUMBER(r)
        ! a: scale, b: smallest eigenvalue, c and d: gaps
        a = SCL(j)
        b = 2.0_RK * r(1) - 1.0_RK
        c = r(2) + 0.1_RK
        d = r(3) + 0.1_RK
        call check_eigh3("distinct", a * [b, b + c, b + c + d], .true., tol, n, nfail_total)
        call check_eigh3("double, smallest", a * [b, b, b + d], .true., tol, n, nfail_total)
        call check_eigh3("double, largest", a * [b, b + c, b + c], .true., tol, n, nfail_total)
        call check_eigh3("triple", a * [b, b, b], .true., tol, n, nfail_total)
        ! det(D) = 0, where the isolated eigenvalue changes
        call check_eigh3("equal gaps", a * [b, b + c, b + 2 * c], .true., tol, n, nfail_total)
        ! Small gaps, from 1E-1 to 1E-16
        g = 10.0_RK**(-1 - MOD(i, 16))
        call check_eigh3("nearly double, smallest", a * [b, b + g, b + g + d], .true., tol, n, nfail_total)
        call check_eigh3("nearly double, largest", a * [b, b + c, b + c + g], .true., tol, n, nfail_total)
        call check_eigh3("nearly triple", a * [b, b + g * c, b + g * (c + d)], .true., tol, n, nfail_total)
      end do
    end do
    if (n == 0) then
      write (*, '(2x, i6, a)') 4 + 8 * NTRIAL * SIZE(SCL), " trials PASSED"
    else
      write (*, '(2x, i6, a)') n, " failures"
    end if
    write (*, *)
  end subroutine test_eigh3

  !| Check the eigenvalues, their order, the residual and the orthonormality for one 3x3 matrix.
  subroutine check_eigh3(msg, ref, rotate, tol, n, nfail_total)
    character(*), intent(in) :: msg
    !! Name of the case.
    real(RK), intent(in)     :: ref(3)
    !! Eigenvalues in ascending order.
    logical, intent(in)      :: rotate
    !! Random eigenvectors if true, and the unit vectors otherwise.
    real(RK), intent(in)     :: tol
    !! Tolerance relative to the largest absolute eigenvalue.
    integer, intent(inout)   :: n
    !! Number of failures of eigh3.
    integer, intent(inout)   :: nfail_total
    !! Number of all failures.
    real(RK) :: Q(3, 3), T(3, 3), lam(3), U(3, 3), s, err(3)
    integer  :: i, j
    Q = 0.0_RK
    do i = 1, 3
      Q(i, i) = 1.0_RK
    end do
    if (rotate) call random_orthogonal(Q)
    T = 0.0_RK
    do i = 1, 3
      do j = 1, 3
        T(:, j) = T(:, j) + ref(i) * Q(:, i) * Q(j, i)
      end do
    end do
    T(2, 1) = T(1, 2); T(3, 1) = T(1, 3); T(3, 2) = T(2, 3)
    call eigh3(T, lam, U)
    s = MAXVAL(ABS(ref))
    if (s <= 0.0_RK) s = 1.0_RK
    err(1) = MAXVAL(ABS(lam - ref)) / s
    err(2) = 0.0_RK
    do i = 1, 3
      err(2) = MAX(err(2), MAXVAL(ABS(MATMUL(T, U(:, i)) - lam(i) * U(:, i))) / s)
    end do
    Q = MATMUL(TRANSPOSE(U), U)
    do i = 1, 3
      Q(i, i) = Q(i, i) - 1.0_RK
    end do
    err(3) = MAXVAL(ABS(Q))
    ! NaN is a failure
    if (ALL(lam == lam) .and. ALL(U == U) .and. ALL(err <= tol) .and. ALL(lam(1:2) <= lam(2:3) + tol * s)) return
    if (n < 10) then
      write (*, '(2x, 3a, 3es12.4)') "FAIL ", msg, " ref=", ref
      write (*, '(4x, a, 3es12.4)') "err(lam, residual, orthonormality)=", err
    end if
    n = n + 1
    nfail_total = nfail_total + 1
  end subroutine check_eigh3

  !| Test of eigh4 with known eigenvalues, including degenerate and nearly degenerate ones.
  !
  !  The matrix is \(K=\sum_i\lambda_i v_iv_i^\top\) with random orthonormal \(v_i\).
  subroutine test_eigh4(tol, nfail_total)
    real(RK), intent(in)   :: tol
    !! Tolerance relative to the largest absolute eigenvalue.
    integer, intent(inout) :: nfail_total
    !! Number of failures, accumulated.
    integer, parameter     :: NTRIAL = 2000
    !! Number of trials of each spectrum.
    real(RK), parameter    :: SCL(3) = [1.0_RK, 1.0E-6_RK, 1.0E+6_RK]
    !! Scales of the matrix.
    real(RK) :: r(4), a, g
    integer  :: i, j, n
    n = 0
    write (*, '(a)') "=== eigh4 correctness ==="
    ! Exact cases
    call check_eigh4("zero", [0.0_RK, 0.0_RK, 0.0_RK, 0.0_RK], .false., tol, n, nfail_total)
    call check_eigh4("diagonal", [-6.0_RK, 1.0_RK, 2.0_RK, 3.0_RK], .false., tol, n, nfail_total)
    call check_eigh4("diagonal, double pairs", [-1.0_RK, -1.0_RK, 1.0_RK, 1.0_RK], .false., tol, n, nfail_total)
    call check_eigh4("diagonal, triple", [-1.0_RK, -1.0_RK, -1.0_RK, 3.0_RK], .false., tol, n, nfail_total)
    call check_eigh4("diagonal, quadruple", [2.0_RK, 2.0_RK, 2.0_RK, 2.0_RK], .false., tol, n, nfail_total)
    do i = 1, NTRIAL
      do j = 1, SIZE(SCL)
        call RANDOM_NUMBER(r)
        ! r = (offset, gap, gap, gap). The matrix is not traceless in general.
        r(1) = 2.0_RK * r(1) - 1.0_RK
        r(2:4) = r(2:4) + 0.1_RK
        a = SCL(j)
        call check_eigh4("distinct", a * spectrum(r(1), r(2), r(3), r(4)), .true., tol, n, nfail_total)
        ! One gap is 0
        call check_eigh4("double, smallest", a * spectrum(r(1), 0.0_RK, r(3), r(4)), .true., tol, n, nfail_total)
        call check_eigh4("double, middle", a * spectrum(r(1), r(2), 0.0_RK, r(4)), .true., tol, n, nfail_total)
        call check_eigh4("double, largest", a * spectrum(r(1), r(2), r(3), 0.0_RK), .true., tol, n, nfail_total)
        ! Two gaps are 0. The double pairs appear for a pair of molecules with one atom.
        call check_eigh4("double pairs", a * spectrum(r(1), 0.0_RK, r(3), 0.0_RK), .true., tol, n, nfail_total)
        call check_eigh4("triple, smallest", a * spectrum(r(1), 0.0_RK, 0.0_RK, r(4)), .true., tol, n, nfail_total)
        call check_eigh4("triple, largest", a * spectrum(r(1), r(2), 0.0_RK, 0.0_RK), .true., tol, n, nfail_total)
        ! All the gaps are 0
        call check_eigh4("quadruple", a * spectrum(r(1), 0.0_RK, 0.0_RK, 0.0_RK), .true., tol, n, nfail_total)
        ! Two of the gaps are equal, where the point of the division changes
        call check_eigh4("equal gaps", a * spectrum(r(1), r(2), r(2), r(4)), .true., tol, n, nfail_total)
        ! Small gaps, from 1E-1 to 1E-16
        g = 10.0_RK**(-1 - MOD(i, 16))
        call check_eigh4("nearly double", a * spectrum(r(1), r(2), g, r(4)), .true., tol, n, nfail_total)
        call check_eigh4("nearly double pairs", a * spectrum(r(1), g, r(3), g * r(4)), .true., tol, n, nfail_total)
        call check_eigh4("nearly triple, smallest", a * spectrum(r(1), g, g * r(3), r(4)), .true., tol, n, nfail_total)
        call check_eigh4("nearly triple, largest", a * spectrum(r(1), r(2), g, g * r(4)), .true., tol, n, nfail_total)
        call check_eigh4("nearly quadruple", a * spectrum(r(1), g, g * r(3), g * r(4)), .true., tol, n, nfail_total)
      end do
    end do
    if (n == 0) then
      write (*, '(2x, i6, a)') 5 + 14 * NTRIAL * SIZE(SCL), " trials PASSED"
    else
      write (*, '(2x, i6, a)') n, " failures"
    end if
    write (*, *)
  end subroutine test_eigh4

  !| Eigenvalues from the smallest one and the gaps.
  pure function spectrum(l1, g1, g2, g3) result(res)
    real(RK), intent(in) :: l1
    !! The smallest eigenvalue.
    real(RK), intent(in) :: g1
    !! Gap between the 1st and the 2nd.
    real(RK), intent(in) :: g2
    !! Gap between the 2nd and the 3rd.
    real(RK), intent(in) :: g3
    !! Gap between the 3rd and the 4th.
    real(RK) :: res(4)
    !! Eigenvalues in ascending order.
    res(1) = l1
    res(2) = res(1) + g1
    res(3) = res(2) + g2
    res(4) = res(3) + g3
  end function spectrum

  !| Check the eigenvalues, their order, the residual and the orthonormality for one matrix.
  subroutine check_eigh4(msg, ref, rotate, tol, n, nfail_total)
    character(*), intent(in) :: msg
    !! Name of the case.
    real(RK), intent(in)     :: ref(4)
    !! Eigenvalues in ascending order.
    logical, intent(in)      :: rotate
    !! Random eigenvectors if true, and the unit vectors otherwise.
    real(RK), intent(in)     :: tol
    !! Tolerance relative to the largest absolute eigenvalue.
    integer, intent(inout)   :: n
    !! Number of failures of eigh4.
    integer, intent(inout)   :: nfail_total
    !! Number of all failures.
    real(RK) :: Q(4, 4), A(4, 4), K(10), lam(4), V(4, 4), W(eigh4_worksize()), s, err(3)
    integer  :: i, j, l
    Q = 0.0_RK
    do i = 1, 4
      Q(i, i) = 1.0_RK
    end do
    if (rotate) call random_orthogonal(Q)
    A = 0.0_RK
    do i = 1, 4
      do j = 1, 4
        A(:, j) = A(:, j) + ref(i) * Q(:, i) * Q(j, i)
      end do
    end do
    l = 0
    do i = 1, 4
      do j = i, 4
        l = l + 1
        K(l) = A(i, j)
        A(j, i) = A(i, j)
      end do
    end do
    call eigh4(K, lam, V, W)
    s = MAXVAL(ABS(ref))
    if (s <= 0.0_RK) s = 1.0_RK
    err(1) = MAXVAL(ABS(lam - ref)) / s
    err(2) = 0.0_RK
    do i = 1, 4
      err(2) = MAX(err(2), MAXVAL(ABS(MATMUL(A, V(:, i)) - lam(i) * V(:, i))) / s)
    end do
    Q = MATMUL(TRANSPOSE(V), V)
    do i = 1, 4
      Q(i, i) = Q(i, i) - 1.0_RK
    end do
    err(3) = MAXVAL(ABS(Q))
    ! NaN is a failure
    if (ALL(lam == lam) .and. ALL(V == V) .and. ALL(err <= tol) .and. ALL(lam(1:3) <= lam(2:4) + tol * s)) return
    if (n < 10) then
      write (*, '(2x, 3a, 4es12.4)') "FAIL ", msg, " ref=", ref
      write (*, '(4x, a, 3es12.4)') "err(lam, residual, orthonormality)=", err
    end if
    n = n + 1
    nfail_total = nfail_total + 1
  end subroutine check_eigh4

  !| Test of null2 and null3, including nearly parallel and nearly dependent vectors.
  subroutine test_null_space(tol, nfail_total)
    real(RK), intent(in)   :: tol
    !! Tolerance of the inner products for the unit vectors.
    integer, intent(inout) :: nfail_total
    !! Number of failures, accumulated.
    integer, parameter     :: NTRIAL = 20000
    !! Number of trials.
    real(RK) :: Q(4, 4), c(4, 3), q3(4), g, r(3)
    integer  :: i, n
    logical  :: ok
    n = 0
    write (*, '(a)') "=== null2, null3 correctness ==="
    do i = 1, NTRIAL
      call random_orthogonal(Q)
      call RANDOM_NUMBER(r)
      r = r + 0.1_RK
      ! Angles from 1E-1 to 1E-16
      g = 10.0_RK**(-1 - MOD(i, 16))
      c(:, 1) = Q(:, 1)
      ! General
      c(:, 2) = r(1) * Q(:, 1) + r(2) * Q(:, 2)
      c(:, 3) = r(3) * Q(:, 1) - r(1) * Q(:, 2) + r(2) * Q(:, 3)
      call check_null_space("general", c, tol, n, nfail_total)
      ! The first two are nearly parallel or antiparallel
      c(:, 2) = SIGN(1.0_RK, r(1) - 0.6_RK) * Q(:, 1) + g * Q(:, 2)
      call check_null_space("nearly parallel, 1 and 2", c, tol, n, nfail_total)
      ! The third one is nearly in the plane of the others
      c(:, 2) = r(1) * Q(:, 1) + r(2) * Q(:, 2)
      c(:, 3) = r(2) * Q(:, 1) + r(3) * Q(:, 2) + g * Q(:, 3)
      call check_null_space("nearly dependent, 3", c, tol, n, nfail_total)
      ! All are nearly parallel
      c(:, 2) = Q(:, 1) + g * Q(:, 2)
      c(:, 3) = Q(:, 1) + g * r(1) * Q(:, 2) + g * r(2) * Q(:, 3)
      call check_null_space("nearly parallel, all", c, tol, n, nfail_total)
    end do
    ! No circle for a zero vector and for parallel vectors
    c = 0.0_RK
    c(1, 1) = 1.0_RK
    call null3(c(1, 1), c(1, 2), c(1, 3), q3, ok)
    if (ok .or. ANY(ABS(q3) > 0.0_RK)) n = n + 1
    call null3(c(1, 2), c(1, 1), c(1, 3), q3, ok)
    if (ok .or. ANY(ABS(q3) > 0.0_RK)) n = n + 1
    c(1, 2) = -2.0_RK
    c(2, 3) = 1.0_RK
    call null3(c(1, 1), c(1, 2), c(1, 3), q3, ok)
    if (ok .or. ANY(ABS(q3) > 0.0_RK)) n = n + 1
    ! The circle exists, but the third vector is dependent
    c(3, 2) = 1.0_RK
    c(:, 3) = [1.0_RK, 0.0_RK, 1.0_RK, 0.0_RK]
    call null3(c(1, 1), c(1, 2), c(1, 3), q3, ok)
    if (ok .or. ANY(ABS(q3) > 0.0_RK)) n = n + 1
    if (n == 0) then
      write (*, '(2x, i6, a)') 4 * NTRIAL + 4, " trials PASSED"
    else
      write (*, '(2x, i6, a)') n, " failures"
      nfail_total = MAX(nfail_total, 1)
    end if
    write (*, *)
  end subroutine test_null_space

  !| Check the orthonormality of the results of null2 and null3 and their orthogonality to the inputs.
  subroutine check_null_space(msg, c, tol, n, nfail_total)
    character(*), intent(in) :: msg
    !! Name of the case.
    real(RK), intent(in)     :: c(4, 3)
    !! The vectors.
    real(RK), intent(in)     :: tol
    !! Tolerance of the inner products for the unit vectors.
    integer, intent(inout)   :: n
    !! Number of failures of null2 and null3.
    integer, intent(inout)   :: nfail_total
    !! Number of all failures.
    real(RK) :: u(4, 3), ns(4, 2), G(2, 2), q(4), err(4)
    integer  :: i
    logical  :: ok2, ok3
    do i = 1, 3
      u(:, i) = c(:, i) / SQRT(SUM(c(:, i)**2))
    end do
    call null2(c(1, 1), c(1, 2), ns, ok2)
    call null3(c(1, 1), c(1, 2), c(1, 3), q, ok3)
    G = MATMUL(TRANSPOSE(ns), ns)
    G(1, 1) = G(1, 1) - 1.0_RK
    G(2, 2) = G(2, 2) - 1.0_RK
    err(1) = MAXVAL(ABS(G))
    err(2) = MAXVAL(ABS(MATMUL(TRANSPOSE(u(:, 1:2)), ns)))
    err(3) = ABS(SUM(q**2) - 1.0_RK)
    err(4) = MAXVAL(ABS(MATMUL(TRANSPOSE(u), q)))
    ! ok can be false only if the vectors are dependent in the working precision
    if (.not. ok2) err(1:2) = 0.0_RK
    if (.not. ok3) err(3:4) = 0.0_RK
    if (msg == "general" .and. .not. ok3) err = HUGE(err)
    ! NaN is a failure
    if (ALL(ns == ns) .and. ALL(q == q) .and. ALL(err <= tol)) return
    if (n < 10) then
      write (*, '(2x, 2a)') "FAIL ", msg
      write (*, '(4x, a, 4es12.4)') "err(null2, null2, null3, null3)=", err
    end if
    n = n + 1
    nfail_total = nfail_total + 1
  end subroutine check_null_space

  !| Test of det3 for all the orders of the first column, including tiny elements.
  !
  !  The first column has elements of 1, \(g\) and \(g^2\) in all the orders, so every row is the pivot once.
  !  The reference is the cofactor expansion by the first column.
  subroutine test_det3(tol, nfail_total)
    real(RK), intent(in)   :: tol
    !! Absolute tolerance. The elements are not larger than 1.
    integer, intent(inout) :: nfail_total
    !! Number of failures, accumulated.
    integer, parameter     :: NTRIAL = 20000
    !! Number of trials.
    integer, parameter     :: P(3, 6) = RESHAPE([1, 2, 3, 1, 3, 2, 2, 1, 3, 2, 3, 1, 3, 1, 2, 3, 2, 1], [3, 6])
    !! Permutations.
    real(RK) :: A(3, 3), w(9), g, ref
    integer  :: i, n
    n = 0
    write (*, '(a)') "=== det3 correctness ==="
    do i = 1, NTRIAL
      call RANDOM_NUMBER(A)
      A = 2 * A - 1.0_RK
      g = 10.0_RK**(-MOD(i / 6, 16))
      A(P(:, 1 + MOD(i, 6)), 1) = [1.0_RK, g, g * g]
      ref = A(1, 1) * (A(2, 2) * A(3, 3) - A(3, 2) * A(2, 3)) &
            - A(2, 1) * (A(1, 2) * A(3, 3) - A(3, 2) * A(1, 3)) &
            + A(3, 1) * (A(1, 2) * A(2, 3) - A(2, 2) * A(1, 3))
      call det3(A(1, 1), A(1, 2), A(1, 3), A(2, 1), A(2, 2), A(2, 3), A(3, 1), A(3, 2), A(3, 3), w)
      if (.not. ABS(w(1) - ref) <= tol) n = n + 1
    end do
    if (n == 0) then
      write (*, '(2x, i6, a)') NTRIAL, " trials PASSED"
    else
      write (*, '(2x, i6, a)') n, " failures"
      nfail_total = nfail_total + n
    end if
    write (*, *)
  end subroutine test_det3

  !| Random orthogonal matrix by the Gram-Schmidt method.
  subroutine random_orthogonal(Q)
    real(RK), intent(inout) :: Q(:, :)
    !! Orthogonal matrix. The shape must be square.
    real(RK) :: s
    integer  :: i, j, l
    do i = 1, SIZE(Q, 2)
      do
        call RANDOM_NUMBER(Q(:, i))
        Q(:, i) = Q(:, i) - 0.5_RK
        do l = 1, 3   ! repeated for the orthogonality
          do j = 1, i - 1
            Q(:, i) = Q(:, i) - DOT_PRODUCT(Q(:, i), Q(:, j)) * Q(:, j)
          end do
          if (l == 1) s = SQRT(SUM(Q(:, i)**2))
          if (s < 0.01_RK) exit   ! almost dependent on the others, try again
          Q(:, i) = Q(:, i) / SQRT(SUM(Q(:, i)**2))
        end do
        if (s >= 0.01_RK) exit
      end do
    end do
  end subroutine random_orthogonal

end program main
