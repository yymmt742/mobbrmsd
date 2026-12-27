!| Unit tests for mobbrmsd_3d primitive subroutines:
!  invcbrt, cos_acos, cosh_acosh, sinh_asinh, find_a_cubic_root.
!
!  Each subroutine is included directly so it can be tested in isolation,
!  without going through mod_constrained_rotation.
module mod_prim_test
  use mod_kinds
  use mod_params, only: RK, IK
  implicit none
  private
  public :: cos_acos, cosh_acosh, sinh_asinh, invcbrt, find_a_cubic_root
  real(RK), parameter    :: ZERO = 0.0_RK
  real(RK), parameter    :: ONE = 1.0_RK
  real(RK), parameter    :: TWO = 2.0_RK
  real(RK), parameter    :: THREE = 3.0_RK
  real(RK), parameter    :: ONETHIRD = 1.0_RK / 3.0_RK
#ifdef USE_REAL32
  real(RK), parameter    :: THRESHOLD = 1E-6_RK
#else
  real(RK), parameter    :: THRESHOLD = 1E-12_RK
#endif
  integer(IK), parameter :: MAXITER = 10
contains
#include "invcbrt.f90"
#include "cos_acos.f90"
#include "cosh_acosh.f90"
#include "sinh_asinh.f90"
#include "find_cubic_root.f90"
end module mod_prim_test

program main
  use mod_kinds
  use mod_params, only: RK, IK
  use mod_prim_test
  implicit none
#ifdef USE_REAL32
  real(RK), parameter :: TOL_TRIG = 1.0E-4_RK
  real(RK), parameter :: TOL_INVCB = 1.0E-3_RK
#else
  real(RK), parameter :: TOL_TRIG = 1.0E-10_RK
  real(RK), parameter :: TOL_INVCB = 1.0E-7_RK
#endif
  integer :: nfail_total
  nfail_total = 0
  call test_invcbrt(TOL_INVCB, nfail_total)
  call test_cos_acos(TOL_TRIG, nfail_total)
  call test_cosh_acosh(TOL_TRIG, nfail_total)
  call test_sinh_asinh(TOL_TRIG, nfail_total)
  call test_find_a_cubic_root(TOL_TRIG, TOL_INVCB, nfail_total)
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
      write (*, '(2x, i6, a)') NTRIAL + 9, " trials PASSED"
    else
      write (*, '(2x, i6, a)') nfail, " failures"
    end if
    write (*, *)
    nfail_total = nfail_total + nfail
  end subroutine test_find_a_cubic_root

end program main
