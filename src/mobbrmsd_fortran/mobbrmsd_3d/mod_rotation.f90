!| Rotation module for the 3D mobbrmsd driver.
!
!  Unconstrained optimal rotation:
!    sdmin_worksize, estimate_rcmax, estimate_sdmin,
!    rotation_worksize, estimate_rotation
!  (Coutsias et al. doi:10.1002/jcc.25802)
module mod_rotation
  use mod_params, only: IK, RK
  implicit none
  private

  ! --- unconstrained rotation ---
  public :: sdmin_worksize
  public :: estimate_rcmax
  public :: estimate_sdmin
  public :: rotation_worksize
  public :: estimate_rotation

  ! --- constants (unconstrained rotation) ---
  real(RK), parameter :: ZERO       = 0.0_RK
  real(RK), parameter :: QUARTER    = 0.25_RK
  real(RK), parameter :: HALF       = 0.5_RK
  real(RK), parameter :: ONE        = 1.0_RK
  real(RK), parameter :: TWO        = 2.0_RK
  real(RK), parameter :: THREE      = 3.0_RK
  real(RK), parameter :: FOUR       = 4.0_RK
  real(RK), parameter :: SIX        = 6.0_RK
  real(RK), parameter :: EIGHT      = 8.0_RK
  real(RK), parameter :: SIXTEEN    = 16.0_RK
  real(RK), parameter :: ONETHIRD   = 1.0_RK / 3.0_RK
  real(RK), parameter :: ONESIX     = 1.0_RK / 6.0_RK
  real(RK), parameter :: ONEQUARTER = 0.25_RK
  real(RK), parameter :: ONEEIGHT   = 0.125_RK
  real(RK), parameter :: EIGHTNINE  = 8.0_RK / 9.0_RK
  real(RK), parameter :: TWOTHIRD   = 2.0_RK / 3.0_RK
  real(RK), parameter :: FOURTHIRD  = 4.0_RK / 3.0_RK
  real(RK), parameter :: SQRT2      = SQRT(2.0_RK)
  real(RK), parameter :: SQRT3      = SQRT(3.0_RK)
  real(RK), parameter :: HALFSQRT3  = HALF * SQRT3
  real(RK), parameter :: PI         = acos(-ONE)
#ifdef USE_REAL32
  real(RK), parameter :: THRESHOLD  = 1.0E-6_RK
  real(RK), parameter :: DEGENERACY = 1.0E-3_RK
  real(RK), parameter :: JACOBI_EPS = 1.0E-7_RK
#else
  real(RK), parameter :: THRESHOLD  = 1.0E-12_RK
  real(RK), parameter :: DEGENERACY = 1.0E-6_RK
  real(RK), parameter :: JACOBI_EPS = 1.0E-15_RK
#endif
  integer(IK), parameter :: MAXITER   = 10_IK
  integer(IK), parameter :: MAX_SWEEP = 50_IK

contains

! --- Unconstrained rotation routines ---

!| Inquire function for memory size of estimate_sdmin.
  pure elemental function sdmin_worksize() result(res)
    integer(IK) :: res
    res = 9
  end function sdmin_worksize

!| Compute max_R tr[RC].
  pure subroutine estimate_rcmax(g, cov, w)
    real(RK), intent(in)    :: g, cov(*)
    real(RK), intent(inout) :: w(*)
    call find_lambda_max(g, cov, w)
  end subroutine estimate_rcmax

!| Compute SD min = g - 2 * max_R tr[RC].
  pure subroutine estimate_sdmin(g, cov, w)
    real(RK), intent(in)    :: g, cov(*)
    real(RK), intent(inout) :: w(*)
    call find_lambda_max(g, cov, w)
    w(1) = g - TWO * w(1)
  end subroutine estimate_sdmin

!| Inquire function for memory size of estimate_rotation.
  pure elemental function rotation_worksize() result(res)
    integer(IK) :: res
    res = 17
  end function rotation_worksize

!| Compute the rotation matrix minimising tr[CR], given cov = YX^T.
  pure subroutine estimate_rotation(g, cov, rot, w)
    real(RK), intent(in)    :: g, cov(*)
    real(RK), intent(inout) :: rot(*), w(*)
    integer(IK), parameter  :: q0 = 1, q1 = 2, q2 = 3, q3 = 4, ww = 15
    integer(IK), parameter  :: a00 = 5
    integer(IK), parameter  :: a10 = 6, a11 = 7
    integer(IK), parameter  :: a20 = 8, a21 = 9, a22 = 10
    integer(IK), parameter  :: a30 = 11, a31 = 12, a32 = 13, a33 = 14
    integer(IK), parameter  :: p01 = 1, m01 = 2, p2d = 3, m2d = 4
    integer(IK), parameter  :: abs00 = 1, abs11 = 2, abs22 = 2, abs33 = 1
    integer(IK), parameter  :: v11 = 5, v21 = 6, v31 = 7, v41 = 8
    integer(IK), parameter  :: v22 = 9, v32 = 10, v42 = 11, v33 = 12, v43 = 13, v44 = 14
    if (g < THRESHOLD) then
      rot(1) = ONE;  rot(2) = ZERO; rot(3) = ZERO
      rot(4) = ZERO; rot(5) = ONE;  rot(6) = ZERO
      rot(7) = ZERO; rot(8) = ZERO; rot(9) = ONE
      return
    end if
    call find_lambda_max(g, cov, w)
    w(p2d) = cov(9) - w(1)
    w(m2d) = -cov(9) - w(1)
    w(p01) = cov(1) + cov(5)
    w(m01) = cov(1) - cov(5)
    w(a00) = w(p2d) + w(p01)
    w(a11) = w(m2d) + w(m01)
    w(a22) = w(m2d) - w(m01)
    w(a33) = w(p2d) - w(p01)
    w(a10) = cov(8) - cov(6)
    w(a20) = cov(3) - cov(7);  w(a21) = cov(2) + cov(4)
    w(a30) = cov(4) - cov(2);  w(a31) = cov(7) + cov(3);  w(a32) = cov(6) + cov(8)
    w(abs00) = ABS(w(a00))
    w(abs22) = ABS(w(a22))
    if (w(abs00) > w(abs22)) then
      w(abs11) = ABS(w(a11))
      if (w(abs00) > w(abs11)) then
        call find_null_vector(w(a00), w(a10), w(a11), w(a20), w(a21), w(a22), w(a30), w(a31), w(a32), w(a33), &
            &                 w(q0), w(q1), w(q2), w(q3), w(ww))
      else
        call find_null_vector(w(a11), w(a10), w(a00), w(a21), w(a20), w(a22), w(a31), w(a30), w(a32), w(a33), &
            &                 w(q1), w(q0), w(q2), w(q3), w(ww))
      end if
    else
      w(abs33) = ABS(a33)
      if (w(abs22) > w(abs33)) then
        call find_null_vector(w(a22), w(a21), w(a11), w(a20), w(a10), w(a00), w(a32), w(a31), w(a30), w(a33), &
            &                 w(q2), w(q1), w(q0), w(q3), w(ww))
      else
        call find_null_vector(w(a33), w(a31), w(a11), w(a32), w(a21), w(a22), w(a30), w(a10), w(a20), w(a00), &
            &                 w(q3), w(q1), w(q2), w(q0), w(ww))
      end if
    end if
    w(v11) = w(q0) * w(q0)
    w(v22) = w(q1) * w(q1)
    w(v33) = w(q2) * w(q2)
    w(v44) = w(q3) * w(q3)
    w(q0) = w(q0) * SQRT2
    w(q1) = w(q1) * SQRT2
    w(q2) = w(q2) * SQRT2
    w(q3) = w(q3) * SQRT2
    w(v21) = w(q0) * w(q1)
    w(v31) = w(q0) * w(q2)
    w(v41) = w(q0) * w(q3)
    w(v32) = w(q1) * w(q2)
    w(v42) = w(q1) * w(q3)
    w(v43) = w(q2) * w(q3)
    rot(1) = w(v11) + w(v22) - w(v33) - w(v44)
    rot(2) = w(v32) - w(v41)
    rot(3) = w(v42) + w(v31)
    rot(4) = w(v32) + w(v41)
    rot(5) = w(v11) - w(v22) + w(v33) - w(v44)
    rot(6) = w(v43) - w(v21)
    rot(7) = w(v42) - w(v31)
    rot(8) = w(v43) + w(v21)
    rot(9) = w(v11) - w(v22) - w(v33) + w(v44)
  end subroutine estimate_rotation

! --- private helpers ---

  pure subroutine find_lambda_max(g, cov, w)
    real(RK), intent(in)    :: g, cov(*)
    real(RK), intent(inout) :: w(*)
    integer(IK), parameter  :: x = 1, a = 2, b = 3, sr = 4
    integer(IK), parameter  :: d11 = 4, d22 = 5, d33 = 6, d21 = 7, d31 = 8, d32 = 9
    integer(IK), parameter  :: p = 3, r = 2, q = 1, rr = 5
    integer(IK), parameter  :: w1 = 5, w2 = 6, w3 = 7, w4 = 8, w5 = 9
    if (g < THRESHOLD) then
      w(x) = ZERO;  return
    end if
    call det3(cov(1), cov(2), cov(3), cov(4), cov(5), cov(6), cov(7), cov(8), cov(9), w(q))
    w(d11) = cov(1) * cov(1) + cov(2) * cov(2) + cov(3) * cov(3)
    w(d22) = cov(4) * cov(4) + cov(5) * cov(5) + cov(6) * cov(6)
    w(d33) = cov(7) * cov(7) + cov(8) * cov(8) + cov(9) * cov(9)
    w(d21) = cov(4) * cov(1) + cov(5) * cov(2) + cov(6) * cov(3)
    w(d31) = cov(7) * cov(1) + cov(8) * cov(2) + cov(9) * cov(3)
    w(d32) = cov(4) * cov(7) + cov(5) * cov(8) + cov(6) * cov(9)
    w(p) = w(d22) + w(d33)
    w(r) = w(d11) + w(p)
    if (w(r) < THRESHOLD) then
      w(x) = ZERO;  return
    end if
    w(p) = w(p) * w(d11)
    w(d22) = w(d22) * w(d33)
    w(d21) = w(d21) * w(d21)
    w(d31) = w(d31) * w(d31)
    w(d32) = w(d32) * w(d32)
    if ((w(d21) > w(d31)) .and. (w(d21) > w(d32))) then
      w(d31) = w(d31) + w(d32)
      w(d21) = w(d21) + w(d31)
    elseif ((w(d31) > w(d21)) .and. (w(d31) > w(d32))) then
      w(d21) = w(d21) + w(d32)
      w(d21) = w(d21) + w(d31)
    else
      w(d21) = w(d21) + w(d31)
      w(d21) = w(d21) + w(d32)
    end if
    w(p) = w(p) + w(d22) - w(d21)
    w(sr) = SQRT(w(r))
    w(rr) = FOUR / (w(r) * w(r))
    w(a) = -TWO * w(q) * w(rr) * w(sr)
    w(b) = ONE - w(p) * w(rr)
    call find_a_quartic_root(w(a), w(b), w(x), w(w1), w(w2), w(w3), w(w4), w(w5))
    w(x) = w(x) * w(sr)
  end subroutine find_lambda_max

  pure elemental subroutine find_a_quartic_root(a, b, x, w1, w2, w3, w4, w5)
    real(RK), intent(in)    :: a, b
    real(RK), intent(inout) :: x, w1, w2, w3, w4, w5
    real(RK), parameter     :: ONESQRT3     = ONE / SQRT3
    real(RK), parameter     :: ONESIX_LCL   = ONE / SIX
    real(RK), parameter     :: QUARTERSQRT3 = QUARTER * SQRT3
    real(RK), parameter     :: TWOTHIRD_LCL = TWO / THREE
    real(RK), parameter     :: CONST = -5.0_RK * SQRT3 / 36.0_RK + ONESQRT3
    integer(IK)             :: i
    if (ABS(a) < THRESHOLD) then
      x = SQRT(ONE + SQRT(MAX(ONE - b, ZERO)));  return
    end if
    call find_a_cubic_root(-ONE, QUARTER * a, x, w1, w2, w3, w4)
    w5 = x * x
    w5 = w5 * (w5 - TWO) + a * x + b
    i = MERGE(1_IK, 0_IK, THRESHOLD + w5 > ZERO)
    if (x < ONESQRT3) then
      call find_a_cubic_root(QUARTERSQRT3 * a - TWOTHIRD_LCL, &
          &                   QUARTER * (a + SQRT3 * b) + CONST, x, w1, w2, w3, w4)
    else
      w1 = ONE / x
      w2 = HALF * x - ONESIX_LCL * w1
      w3 = w2 * w2
      w4 = w5 * w1
      w5 = x - w2
      call find_a_cubic_root(-THREE * w3, QUARTER * (w4 + EIGHT * w2 * w3), x, w1, w2, w3, w4)
      x = x + w5
    end if
    if (i > 0) return
    do i = 1, MAXITER
      w1 = x * x
      w2 = -TWO + w1
      w3 = w2 * w1 + a * x + b
      if (ABS(w3) < THRESHOLD) exit
      w2 = a + TWO * x * (w2 + w1)
      if (ABS(w2) < THRESHOLD) exit
      w1 = w3 / w2
      x = x - w1
      if (ABS(w1) < THRESHOLD) exit
    end do
  end subroutine find_a_quartic_root

#include "find_cubic_root.f90"

#include "find_null_vector.f90"

#include "det3.f90"

#include "cos_acos.f90"
#include "cosh_acosh.f90"
#include "sinh_asinh.f90"

#include "invcbrt.f90"

end module mod_rotation

