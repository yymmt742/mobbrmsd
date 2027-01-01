!| Find one real root of the depressed cubic \(t^3 + p\,t + q = 0\).
!
!  Strategy by discriminant sign:
!    \(p \approx 0\):  \(t = -q^{1/3}\) (via invcbrt).
!    \(p < 0\), \(q \approx 0\):  \(t = \sqrt{-p}\).
!    \(p < 0\): trigonometric method when \(\rho^3 \ge |q|/2\) with \(\rho=\sqrt{-p/3}\) (three real roots),
!      hyperbolic (\(\cosh\)) otherwise.
!    \(p > 0\) (one real root): hyperbolic (\(\sinh\)) method, also for \(q \approx 0\), where \(t \approx -q/p\).
!
!  Workspace w1..w4 are overwritten.
!
!  The primitives are included as internal procedures, so nothing is required in the scope of the includer.
  pure subroutine find_a_cubic_root(p, q, x, w1, w2, w3, w4)
    use mod_params, only: RK, R4, ZERO => RZERO, ONE => RONE, TWO => RTWO
    implicit none
    real(RK), intent(in)    :: p, q
    real(RK), intent(inout) :: x, w1, w2, w3, w4
    real(RK), parameter     :: THREE = 3.0_RK
    real(RK), parameter     :: ONETHIRD = 1.0_RK / 3.0_RK
    real(RK), parameter     :: THRESHOLD = MERGE(1.0E-6_RK, 1.0E-12_RK, RK == R4)
    if (ABS(p) < THRESHOLD) then
      if (ABS(q) < THRESHOLD) then
        x = ZERO
      else
        call invcbrt(q, x, w1)
        x = -ONE / x
      end if
      return
    elseif (p < ZERO .and. ABS(q) < THRESHOLD) then
      x = SQRT(-p)
    elseif (p < ZERO) then
      w1 = TWO * SQRT(p * (-ONETHIRD))
      w2 = -ONETHIRD * p * w1
      if (w2 < ABS(q)) then
        if (q < ZERO) then
          w2 = -w2 / q
          call cosh_acosh(w2, x, w3, w4)
          x = w1 * x
        else
          w2 = w2 / q
          call cosh_acosh(w2, x, w3, w4)
          x = -w1 * x
        end if
      else
        w2 = -q / w2
        call cos_acos(w2, x, w3, w4)
        x = w1 * x
      end if
    else
      w1 = TWO * SQRT(ONETHIRD * p)
      w2 = THREE * q / (p * w1)
      call sinh_asinh(w2, x, w3)
      x = -w1 * x
    end if
  contains
#include "invcbrt.f90"
#include "cos_acos.f90"
#include "cosh_acosh.f90"
#include "sinh_asinh.f90"
  end subroutine find_a_cubic_root
