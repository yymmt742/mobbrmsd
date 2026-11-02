!| Find one real root of the depressed cubic \(t^3 + p\,t + q = 0\).
!
!  Strategy by discriminant sign:
!    \(p \approx 0\):  \(t = -q^{1/3}\) (via invcbrt).
!    \(q \approx 0\):  \(t = \sqrt{-p}\) (p<0) or \(t = \sqrt{p}\) (p>0).
!    \(p < 0\) (three real roots): trigonometric method when \(\rho^3 \ge |q|/2\),
!      hyperbolic (\cosh) otherwise.
!    \(p > 0\) (one real root): hyperbolic (\sinh) method.
!
!  Workspace w1..w4 are overwritten.
  pure subroutine find_a_cubic_root(p, q, x, w1, w2, w3, w4)
    real(RK), intent(in)    :: p, q
    real(RK), intent(inout) :: x, w1, w2, w3, w4
    if (ABS(p) < THRESHOLD) then
      if (ABS(q) < THRESHOLD) then
        x = ZERO
      else
        call invcbrt(q, x, w1)
        x = -ONE / x
      end if
      return
    elseif (ABS(q) < THRESHOLD) then
      if (p < ZERO) then
        x = SQRT(-p)
      else
        x = SQRT(p)
      end if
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
  end subroutine find_a_cubic_root
