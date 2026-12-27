!| Compute \(\sinh(\mathrm{arcsinh}(x)/3)\) for any real \(x\).
!
!  Solves \(4t^3 + 3t = x\) for \(t = \sinh(\mathrm{arcsinh}(x)/3)\),
!  using the hyperbolic triple-angle identity \(\sinh(3u) = 4\sinh^3(u) + 3\sinh(u)\).
!
!  Used in \texttt{find\_a\_cubic\_root} for the \(p > 0\) branch (one real root).
!  The unique real root of \(t^3 + pt + q = 0\) with \(p > 0\) is
!  \(t = -2\sqrt{p/3}\,\sinh\!\bigl(\mathrm{arcsinh}(x_0)/3\bigr)\)
!  where \(x_0 = 3q\,/\,(p \cdot 2\sqrt{p/3})\).
!
!  Implementation: linear approximation \(t \approx x/3\) for \(|x| \le 1.3\),
!  \texttt{invcbrt}-based asymptotic for larger \(|x|\),
!  followed by Newton steps \(t \leftarrow t - (4t^3+3t-x)/(12t^2+3)\)
!  until \(|\Delta t| < \text{THRESHOLD}\), up to 10 iterations.
!
!  No domain restriction.  Requires \texttt{invcbrt} and \texttt{THRESHOLD}
!  to be in module scope.
  pure elemental subroutine sinh_asinh(x, res, yy)
    real(RK), intent(in)    :: x
    real(RK), intent(inout) :: res, yy
    integer                 :: i
    yy = x * x
    if (yy < 1.69_RK) then ! 1.3^2
      res = x * (1.0_RK / 3.0_RK) - x * yy * (4.0_RK / 81.0_RK)
    else
      ! yy = x**(-1/3)
      call invcbrt(x, yy, res)
      ! res = 2**(-2/3) * x**(1/3) - 2**(-4/3) * x**(-1/3)
      res = 0.6299605249474366_RK / yy - 0.3968502629920499_RK * yy
    end if
    do i = 1, 10
      yy = res * res
      yy = ((4.0_RK * yy + 3.0_RK) * res - x) / (12.0_RK * yy + 3.0_RK)
      res = res - yy
      if (ABS(yy) < THRESHOLD) return
    end do
  end subroutine sinh_asinh

