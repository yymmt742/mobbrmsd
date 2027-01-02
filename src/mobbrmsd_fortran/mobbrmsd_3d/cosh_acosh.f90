!| Compute \(\cosh(\mathrm{arccosh}(1/x)/3)\) for \(x \in (0, 1]\).
!
!  Solves \(4t^3 - 3t = 1/x\) for \(t = \cosh(\mathrm{arccosh}(1/x)/3)\).
!  Since \(1/x \ge 1\), the solution satisfies \(t \ge 1\).
!
!  This is the hyperbolic analogue of \texttt{cos\_acos}, used when the depressed
!  cubic \(t^3 + pt + q = 0\) has \(p < 0\) but only one real root
!  (i.e.\ \(|q| > 2\rho^3\) where \(\rho = \sqrt{-p/3}\)).
!
!  Implementation: piecewise degree-4 polynomial initial guess corrected by an
!  term with \(x^{-1/3}\), then Schr\"oder refinement
!  \(t \leftarrow t - f f' / (f'^2 - f f'')\)
!  where \(f = 4t^3-3t-1/x\), \(f' = 12t^2-3\), \(f'' = 24t\),
!  until \(|\Delta t| < \text{THRESHOLD}\), up to MAXITER iterations.
!  For very small \(x\) (large \(1/x\)) the initial guess may be \(\sim 37\%\) off
!  the root; Schr\"oder's method converges from any starting point.
!
!  Boundary behaviour: returns without modifying \texttt{res} when \(x < 0\)
!  or \(x > 1\).  The caller (find\_a\_cubic\_root) guarantees \(x \in (0,1]\).
!  If \(x\) is NaN, `res` is NaN, and `yy` and `df` are not modified.
  pure elemental subroutine cosh_acosh(x, res, yy, df)
    use mod_params, only: RK, IK, I4, R4, ZERO => RZERO, ONE => RONE
    implicit none
    real(RK), intent(in)    :: x
    real(RK), intent(inout) :: res, yy, df
    real(RK), parameter     :: ONETHIRD = 1.0_RK / 3.0_RK
    real(RK), parameter     :: THRESHOLD = MERGE(1.0E-6_RK, 1.0E-12_RK, RK == R4)
    integer(IK), parameter  :: MAXITER = 10_IK
    real(R4)                :: y4
    integer(IK)             :: i
    if (x < ZERO) return
    if (x < 5.0000000000000000E-01_RK) then
      if (x < 1.4644660940672627E-01_RK) then
        res = (2.9546700898745084E+00_RK) * x + (-6.8732996465706475E-01_RK)
        res = res * x + (-1.3519484012953734E-02_RK)
        res = res * x + (-4.6741735498024902E-03_RK)
        res = res * x + (0.0000000000000000E+00_RK)
      else
        res = (-1.0623675833993933E-01_RK) * x + (1.5654255346132895E-01_RK)
        res = res * x + (-9.6794886272540959E-02_RK)
        res = res * x + (1.8177193622178180E-03_RK)
        res = res * x + (-4.0727563438808847E-04_RK)
      end if
    else
      if (x < 8.5355339059327373E-01_RK) then
        res = (2.3919197448076808E-02_RK) * x + (-5.9903084576736369E-02_RK)
        res = res * x + (5.0794386881566130E-02_RK)
        res = res * x + (-4.7880140922667278E-02_RK)
        res = res * x + (6.4652937375348487E-03_RK)
      elseif (x <= ONE) then
        res = (-1.3435433998222815E-01_RK) * x + (5.0040317286635916E-01_RK)
        res = res * x + (-6.9989274807980062E-01_RK)
        res = res * x + (4.0248132481808807E-01_RK)
        res = res * x + (-9.5448197561904868E-02_RK)
      elseif (x > ONE) then
        return
      else   ! NaN
        res = x
        return
      end if
    end if
    ! res = 2**(-2/3) * x**(1/3) - 2**(-4/3) * x**(-1/3)
    ! yy = x**(-1/3), the same as invcbrt
    y4 = ABS(x)
    yy = SIGN(ONE, x) * TRANSFER(INT(z"548C2B4B", I4) - TRANSFER(y4, 0_I4) / 3, y4)
    df = yy * yy * yy * x
    yy = yy * (1.752319676_RK - df * (1.2509524245_RK - 0.5093818292_RK * df))
    df = ONE - yy * yy * yy * x
    yy = yy * (ONE + ONETHIRD * df)
    res = res + 0.6299605249474366_RK / yy + 0.3968502629920499_RK * yy
    do i = 1, MAXITER
      yy = res * res
      df = 12.0_RK * yy - 3.0_RK                              ! f'(t) = 12t^2-3
      if (ABS(df) < 1E-18_RK) return
      yy = (4.0_RK * yy - 3.0_RK) * res - ONE / x             ! f(t) = 4t^3-3t-1/x
      df = yy * df / (df * df - 24.0_RK * yy * res)            ! Schroeder: f*f'/(f'^2 - f*f'')
      res = res - df
      if (ABS(df) < THRESHOLD) return
    end do
  end subroutine cosh_acosh

