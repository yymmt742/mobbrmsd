!| Fast inverse cube root: res = x^{-1/3}.
!
!  Uses the bit-hack initial guess (Kahan/Wikipedia) followed by two
!  Newton-Raphson steps for \(f(y) = y^{-3} - x = 0\), i.e.
!  \(y \leftarrow y(4/3 - x\,y^3/3)\).
!  Reference: https://www.mdpi.com/1996-1073/14/4/1058
  pure elemental subroutine invcbrt(x, res, c)
    use mod_params, only: RK, I4, R4, ONE => RONE
    implicit none
    real(RK), intent(in)    :: x
    real(RK), intent(inout) :: res, c
    real(RK), parameter     :: ONETHIRD = 1.0_RK / 3.0_RK
    real(R4)                :: y
    y   = ABS(x)
    res = SIGN(ONE, x) * TRANSFER(INT(z"548C2B4B", I4) - TRANSFER(y, 0_I4) / 3, y)
    c   = res * res * res * x
    res = res * (1.752319676_RK - c * (1.2509524245_RK - 0.5093818292_RK * c))
    c   = ONE - res * res * res * x
    res = res * (ONE + ONETHIRD * c)
  end subroutine invcbrt
