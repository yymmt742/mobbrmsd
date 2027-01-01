!| Numerically stable 3x3 determinant with partial pivoting.
!
!  Selects the row with the largest leading entry as the pivot row,
!  then delegates to det3p (positive sign) or det3m (negative sign).
!  Workspace w(1..3) is overwritten.
  pure subroutine det3(a11, a12, a13, a21, a22, a23, a31, a32, a33, w)
    use mod_params, only: RK, R4, ZERO => RZERO
    implicit none
    real(RK), intent(in)    :: a11, a12, a13
    real(RK), intent(in)    :: a21, a22, a23
    real(RK), intent(in)    :: a31, a32, a33
    real(RK), intent(inout) :: w(*)
    real(RK), parameter     :: THRESHOLD = MERGE(1.0E-6_RK, 1.0E-12_RK, RK == R4)
    w(1) = ABS(a11);  w(2) = ABS(a21);  w(3) = ABS(a31)
    if (w(1) > w(2)) then
      if (w(1) > w(3)) then
        if (w(1) < THRESHOLD) then;  w(1) = ZERO;  return;  end if
        w(1) = ABS(a22);  w(2) = ABS(a32)
        if (w(1) > w(2)) then
          call det3p(a11, a12, a13, a21, a22, a23, a31, a32, a33, w(1));  return
        else
          call det3m(a11, a12, a13, a31, a32, a33, a21, a22, a23, w(1));  return
        end if
      end if
    else
      if (w(3) < w(2)) then
        w(1) = ZERO
        if (w(2) < THRESHOLD) then;  w(1) = ZERO;  return;  end if
        w(1) = ABS(a12);  w(2) = ABS(a32)
        if (w(1) > w(2)) then
          call det3m(a21, a22, a23, a11, a12, a13, a31, a32, a33, w(1));  return
        else
          call det3p(a21, a22, a23, a31, a32, a33, a11, a12, a13, w(1));  return
        end if
      end if
    end if
    if (w(3) < THRESHOLD) then;  w(1) = ZERO;  return;  end if
    w(1) = ABS(a12);  w(2) = ABS(a22)
    if (w(1) < w(2)) then
      call det3p(a31, a32, a33, a11, a12, a13, a21, a22, a23, w(1));  return
    else
      call det3m(a31, a32, a33, a21, a22, a23, a11, a12, a13, w(1));  return
    end if

  contains

! det of [a11..] where row 0 is the pivot; result is positive.
  pure elemental subroutine det3p(a11, a12, a13, a21, a22, a23, a31, a32, a33, ret)
    real(RK), intent(in)    :: a11, a12, a13, a21, a22, a23, a31, a32, a33
    real(RK), intent(inout) :: ret
    ret = ((a11 * a22 - a21 * a12) * (a11 * a33 - a31 * a13) &
   &     - (a11 * a23 - a21 * a13) * (a11 * a32 - a31 * a12)) / a11
  end subroutine det3p

! det of [a11..] where row 0 is the pivot; result is negated (odd permutation).
  pure elemental subroutine det3m(a11, a12, a13, a21, a22, a23, a31, a32, a33, ret)
    real(RK), intent(in)    :: a11, a12, a13, a21, a22, a23, a31, a32, a33
    real(RK), intent(inout) :: ret
    ret = -((a11 * a22 - a21 * a12) * (a11 * a33 - a31 * a13) &
   &      - (a11 * a23 - a21 * a13) * (a11 * a32 - a31 * a12)) / a11
  end subroutine det3m
  end subroutine det3
