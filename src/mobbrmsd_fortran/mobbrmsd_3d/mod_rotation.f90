!| Rotation module for the 3D mobbrmsd driver.
!
!  Unconstrained optimal rotation:
!    sdmin_worksize, estimate_rcmax, estimate_sdmin,
!    rotation_worksize, estimate_rotation
!  (Coutsias et al. doi:10.1002/jcc.25802)
!
!  SO3 subregion upper bound (constrained maximisation of tr[RC]):
!    build_K, eigh4, subregion_upper, constrained_upper,
!    secular_roots, feasible
!  (ported from feature/rmsd-bb:src/rmsd_bb/rmsd_eigen.f90)
module mod_rotation
  use mod_params, only: IK, RK
  implicit none
  private

  ! ── unconstrained rotation ───────────────────────────────────────────────
  public :: sdmin_worksize
  public :: estimate_rcmax
  public :: estimate_sdmin
  public :: rotation_worksize
  public :: estimate_rotation

  ! ── SO3 constrained upper bound ──────────────────────────────────────────
  public :: build_K
  public :: eigh4
  public :: eigh3
  public :: subregion_upper
  public :: constrained_upper
  public :: secular_roots
  public :: secular_roots_newton
  public :: feasible

  ! ── constants (unconstrained rotation) ──────────────────────────────────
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

! ═══════════════════════════════════════════════════════════════════════════
!  Unconstrained rotation routines
! ═══════════════════════════════════════════════════════════════════════════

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

! ── private helpers (unconstrained) ─────────────────────────────────────────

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

  pure subroutine find_null_vector(a00, a10, a11, a20, a21, a22, a30, a31, a32, a33, q0, q1, q2, q3, w)
    real(RK), intent(inout) :: a00
    real(RK), intent(inout) :: a10, a11
    real(RK), intent(inout) :: a20, a21, a22
    real(RK), intent(inout) :: a30, a31, a32, a33
    real(RK), intent(inout) :: q0, q1, q2, q3, w(*)
    integer(IK), parameter  :: d3 = 1
    integer(IK), parameter  :: l1 = 1, l2 = 2, l3 = 3
    if (ABS(a00) < THRESHOLD) then
      a00 = ZERO
      call det3(a11, a21, a31, a21, a22, a32, a31, a32, a33, w(d3)); q0 = w(d3); a00 = a00 + w(d3) * w(d3)
      call det3(a10, a21, a31, a30, a32, a33, a20, a22, a32, w(d3)); q1 = w(d3); a00 = a00 + w(d3) * w(d3)
      call det3(a10, a11, a31, a20, a21, a32, a30, a31, a33, w(d3)); q2 = w(d3); a00 = a00 + w(d3) * w(d3)
      call det3(a10, a11, a21, a30, a31, a32, a20, a21, a22, w(d3)); q3 = w(d3); a00 = a00 + w(d3) * w(d3)
      a00 = ONE / SQRT(a00)
      q0 = q0 * a00;  q1 = q1 * a00;  q2 = q2 * a00;  q3 = q3 * a00
      return
    end if
    a00 = ONE / a00
    w(l1) = -a10 * a00
    w(l2) = -a20 * a00
    w(l3) = -a30 * a00
    a11 = a11 + a10 * w(l1)
    a21 = a21 + a20 * w(l1);  a22 = a22 + a20 * w(l2)
    a31 = a31 + a30 * w(l1);  a32 = a32 + a30 * w(l2);  a33 = a33 + a30 * w(l3)
    q1 = a22 * a33 - a32 * a32
    q2 = a31 * a32 - a21 * a33
    q3 = a21 * a32 - a31 * a22
    a00 = ABS(q1) + ABS(q2) + ABS(q3)
    if (a00 < DEGENERACY) then
      q1 = ZERO
      q2 = a11 * a33 - a31 * a31
      q3 = a21 * a31 - a11 * a32
      a00 = ABS(q2) + ABS(q3)
      if (a00 < DEGENERACY) then
        a00 = ABS(a11 * a22 - a21 * a21)
        if (a00 < DEGENERACY) then
          if (ABS(a11) > DEGENERACY) then
            q0 = w(l1) * a21 - w(l2) * a11
            q1 = a21;  q2 = -a11;  q3 = ZERO
            a00 = ONE / SQRT(q0 * q0 + q1 * q1 + q2 * q2)
            q0 = q0 * a00;  q1 = q1 * a00;  q2 = q2 * a00
          elseif (ABS(a22) > DEGENERACY) then
            q0 = w(l2) * a32 - w(l3) * a22
            q2 = a32;  q3 = -a22
            a00 = ONE / SQRT(q0 * q0 + q2 * q2 + q3 * q3)
            q0 = q0 * a00;  q2 = q2 * a00;  q3 = q3 * a00
          elseif (ABS(a33) > DEGENERACY) then
            q0 = w(l1) * a33 - w(l3) * a31
            q1 = a33;  q2 = ZERO;  q3 = -a31
            a00 = ONE / SQRT(q0 * q0 + q1 * q1 + q3 * q3)
            q0 = q0 * a00;  q1 = q1 * a00;  q3 = q3 * a00
          else
            q0 = ONE;  q2 = ZERO;  q3 = ZERO
          end if
        else
          q2 = ZERO
          q3 = ONE / SQRT(ONE + w(l3) * w(l3))
          q0 = w(l3) * q3
        end if
      else
        q0 = w(l2) * q2 + w(l3) * q3
        a00 = ONE / SQRT(q0 * q0 + q2 * q2 + q3 * q3)
        q0 = q0 * a00;  q2 = q2 * a00;  q3 = q3 * a00
      end if
    else
      q0 = w(l1) * q1 + w(l2) * q2 + w(l3) * q3
      a00 = ONE / SQRT(q0 * q0 + q1 * q1 + q2 * q2 + q3 * q3)
      q0 = q0 * a00;  q1 = q1 * a00;  q2 = q2 * a00;  q3 = q3 * a00
    end if
  end subroutine find_null_vector

  pure subroutine det3(a11, a12, a13, a21, a22, a23, a31, a32, a33, w)
    real(RK), intent(in)    :: a11, a12, a13
    real(RK), intent(in)    :: a21, a22, a23
    real(RK), intent(in)    :: a31, a32, a33
    real(RK), intent(inout) :: w(*)
    w(1) = ABS(a11);  w(2) = ABS(a21);  w(3) = ABS(a31)
    if (w(1) > w(2)) then
      if (w(1) > w(2)) then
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
  end subroutine det3

  pure elemental subroutine det3p(a11, a12, a13, a21, a22, a23, a31, a32, a33, ret)
    real(RK), intent(in)    :: a11, a12, a13, a21, a22, a23, a31, a32, a33
    real(RK), intent(inout) :: ret
    ret = ((a11 * a22 - a21 * a12) * (a11 * a33 - a31 * a13) &
   &     - (a11 * a23 - a21 * a13) * (a11 * a32 - a31 * a12)) / a11
  end subroutine det3p

  pure elemental subroutine det3m(a11, a12, a13, a21, a22, a23, a31, a32, a33, ret)
    real(RK), intent(in)    :: a11, a12, a13, a21, a22, a23, a31, a32, a33
    real(RK), intent(inout) :: ret
    ret = -((a11 * a22 - a21 * a12) * (a11 * a33 - a31 * a13) &
   &      - (a11 * a23 - a21 * a13) * (a11 * a32 - a31 * a12)) / a11
  end subroutine det3m

#include "cos_acos.f90"
#include "cosh_acosh.f90"
#include "sinh_asinh.f90"

!| https://www.mdpi.com/1996-1073/14/4/1058
  pure elemental subroutine invcbrt(x, res, c)
    use mod_params, only: I4, R4
    implicit none
    real(RK), intent(in)    :: x
    real(RK), intent(inout) :: res, c
    real(R4)                :: y
    y   = ABS(x)
    res = SIGN(ONE, x) * TRANSFER(INT(z"548C2B4B", I4) - TRANSFER(y, 0_I4) / 3, y)
    c   = res * res * res * x
    res = res * (1.752319676_RK - c * (1.2509524245_RK - 0.5093818292_RK * c))
    c   = ONE - res * res * res * x
    res = res * (ONE + ONETHIRD * c)
  end subroutine invcbrt

! ═══════════════════════════════════════════════════════════════════════════
!  SO3 constrained upper bound routines
!  (Coutsias K-matrix + Jacobi eigensolver + secular equation on constraint faces
!   + sinusoidal edge max + vertex enumeration)
! ═══════════════════════════════════════════════════════════════════════════

!| Build the 4×4 Horn/Coutsias correlation matrix K from cross-covariance C(3,3).
!
!  For any rotation R (represented by unit quaternion q), tr[RC] = q^T K q.
!  K is real symmetric; its maximum eigenvalue equals max_{R∈SO(3)} tr[RC].
  pure subroutine build_K(C, K)
    real(RK), intent(in)  :: C(3, 3)
    real(RK), intent(out) :: K(4, 4)
    K(1, 1) =  C(1, 1) + C(2, 2) + C(3, 3)
    K(2, 1) =  C(2, 3) - C(3, 2)
    K(3, 1) =  C(3, 1) - C(1, 3)
    K(4, 1) =  C(1, 2) - C(2, 1)
    K(1, 2) =  K(2, 1);  K(1, 3) = K(3, 1);  K(1, 4) = K(4, 1)
    K(2, 2) =  C(1, 1) - C(2, 2) - C(3, 3)
    K(3, 2) =  C(1, 2) + C(2, 1)
    K(4, 2) =  C(3, 1) + C(1, 3)
    K(2, 3) =  K(3, 2);  K(2, 4) = K(4, 2)
    K(3, 3) = -C(1, 1) + C(2, 2) - C(3, 3)
    K(4, 3) =  C(2, 3) + C(3, 2)
    K(3, 4) =  K(4, 3)
    K(4, 4) = -C(1, 1) - C(2, 2) + C(3, 3)
  end subroutine build_K

!| Symmetric eigensystem of a real 4×4 traceless matrix via Ferrari's method.
!
!  Returns eigenvalues lam(1)≤…≤lam(4) and eigenvectors V(:,k).
!  The K matrix (from build_K) always has tr(K)=0, so the characteristic
!  polynomial is depressed: λ^4 + e2·λ^2 − e3·λ + e4 = 0.
!  Ferrari reduces this to a resolvent cubic; eigenvalues emerge from two
!  quadratics.  Eigenvectors are recovered via the adjugate of (K−λI).
!  Falls back to cyclic Jacobi when Ferrari encounters a degenerate case.
  pure subroutine eigh4(A, lam, V)
    real(RK), intent(in)  :: A(4, 4)
    real(RK), intent(out) :: lam(4), V(4, 4)
    real(RK) :: a11, a12, a13, a14, a22, a23, a24, a33, a34, a44
    real(RK) :: e2, e3, e4, p, q, r
    real(RK) :: P_c, Q_c, rho, phi, t_val, m_val, beta, c_val
    real(RK) :: d1, d2, f
    real(RK) :: b11, b12, b13, b14, b22, b23, b24, b33, b34, b44
    real(RK) :: col(4), nrm
    integer(IK) :: k

    a11 = A(1,1); a22 = A(2,2); a33 = A(3,3); a44 = A(4,4)
    a12 = HALF*(A(1,2)+A(2,1)); a13 = HALF*(A(1,3)+A(3,1))
    a14 = HALF*(A(1,4)+A(4,1)); a23 = HALF*(A(2,3)+A(3,2))
    a24 = HALF*(A(2,4)+A(4,2)); a34 = HALF*(A(3,4)+A(4,3))

    ! Characteristic polynomial coefficients (tr=0 → no cubic term)
    e2 = a11*a22 - a12**2 + a11*a33 - a13**2 + a11*a44 - a14**2 &
       + a22*a33 - a23**2 + a22*a44 - a24**2 + a33*a44 - a34**2
    e3 = a11*(a22*a33-a23**2) - a12*(a12*a33-a13*a23) + a13*(a12*a23-a22*a13) &
       + a11*(a22*a44-a24**2) - a12*(a12*a44-a14*a24) + a14*(a12*a24-a22*a14) &
       + a11*(a33*a44-a34**2) - a13*(a13*a44-a14*a34) + a14*(a13*a34-a33*a14) &
       + a22*(a33*a44-a34**2) - a23*(a23*a44-a24*a34) + a24*(a23*a34-a33*a24)
    e4 = a11*(a22*(a33*a44-a34**2) - a23*(a23*a44-a24*a34) + a24*(a23*a34-a24*a33)) &
       - a12*(a12*(a33*a44-a34**2) - a23*(a13*a44-a14*a34) + a24*(a13*a34-a14*a33)) &
       + a13*(a12*(a23*a44-a24*a34) - a22*(a13*a44-a14*a34) + a24*(a13*a24-a14*a23)) &
       - a14*(a12*(a23*a34-a24*a33) - a22*(a13*a34-a14*a33) + a23*(a13*a24-a14*a23))

    ! Ferrari: char poly is λ^4 + p·λ^2 + q·λ + r = 0 (p=e2, q=−e3, r=e4)
    p = e2;  q = -e3;  r = e4

    ! Resolvent cubic depressed form t^3 + P_c·t + Q_c = 0  (m = t + p/6)
    P_c = -(p**2 / 12.0_RK + r)
    Q_c =  p*r / THREE - p**3 / 108.0_RK - q**2 / EIGHT

    ! Solve cubic for one real root (trigonometric or cbrt fallback)
    rho = max(ZERO, -P_c * ONETHIRD)
    rho = SQRT(rho)
    if (rho < JACOBI_EPS) then
      if (abs(Q_c) < JACOBI_EPS) then
        t_val = ZERO
      else
        t_val = -sign(abs(Q_c)**ONETHIRD, Q_c)
      end if
    else
      f = -Q_c / (TWO * rho**3)   ! cos(3θ) = -Q_c/(2ρ³)
      f = max(-ONE, min(ONE, f))
      phi = acos(f)
      t_val = TWO * rho * cos(phi * ONETHIRD)
    end if
    m_val = t_val + p / SIX

    ! Ferrari factors: (λ²+β·λ+(m+c))(λ²−β·λ+(m−c))
    f = TWO*m_val - p
    if (f < -JACOBI_EPS) then
      call eigh4_jacobi(A, lam, V); return
    end if
    beta = SQRT(max(ZERO, f))
    if (beta > JACOBI_EPS) then
      c_val = -q / (TWO * beta)
    else
      if (abs(q) > JACOBI_EPS) then
        call eigh4_jacobi(A, lam, V); return
      end if
      c_val = ZERO
    end if

    d1 = SQRT(max(ZERO, beta**2 - FOUR*(m_val + c_val)))
    d2 = SQRT(max(ZERO, beta**2 - FOUR*(m_val - c_val)))
    lam(1) = HALF*(-beta - d1)
    lam(2) = HALF*(-beta + d1)
    lam(3) = HALF*( beta - d2)
    lam(4) = HALF*( beta + d2)
    call sort_lam4(lam)

    ! Eigenvectors via adjugate of B = A − lam(k)·I
    do k = 1, 4
      b11 = a11-lam(k); b22 = a22-lam(k); b33 = a33-lam(k); b44 = a44-lam(k)
      b12 = a12; b13 = a13; b14 = a14; b23 = a23; b24 = a24; b34 = a34

      ! Column 1 of adj(B)
      col(1) = b22*(b33*b44-b34**2) - b23*(b23*b44-b24*b34) + b24*(b23*b34-b24*b33)
      col(2) = -(b12*(b33*b44-b34**2) - b23*(b13*b44-b14*b34) + b24*(b13*b34-b14*b33))
      col(3) = b12*(b23*b44-b24*b34) - b22*(b13*b44-b14*b34) + b24*(b13*b24-b14*b23)
      col(4) = -(b12*(b23*b34-b24*b33) - b22*(b13*b34-b14*b33) + b23*(b13*b24-b14*b23))
      nrm = dot_product(col, col)
      if (nrm > JACOBI_EPS) then
        V(:,k) = col / SQRT(nrm); cycle
      end if

      ! Column 2 of adj(B)
      col(1) = -(b12*(b33*b44-b34**2) - b13*(b23*b44-b24*b34) + b14*(b23*b34-b24*b33))
      col(2) = b11*(b33*b44-b34**2) - b13*(b13*b44-b14*b34) + b14*(b13*b34-b14*b33)
      col(3) = -(b11*(b23*b44-b24*b34) - b12*(b13*b44-b14*b34) + b14*(b13*b24-b14*b23))
      col(4) = b11*(b23*b34-b24*b33) - b12*(b13*b34-b14*b33) + b13*(b13*b24-b14*b23)
      nrm = dot_product(col, col)
      if (nrm > JACOBI_EPS) then
        V(:,k) = col / SQRT(nrm); cycle
      end if

      ! Degenerate (≥2-fold repeated eigenvalue): fall back entirely to Jacobi
      call eigh4_jacobi(A, lam, V); return
    end do
  end subroutine eigh4

!| Cyclic Jacobi fallback for eigh4 (used when Ferrari encounters degeneracy).
  pure subroutine eigh4_jacobi(A, lam, V)
    real(RK), intent(in)  :: A(4, 4)
    real(RK), intent(out) :: lam(4), V(4, 4)
    real(RK) :: B(4, 4), g, h, t, tau, c, s
    integer(IK) :: i, p, q, sweep
    do p = 1, 4
      do q = 1, 4
        B(p, q) = HALF * (A(p, q) + A(q, p))
      end do
    end do
    V = ZERO
    do i = 1, 4
      V(i, i) = ONE
    end do
    do sweep = 1, MAX_SWEEP
      g = ZERO
      do p = 1, 3
        do q = p + 1, 4
          g = g + B(p, q)**2
        end do
      end do
      if (g < JACOBI_EPS) exit
      do p = 1, 3
        do q = p + 1, 4
          if (ABS(B(p, q)) < JACOBI_EPS * 0.01_RK) cycle
          tau = (B(q, q) - B(p, p)) / (TWO * B(p, q))
          if (tau >= ZERO) then
            t = ONE / (tau + SQRT(ONE + tau**2))
          else
            t = -ONE / (-tau + SQRT(ONE + tau**2))
          end if
          c   = ONE / SQRT(ONE + t**2)
          s   = t * c
          tau = s / (ONE + c)
          g        = B(p, q)
          B(p, p)  = B(p, p) - t * g
          B(q, q)  = B(q, q) + t * g
          B(p, q)  = ZERO
          B(q, p)  = ZERO
          do i = 1, 4
            if (i == p .or. i == q) cycle
            g      = B(i, p)
            h      = B(i, q)
            B(i, p) = g - s * (h + g * tau)
            B(p, i) = B(i, p)
            B(i, q) = h + s * (g - h * tau)
            B(q, i) = B(i, q)
          end do
          do i = 1, 4
            g      = V(i, p)
            h      = V(i, q)
            V(i, p) = g - s * (h + g * tau)
            V(i, q) = h + s * (g - h * tau)
          end do
        end do
      end do
    end do
    do i = 1, 4
      lam(i) = B(i, i)
    end do
    call sort_eig4(lam, V)
  end subroutine eigh4_jacobi

  pure subroutine sort_eig4(lam, V)
    real(RK), intent(inout) :: lam(4), V(4, 4)
    real(RK) :: tmp_lam, tmp_col(4)
    integer(IK) :: i, j
    do i = 2, 4
      tmp_lam = lam(i)
      tmp_col = V(:, i)
      j = i - 1
      do while (j >= 1)
        if (lam(j) <= tmp_lam) exit
        lam(j + 1) = lam(j)
        V(:, j + 1) = V(:, j)
        j = j - 1
      end do
      lam(j + 1) = tmp_lam
      V(:, j + 1) = tmp_col
    end do
  end subroutine sort_eig4

  pure subroutine sort_lam4(lam)
    real(RK), intent(inout) :: lam(4)
    real(RK) :: tmp
    integer(IK) :: i, j
    do i = 2, 4
      tmp = lam(i); j = i - 1
      do while (j >= 1)
        if (lam(j) <= tmp) exit
        lam(j + 1) = lam(j); j = j - 1
      end do
      lam(j + 1) = tmp
    end do
  end subroutine sort_lam4

!| Symmetric eigensystem of a real 3×3 matrix via Cardano's trigonometric formula.
!
!  Returns eigenvalues lam(1)≤lam(2)≤lam(3) and eigenvectors V(:,k).
!  Eigenvectors are recovered via the adjugate of (A−λI); columns are tried in
!  order until a nonzero one is found.
  pure subroutine eigh3(A, lam, V, W)
    real(RK), intent(in)    :: A(3, 3)
    real(RK), intent(out)   :: lam(3), V(3, 3)
    real(RK), intent(inout) :: W(*)
    ! W layout (24 elements):
    !   W(1..6)  = a11,a12,a13,a22,a23,a33  (symmetrized input)
    !   W(7..14) = I1,I2,I3,p3,q3,rho,phi,f (Cardano intermediates)
    !   W(15..20)= b11,b12,b13,b22,b23,b33  (shifted diagonal, reused per k)
    !   W(21..24)= c1,c2,c3,nrm             (adjugate column and norm, reused)
    integer(IK) :: k

    W(1)  = A(1,1); W(4)  = A(2,2); W(6)  = A(3,3)
    W(2)  = HALF*(A(1,2)+A(2,1))
    W(3)  = HALF*(A(1,3)+A(3,1))
    W(5)  = HALF*(A(2,3)+A(3,2))

    W(7)  = W(1) + W(4) + W(6)
    W(8)  = W(1)*W(4) - W(2)**2 + W(1)*W(6) - W(3)**2 + W(4)*W(6) - W(5)**2
    W(9)  = W(1)*(W(4)*W(6)-W(5)**2) - W(2)*(W(2)*W(6)-W(3)*W(5)) &
          + W(3)*(W(2)*W(5)-W(4)*W(3))
    W(10) = W(8) - W(7)**2 * ONETHIRD
    W(11) = TWO * W(7)**3 / 27.0_RK - W(7)*W(8)*ONETHIRD + W(9)

    W(12) = max(ZERO, -W(10) * ONETHIRD)
    W(12) = SQRT(W(12))
    if (W(12) < JACOBI_EPS) then
      W(14) = W(7) * ONETHIRD
      lam(1) = W(14); lam(2) = W(14); lam(3) = W(14)
      V = ZERO; V(1,1) = ONE; V(2,2) = ONE; V(3,3) = ONE
      return
    end if

    W(14) = W(11) / (TWO * W(12)**3)
    W(14) = max(-ONE, min(ONE, W(14)))
    W(13) = acos(W(14))
    W(14) = TWO * W(12)

    lam(3) = W(14)*cos(W(13)*ONETHIRD)                  + W(7)*ONETHIRD
    lam(2) = W(14)*cos(W(13)*ONETHIRD - TWOTHIRD*PI)    + W(7)*ONETHIRD
    lam(1) = W(14)*cos(W(13)*ONETHIRD - FOURTHIRD*PI)   + W(7)*ONETHIRD

    do k = 1, 3
      W(15) = W(1)-lam(k); W(18) = W(4)-lam(k); W(20) = W(6)-lam(k)
      W(16) = W(2); W(17) = W(3); W(19) = W(5)

      W(21) = W(18)*W(20) - W(19)**2
      W(22) = W(17)*W(19) - W(16)*W(20)
      W(23) = W(16)*W(19) - W(17)*W(18)
      W(24) = W(21)**2 + W(22)**2 + W(23)**2
      if (W(24) > JACOBI_EPS) then
        W(24) = ONE/SQRT(W(24))
        V(1,k)=W(21)*W(24); V(2,k)=W(22)*W(24); V(3,k)=W(23)*W(24); cycle
      end if

      W(21) = W(17)*W(19) - W(16)*W(20)
      W(22) = W(15)*W(20) - W(17)**2
      W(23) = W(16)*W(17) - W(15)*W(19)
      W(24) = W(21)**2 + W(22)**2 + W(23)**2
      if (W(24) > JACOBI_EPS) then
        W(24) = ONE/SQRT(W(24))
        V(1,k)=W(21)*W(24); V(2,k)=W(22)*W(24); V(3,k)=W(23)*W(24); cycle
      end if

      W(21) = W(16)*W(19) - W(17)*W(18)
      W(22) = W(16)*W(17) - W(15)*W(19)
      W(23) = W(15)*W(18) - W(16)**2
      W(24) = W(21)**2 + W(22)**2 + W(23)**2
      if (W(24) > JACOBI_EPS) then
        W(24) = ONE/SQRT(W(24))
        V(1,k)=W(21)*W(24); V(2,k)=W(22)*W(24); V(3,k)=W(23)*W(24); cycle
      end if

      V(:,k) = ZERO; V(k,k) = ONE
    end do
  end subroutine eigh3

  pure subroutine sort_eig3(lam, V)
    real(RK), intent(inout) :: lam(3), V(3, 3)
    real(RK) :: tmp_lam, tmp_col(3)
    integer(IK) :: i, j
    do i = 2, 3
      tmp_lam = lam(i)
      tmp_col = V(:, i)
      j = i - 1
      do while (j >= 1)
        if (lam(j) <= tmp_lam) exit
        lam(j + 1) = lam(j)
        V(:, j + 1) = V(:, j)
        j = j - 1
      end do
      lam(j + 1) = tmp_lam
      V(:, j + 1) = tmp_col
    end do
  end subroutine sort_eig3

!| Check that quaternion q satisfies all half-space constraints c_k^T q ≥ −tol.
!
!  Returns ok=.true. if q is feasible (lies in or near the intersection of all
!  half-spaces defined by the constraint normals), .false. otherwise.
  pure subroutine feasible(q, constraints, n_cs, tol, ok)
    real(RK), intent(in)  :: q(4), constraints(4, *), tol
    integer(IK), intent(in)  :: n_cs
    logical, intent(out)  :: ok
    integer(IK) :: k
    ok = .true.
    do k = 1, n_cs
      if (dot_product(constraints(:, k), q) < -tol) then
        ok = .false.;  return
      end if
    end do
  end subroutine feasible

!| Secular function f(σ) = Σ_i c̃_i² / (λ_i − σ).
  pure real(RK) function secular_f(lam, c_tilde, sigma)
    real(RK), intent(in) :: lam(4), c_tilde(4), sigma
    integer(IK) :: i
    secular_f = ZERO
    do i = 1, 4
      secular_f = secular_f + c_tilde(i)**2 / (lam(i) - sigma)
    end do
  end function secular_f

!| Find roots of the secular equation Σ_i c̃_i²/(λ_i−σ)=0 by bisection.
!
!  One root is sought in each open interval (λ_k, λ_{k+1}) where the function
!  changes sign.  Returns up to 3 roots in ascending order.
  pure subroutine secular_roots(lam, c_tilde, tol, roots, n_roots)
    real(RK), intent(in)     :: lam(4), c_tilde(4), tol
    real(RK), intent(out)    :: roots(3)
    integer(IK), intent(out) :: n_roots
    real(RK)    :: lo, hi, mid, f_mid
    integer(IK) :: k, iter
    integer(IK), parameter :: MAX_ITER = 80_IK
    n_roots = 0
    do k = 1, 3
      if (lam(k + 1) - lam(k) < tol) cycle
      lo = lam(k)     + tol * 1.0E3_RK
      hi = lam(k + 1) - tol * 1.0E3_RK
      if (secular_f(lam, c_tilde, lo) * secular_f(lam, c_tilde, hi) > ZERO) cycle
      do iter = 1, MAX_ITER
        mid   = HALF * (lo + hi)
        f_mid = secular_f(lam, c_tilde, mid)
        if (ABS(hi - lo) < tol .or. ABS(f_mid) < tol * 1.0E-3_RK) exit
        if (f_mid < ZERO) then
          lo = mid
        else
          hi = mid
        end if
      end do
      n_roots = n_roots + 1
      roots(n_roots) = mid
    end do
  end subroutine secular_roots

!| Find secular roots using merged near-degenerate eigenvalues and safeguarded Newton.
!
!  Collapses eigenvalues within gap_tol into weighted poles, then applies
!  Newton steps bracketed by bisection for each inter-pole interval.
  pure subroutine secular_roots_newton(lam, c_tilde, tol, roots, n_roots)
    real(RK), intent(in)     :: lam(4), c_tilde(4), tol
    real(RK), intent(out)    :: roots(3)
    integer(IK), intent(out) :: n_roots
    real(RK) :: mu(4), weight(4), scale, gap_tol, lo, hi, x, trial
    real(RK) :: dscale, f, df, step, width
    integer(IK) :: i, n_unique, r, iter
    integer(IK), parameter :: MAX_ITER = 100_IK

    roots = ZERO
    n_roots = 0_IK
    scale = max(ONE, maxval(abs(lam)))
    gap_tol = 64.0_RK * epsilon(ONE) * scale

    n_unique = 0_IK
    do i = 1, 4
      if (n_unique == 0_IK) then
        n_unique = 1_IK
        mu(n_unique) = lam(i)
        weight(n_unique) = c_tilde(i)**2
      else if (abs(lam(i) - mu(n_unique)) <= gap_tol) then
        weight(n_unique) = weight(n_unique) + c_tilde(i)**2
      else
        n_unique = n_unique + 1_IK
        mu(n_unique) = lam(i)
        weight(n_unique) = c_tilde(i)**2
      end if
    end do

    do i = n_unique, 1, -1
      if (weight(i) > tiny(ONE)) cycle
      do r = i, n_unique - 1
        mu(r) = mu(r + 1)
        weight(r) = weight(r + 1)
      end do
      n_unique = n_unique - 1
    end do
    if (n_unique < 2_IK) return

    do r = 1, n_unique - 1
      lo = mu(r)
      hi = mu(r + 1)
      x = lo + HALF * (hi - lo)
      do iter = 1, MAX_ITER
        dscale = ZERO
        do i = 1, n_unique
          dscale = max(dscale, abs(mu(i) - x))
        end do
        if (dscale <= ZERO) exit
        f = ZERO
        df = ZERO
        do i = 1, n_unique
          trial = dscale / (mu(i) - x)
          f = f + weight(i) * trial
          df = df + weight(i) * trial * trial
        end do
        if (f < ZERO) then
          lo = x
        else
          hi = x
        end if
        width = hi - lo
        if (width <= max(tol, 8.0_RK * epsilon(ONE) * max(ONE, abs(x)))) exit
        if (df > ZERO) then
          step = dscale * f / df
          trial = x - step
        else
          trial = lo + HALF * width
        end if
        if (trial <= lo .or. trial >= hi .or. trial /= trial) &
          trial = lo + HALF * width
        if (trial == x) trial = lo + HALF * width
        if (trial == x) exit
        x = trial
      end do
      n_roots = n_roots + 1_IK
      roots(n_roots) = lo + HALF * (hi - lo)
    end do
  end subroutine secular_roots_newton

!| Upper bound on max_{q∈A} q^T K q subject to half-space constraints.
!
!  Checks (i) the unconstrained maximiser V(:,4), (ii) the restricted eigenproblem
!  on each constraint face, (iii) sinusoidal maxima along each pair of constraint
!  face normals (edges), and (iv) intersection points of three faces (vertices).
!  Returns the tightest upper bound found over all candidates.
  pure subroutine constrained_upper(K, lam, V, constraints, n_cs, tol, ub)
    real(RK), intent(in)     :: K(4, 4), lam(4), V(4, 4)
    real(RK), intent(in)     :: constraints(4, *), tol
    integer(IK), intent(in)  :: n_cs
    real(RK), intent(out)    :: ub
    ! W layout (70 elements):
    !   W(1:12)  = U(4,3) col-major: U(:,k) = W(4k-3:4k)
    !   W(13:21) = B(3,3) col-major: B(i,j) = W(12+3*(j-1)+i)
    !   W(22:24) = evals(3)
    !   W(25:33) = evecs(3,3) col-major: evecs(i,j) = W(24+3*(j-1)+i)
    !   W(34:37) = q(4)
    !   W(38)    = face_max
    !   W(39:70) = callee scratch (max 32 elements)
    real(RK) :: W(70)
    integer(IK) :: i, j, jj, kk, ii
    logical :: ok

    ub = -huge(ub)
    if (n_cs == 0_IK) then
      ub = lam(4)
      return
    end if
    call try_q(V(:, 4), K, constraints, n_cs, tol, ub, W(39))
    if (ub >= lam(4) - tol) return

    W(38) = -huge(ub)
    do j = 1, n_cs
      call constraint_null_basis(constraints(:, j), tol, W(1), ok)
      if (.not. ok) cycle
      ! Compute KU(4,3) into W(39:50): KU(ii,jj) = K(ii,:) . U(:,jj)
      do jj = 1, 3
        do ii = 1, 4
          W(38+4*(jj-1)+ii) = K(ii,1)*W(4*jj-3)+K(ii,2)*W(4*jj-2) &
                             + K(ii,3)*W(4*jj-1)+K(ii,4)*W(4*jj)
        end do
      end do
      ! Compute B(3,3) = U^T KU into W(13:21): B(ii,jj) = U(:,ii) . KU(:,jj)
      do jj = 1, 3
        do ii = 1, 3
          W(12+3*(jj-1)+ii) = W(4*(ii-1)+1)*W(38+4*(jj-1)+1) &
                            + W(4*(ii-1)+2)*W(38+4*(jj-1)+2) &
                            + W(4*(ii-1)+3)*W(38+4*(jj-1)+3) &
                            + W(4*(ii-1)+4)*W(38+4*(jj-1)+4)
        end do
      end do
      call eigh3(W(13), W(22), W(25), W(39))
      ! evals(3) = W(24); face_max = max(face_max, evals(3))
      if (W(24) > W(38)) W(38) = W(24)
      ! q = U * evecs(:,i) stored in W(34:37)
      do i = 1, 3
        do ii = 1, 4
          W(33+ii) = W(ii)*W(24+3*(i-1)+1) + W(4+ii)*W(24+3*(i-1)+2) &
                   + W(8+ii)*W(24+3*(i-1)+3)
        end do
        call try_q(W(34), K, constraints, n_cs, tol, ub, W(39))
        if (ub >= lam(4) - tol) return
      end do
    end do
    ! edge_max ≤ face_max and vertex_max ≤ face_max by geometry
    if (W(38) > -huge(ub) * HALF .and. ub >= W(38) - tol) return

    if (n_cs >= 2) then
      do j = 1, n_cs - 1
        do kk = j + 1, n_cs
          call edge_candidate(K, constraints(:, j), constraints(:, kk), tol, W(34), W(39))
          if (W(34)**2+W(35)**2+W(36)**2+W(37)**2 > HALF) then
            call try_q(W(34), K, constraints, n_cs, tol, ub, W(39))
            if (ub >= lam(4) - tol) return
          end if
        end do
      end do
    end if

    if (n_cs >= 3) then
      do j = 1, n_cs - 2
        do jj = j + 1, n_cs - 1
          do kk = jj + 1, n_cs
            call vertex_candidate(constraints(:, j), constraints(:, jj), &
                &                  constraints(:, kk), tol, W(34), W(39))
            if (W(34)**2+W(35)**2+W(36)**2+W(37)**2 > HALF) then
              call try_q(W(34), K, constraints, n_cs, tol, ub, W(39))
              if (ub >= lam(4) - tol) return
            end if
          end do
        end do
      end do
    end if
  end subroutine constrained_upper

  pure subroutine constraint_null_basis(c, tol, U, ok)
    real(RK), intent(in)  :: c(4), tol
    real(RK), intent(out) :: U(4, 3)
    logical, intent(out)  :: ok
    real(RK) :: v(4), nrm, v2, sgn
    integer(IK) :: j
    nrm = sqrt(dot_product(c, c))
    U = ZERO
    ok = nrm > tol
    if (.not. ok) return
    v = c / nrm
    sgn = ONE
    if (v(1) < ZERO) sgn = -ONE
    v(1) = v(1) + sgn
    v2 = dot_product(v, v)
    do j = 1, 3
      U(j + 1, j) = ONE
      U(:, j) = U(:, j) - (TWO * v(j + 1) / v2) * v
    end do
  end subroutine constraint_null_basis

  pure subroutine try_q(q_in, K, constraints, n_cs, tol, ub, W)
    real(RK), intent(in)     :: q_in(4), K(4, 4), constraints(4, *), tol
    integer(IK), intent(in)  :: n_cs
    real(RK), intent(inout)  :: ub, W(*)
    ! W layout (5 elements): W(1:4)=q(4), W(5)=val
    logical     :: ok
    integer(IK) :: sign_
    do sign_ = 1, -1, -2
      W(1) = sign_*q_in(1); W(2) = sign_*q_in(2)
      W(3) = sign_*q_in(3); W(4) = sign_*q_in(4)
      call feasible(W(1), constraints, n_cs, tol, ok)
      if (ok) then
        W(5) = K(1,1)*W(1)**2 + K(2,2)*W(2)**2 + K(3,3)*W(3)**2 + K(4,4)*W(4)**2 &
             + 2*(K(1,2)*W(1)*W(2) + K(1,3)*W(1)*W(3) + K(1,4)*W(1)*W(4) &
                + K(2,3)*W(2)*W(3) + K(2,4)*W(2)*W(4) + K(3,4)*W(3)*W(4))
        if (W(5) > ub) ub = W(5)
        return
      end if
    end do
  end subroutine try_q

  pure subroutine edge_candidate(K, ci, cj, tol, q, W)
    real(RK), intent(in)    :: K(4, 4), ci(4), cj(4), tol
    real(RK), intent(out)   :: q(4)
    real(RK), intent(inout) :: W(*)
    ! W layout (32 elements):
    !   W(1:4)   = null vector 1 (u), W(5:8) = null vector 2 (v)  [ns(4,2) by seq assoc]
    !   W(9)     = B_coef, W(10) = C_coef, W(11) = t_star
    !   W(12:32) = null2 workspace (21 elements)
    q = ZERO
    call null2(ci, cj, W(1), tol, W(12))
    ! null2 writes ns(4,2): ns(:,1)=W(1:4), ns(:,2)=W(5:8)
    if (W(1)**2+W(2)**2+W(3)**2+W(4)**2 < HALF) return
    ! B_coef = HALF*(u^T K u - v^T K v)
    W(9) = HALF * ( &
        K(1,1)*W(1)**2 + K(2,2)*W(2)**2 + K(3,3)*W(3)**2 + K(4,4)*W(4)**2 &
      + 2*(K(1,2)*W(1)*W(2)+K(1,3)*W(1)*W(3)+K(1,4)*W(1)*W(4) &
          +K(2,3)*W(2)*W(3)+K(2,4)*W(2)*W(4)+K(3,4)*W(3)*W(4)) &
      - K(1,1)*W(5)**2 - K(2,2)*W(6)**2 - K(3,3)*W(7)**2 - K(4,4)*W(8)**2 &
      - 2*(K(1,2)*W(5)*W(6)+K(1,3)*W(5)*W(7)+K(1,4)*W(5)*W(8) &
          +K(2,3)*W(6)*W(7)+K(2,4)*W(6)*W(8)+K(3,4)*W(7)*W(8)))
    ! C_coef = u^T K v (symmetric bilinear form)
    W(10) = K(1,1)*W(1)*W(5) + K(2,2)*W(2)*W(6) + K(3,3)*W(3)*W(7) + K(4,4)*W(4)*W(8) &
          + K(1,2)*(W(1)*W(6)+W(2)*W(5)) + K(1,3)*(W(1)*W(7)+W(3)*W(5)) &
          + K(1,4)*(W(1)*W(8)+W(4)*W(5)) + K(2,3)*(W(2)*W(7)+W(3)*W(6)) &
          + K(2,4)*(W(2)*W(8)+W(4)*W(6)) + K(3,4)*(W(3)*W(8)+W(4)*W(7))
    W(11) = HALF * ATAN2(W(10), W(9))
    q(1) = COS(W(11))*W(1) + SIN(W(11))*W(5)
    q(2) = COS(W(11))*W(2) + SIN(W(11))*W(6)
    q(3) = COS(W(11))*W(3) + SIN(W(11))*W(7)
    q(4) = COS(W(11))*W(4) + SIN(W(11))*W(8)
  end subroutine edge_candidate

  pure subroutine vertex_candidate(ci, cj, ck, tol, q, W)
    real(RK), intent(in)    :: ci(4), cj(4), ck(4), tol
    real(RK), intent(out)   :: q(4)
    real(RK), intent(inout) :: W(*)
    ! W layout (22 elements):
    !   W(1:4)  = null vector (ns(:,1) by seq assoc)
    !   W(5)    = nrm
    !   W(6:22) = null3 workspace (17 elements)
    q = ZERO
    call null3(ci, cj, ck, W(1), tol, W(6))
    W(5) = W(1)**2 + W(2)**2 + W(3)**2 + W(4)**2
    W(5) = SQRT(W(5))
    if (W(5) > tol) then
      q(1) = W(1)/W(5); q(2) = W(2)/W(5); q(3) = W(3)/W(5); q(4) = W(4)/W(5)
    end if
  end subroutine vertex_candidate

  pure subroutine null2(ci, cj, ns, tol, W)
    real(RK), intent(in)    :: ci(4), cj(4), tol
    real(RK), intent(out)   :: ns(4, 2)
    ! ns(:,1) and ns(:,2) are the two null vectors (contiguous columns)
    real(RK), intent(inout) :: W(*)
    ! W layout (21 elements):
    !   W(1:16)  = onb(4,4) col-major: onb(:,k) = W(4k-3:4k)
    !   W(17:20) = work(4)
    !   W(21)    = nrm (scalar, reused)
    integer(IK) :: i, k, n_onb, n_null
    ns = ZERO;  n_onb = 0;  n_null = 0
    W(21) = ci(1)**2 + ci(2)**2 + ci(3)**2 + ci(4)**2
    W(21) = SQRT(W(21))
    if (W(21) < tol) return
    n_onb = 1
    W(1) = ci(1)/W(21); W(2) = ci(2)/W(21); W(3) = ci(3)/W(21); W(4) = ci(4)/W(21)
    W(17) = cj(1); W(18) = cj(2); W(19) = cj(3); W(20) = cj(4)
    do k = 1, n_onb
      W(21) = W(17)*W(4*k-3) + W(18)*W(4*k-2) + W(19)*W(4*k-1) + W(20)*W(4*k)
      W(17) = W(17)-W(21)*W(4*k-3); W(18) = W(18)-W(21)*W(4*k-2)
      W(19) = W(19)-W(21)*W(4*k-1); W(20) = W(20)-W(21)*W(4*k)
    end do
    W(21) = W(17)**2 + W(18)**2 + W(19)**2 + W(20)**2
    W(21) = SQRT(W(21))
    if (W(21) < tol) return
    n_onb = 2
    W(5) = W(17)/W(21); W(6) = W(18)/W(21); W(7) = W(19)/W(21); W(8) = W(20)/W(21)
    do i = 1, 4
      if (n_null == 2) exit
      W(17) = ZERO; W(18) = ZERO; W(19) = ZERO; W(20) = ZERO; W(16+i) = ONE
      do k = 1, n_onb
        W(21) = W(17)*W(4*k-3) + W(18)*W(4*k-2) + W(19)*W(4*k-1) + W(20)*W(4*k)
        W(17) = W(17)-W(21)*W(4*k-3); W(18) = W(18)-W(21)*W(4*k-2)
        W(19) = W(19)-W(21)*W(4*k-1); W(20) = W(20)-W(21)*W(4*k)
      end do
      W(21) = W(17)**2 + W(18)**2 + W(19)**2 + W(20)**2
      W(21) = SQRT(W(21))
      if (W(21) < tol) cycle
      W(17) = W(17)/W(21); W(18) = W(18)/W(21); W(19) = W(19)/W(21); W(20) = W(20)/W(21)
      n_onb = n_onb + 1
      W(4*n_onb-3) = W(17); W(4*n_onb-2) = W(18); W(4*n_onb-1) = W(19); W(4*n_onb) = W(20)
      n_null = n_null + 1
      ns(1,n_null) = W(17); ns(2,n_null) = W(18); ns(3,n_null) = W(19); ns(4,n_null) = W(20)
    end do
    if (n_null < 2) ns = ZERO
  end subroutine null2

  pure subroutine null3(ci, cj, ck, ns, tol, W)
    real(RK), intent(in)    :: ci(4), cj(4), ck(4), tol
    real(RK), intent(out)   :: ns(4, 1)
    ! ns(:,1) is the null vector (contiguous column)
    real(RK), intent(inout) :: W(*)
    ! W layout (17 elements):
    !   W(1:12)  = Q rows stored row-contiguous: W(4k-3:4k) = row k, k=1,2,3
    !   W(13:16) = work(4)
    !   W(17)    = nrm (scalar, reused)
    integer(IK) :: i, k
    ns = ZERO
    W(1)=ci(1); W(2)=ci(2); W(3)=ci(3); W(4)=ci(4)
    W(5)=cj(1); W(6)=cj(2); W(7)=cj(3); W(8)=cj(4)
    W(9)=ck(1); W(10)=ck(2); W(11)=ck(3); W(12)=ck(4)
    do k = 1, 3
      do i = 1, k-1
        W(17) = W(4*k-3)*W(4*i-3)+W(4*k-2)*W(4*i-2)+W(4*k-1)*W(4*i-1)+W(4*k)*W(4*i)
        W(4*k-3)=W(4*k-3)-W(17)*W(4*i-3); W(4*k-2)=W(4*k-2)-W(17)*W(4*i-2)
        W(4*k-1)=W(4*k-1)-W(17)*W(4*i-1); W(4*k  )=W(4*k  )-W(17)*W(4*i  )
      end do
      W(17) = W(4*k-3)**2+W(4*k-2)**2+W(4*k-1)**2+W(4*k)**2
      W(17) = SQRT(W(17))
      if (W(17) < tol) return
      W(4*k-3)=W(4*k-3)/W(17); W(4*k-2)=W(4*k-2)/W(17)
      W(4*k-1)=W(4*k-1)/W(17); W(4*k  )=W(4*k  )/W(17)
    end do
    do i = 1, 4
      W(13)=ZERO; W(14)=ZERO; W(15)=ZERO; W(16)=ZERO; W(12+i)=ONE
      do k = 1, 3
        W(17) = W(13)*W(4*k-3)+W(14)*W(4*k-2)+W(15)*W(4*k-1)+W(16)*W(4*k)
        W(13)=W(13)-W(17)*W(4*k-3); W(14)=W(14)-W(17)*W(4*k-2)
        W(15)=W(15)-W(17)*W(4*k-1); W(16)=W(16)-W(17)*W(4*k  )
      end do
      W(17) = W(13)**2+W(14)**2+W(15)**2+W(16)**2
      W(17) = SQRT(W(17))
      if (W(17) > tol) then
        ns(1,1)=W(13)/W(17); ns(2,1)=W(14)/W(17)
        ns(3,1)=W(15)/W(17); ns(4,1)=W(16)/W(17)
        return
      end if
    end do
  end subroutine null3

!| Compute max_{R ∈ A} tr[RC] for a convex SO(3) subregion A.
!
!  A is described by n_cs half-space constraints: A = {q∈S³ : A(:,k)^T q ≥ 0, k=1..n_cs}.
!  With n_cs=0 the full SO(3) group is searched and ret = λ_max(K).
!  Internally calls build_K, eigh4, and constrained_upper.
  pure subroutine subregion_upper(C, A, n_cs, tol, ret)
    real(RK), intent(in)    :: C(3, 3), A(4, *), tol
    integer(IK), intent(in) :: n_cs
    real(RK), intent(out)   :: ret
    real(RK) :: K(4, 4), lam(4), V(4, 4)
    call build_K(C, K)
    call eigh4(K, lam, V)
    call constrained_upper(K, lam, V, A, n_cs, tol, ret)
  end subroutine subregion_upper

end module mod_rotation
