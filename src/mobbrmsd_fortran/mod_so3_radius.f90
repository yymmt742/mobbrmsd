!| Radial-interval state for SO3 DFS quaternion partitioning.
!
!  The quaternion sphere S³ is parametrised by (q₀, x) with |q₀|²+|x|²=1.
!  The vector-part norm r = |x|² = sin²(θ/2) measures the rotation angle θ.
!  Partitioning by r splits the DFS into radial shells.
!
!  ENCODING
!  --------
!  State: rad(2) = (depth, bits).
!    depth: number of radial bisections applied (0 at root).
!    bits:  packed path: bit i (0-indexed, LSB) = 0 → left child at step i+1
!                                                = 1 → right child at step i+1.
!  Root interval: [r₁, r₂] = [0, 1] (all rotations).
!  Left  child:  [r₁, r*]  (smaller rotation angles), bits unchanged.
!  Right child:  [r*, r₂]  (larger rotation angles),  bit at current depth set.
!
!  EQUAL-VOLUME BISECTION
!  ----------------------
!  Volume element on S³ in (q₀, x) coordinates:
!    dV ∝ √r / √(1−r)  dr  (marginal in r = |x|²)
!  Cumulative CDF:
!    F(r) = arcsin(√r) − √r √(1−r),   F(0)=0, F(1)=π/2
!  Midpoint r* satisfies F(r*) = ½(F(r₁)+F(r₂)), found by bisection.
!
module mod_so3_radius
  use mod_params, only: IK, RK, RZERO, RONE
  implicit none
  private

  public :: rad_init
  public :: rad_decode
  public :: rad_midpoint_r
  public :: rad_update

  real(RK), parameter :: RHALF_S = 0.5_RK

contains

  !| Cumulative equal-volume CDF F(r) = arcsin(√r) − √r·√(1−r).
  pure function rad_cumul(r) result(fr)
    real(RK), intent(in) :: r
    real(RK) :: fr
    if (r <= RZERO) then
      fr = RZERO
    else if (r >= RONE) then
      fr = ASIN(RONE)         ! π/2
    else
      fr = ASIN(SQRT(r)) - SQRT(r * (RONE - r))
    end if
  end function rad_cumul

  !| Initialise radial state: depth=0, bits=0 → interval [0, 1].
  pure subroutine rad_init(rad)
    integer(IK), intent(out) :: rad(2)
    rad(1) = 0_IK  ! depth
    rad(2) = 0_IK  ! path bits
  end subroutine rad_init

  !| Decode radial state → interval [r1, r2] by replaying the bisection path.
  pure subroutine rad_decode(rad, r1, r2)
    integer(IK), intent(in) :: rad(2)
    real(RK), intent(out)   :: r1, r2
    integer(IK) :: depth, bits, i
    real(RK)    :: rm
    depth = rad(1)
    bits  = rad(2)
    r1 = RZERO
    r2 = RONE
    do i = 1, depth
      call rad_midpoint_r(r1, r2, rm)
      if (IAND(bits, ISHFT(1_IK, i - 1_IK)) == 0_IK) then
        r2 = rm           ! left child  → [r1, rm]
      else
        r1 = rm           ! right child → [rm, r2]
      end if
    end do
  end subroutine rad_decode

  !| Compute equal-volume midpoint rm of [r1, r2]:
  !  find rm s.t. F(rm) = ½(F(r1)+F(r2)) by bisection on F.
  pure subroutine rad_midpoint_r(r1, r2, rm)
    real(RK), intent(in)  :: r1, r2
    real(RK), intent(out) :: rm
    real(RK)    :: f_target, lo, hi, mid, f_mid
    integer(IK) :: iter
    f_target = RHALF_S * (rad_cumul(r1) + rad_cumul(r2))
    lo = r1
    hi = r2
    do iter = 1, 60
      mid   = RHALF_S * (lo + hi)
      f_mid = rad_cumul(mid)
      if (f_mid < f_target) then
        lo = mid
      else
        hi = mid
      end if
    end do
    rm = RHALF_S * (lo + hi)
  end subroutine rad_midpoint_r

  !| Update radial state for a child node.
  !  is_left = .true.  → left  child [r1, rm]: depth+1, bit at current depth = 0.
  !  is_left = .false. → right child [rm, r2]: depth+1, bit at current depth = 1.
  pure subroutine rad_update(rad, is_left, rad_new)
    integer(IK), intent(in)  :: rad(2)
    logical,     intent(in)  :: is_left
    integer(IK), intent(out) :: rad_new(2)
    rad_new(1) = rad(1) + 1_IK
    if (is_left) then
      rad_new(2) = rad(2)
    else
      rad_new(2) = IOR(rad(2), ISHFT(1_IK, rad(1)))
    end if
  end subroutine rad_update

end module mod_so3_radius
