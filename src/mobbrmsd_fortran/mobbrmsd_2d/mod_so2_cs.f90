!| Arcs that constrain the rotations in two dimensions, and the maximum of a linear function on them.
!
!  A rotation is represented by the unit vector \( \mathbf{q} = (\cos\theta, \sin\theta) \)
!  with the rotation angle \( \theta \).
!  The trace to be maximized is linear in it,
!
!  \[ \mathrm{tr}[R(\mathbf{q}) C] = \mathbf{k} \cdot \mathbf{q}, \qquad
!     \mathbf{k} = ( C_{11} + C_{22}, \; C_{12} - C_{21} ) \]
!
!  while it is a quadratic form of a quaternion in three dimensions.
!
!  An arc is the set of the rotations with \( \theta \in [\theta_1, \theta_2] \), where
!  \( 0 \le \theta_2 - \theta_1 \le \pi \). It is stored as the unit vectors of both ends,
!  `arc = (cos(theta_1), sin(theta_1), cos(theta_2), sin(theta_2))`.
!
!  The maximum on an arc is given by a closed form,
!
!  \[ u(\mathbf{k}) = \max_{\theta \in [\theta_1, \theta_2]} \mathbf{k} \cdot \mathbf{q}(\theta)
!     = \begin{cases} \lVert \mathbf{k} \rVert & \text{if the direction of } \mathbf{k} \text{ is in the arc} \\
!       \max( \mathbf{k} \cdot \mathbf{q}(\theta_1), \mathbf{k} \cdot \mathbf{q}(\theta_2) ) & \text{otherwise}
!       \end{cases} \]
!
!  so it is exact for any arc, unlike `so3_cs_upper` of `mod_so3_cs`.
!
!  This module has no state. The region of a node belongs to `mod_so2_dfs`.
module mod_so2_cs
  use mod_params, only: IK, RK, RZERO, RONE
  implicit none
  private
  public :: so2_cs_linear
  public :: so2_cs_max
  public :: so2_cs_half
  public :: so2_cs_center
  public :: so2_cs_bisect
  public :: so2_cs_upper
  public :: so2_cs_argmax

contains

  !| Vector \( \mathbf{k} \) of a cross-covariance matrix.
  pure subroutine so2_cs_linear(C, k)
    real(RK), intent(in)  :: C(2, 2)
    !! Cross-covariance matrix \( \sum_t \mathbf{y}_t \mathbf{x}_t^\top \).
    real(RK), intent(out) :: k(2)
    !! \( \mathbf{k} \).
    k(1) = C(1, 1) + C(2, 2)
    k(2) = C(1, 2) - C(2, 1)
  end subroutine so2_cs_linear

  !| Maximum of \( \mathbf{k} \cdot \mathbf{q} \) over all the rotations.
  pure subroutine so2_cs_max(k, val, q)
    real(RK), intent(in)  :: k(2)
    !! \( \mathbf{k} \).
    real(RK), intent(out) :: val
    !! Maximum, \( \lVert \mathbf{k} \rVert \).
    real(RK), intent(out) :: q(2)
    !! Rotation that gives it. It is the identity if \( \mathbf{k} \) is zero.
    val = SQRT(k(1) * k(1) + k(2) * k(2))
    if (val > RZERO) then
      q = k / val
    else
      q = [RONE, RZERO]
    end if
  end subroutine so2_cs_max

  !| Return a half of the circle, \( [0, \pi] \) or \( [\pi, 2\pi] \).
  pure function so2_cs_half(is_upper) result(res)
    logical, intent(in) :: is_upper
    !! True for \( [0, \pi] \).
    real(RK) :: res(4)
    !! Arc.
    res = [RONE, RZERO, -RONE, RZERO]
    if (.not. is_upper) res = -res
  end function so2_cs_half

  !| Unit vector at the center of an arc.
  !
  !  It is the direction of \( \mathbf{q}_1 + \mathbf{q}_2 \), which vanishes for a half of the circle.
  !  \( \mathbf{q}_2 - \mathbf{q}_1 \) rotated by \( -\pi / 2 \) has the same direction,
  !  and is used if the angle is not less than \( \pi / 2 \).
  pure function so2_cs_center(arc) result(res)
    real(RK), intent(in) :: arc(4)
    !! Arc.
    real(RK) :: res(2)
    !! Unit vector.
    if (arc(1) * arc(3) + arc(2) * arc(4) > RZERO) then
      res = [arc(1) + arc(3), arc(2) + arc(4)]
    else
      res = [arc(4) - arc(2), arc(1) - arc(3)]
    end if
    res = res / SQRT(res(1) * res(1) + res(2) * res(2))
  end function so2_cs_center

  !| Return the former or the latter half of an arc.
  pure function so2_cs_bisect(arc, is_former) result(res)
    real(RK), intent(in) :: arc(4)
    !! Arc.
    logical, intent(in) :: is_former
    !! True for the half on the side of \( \theta_1 \).
    real(RK) :: res(4)
    !! A half of the arc.
    res = arc
    if (is_former) then
      res(3:4) = so2_cs_center(arc)
    else
      res(1:2) = so2_cs_center(arc)
    end if
  end function so2_cs_bisect

  !| Maximum of \( \mathbf{k} \cdot \mathbf{q} \) on an arc, \( u(\mathbf{k}) \) of the module description.
  pure function so2_cs_upper(arc, k) result(res)
    real(RK), intent(in) :: arc(4)
    !! Arc.
    real(RK), intent(in) :: k(2)
    !! \( \mathbf{k} \).
    real(RK) :: res
    !! Maximum.
    if (arc(1) * k(2) - arc(2) * k(1) >= RZERO .and. k(1) * arc(4) - k(2) * arc(3) >= RZERO) then
      res = SQRT(k(1) * k(1) + k(2) * k(2))
    else
      res = MAX(arc(1) * k(1) + arc(2) * k(2), arc(3) * k(1) + arc(4) * k(2))
    end if
  end function so2_cs_upper

  !| Value of `so2_cs_upper`, and the rotation that gives it.
  !
  !  \( u \) is the maximum of linear functions, so it is convex, and \( \mathbf{m} \) is its subgradient,
  !  i.e. \( u(\mathbf{k}') \ge \mathbf{m} \cdot \mathbf{k}' \) for any \( \mathbf{k}' \).
  pure subroutine so2_cs_argmax(arc, k, ub, m)
    real(RK), intent(in)  :: arc(4)
    !! Arc.
    real(RK), intent(in)  :: k(2)
    !! \( \mathbf{k} \).
    real(RK), intent(out) :: ub
    !! Maximum, \( u(\mathbf{k}) \).
    real(RK), intent(out) :: m(2)
    !! Unit vector in the arc, \( u(\mathbf{k}) = \mathbf{m} \cdot \mathbf{k} \).
    real(RK) :: a, b
    a = arc(1) * k(1) + arc(2) * k(2)
    b = arc(3) * k(1) + arc(4) * k(2)
    if (a >= b) then
      ub = a; m = arc(1:2)
    else
      ub = b; m = arc(3:4)
    end if
    if (arc(1) * k(2) - arc(2) * k(1) < RZERO .or. k(1) * arc(4) - k(2) * arc(3) < RZERO) return
    a = SQRT(k(1) * k(1) + k(2) * k(2))
    if (a <= RZERO) return   ! any rotation gives zero
    ub = a
    m = k / a
  end subroutine so2_cs_argmax

end module mod_so2_cs
