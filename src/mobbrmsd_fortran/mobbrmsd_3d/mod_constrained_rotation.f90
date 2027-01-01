!| SO3 constrained rotation upper bound module.
!
!  Provides the K-matrix construction and the constrained maximisation routines
!  for the SO3 branch-and-bound. The eigensolver for the K-matrix is in `mod_eigh4`.
!  (Coutsias et al. doi:10.1002/jcc.25802)
module mod_constrained_rotation
  use mod_params, only: IK, RK, ZERO => RZERO, HALF => RHALF, ONE => RONE, TWO => RTWO
  implicit none
  private

  public :: build_K
  public :: K10_mv
  public :: qtKq
  public :: constrained_upper_worksize
  public :: constrained_upper
  public :: constrained_upper_nc_worksize
  public :: constrained_upper_nc

contains

!| Build the Horn/Coutsias K matrix from cross-covariance C(3,3), packed upper-triangular.
!
!  For any rotation R (represented by unit quaternion q), tr[RC] = q^T K q.
!  K is real symmetric; its maximum eigenvalue equals max_{R∈SO(3)} tr[RC].
!  Packed storage (row-major upper triangle):
!    K(1)=K11, K(2)=K12, K(3)=K13, K(4)=K14,
!    K(5)=K22, K(6)=K23, K(7)=K24, K(8)=K33, K(9)=K34, K(10)=K44.
  pure subroutine build_K(C, K)
    real(RK), intent(in)  :: C(3, 3)
    !! Cross-covariance matrix \(C = \sum_i x_i y_i^\top\).
    real(RK), intent(out) :: K(10)
    !! Packed upper-triangular K(10): K(1)=K11, K(2)=K12, K(3)=K13, K(4)=K14,
    !!   K(5)=K22, K(6)=K23, K(7)=K24, K(8)=K33, K(9)=K34, K(10)=K44.
    K(5) = C(2, 2) + C(3, 3)
    K(1) = C(1, 1) + K(5)
    K(2) = C(2, 3) - C(3, 2)
    K(3) = C(3, 1) - C(1, 3)
    K(4) = C(1, 2) - C(2, 1)
    K(5) = C(1, 1) - K(5)
    K(6) = C(1, 2) + C(2, 1)
    K(7) = C(3, 1) + C(1, 3)
    K(10) = C(2, 2) - C(3, 3)
    K(8) = -C(1, 1) + K(10)
    K(9) = C(2, 3) + C(3, 2)
    K(10) = -C(1, 1) - K(10)
  end subroutine build_K

!| Check that a quaternion is in the region of `constrained_upper_nc`, within the tolerance.
  pure subroutine feasible(q, constraints, n_cs, r1, r2, tol, ok)
    real(RK), intent(in)    :: q(4)
    !! Unit quaternion.
    real(RK), intent(in)    :: constraints(4, *)
    !! Normals of the halfplanes.
    integer(IK), intent(in) :: n_cs
    !! Number of the halfplanes.
    real(RK), intent(in)    :: r1
    !! Lower bound of \( q_2^2 + q_3^2 + q_4^2 \).
    real(RK), intent(in)    :: r2
    !! Upper bound of \( q_2^2 + q_3^2 + q_4^2 \).
    real(RK), intent(in)    :: tol
    !! Tolerance.
    logical, intent(out)    :: ok
    !! True if all the constraints are satisfied.
    real(RK)                :: inner
    integer(IK)             :: k
    inner = q(2)**2 + q(3)**2 + q(4)**2
    ok = inner >= r1 - tol .and. inner <= r2 + tol
    if (.not. ok) return
    do k = 1, n_cs
      call dot_product_4(constraints(1, k), q, inner)
      if (inner < -tol) then
        ok = .false.; return
      end if
    end do
  end subroutine feasible

!| Inquire function for memory size of constrained_upper.
  pure elemental function constrained_upper_worksize() result(res)
    integer(IK) :: res
    !! The minimum memory size required by constrained_upper.
    res = 99
  end function constrained_upper_worksize

!| Maximum of \( \mathbf{q}^\top K \mathbf{q} \) in a region given by `s_to_S` of `mod_so3_cs`.
!
!  The region is that of `constrained_upper_nc` with the six halfplanes, the radial constraint, and
!
!  \[ q_1 = \cos(\theta / 2) \ge 0 \]
!
!  The last one is always added as the seventh halfplane. \( \mathbf{q} \) and \( -\mathbf{q} \) are the same
!  rotation, and the rotation angle \( \theta \in [0, \pi] \) requires it. It is the region of a node of
!  `mod_so3_dfs`. Without it, the rotations about the opposite axes would also be included.
  pure subroutine constrained_upper(K, lam, V, a1, a2, b1, b2, c1, c2, r1, r2, tol, ub, W, q_out)
    real(RK), intent(in) :: K(10), lam(4), V(4, 4)
    !! K matrix (packed upper-triangular K(10)), its eigenvalues and eigenvectors.
    real(RK), intent(in) :: a1(4), a2(4), b1(4), b2(4), c1(4), c2(4)
    !! Normals of the halfplanes. Zero vector = inactive.
    real(RK), intent(in) :: r1, r2
    !! Bounds of \( r = \sin^2(\theta/2) \). \( r_1 = 0 \) and \( r_2 = 1 \) mean no constraint.
    real(RK), intent(in) :: tol
    !! Numerical tolerance.
    real(RK), intent(out) :: ub
    !! Maximum in the region.
    real(RK), intent(inout) :: W(*)
    !! Working memory of `constrained_upper_worksize` elements.
    real(RK), intent(out), optional :: q_out(4)
    !! Optional: on exit, the quaternion that gives `ub`.
    integer(IK), parameter :: CS_OFF = 71_IK
    !! The normals are stored after the working memory of `constrained_upper_nc`.
    integer(IK) :: n_cs
    n_cs = 0_IK
    if (ANY(a1 /= ZERO)) then; W(CS_OFF + 4 * n_cs + 1:CS_OFF + 4 * n_cs + 4) = a1; n_cs = n_cs + 1_IK; end if
    if (ANY(a2 /= ZERO)) then; W(CS_OFF + 4 * n_cs + 1:CS_OFF + 4 * n_cs + 4) = a2; n_cs = n_cs + 1_IK; end if
    if (ANY(b1 /= ZERO)) then; W(CS_OFF + 4 * n_cs + 1:CS_OFF + 4 * n_cs + 4) = b1; n_cs = n_cs + 1_IK; end if
    if (ANY(b2 /= ZERO)) then; W(CS_OFF + 4 * n_cs + 1:CS_OFF + 4 * n_cs + 4) = b2; n_cs = n_cs + 1_IK; end if
    if (ANY(c1 /= ZERO)) then; W(CS_OFF + 4 * n_cs + 1:CS_OFF + 4 * n_cs + 4) = c1; n_cs = n_cs + 1_IK; end if
    if (ANY(c2 /= ZERO)) then; W(CS_OFF + 4 * n_cs + 1:CS_OFF + 4 * n_cs + 4) = c2; n_cs = n_cs + 1_IK; end if
    W(CS_OFF + 4 * n_cs + 1:CS_OFF + 4 * n_cs + 4) = [ONE, ZERO, ZERO, ZERO]; n_cs = n_cs + 1_IK
    call constrained_upper_nc(K, lam, V, W(CS_OFF + 1), n_cs, r1, r2, tol, ub, W, q_out)
  end subroutine constrained_upper

!| Inquire function for memory size of constrained_upper_nc.
  pure elemental function constrained_upper_nc_worksize() result(res)
    integer(IK) :: res
    !! The minimum memory size required by constrained_upper_nc.
    res = 71
  end function constrained_upper_nc_worksize

!| Maximum of \( \mathbf{q}^\top K \mathbf{q} \) subject to any number of halfplanes and the radial constraint.
!
!  The region is
!
!  \[ A = \left\{ \mathbf{q} \in S^3 \mid \mathbf{n}_k \cdot \mathbf{q} \ge 0, \;
!     r_1 \le \lVert \mathbf{v} \rVert^2 \le r_2 \right\}, \qquad
!     \mathbf{v} = (q_2, q_3, q_4), \quad \lVert \mathbf{v} \rVert^2 = \sin^2(\theta/2) \]
!
!  where \( \theta \) is the rotation angle. The maximum is exact, i.e. no constraint is approximated.
!
!  The maximum is a critical point with some of the constraints active. All of them are examined:
!
!  | Active halfplanes | Radial constraint is inactive      | Radial constraint is active      |
!  | :---------------- | :--------------------------------- | :------------------------------- |
!  | 0                 | Eigenvectors of \( K \)            | Local maxima on a sphere         |
!  | 1                 | Eigenvectors on the face           | Local maxima on a circle         |
!  | 2                 | Maximum on a great circle          | Two points                       |
!  | 3                 | A point                            | -                                |
!
!  On the sphere \( \lVert \mathbf{v} \rVert = s \), \( \mathbf{q} = (\sqrt{1 - s^2}, s \mathbf{n}) \) with a unit
!  vector \( \mathbf{n} \), and the objective is quadratic but not homogeneous in \( \mathbf{n} \).
!  Its local maxima are given by `sphere_max`.
!
!@note
!    \( \mathbf{q} \) and \( -\mathbf{q} \) are the same rotation, but the halfplanes distinguish them.
!    The normals of `mod_so3_cs` do not restrict the sign of \( q_1 \), and its regions are for
!    \( q_1 = \cos(\theta/2) \ge 0 \). Use `constrained_upper` for them, which adds the normal \( (1, 0, 0, 0) \).
!    Otherwise, the region has also the rotations about the opposite axes,
!    and the maximum is not smaller than that for \( q_1 \ge 0 \).
!@endnote
!
!  W layout (71 elements):
!    W(1:12)  = U(4,3) col-major: U(:,k) = W(4k-3:4k)
!    W(13:21) = B(3,3) col-major: B(i,j) = W(12+3*(j-1)+i)
!    W(22:24) = evals(3)
!    W(25:33) = evecs(3,3) col-major: evecs(i,j) = W(24+3*(j-1)+i)
!    W(34:37) = q(4)
!    W(38)    = maximum of the eigenvalues on the faces
!    W(39)    = tol2  (= tol*tol, precomputed once)
!    W(40:71) = callee scratch (max 32 elements)
  pure subroutine constrained_upper_nc(K, lam, V, normals, n_cs, r1, r2, tol, ub, W, q_out)
    real(RK), intent(in)    :: K(10), lam(4), V(4, 4)
    !! K matrix (packed upper-triangular K(10)), its eigenvalues and eigenvectors.
    real(RK), intent(in)    :: normals(4, *)
    !! Normals of the halfplanes, \( \mathbf{n}_k \).
    integer(IK), intent(in) :: n_cs
    !! Number of the halfplanes. The time is \( O(n^3) \).
    real(RK), intent(in)    :: r1, r2
    !! Bounds of \( r = \sin^2(\theta/2) \). \( r_1 = 0 \) and \( r_2 = 1 \) mean no constraint.
    real(RK), intent(in)    :: tol
    !! Numerical tolerance of the constraints.
    real(RK), intent(out)   :: ub
    !! Maximum in the region, or `-HUGE(ub)` if the region is empty.
    real(RK), intent(inout) :: W(*)
    !! Working memory of `constrained_upper_nc_worksize` elements.
    real(RK), intent(out), optional :: q_out(4)
    !! Optional: on exit, the quaternion that gives `ub`.
    real(RK)    :: M(3, 3), lam3(3), U3(3, 3), s(2)
    integer(IK) :: i, j, jj, kk, ii, ir, n_s
    logical     :: ok

    ub = -HUGE(ub)
    if (PRESENT(q_out)) q_out = V(:, 4)
    ! Radii of the spheres on which the radial constraint is active
    n_s = 0_IK
    if (r1 > ZERO) then; n_s = n_s + 1_IK; s(n_s) = SQRT(MIN(r1, ONE)); end if
    if (r2 < ONE) then; n_s = n_s + 1_IK; s(n_s) = SQRT(MAX(r2, ZERO)); end if
    if (n_cs == 0_IK .and. n_s == 0_IK) then
      ub = lam(4); return
    end if

    ! No active constraint
    do i = 4, 1, -1
      call try_q(V(:, i), K, normals, n_cs, r1, r2, tol, ub, W(40), q_out)
      if (ub >= lam(4) - tol) return
    end do

    ! Only the radial constraint is active
    if (n_s > 0) then
      M(:, 1) = [K(5), K(6), K(7)]; M(:, 2) = [K(6), K(8), K(9)]; M(:, 3) = [K(7), K(9), K(10)]
      call eigh3(M, lam3, U3)
      do ir = 1, n_s
        call radial_face(K, lam3, U3, s(ir), normals, n_cs, r1, r2, tol, ub, W(40), q_out)
      end do
    end if

    ! One halfplane is active
    W(39) = tol * tol
    W(38) = -HUGE(ub)
    do j = 1, n_cs
      call constraint_null_basis(normals(:, j), W(39), W(1), ok)
      if (.not. ok) cycle
      do jj = 1, 3
        W(39 + 4 * (jj - 1) + 1) = K(1) * W(4 * jj - 3) + K(2) * W(4 * jj - 2) + K(3) * W(4 * jj - 1) + K(4) * W(4 * jj)
        W(39 + 4 * (jj - 1) + 2) = K(2) * W(4 * jj - 3) + K(5) * W(4 * jj - 2) + K(6) * W(4 * jj - 1) + K(7) * W(4 * jj)
        W(39 + 4 * (jj - 1) + 3) = K(3) * W(4 * jj - 3) + K(6) * W(4 * jj - 2) + K(8) * W(4 * jj - 1) + K(9) * W(4 * jj)
        W(39 + 4 * (jj - 1) + 4) = K(4) * W(4 * jj - 3) + K(7) * W(4 * jj - 2) + K(9) * W(4 * jj - 1) + K(10) * W(4 * jj)
      end do
      do jj = 1, 3
        do ii = 1, 3
          W(12 + 3 * (jj - 1) + ii) = W(4 * (ii - 1) + 1) * W(39 + 4 * (jj - 1) + 1) &
                                      + W(4 * (ii - 1) + 2) * W(39 + 4 * (jj - 1) + 2) &
                                      + W(4 * (ii - 1) + 3) * W(39 + 4 * (jj - 1) + 3) &
                                      + W(4 * (ii - 1) + 4) * W(39 + 4 * (jj - 1) + 4)
        end do
      end do
      call eigh3(W(13), W(22), W(25))
      if (W(24) > W(38)) W(38) = W(24)
      do i = 1, 3
        do ii = 1, 4
          W(33 + ii) = W(ii) * W(24 + 3 * (i - 1) + 1) + W(4 + ii) * W(24 + 3 * (i - 1) + 2) &
                       + W(8 + ii) * W(24 + 3 * (i - 1) + 3)
        end do
        call try_q(W(34), K, normals, n_cs, r1, r2, tol, ub, W(40), q_out)
        if (ub >= lam(4) - tol) return
      end do
    end do
    ! The rest of the candidates are on the faces
    if (ub >= W(38) - tol) return

    ! One or two halfplanes and the radial constraint are active
    do ir = 1, n_s
      do j = 1, n_cs
        call radial_circle(K, M, s(ir), normals(:, j), normals, n_cs, r1, r2, tol, ub, W(40), q_out)
        do jj = j + 1, n_cs
          call radial_vertex(K, s(ir), normals(:, j), normals(:, jj), &
                             normals, n_cs, r1, r2, tol, ub, W(40), q_out)
        end do
      end do
    end do

    ! Two halfplanes are active
    do j = 1, n_cs - 1
      do kk = j + 1, n_cs
        call edge_candidate(K, normals(:, j), normals(:, kk), W(34), W(40), ok)
        if (.not. ok) cycle
        call try_q(W(34), K, normals, n_cs, r1, r2, tol, ub, W(40), q_out)
        if (ub >= lam(4) - tol) return
      end do
    end do

    ! Three halfplanes are active
    do j = 1, n_cs - 2
      do jj = j + 1, n_cs - 1
        do kk = jj + 1, n_cs
          call null3(normals(:, j), normals(:, jj), normals(:, kk), W(34), ok)
          if (.not. ok) cycle
          call try_q(W(34), K, normals, n_cs, r1, r2, tol, ub, W(40), q_out)
          if (ub >= lam(4) - tol) return
        end do
      end do
    end do
  end subroutine constrained_upper_nc

!| Candidates on the sphere \( \lVert \mathbf{v} \rVert = s \) without active halfplanes.
!
!  The objective is \( s^2 \mathbf{n}^\top M \mathbf{n} + 2 c s \mathbf{k} \cdot \mathbf{n} \) and a constant, where
!  \( c = \sqrt{1 - s^2} \), \( \mathbf{k} = (K_{12}, K_{13}, K_{14}) \) and \( M \) is the lower-right block of \( K \).
  pure subroutine radial_face(K, lam3, U3, s, normals, n_cs, r1, r2, tol, ub, W, q_out)
    real(RK), intent(in)    :: K(10)
    !! Packed upper triangle of the matrix.
    real(RK), intent(in)    :: lam3(3)
    !! Eigenvalues of \( M \) in ascending order.
    real(RK), intent(in)    :: U3(3, 3)
    !! Eigenvectors of \( M \).
    real(RK), intent(in)    :: s
    !! Radius of the sphere.
    real(RK), intent(in)    :: normals(4, *)
    !! Normals of the halfplanes.
    integer(IK), intent(in) :: n_cs
    !! Number of the halfplanes.
    real(RK), intent(in)    :: r1, r2
    !! Bounds of \( \lVert \mathbf{v} \rVert^2 \).
    real(RK), intent(in)    :: tol
    !! Tolerance of the constraints.
    real(RK), intent(inout) :: ub
    !! Maximum found so far.
    real(RK), intent(inout) :: W(*)
    !! Working memory of 5 elements.
    real(RK), intent(inout), optional :: q_out(4)
    !! Quaternion that gives `ub`.
    real(RK)    :: c, y(3, 2)
    integer(IK) :: i, n_y
    c = SQRT(MAX(ZERO, ONE - s**2))
    call sphere_max(3_IK, s**2 * lam3, c * s * MATMUL(K(2:4), U3), y, n_y)
    do i = 1, n_y
      call try_q([c, s * MATMUL(U3, y(:, i))], K, normals, n_cs, r1, r2, tol, ub, W, q_out)
    end do
  end subroutine radial_face

!| Candidates on the intersection of the sphere \( \lVert \mathbf{v} \rVert = s \) and a halfplane.
!
!  For the normal \( (h_1, \mathbf{h}) \) and \( \hat{\mathbf{h}} = \mathbf{h} / \lVert \mathbf{h} \rVert \), it is a circle
!  \( \mathbf{n} = t \hat{\mathbf{h}} + \sqrt{1 - t^2} \, \mathbf{y} \), where
!  \( t = -c h_1 / (s \lVert \mathbf{h} \rVert) \) and \( \mathbf{y} \) is a unit vector normal to \( \mathbf{h} \).
  pure subroutine radial_circle(K, M, s, h, normals, n_cs, r1, r2, tol, ub, W, q_out)
    real(RK), intent(in)    :: K(10)
    !! Packed upper triangle of the matrix.
    real(RK), intent(in)    :: M(3, 3)
    !! Lower-right block of the matrix.
    real(RK), intent(in)    :: s
    !! Radius of the sphere.
    real(RK), intent(in)    :: h(4)
    !! Normal of the active halfplane.
    real(RK), intent(in)    :: normals(4, *)
    !! Normals of the halfplanes.
    integer(IK), intent(in) :: n_cs
    !! Number of the halfplanes.
    real(RK), intent(in)    :: r1, r2
    !! Bounds of \( \lVert \mathbf{v} \rVert^2 \).
    real(RK), intent(in)    :: tol
    !! Tolerance of the constraints.
    real(RK), intent(inout) :: ub
    !! Maximum found so far.
    real(RK), intent(inout) :: W(*)
    !! Working memory of 5 elements.
    real(RK), intent(inout), optional :: q_out(4)
    !! Quaternion that gives `ub`.
    real(RK)    :: c, t, p, x, cs, sn, e(3), a(3), b(3), g(3), Ma(3), Mb(3), B2(3), lam2(2), y(2, 2)
    integer(IK) :: i, n_y
    c = SQRT(MAX(ZERO, ONE - s**2))
    call circle_plane(c, s, h, e, t)
    if (ABS(t) > ONE) return
    p = SQRT(ONE - t**2)
    ! Orthonormal basis of the plane normal to e
    a = ZERO
    a(MINLOC(ABS(e), dim=1)) = ONE
    a = a - DOT_PRODUCT(a, e) * e
    a = a / SQRT(SUM(a**2))
    b = [e(2) * a(3) - e(3) * a(2), e(3) * a(1) - e(1) * a(3), e(1) * a(2) - e(2) * a(1)]
    ! Diagonalize the quadratic part by rotating the basis
    Ma = MATMUL(M, a); Mb = MATMUL(M, b)
    B2 = [DOT_PRODUCT(a, Ma), DOT_PRODUCT(a, Mb), DOT_PRODUCT(b, Mb)]
    x = HALF * ATAN2(TWO * B2(2), B2(1) - B2(3))   ! the larger eigenvalue for (cs, sn)
    cs = COS(x); sn = SIN(x)
    g = cs * b - sn * a
    a = cs * a + sn * b
    b = g
    x = SQRT((HALF * (B2(1) - B2(3)))**2 + B2(2)**2)
    lam2 = HALF * (B2(1) + B2(3)) + [-x, x]
    g = c * s * p * K(2:4) + s**2 * p * t * MATMUL(M, e)
    call sphere_max(2_IK, (s * p)**2 * lam2, [DOT_PRODUCT(g, b), DOT_PRODUCT(g, a)], y, n_y)
    do i = 1, n_y
      call try_q([c, s * (t * e + p * (y(1, i) * b + y(2, i) * a))], &
                 K, normals, n_cs, r1, r2, tol, ub, W, q_out)
    end do
  end subroutine radial_circle

!| Two points at the intersection of the sphere \( \lVert \mathbf{v} \rVert = s \) and two halfplanes.
  pure subroutine radial_vertex(K, s, h1, h2, normals, n_cs, r1, r2, tol, ub, W, q_out)
    real(RK), intent(in)    :: K(10)
    !! Packed upper triangle of the matrix.
    real(RK), intent(in)    :: s
    !! Radius of the sphere.
    real(RK), intent(in)    :: h1(4), h2(4)
    !! Normals of the active halfplanes.
    real(RK), intent(in)    :: normals(4, *)
    !! Normals of the halfplanes.
    integer(IK), intent(in) :: n_cs
    !! Number of the halfplanes.
    real(RK), intent(in)    :: r1, r2
    !! Bounds of \( \lVert \mathbf{v} \rVert^2 \).
    real(RK), intent(in)    :: tol
    !! Tolerance of the constraints.
    real(RK), intent(inout) :: ub
    !! Maximum found so far.
    real(RK), intent(inout) :: W(*)
    !! Working memory of 5 elements.
    real(RK), intent(inout), optional :: q_out(4)
    !! Quaternion that gives `ub`.
    real(RK) :: c, t1, t2, e1(3), e2(3), x(3), p(3), d, g, rem
    c = SQRT(MAX(ZERO, ONE - s**2))
    call circle_plane(c, s, h1, e1, t1)
    call circle_plane(c, s, h2, e2, t2)
    if (ABS(t1) > ONE .or. ABS(t2) > ONE) return
    x = [e1(2) * e2(3) - e1(3) * e2(2), e1(3) * e2(1) - e1(1) * e2(3), e1(1) * e2(2) - e1(2) * e2(1)]
    d = SUM(x**2)
    if (d <= EPSILON(ONE)**2) return   ! parallel
    g = DOT_PRODUCT(e1, e2)
    p = ((t1 - g * t2) * e1 + (t2 - g * t1) * e2) / d
    rem = ONE - SUM(p**2)
    if (rem < ZERO) return
    x = SQRT(rem / d) * x
    call try_q([c, s * (p + x)], K, normals, n_cs, r1, r2, tol, ub, W, q_out)
    call try_q([c, s * (p - x)], K, normals, n_cs, r1, r2, tol, ub, W, q_out)
  end subroutine radial_vertex

!| Plane \( \mathbf{e} \cdot \mathbf{n} = t \) of a halfplane on the sphere \( \mathbf{q} = (c, s \mathbf{n}) \).
  pure subroutine circle_plane(c, s, h, e, t)
    real(RK), intent(in)  :: c
    !! Scalar part of the quaternion.
    real(RK), intent(in)  :: s
    !! Norm of the vector part.
    real(RK), intent(in)  :: h(4)
    !! Normal of the halfplane.
    real(RK), intent(out) :: e(3)
    !! Unit vector.
    real(RK), intent(out) :: t
    !! Distance from the origin. It is larger than 1 if there is no intersection.
    real(RK) :: x
    x = SQRT(h(2)**2 + h(3)**2 + h(4)**2)
    e = [ONE, ZERO, ZERO]
    t = TWO
    if (c * ABS(h(1)) > s * x .or. s * x <= ZERO) return
    e = h(2:4) / x
    t = -c * h(1) / (s * x)
  end subroutine circle_plane

!| Local maxima of \( \sum_i \lambda_i y_i^2 + 2 \sum_i \beta_i y_i \) on the unit sphere or the unit circle.
!
!  A critical point is \( y_i = \beta_i / (\mu - \lambda_i) \) with the multiplier \( \mu \) that satisfies
!  \( \sum_i y_i^2 = 1 \). The global maximum has \( \mu \ge \lambda_n \). There is at most one more local
!  maximum, whose multiplier is the largest root in \( (\lambda_{n-1}, \lambda_n) \)
!  (J. M. Martinez, SIAM J. Optim. 4, 159 (1994)).
!  If \( \beta_n = 0 \), there may be two equivalent maxima with \( \mu = \lambda_n \).
!
!  The distance from \( \lambda_n \) is used as the unknown for avoiding the cancellation.
  pure subroutine sphere_max(n, lam, beta, y, n_y)
    integer(IK), intent(in)  :: n
    !! Dimension, 2 or 3.
    real(RK), intent(in)     :: lam(n)
    !! Coefficients of the quadratic part in ascending order.
    real(RK), intent(in)     :: beta(n)
    !! Coefficients of the linear part.
    real(RK), intent(out)    :: y(n, 2)
    !! Local maxima.
    integer(IK), intent(out) :: n_y
    !! Number of the local maxima.
    integer(IK), parameter :: MAX_IT = 100_IK
    real(RK)    :: d(n), x, x_new, hi, f, g, nb
    integer(IK) :: i, it
    d = lam(n) - lam
    nb = SQRT(SUM(beta**2))
    y = ZERO
    ! beta(n) is negligible: the maximum may be at mu = lam(n)
    if (ABS(beta(n)) <= EPSILON(ONE)**2 * (nb + MAXVAL(d))) then
      f = ONE
      do i = 1, n - 1
        if (ABS(beta(i)) <= ZERO) cycle
        if (ABS(beta(i)) >= d(i)) then; f = -ONE; exit; end if
        y(i, 1) = beta(i) / d(i)
        f = f - y(i, 1)**2
      end do
      if (f >= ZERO) then
        y(:, 2) = y(:, 1)
        y(n, 1) = SQRT(f); y(n, 2) = -y(n, 1)
        n_y = 2_IK
        return
      end if
    end if
    ! Global maximum: the root x = mu - lam(n) > 0. The function is not less than 1 at x, and not more at hi.
    n_y = 1_IK
    x = MAX(MAXVAL(ABS(beta) - d), ABS(beta(n)))
    hi = nb
    do it = 1, MAX_IT
      call secular(x, f, g)
      if (f <= ONE) exit
      x_new = MIN(x + (f - ONE) / g, hi)
      call secular(HALF * (x + hi), f, g)
      if (f >= ONE) then; x_new = MAX(x_new, HALF * (x + hi)); else; hi = HALF * (x + hi); end if
      if (x_new - x <= 4 * EPSILON(ONE) * x) exit
      x = x_new
    end do
    y(:, 1) = beta / (x + d)
    y(:, 1) = y(:, 1) / SQRT(SUM(y(:, 1)**2))
    ! The other local maximum: the smallest root x = lam(n) - mu. The function is convex, and is larger than
    ! 1 at the initial value, so Newton's method does not go over the root.
    x = ABS(beta(n))
    if (x >= d(n - 1) .or. x <= ZERO) return
    do it = 1, MAX_IT
      call secular(-x, f, g)
      if (f <= ONE) exit
      if (g <= ZERO) return   ! no root
      x_new = x + (f - ONE) / g
      if (x_new >= d(n - 1)) return
      if (x_new - x <= 4 * EPSILON(ONE) * x) exit
      x = x_new
    end do
    n_y = 2_IK
    y(:, 2) = beta / (d - x)
    y(:, 2) = y(:, 2) / SQRT(SUM(y(:, 2)**2))
  contains
    !| Squared norm of `beta / (x + d)`, and the rate of its decrease as `x` leaves zero.
    pure subroutine secular(x, f, g)
      real(RK), intent(in)  :: x
      !! Distance from the largest eigenvalue.
      real(RK), intent(out) :: f
      !! Squared norm.
      real(RK), intent(out) :: g
      !! Minus the derivative with respect to \( |x| \).
      real(RK) :: z
      integer(IK) :: i
      f = ZERO; g = ZERO
      do i = 1, n
        if (ABS(beta(i)) <= ZERO) cycle
        z = ONE / (x + d(i))
        f = f + (beta(i) * z)**2
        g = g + TWO * beta(i)**2 * z * z * z
      end do
      if (x < ZERO) g = -g
    end subroutine secular
  end subroutine sphere_max

  pure subroutine constraint_null_basis(c, tol2, U, ok)
    real(RK), intent(in)  :: c(4), tol2
    real(RK), intent(out) :: U(4, 3)
    logical, intent(out)  :: ok
    real(RK) :: v(4), nrm, v2, sgn
    integer(IK) :: j
    call dot_product_4(c, c, nrm)
    U = ZERO
    ok = nrm > tol2
    if (.not. ok) return
    v = c / SQRT(nrm)
    sgn = ONE
    if (v(1) < ZERO) sgn = -ONE
    v(1) = v(1) + sgn
    call dot_product_4(v, v, v2)
    do j = 1, 3
      U(j + 1, j) = ONE
      U(:, j) = U(:, j) - (TWO * v(j + 1) / v2) * v
    end do
  end subroutine constraint_null_basis

!| Update the maximum by a candidate or its negative, if it is in the region.
  pure subroutine try_q(q_in, K, constraints, n_cs, r1, r2, tol, ub, W, q_out)
    real(RK), intent(in)     :: q_in(4), K(10), constraints(4, *), r1, r2, tol
    integer(IK), intent(in)  :: n_cs
    real(RK), intent(inout)  :: ub, W(*)
    real(RK), intent(inout), optional :: q_out(4)
    ! W layout (5 elements): W(1:4)=q(4), W(5)=val
    logical     :: ok
    integer(IK) :: sign_
    do sign_ = 1, -1, -2
      W(1) = sign_ * q_in(1); W(2) = sign_ * q_in(2)
      W(3) = sign_ * q_in(3); W(4) = sign_ * q_in(4)
      call feasible(W(1), constraints, n_cs, r1, r2, tol, ok)
      if (ok) then
        W(5) = K(1) * W(1)**2 + K(5) * W(2)**2 + K(8) * W(3)**2 + K(10) * W(4)**2 &
               + 2 * (K(2) * W(1) * W(2) + K(3) * W(1) * W(3) + K(4) * W(1) * W(4) &
                      + K(6) * W(2) * W(3) + K(7) * W(2) * W(4) + K(9) * W(3) * W(4))
        if (W(5) > ub) then
          ub = W(5)
          if (PRESENT(q_out)) q_out(1:4) = W(1:4)
        end if
        return
      end if
    end do
  end subroutine try_q

!| Maximizer of \(q^\top Kq\) on the unit circle orthogonal to \(c_i\) and \(c_j\).
  pure subroutine edge_candidate(K, ci, cj, q, W, ok)
    real(RK), intent(in)    :: K(10)
    !! Packed upper triangle of the matrix.
    real(RK), intent(in)    :: ci(4)
    !! The first normal.
    real(RK), intent(in)    :: cj(4)
    !! The second normal.
    real(RK), intent(out)   :: q(4)
    !! The maximizer, or 0 if `ok` is false.
    real(RK), intent(inout) :: W(*)
    !! Working memory of 11 elements.
    logical, intent(out)    :: ok
    !! False if the normals do not determine the circle.
    ! W layout (11 elements):
    !   W(1:4)   = null vector 1 (u), W(5:8) = null vector 2 (v)  [ns(4,2) by seq assoc]
    !   W(9)     = B_coef, W(10) = C_coef, W(11) = t_star
    q = ZERO
    call null2(ci, cj, W(1), ok) ! null2 writes ns(4,2): ns(:,1)=W(1:4), ns(:,2)=W(5:8)
    if (.not. ok) return
    ! B_coef = HALF * (u^T K u - v^T K v)
    W(9) = HALF * ( &
           K(1) * W(1)**2 + K(5) * W(2)**2 + K(8) * W(3)**2 + K(10) * W(4)**2 &
           + 2 * (K(2) * W(1) * W(2) + K(3) * W(1) * W(3) + K(4) * W(1) * W(4) &
                  + K(6) * W(2) * W(3) + K(7) * W(2) * W(4) + K(9) * W(3) * W(4)) &
           - K(1) * W(5)**2 - K(5) * W(6)**2 - K(8) * W(7)**2 - K(10) * W(8)**2 &
           - 2 * (K(2) * W(5) * W(6) + K(3) * W(5) * W(7) + K(4) * W(5) * W(8) &
                  + K(6) * W(6) * W(7) + K(7) * W(6) * W(8) + K(9) * W(7) * W(8)))
    ! C_coef = u^T K v (symmetric bilinear form)
    W(10) = K(1) * W(1) * W(5) + K(5) * W(2) * W(6) + K(8) * W(3) * W(7) + K(10) * W(4) * W(8) &
            + K(2) * (W(1) * W(6) + W(2) * W(5)) + K(3) * (W(1) * W(7) + W(3) * W(5)) &
            + K(4) * (W(1) * W(8) + W(4) * W(5)) + K(6) * (W(2) * W(7) + W(3) * W(6)) &
            + K(7) * (W(2) * W(8) + W(4) * W(6)) + K(9) * (W(3) * W(8) + W(4) * W(7))
    W(11) = HALF * ATAN2(W(10), W(9))
    W(9) = COS(W(11)); W(10) = SIN(W(11))   ! cache; W(9,10) no longer hold B,C coefficients
    q(1) = W(9) * W(1) + W(10) * W(5)
    q(2) = W(9) * W(2) + W(10) * W(6)
    q(3) = W(9) * W(3) + W(10) * W(7)
    q(4) = W(9) * W(4) + W(10) * W(8)
  end subroutine edge_candidate

!| Compute ret = DOT_PRODUCT(A, B)
  pure subroutine dot_product_4(A, B, ret)
    real(RK), intent(in)    :: A(4), B(4)
    real(RK), intent(inout) :: ret
    ret = A(1) * B(1) + A(2) * B(2) + A(3) * B(3) + A(4) * B(4)
  end subroutine dot_product_4

!| Packed quadratic form q^T K q for K(10) upper-triangular packed storage.
  pure function qtKq(K, q) result(val)
    real(RK), intent(in) :: K(10), q(4)
    real(RK) :: val
    val = K(1) * q(1)**2 + K(5) * q(2)**2 + K(8) * q(3)**2 + K(10) * q(4)**2 &
   &    + 2 * (K(2) * q(1) * q(2) + K(3) * q(1) * q(3) + K(4) * q(1) * q(4) &
   &    + K(6) * q(2) * q(3) + K(7) * q(2) * q(4) + K(9) * q(3) * q(4))
  end function qtKq

!| Matrix-vector product K(10) @ q for packed symmetric 4×4 K.
  pure function K10_mv(K, q) result(Kq)
    real(RK), intent(in) :: K(10), q(4)
    real(RK) :: Kq(4)
    Kq(1) = K(1) * q(1) + K(2) * q(2) + K(3) * q(3) + K(4) * q(4)
    Kq(2) = K(2) * q(1) + K(5) * q(2) + K(6) * q(3) + K(7) * q(4)
    Kq(3) = K(3) * q(1) + K(6) * q(2) + K(8) * q(3) + K(9) * q(4)
    Kq(4) = K(4) * q(1) + K(7) * q(2) + K(9) * q(3) + K(10) * q(4)
  end function K10_mv

#include "null2.f90"
#include "null3.f90"
#include "eigh3.f90"

end module mod_constrained_rotation
