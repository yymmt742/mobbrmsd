!| SO3 constrained rotation upper bound module.
!
!  Provides the K-matrix construction, eigensolvers (4×4 Ferrari, 3×3 Cardano),
!  and constrained maximisation routines for the SO3 branch-and-bound.
!  (Coutsias et al. doi:10.1002/jcc.25802)
module mod_constrained_rotation
  use mod_params, only: IK, RK
  implicit none
  private

  public :: build_K
  public :: eigh4_worksize
  public :: eigh4
  public :: K10_mv
  public :: qtKq
  public :: constrained_upper_worksize
  public :: constrained_upper
  public :: constrained_upper_nc_worksize
  public :: constrained_upper_nc

  real(RK), parameter :: ZERO = 0.0_RK
  real(RK), parameter :: HALF = 0.5_RK
  real(RK), parameter :: ONE = 1.0_RK
  real(RK), parameter :: TWO = 2.0_RK
  real(RK), parameter :: THREE = 3.0_RK
  real(RK), parameter :: FOUR = 4.0_RK
  real(RK), parameter :: SIX = 6.0_RK
  real(RK), parameter :: ONETHIRD = 1.0_RK / 3.0_RK
#ifdef USE_REAL32
  real(RK), parameter :: THRESHOLD = 1.0E-6_RK
#else
  real(RK), parameter :: THRESHOLD = 1.0E-12_RK
#endif
  integer(IK), parameter :: MAXITER = 10_IK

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

!| Inquire function for memory size of eigh4.
  pure elemental function eigh4_worksize() result(res)
    integer(IK) :: res
    !! The minimum memory size required by eigh4.
    res = 32
  end function eigh4_worksize

!| Check that quaternion q satisfies all half-space constraints c_k^T q ≥ −tol.
!
!  Returns ok=.true. if q is feasible (lies in or near the intersection of all
!  half-spaces defined by the constraint normals), .false. otherwise.
  pure subroutine feasible(q, constraints, n_cs, tol, ok)
    real(RK), intent(in)    :: q(4), constraints(4, *), tol
    integer(IK), intent(in) :: n_cs
    logical, intent(out)    :: ok
    real(RK)                :: inner
    integer(IK)             :: k
    ok = .true.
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
    res = 95
  end function constrained_upper_worksize

!| Upper bound on max_{q∈A} q^T K q subject to half-space and radial constraints.
!
!  A is defined by six halfplane normals (each vi·q ≥ 0; zero vector = inactive)
!  and radial bounds r1 ≤ |q| ≤ r2.  With r1=0, r2=1 all unit quaternions satisfy
!  the radial constraint.  Only the first six halfplane normals are stored; callers
!  with more than six constraints should pass the six most informative ones.
!
!  Checks (i) the unconstrained maximiser V(:,4), (ii) the restricted eigenproblem
!  on each constraint face, (iii) sinusoidal maxima along each pair of constraint
!  face normals (edges), and (iv) intersection points of three faces (vertices).
!  Returns the tightest upper bound found over all candidates.
!  W layout (95 elements):
!    W(1:12)  = U(4,3) col-major: U(:,k) = W(4k-3:4k)
!    W(13:21) = B(3,3) col-major: B(i,j) = W(12+3*(j-1)+i)
!    W(22:24) = evals(3)
!    W(25:33) = evecs(3,3) col-major: evecs(i,j) = W(24+3*(j-1)+i)
!    W(34:37) = q(4)
!    W(38)    = face_max
!    W(39)    = tol2  (= tol*tol, precomputed once)
!    W(40:71) = callee scratch (max 32 elements)
!    W(72:95) = cs_loc(4,6) col-major: cs_loc(:,k) = W(71+4*(k-1)+1:71+4*k)
  pure subroutine constrained_upper(K, lam, V, a1, a2, b1, b2, c1, c2, r1, r2, tol, ub, W, q_out)
    real(RK), intent(in) :: K(10), lam(4), V(4, 4)
    !! K matrix (packed upper-triangular K(10)), its eigenvalues and eigenvectors.
    real(RK), intent(in) :: a1(4), a2(4), b1(4), b2(4), c1(4), c2(4)
    !! Halfplane normals defining A: each vi·q ≥ 0.  Zero vector = inactive.
    real(RK), intent(in) :: r1, r2
    !! Radial bounds: r1 ≤ |q| ≤ r2.  Placeholder: r1=0, r2=1.
    real(RK), intent(in) :: tol
    !! Numerical tolerance.
    real(RK), intent(out) :: ub
    !! Upper bound on max_{q∈A} q^T K q.
    real(RK), intent(inout) :: W(*)
    !! Working memory; at least 95 elements required (see W layout in doc comment).
    real(RK), intent(out), optional :: q_out(4)
    !! Optional: on exit, the feasible quaternion achieving ub.
    integer(IK), parameter :: CS_OFF = 71_IK  ! cs_loc(4,6) stored at W(CS_OFF+1:CS_OFF+24)
    integer(IK) :: i, j, jj, kk, ii, n_cs
    logical :: ok

    ! Pack active halfplane constraints into W(CS_OFF+1:CS_OFF+24); skip zero-norm vectors.
    n_cs = 0_IK; W(CS_OFF + 1:CS_OFF + 24) = ZERO
    if (ANY(a1 /= ZERO)) then; n_cs = n_cs + 1_IK; W(CS_OFF + 4 * n_cs - 3:CS_OFF + 4 * n_cs) = a1; end if
    if (ANY(a2 /= ZERO)) then; n_cs = n_cs + 1_IK; W(CS_OFF + 4 * n_cs - 3:CS_OFF + 4 * n_cs) = a2; end if
    if (ANY(b1 /= ZERO)) then; n_cs = n_cs + 1_IK; W(CS_OFF + 4 * n_cs - 3:CS_OFF + 4 * n_cs) = b1; end if
    if (ANY(b2 /= ZERO)) then; n_cs = n_cs + 1_IK; W(CS_OFF + 4 * n_cs - 3:CS_OFF + 4 * n_cs) = b2; end if
    if (ANY(c1 /= ZERO)) then; n_cs = n_cs + 1_IK; W(CS_OFF + 4 * n_cs - 3:CS_OFF + 4 * n_cs) = c1; end if
    if (ANY(c2 /= ZERO)) then; n_cs = n_cs + 1_IK; W(CS_OFF + 4 * n_cs - 3:CS_OFF + 4 * n_cs) = c2; end if

    ub = -HUGE(ub)
    if (PRESENT(q_out)) q_out = V(:, 4)
    if (n_cs == 0_IK) then
      ub = lam(4); return
    end if
    ! Unconstrained maximizers: check all 4 eigenvectors (KKT interior critical points).
    ! The global unconstrained max is V(:,4), but if V(:,4) is infeasible, V(:,3..1)
    ! can be the constrained maximum as interior KKT points.
    if (r1 <= ONE .and. ONE <= r2) then
      call try_q(V(:, 4), K, W(CS_OFF + 1), n_cs, tol, ub, W(40), q_out)
      if (ub >= lam(4) - tol) return
      call try_q(V(:, 3), K, W(CS_OFF + 1), n_cs, tol, ub, W(40), q_out)
      call try_q(V(:, 2), K, W(CS_OFF + 1), n_cs, tol, ub, W(40), q_out)
      call try_q(V(:, 1), K, W(CS_OFF + 1), n_cs, tol, ub, W(40), q_out)
    end if

    W(39) = tol * tol
    W(38) = -HUGE(ub)
    do j = 1, n_cs
      call constraint_null_basis(W(CS_OFF + 4 * (j - 1) + 1), W(39), W(1), ok)
      if (.not. ok) cycle
      ! Compute KU(4,3) into W(40:51): KU(ii,jj) = K(ii,:) . U(:,jj), K symmetric packed
      do jj = 1, 3
        W(39 + 4 * (jj - 1) + 1) = K(1) * W(4 * jj - 3) + K(2) * W(4 * jj - 2) + K(3) * W(4 * jj - 1) + K(4) * W(4 * jj)
        W(39 + 4 * (jj - 1) + 2) = K(2) * W(4 * jj - 3) + K(5) * W(4 * jj - 2) + K(6) * W(4 * jj - 1) + K(7) * W(4 * jj)
        W(39 + 4 * (jj - 1) + 3) = K(3) * W(4 * jj - 3) + K(6) * W(4 * jj - 2) + K(8) * W(4 * jj - 1) + K(9) * W(4 * jj)
        W(39 + 4 * (jj - 1) + 4) = K(4) * W(4 * jj - 3) + K(7) * W(4 * jj - 2) + K(9) * W(4 * jj - 1) + K(10) * W(4 * jj)
      end do
      ! Compute B(3,3) = U^T KU into W(13:21): B(ii,jj) = U(:,ii) . KU(:,jj)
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
      ! q = U * evecs(:,i) → W(34:37); face candidates have |q|=1.
      do i = 1, 3
        do ii = 1, 4
          W(33 + ii) = W(ii) * W(24 + 3 * (i - 1) + 1) + W(4 + ii) * W(24 + 3 * (i - 1) + 2) &
                       + W(8 + ii) * W(24 + 3 * (i - 1) + 3)
        end do
        if (r1 <= ONE .and. ONE <= r2) then
          call try_q(W(34), K, W(CS_OFF + 1), n_cs, tol, ub, W(40), q_out)
          if (ub >= lam(4) - tol) return
        end if
      end do
    end do
    if (W(38) > -HUGE(ub) * HALF .and. ub >= W(38) - tol) return

    if (n_cs >= 2) then
      do j = 1, n_cs - 1
        do kk = j + 1, n_cs
          call edge_candidate(K, W(CS_OFF + 4 * (j - 1) + 1), W(CS_OFF + 4 * (kk - 1) + 1), W(34), W(40), ok)
          if (ok .and. r1 <= ONE .and. ONE <= r2) then
            call try_q(W(34), K, W(CS_OFF + 1), n_cs, tol, ub, W(40), q_out)
            if (ub >= lam(4) - tol) return
          end if
        end do
      end do
    end if

    if (n_cs >= 3) then
      do j = 1, n_cs - 2
        do jj = j + 1, n_cs - 1
          do kk = jj + 1, n_cs
            call null3(W(CS_OFF + 4 * (j - 1) + 1), W(CS_OFF + 4 * (jj - 1) + 1), &
                       W(CS_OFF + 4 * (kk - 1) + 1), W(34), ok)
            if (ok .and. r1 <= ONE .and. ONE <= r2) then
              call try_q(W(34), K, W(CS_OFF + 1), n_cs, tol, ub, W(40), q_out)
              if (ub >= lam(4) - tol) return
            end if
          end do
        end do
      end do
    end if
  end subroutine constrained_upper

!| Inquire function for memory size of constrained_upper.
  pure elemental function constrained_upper_nc_worksize() result(res)
    integer(IK) :: res
    !! The minimum memory size required by constrained_upper.
    res = 71
  end function constrained_upper_nc_worksize

!| Generalized constrained upper bound: accepts normals(4,n_cs_in) directly (up to 20).
!  Same algorithm as constrained_upper_flat but without the 6-constraint limit.
!  Used by so3_cuf_bb to accumulate constraints across DFS levels.
  pure subroutine constrained_upper_nc(K, lam, V, normals, n_cs_in, r1, r2, tol, ub, W, q_out)
    real(RK), intent(in)    :: K(10), lam(4), V(4, 4)
    real(RK), intent(in)    :: normals(4, *)
    integer(IK), intent(in) :: n_cs_in
    real(RK), intent(in)    :: r1, r2, tol
    real(RK), intent(out)   :: ub
    real(RK), intent(inout) :: W(*)
    real(RK), intent(out), optional :: q_out(4)
    ! N_CS_MAX must be >= MAX_NCS_CUF (mod_so3_bb.f90).
    ! C(N,3) vertex checks: N=20 → 1140, N=100 → 161700. Deep nodes are rare with
    ! unconditional undo (degenerate) so the average n_cs stays small in practice.
    integer(IK), parameter :: N_CS_MAX = 100
    real(RK) :: cs_loc(4, N_CS_MAX)
    integer(IK) :: i, j, jj, kk, ii, n_cs
    logical :: ok

    n_cs = MIN(n_cs_in, N_CS_MAX)
    cs_loc(:, 1:n_cs) = normals(:, 1:n_cs)

    ub = -HUGE(ub)
    if (PRESENT(q_out)) q_out = V(:, 4)
    if (n_cs == 0_IK) then
      ub = lam(4); return
    end if
    if (r1 <= ONE .and. ONE <= r2) then
      call try_q(V(:, 4), K, cs_loc, n_cs, tol, ub, W(40), q_out)
      if (ub >= lam(4) - tol) return
      call try_q(V(:, 3), K, cs_loc, n_cs, tol, ub, W(40), q_out)
      call try_q(V(:, 2), K, cs_loc, n_cs, tol, ub, W(40), q_out)
      call try_q(V(:, 1), K, cs_loc, n_cs, tol, ub, W(40), q_out)
    end if

    W(39) = tol * tol
    W(38) = -HUGE(ub)
    do j = 1, n_cs
      call constraint_null_basis(cs_loc(:, j), W(39), W(1), ok)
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
        if (r1 <= ONE .and. ONE <= r2) then
          call try_q(W(34), K, cs_loc, n_cs, tol, ub, W(40), q_out)
          if (ub >= lam(4) - tol) return
        end if
      end do
    end do
    if (W(38) > -HUGE(ub) * HALF .and. ub >= W(38) - tol) return

    if (n_cs >= 2) then
      do j = 1, n_cs - 1
        do kk = j + 1, n_cs
          call edge_candidate(K, cs_loc(:, j), cs_loc(:, kk), W(34), W(40), ok)
          if (ok .and. r1 <= ONE .and. ONE <= r2) then
            call try_q(W(34), K, cs_loc, n_cs, tol, ub, W(40), q_out)
            if (ub >= lam(4) - tol) return
          end if
        end do
      end do
    end if

    if (n_cs >= 3) then
      do j = 1, n_cs - 2
        do jj = j + 1, n_cs - 1
          do kk = jj + 1, n_cs
            call null3(cs_loc(:, j), cs_loc(:, jj), cs_loc(:, kk), W(34), ok)
            if (ok .and. r1 <= ONE .and. ONE <= r2) then
              call try_q(W(34), K, cs_loc, n_cs, tol, ub, W(40), q_out)
              if (ub >= lam(4) - tol) return
            end if
          end do
        end do
      end do
    end if
  end subroutine constrained_upper_nc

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

  pure subroutine try_q(q_in, K, constraints, n_cs, tol, ub, W, q_out)
    real(RK), intent(in)     :: q_in(4), K(10), constraints(4, *), tol
    integer(IK), intent(in)  :: n_cs
    real(RK), intent(inout)  :: ub, W(*)
    real(RK), intent(inout), optional :: q_out(4)
    ! W layout (5 elements): W(1:4)=q(4), W(5)=val
    logical     :: ok
    integer(IK) :: sign_
    do sign_ = 1, -1, -2
      W(1) = sign_ * q_in(1); W(2) = sign_ * q_in(2)
      W(3) = sign_ * q_in(3); W(4) = sign_ * q_in(4)
      call feasible(W(1), constraints, n_cs, tol, ok)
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

#include "eigh4.f90"
#include "eigh3.f90"
#include "null_space.f90"
#include "cos_acos.f90"

end module mod_constrained_rotation
