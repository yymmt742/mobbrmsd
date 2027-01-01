!| Problems, reference solutions and checks shared by the acceptance tests of `so_cuf_bb`.
!
!  Nothing here depends on how `so_cuf_bb` searches. Only its interface, i.e. `so_bb_init`, `so_bb_setup`,
!  `so_cuf_bb`, `so_bb_restart` and the functions that return the results, is used.
!
!  The reference solution is made from the coordinates, not from the cross-covariance matrices in `W`.
!  The problems are made by a portable random number generator, so they are the same with any compiler.
module mod_so_bb_testutil
  use mod_params, only: IK, RK, R4, RZERO, RONE, RHUGE
  use mod_dimspec_functions, only: D
#ifdef USE_DIM3
  use mod_constrained_rotation, only: build_K
  use mod_eigh4, only: eigh4
#endif
  use mod_so_bb
  implicit none
  private
  public :: problem, result_t
  public :: set_seed, rnd, gauss
  public :: make_problem, symmetry_table
  public :: random_rotation, max_trace, determinant
  public :: solve, solve_with_stops, brute_force, brute_force_size, rmsd_of
  public :: N_SHAPE, SHAPE_NAME, VALUE_TOL, N_COND, COND_NAME

  integer, parameter :: LK = SELECTED_INT_KIND(18)
  !! Kind of the integers of the random number generator.

  real(RK), parameter :: VALUE_TOL = MERGE(1.0E-4_RK, 1.0E-8_RK, RK == R4)
  !! Tolerance of \( f \) relative to \( \max(G, 1) \).

  integer, parameter :: N_SHAPE = 11
  !! Number of the degenerate shapes.
  character(10), parameter :: SHAPE_NAME(0:N_SHAPE) = [ &
                              'random    ', 'superpose ', 'symmetric ', 'sym-random', 'near-tie  ', 'distorted ', &
                              'coincident', 'linear    ', 'planar    ', 'mirror    ', 'zero      ', &
                              'partial   ']
  !! Names of the shapes. See `make_problem`.

  integer, parameter :: N_COND = 7
  !! Number of the conditions for stopping the search in `solve_with_stops`.
  character(16), parameter :: COND_NAME(N_COND) = [ &
                              'max_iter        ', 'maxeval         ', 'maxeval = 0     ', 'cutoff          ', &
                              'ub_cutoff       ', 'difflim         ', 'difflim_absolute']
  !! Names of the conditions.

  !| A problem with its working arrays.
  type problem
    type(so_bb) :: b
    !! Parameter block.
    integer(IK) :: nkind = 0
    !! Number of the kinds.
    integer(IK), allocatable :: nmol(:), napm(:), nsym(:)
    !! Number of the molecules, that of the atoms per molecule and that of the operations of each kind.
    real(RK), allocatable :: X(:, :), Y(:, :)
    !! Reference and target coordinates.
    real(RK) :: G = RZERO
    !! Sum of the squared distances from the centroids.
    real(RK), allocatable :: C(:, :, :, :, :, :)
    !! Cross-covariance matrices, `C(D, D, s, i, j, k)`.
  end type problem

  !| Result of a search.
  type result_t
    real(RK) :: f = RZERO
    !! Best value.
    logical :: exact = .false.
    !! True if the solution is claimed to be proved.
    logical :: valid = .false.
    !! True if the permutation and the rotation reproduce the best value.
    integer(IK) :: n_nodes = 0
    !! Number of the nodes processed.
    real(RK) :: R(D, D) = RZERO
    !! Rotation matrix.
    integer(IK), allocatable :: S(:)
    !! Integer state, which has the permutation and the symmetry operations.
  end type result_t

  integer(LK), save :: seed = 1_LK
  !! State of the random number generator.

contains

  !---------------------------------------------------------------------
  ! Random numbers
  !---------------------------------------------------------------------

  !| Start a sequence. Problems with different `id` are independent of the order in which they are made.
  subroutine set_seed(id)
    integer, intent(in) :: id
    !! Identifier of the sequence, 0 or larger.
    integer :: i
    real(RK) :: dummy
    seed = MODULO(INT(id, LK) * 7919_LK + 12345_LK, 2147483646_LK) + 1_LK
    do i = 1, 10; dummy = rnd(); end do
  end subroutine set_seed

  !| Random number uniformly distributed between 0 and 1, by the Park-Miller generator.
  function rnd() result(res)
    real(RK) :: res
    !! Random number.
    seed = MODULO(seed * 48271_LK, 2147483647_LK)
    res = REAL(REAL(seed, KIND(0.0D0)) / 2147483647.0D0, RK)
  end function rnd

  !| Random number with the standard normal distribution, by the Box-Muller method.
  function gauss() result(res)
    real(RK) :: res
    !! Random number.
    real(RK) :: a
    a = SQRT(-2.0_RK * LOG(MAX(rnd(), 1.0E-9_RK)))
    res = a * COS(6.283185307179586_RK * rnd())
  end function gauss

  !| Random rotation matrix.
  function random_rotation() result(R)
    real(RK) :: R(D, D)
    !! Rotation matrix.
#ifdef USE_DIM2
    real(RK) :: a
    a = 6.283185307179586_RK * rnd()
    R(:, 1) = [COS(a), SIN(a)]
    R(:, 2) = [-SIN(a), COS(a)]
#else
    real(RK) :: q(4)
    integer :: i
    do i = 1, 4; q(i) = gauss(); end do
    q = q / SQRT(SUM(q**2))
    R(:, 1) = [RONE - 2 * (q(3)**2 + q(4)**2), 2 * (q(2) * q(3) + q(1) * q(4)), 2 * (q(2) * q(4) - q(1) * q(3))]
    R(:, 2) = [2 * (q(2) * q(3) - q(1) * q(4)), RONE - 2 * (q(2)**2 + q(4)**2), 2 * (q(3) * q(4) + q(1) * q(2))]
    R(:, 3) = [2 * (q(2) * q(4) + q(1) * q(3)), 2 * (q(3) * q(4) - q(1) * q(2)), RONE - 2 * (q(2)**2 + q(3)**2)]
#endif
  end function random_rotation

  !| Maximum of \( \mathrm{tr}[R C] \) over the rotations.
  function max_trace(C) result(res)
    real(RK), intent(in) :: C(D, D)
    !! Cross-covariance matrix.
    real(RK) :: res
    !! Maximum.
#ifdef USE_DIM2
    res = SQRT((C(1, 1) + C(2, 2))**2 + (C(1, 2) - C(2, 1))**2)
#else
    real(RK) :: K10(10), lam(4), V(4, 4), We(40)
    call build_K(C, K10)
    call eigh4(K10, lam, V, We)
    res = lam(4)
#endif
  end function max_trace

  !| Determinant.
  pure function determinant(R) result(res)
    real(RK), intent(in) :: R(D, D)
    !! Matrix.
    real(RK) :: res
    !! Determinant.
#ifdef USE_DIM2
    res = R(1, 1) * R(2, 2) - R(1, 2) * R(2, 1)
#else
    res = R(1, 1) * (R(2, 2) * R(3, 3) - R(3, 2) * R(2, 3)) &
        - R(1, 2) * (R(2, 1) * R(3, 3) - R(3, 1) * R(2, 3)) &
        + R(1, 3) * (R(2, 1) * R(3, 2) - R(3, 1) * R(2, 2))
#endif
  end function determinant

  !| Random permutation of 1 to `n`.
  function random_permutation(n) result(p)
    integer(IK), intent(in) :: n
    !! Number of the elements.
    integer(IK) :: p(n)
    !! Permutation.
    integer(IK) :: i, j, t
    p = [(i, i=1, n)]
    do i = n, 2, -1
      j = MIN(i, 1_IK + INT(rnd() * i, IK))
      t = p(i); p(i) = p(j); p(j) = t
    end do
  end function random_permutation

  !---------------------------------------------------------------------
  ! Problems
  !---------------------------------------------------------------------

  !| Symmetry operations of a molecule other than the identity.
  !
  !  | `napm` | `nsym` | Operations                                |
  !  | :----- | :----- | :---------------------------------------- |
  !  | 2      | 2      | Exchange of the atoms                     |
  !  | 3      | 2      | Exchange of the atoms 1 and 2             |
  !  | 3      | 3      | Cyclic permutations                       |
  !  | 3      | 6      | All the permutations                      |
  function symmetry_table(napm, nsym) result(sym)
    integer(IK), intent(in) :: napm
    !! Number of the atoms per molecule.
    integer(IK), intent(in) :: nsym
    !! Number of the operations including the identity.
    integer(IK), allocatable :: sym(:, :)
    !! Operations, `sym(napm, nsym - 1)`.
    integer(IK), parameter :: S3(3, 5) = RESHAPE([2, 3, 1, 3, 1, 2, 2, 1, 3, 1, 3, 2, 3, 2, 1], [3, 5])
    allocate (sym(napm, nsym - 1))
    if (nsym == 1) return
    if (napm == 2 .and. nsym == 2) then
      sym(:, 1) = [2, 1]
    elseif (napm == 3 .and. nsym == 2) then
      sym(:, 1) = [2, 1, 3]
    elseif (napm == 3 .and. (nsym == 3 .or. nsym == 6)) then
      sym = S3(:, :nsym - 1)
    else
      error stop 'symmetry_table: not supported'
    end if
  end function symmetry_table

  !| Positions of `n` points with high symmetry on the unit sphere.
  !
  !  The center, a line segment, a triangle, a tetrahedron, a trigonal bipyramid, an octahedron, a cube for
  !  \( n = 8 \), and a regular polygon otherwise. In two dimensions, the center and the regular polygons only.
  function symmetric_points(n) result(p)
    integer(IK), intent(in) :: n
    !! Number of the points.
    real(RK) :: p(D, n)
    !! Coordinates.
#ifdef USE_DIM3
    real(RK), parameter :: T = 0.5773502691896258_RK, H = 0.8660254037844386_RK
#endif
    integer(IK) :: i
    select case (n)
    case (1)
      p(:, 1) = RZERO
#ifdef USE_DIM3
    case (4)
      p = RESHAPE([T, T, T, T, -T, -T, -T, T, -T, -T, -T, T], [3, 4])
    case (5)
      p(:, :3) = RESHAPE([RONE, RZERO, RZERO, -0.5_RK, H, RZERO, -0.5_RK, -H, RZERO], [3, 3])
      p(:, 4) = [RZERO, RZERO, RONE]
      p(:, 5) = [RZERO, RZERO, -RONE]
    case (6)
      p = RZERO
      do i = 1, 3; p(i, 2 * i - 1) = RONE; p(i, 2 * i) = -RONE; end do
    case (8)
      do i = 1, 8
        p(:, i) = [MERGE(T, -T, BTEST(i - 1, 0)), MERGE(T, -T, BTEST(i - 1, 1)), MERGE(T, -T, BTEST(i - 1, 2))]
      end do
#endif
    case default
      do i = 1, n
        p(:, i) = RZERO
        p(1:2, i) = [COS(6.283185307179586_RK * i / n), SIN(6.283185307179586_RK * i / n)]
      end do
    end select
  end function symmetric_points

  !| Highly symmetric structure. The molecules of the kind \( k \) are on `symmetric_points` with the radius
  !  \( k \), and each of them is a regular polygon whose symmetry includes the operations of the molecule.
  subroutine symmetric_structure(p, Z)
    type(problem), intent(in) :: p
    !! Problem.
    real(RK), intent(out) :: Z(:, :)
    !! Coordinates.
    real(RK), allocatable :: c(:, :)
    real(RK) :: a
    integer(IK) :: k, i, t, n
    n = 0
    do k = 1, p%nkind
      c = symmetric_points(p%nmol(k)) * k
      do i = 1, p%nmol(k)
        do t = 1, p%napm(k)
          n = n + 1
          Z(:, n) = c(:, i)
          if (p%napm(k) == 1) cycle
          a = 6.283185307179586_RK * t / p%napm(k)
          Z(1:2, n) = Z(1:2, n) + 0.3_RK * [COS(a), SIN(a)]
        end do
      end do
    end do
  end subroutine symmetric_structure

  !| Make the target by a random permutation, a random operation, a random rotation and a translation.
  subroutine scramble(p, Z)
    type(problem), intent(inout) :: p
    !! Problem. `Y` is set.
    real(RK), intent(in) :: Z(:, :)
    !! Structure to be scrambled.
    integer(IK), allocatable :: perm(:), sym(:, :), map(:)
    real(RK) :: R(D, D), v(D)
    integer(IK) :: k, i, t, s, n0, na
    R = random_rotation()
    do i = 1, D; v(i) = gauss(); end do
    n0 = 0
    do k = 1, p%nkind
      na = p%napm(k)
      perm = random_permutation(p%nmol(k))
      sym = symmetry_table(na, p%nsym(k))
      do i = 1, p%nmol(k)
        map = [(t, t=1, na)]
        s = MIN(p%nsym(k), 1_IK + INT(rnd() * p%nsym(k), IK))
        if (s > 1) map = sym(:, s - 1)
        do t = 1, na
          p%Y(:, n0 + na * (perm(i) - 1) + map(t)) = MATMUL(R, Z(:, n0 + na * (i - 1) + t)) + v
        end do
      end do
      n0 = n0 + na * p%nmol(k)
    end do
  end subroutine scramble

  !| Make a problem.
  !
  !  | `shape` | Name         | Reference                | Target                                             |
  !  | :------ | :----------- | :----------------------- | :------------------------------------------------- |
  !  | 0       | `random`     | Random                   | Random                                             |
  !  | 1       | `superpose`  | Random                   | The reference, scrambled. The RMSD is 0.           |
  !  | 2       | `symmetric`  | Symmetric                | The reference, scrambled. Many optimal solutions.  |
  !  | 3       | `sym-random` | Symmetric                | Random                                             |
  !  | 4       | `near-tie`   | Symmetric                | The reference with the noise of 1E-4, scrambled    |
  !  | 5       | `distorted`  | Symmetric                | The reference with the noise of 0.2, scrambled     |
  !  | 6       | `coincident` | All the molecules at one place | Random. Permutations do not change \( f \).  |
  !  | 7       | `linear`     | On a line                | On a line. The optimal rotations are continuous.   |
  !  | 8       | `planar`     | On a plane               | On a plane. The same as `linear` in two dimensions |
  !  | 9       | `mirror`     | Random                   | Mirror image of the reference, scrambled           |
  !  | 10      | `zero`       | All the atoms at one point | Random. All the solutions are optimal.           |
  !  | 11      | `partial`    | The first two of each kind at one place | The last two of each kind at one place |
  !
  !  "Random" is the standard normal distribution for each coordinate.
  subroutine make_problem(p, nmol, napm, nsym, shp)
    type(problem), intent(out) :: p
    !! Problem.
    integer(IK), intent(in) :: nmol(:)
    !! Number of the molecules of each kind.
    integer(IK), intent(in) :: napm(:)
    !! Number of the atoms per molecule of each kind.
    integer(IK), intent(in) :: nsym(:)
    !! Number of the symmetry operations of each kind, including the identity.
    integer, intent(in) :: shp
    !! Shape.
    type(so_bb_mol_spec) :: spec(SIZE(nmol))
    real(RK), allocatable :: Z(:, :)
    integer(IK) :: i, j, k, n, n0, na
    p%nkind = SIZE(nmol)
    allocate (p%nmol(p%nkind), p%napm(p%nkind), p%nsym(p%nkind))
    p%nmol = nmol; p%napm = napm; p%nsym = nsym
    do k = 1, p%nkind
      spec(k)%nmol = nmol(k); spec(k)%napm = napm(k); spec(k)%nsym = nsym(k)
      if (nsym(k) > 1) spec(k)%sym = symmetry_table(napm(k), nsym(k))
    end do
    call so_bb_init(p%b, p%nkind, spec)
    n = SUM(nmol * napm)
    allocate (p%X(D, n), p%Y(D, n), Z(D, n))
    do j = 1, n
      do i = 1, D; p%X(i, j) = gauss(); p%Y(i, j) = gauss(); end do
    end do
    select case (shp)
    case (0)
    case (1)
      call scramble(p, p%X)
    case (2)
      call symmetric_structure(p, p%X)
      call scramble(p, p%X)
    case (3)
      call symmetric_structure(p, p%X)
    case (4, 5)
      call symmetric_structure(p, p%X)
      Z = p%X + MERGE(1.0E-4_RK, 0.2_RK, shp == 4) * p%Y
      call scramble(p, Z)
    case (6)
      n0 = 0
      do k = 1, p%nkind
        na = napm(k)
        do i = 2, nmol(k)
          p%X(:, n0 + na * (i - 1) + 1:n0 + na * i) = p%X(:, n0 + 1:n0 + na)
        end do
        n0 = n0 + na * nmol(k)
      end do
    case (7)
      p%X(2:D, :) = RZERO
      p%Y(1:D - 1, :) = RZERO
    case (8)
      p%X(D, :) = RZERO
      p%Y(1, :) = RZERO
    case (9)
      Z = -p%X
      if (D == 2) Z(1, :) = p%X(1, :)   ! the inversion is a rotation in two dimensions
      call scramble(p, Z)
    case (10)
      p%X = RZERO
    case (11)
      n0 = 0
      do k = 1, p%nkind
        na = napm(k)
        if (nmol(k) > 1) then
          i = n0 + na * (nmol(k) - 1)
          p%X(:, n0 + na + 1:n0 + 2 * na) = p%X(:, n0 + 1:n0 + na)
          p%Y(:, i - na + 1:i) = p%Y(:, i + 1:i + na)
        end if
        n0 = n0 + na * nmol(k)
      end do
    case default
      error stop 'make_problem: unknown shape'
    end select
    call set_covariance(p)
  end subroutine make_problem

  !| Compute \( G \) and the cross-covariance matrices from the coordinates.
  subroutine set_covariance(p)
    type(problem), intent(inout) :: p
    !! Problem.
    real(RK) :: cx(D), cy(D), xt(D), yt(D)
    integer(IK), allocatable :: sym(:, :)
    integer(IK) :: k, i, j, s, t, t2, a, n0, na
    cx = SUM(p%X, 2) / SIZE(p%X, 2)
    cy = SUM(p%Y, 2) / SIZE(p%Y, 2)
    p%G = RZERO
    do j = 1, SIZE(p%X, 2)
      p%G = p%G + SUM((p%X(:, j) - cx)**2) + SUM((p%Y(:, j) - cy)**2)
    end do
    allocate (p%C(D, D, MAXVAL(p%nsym), MAXVAL(p%nmol), MAXVAL(p%nmol), p%nkind))
    p%C = RZERO
    n0 = 0
    do k = 1, p%nkind
      na = p%napm(k)
      sym = symmetry_table(na, p%nsym(k))
      do j = 1, p%nmol(k)
        do i = 1, p%nmol(k)
          do s = 1, p%nsym(k)
            do t = 1, na
              t2 = t
              if (s > 1) t2 = sym(t, s - 1)
              xt = p%X(:, n0 + na * (i - 1) + t) - cx
              yt = p%Y(:, n0 + na * (j - 1) + t2) - cy
              do a = 1, D
                p%C(:, a, s, i, j, k) = p%C(:, a, s, i, j, k) + yt * xt(a)
              end do
            end do
          end do
        end do
      end do
      n0 = n0 + na * p%nmol(k)
    end do
  end subroutine set_covariance

  !| RMSD for a value of \( f \).
  pure function rmsd_of(p, f) result(res)
    type(problem), intent(in) :: p
    !! Problem.
    real(RK), intent(in) :: f
    !! Value of \( f \).
    real(RK) :: res
    !! RMSD.
    res = SQRT(MAX(p%G - 2.0_RK * f, RZERO) / SIZE(p%X, 2))
  end function rmsd_of

  !---------------------------------------------------------------------
  ! Reference solution
  !---------------------------------------------------------------------

  !| Number of the combinations enumerated by `brute_force`, \( \prod_k M_k! \, S_k^{M_k} \).
  pure function brute_force_size(nmol, nsym) result(res)
    integer(IK), intent(in) :: nmol(:)
    !! Number of the molecules of each kind.
    integer(IK), intent(in) :: nsym(:)
    !! Number of the operations of each kind.
    real(KIND(0.0D0)) :: res
    !! Number of the combinations. This is a real number for avoiding the overflow.
    integer(IK) :: k, i
    res = 1.0D0
    do k = 1, SIZE(nmol)
      do i = 1, nmol(k); res = res * i * nsym(k); end do
    end do
  end function brute_force_size

  !| Maximum of \( f \), by the enumeration of the permutations and the symmetry operations.
  function brute_force(p) result(res)
    type(problem), intent(in) :: p
    !! Problem.
    real(RK) :: res
    !! Maximum.
    logical :: used(MAXVAL(p%nmol), p%nkind)
    real(RK) :: C0(D, D)
    used = .false.
    C0 = RZERO
    res = -RHUGE
    call enumerate_all(p, 1_IK, 1_IK, used, C0, res)
  end function brute_force

  !| Assign the molecule `i` of the kind `k` and the following ones to the free positions.
  recursive subroutine enumerate_all(p, k, i, used, C, best)
    type(problem), intent(in) :: p
    !! Problem.
    integer(IK), intent(in) :: k
    !! Kind.
    integer(IK), intent(in) :: i
    !! Molecule.
    logical, intent(inout) :: used(:, :)
    !! True if the position is already assigned.
    real(RK), intent(in) :: C(D, D)
    !! Sum of the cross-covariance matrices of the assigned molecules.
    real(RK), intent(inout) :: best
    !! Maximum.
    integer(IK) :: j, s
    if (k > p%nkind) then
      best = MAX(best, max_trace(C))
      return
    end if
    if (i > p%nmol(k)) then
      call enumerate_all(p, k + 1_IK, 1_IK, used, C, best)
      return
    end if
    do j = 1, p%nmol(k)
      if (used(j, k)) cycle
      used(j, k) = .true.
      do s = 1, p%nsym(k)
        call enumerate_all(p, k, i + 1_IK, used, C + p%C(:, :, s, i, j, k), best)
      end do
      used(j, k) = .false.
    end do
  end subroutine enumerate_all

  !---------------------------------------------------------------------
  ! Search and check
  !---------------------------------------------------------------------

  !| Run `so_cuf_bb` and check that the result is a valid solution.
  function solve(p, node_cap) result(res)
    type(problem), intent(in) :: p
    !! Problem.
    integer(IK), intent(in) :: node_cap
    !! Limit of the nodes, only for terminating a failed test. The result is not proved if it is reached.
    type(result_t) :: res
    !! Result.
    real(RK), allocatable :: W(:)
    integer(IK), allocatable :: S(:)
    allocate (W(so_bb_memsize(p%b%q)), S(so_bb_statsize(p%b%q)))
    call so_bb_setup(p%b%q, W, S, p%X, p%Y)
    call so_cuf_bb(p%b%q, W, S, max_iter=node_cap)
    res = result_of(p, W, S)
  end function solve

  !| Run the same search as `solve`, but stop it again and again and restart it.
  !
  !  The conditions of `COND_NAME` are used in turn, so that the search stopped by one of them is restarted with
  !  another. Whenever it is stopped, `W` and `S` are moved to new arrays and the original ones are destroyed.
  !  The result must be identical to that of `solve`, because the conditions do not discard any region.
  subroutine solve_with_stops(p, node_cap, first, res, lower, valid, n_stop)
    type(problem), intent(in) :: p
    !! Problem.
    integer(IK), intent(in) :: node_cap
    !! Limit of the nodes, only for terminating a failed test.
    integer, intent(in) :: first
    !! Condition used first, 1 to `N_COND`. In two dimensions, most of the searches are finished in the first turn.
    type(result_t), intent(out) :: res
    !! Result at the end of the search.
    real(RK), intent(out) :: lower
    !! Largest lower bound of \( -f \) at the stops. It must not be larger than the minimum.
    logical, intent(out) :: valid
    !! True if the solution and the bounds are valid at every stop.
    integer, intent(inout) :: n_stop(N_COND)
    !! Number of the searches stopped before the end by each condition, added to the input.
    real(RK), allocatable :: W(:), W2(:)
    integer(IK), allocatable :: S(:), S2(:)
    real(RK) :: c, lb
    integer(IK) :: n
    integer :: i, ic, m
    allocate (W(so_bb_memsize(p%b%q)), S(so_bb_statsize(p%b%q)))
    call so_bb_setup(p%b%q, W, S, p%X, p%Y)
    lower = -RHUGE
    valid = .true.
    i = 0
    do while (.not. so_bb_is_done(p%b%q, S) .and. so_bb_n_nodes(p%b%q, S) < node_cap)
      ic = MODULO(i + first - 1, N_COND) + 1
      m = i / N_COND + 1   ! the conditions become stricter in every turn
      n = so_bb_n_nodes(p%b%q, S)
      select case (ic)
      case (1); call so_bb_restart(p%b%q, W, S, max_iter=1_IK)
      case (2); call so_bb_restart(p%b%q, W, S, maxeval=n + 2_IK)
      case (3); call so_bb_restart(p%b%q, W, S, maxeval=0_IK)
      case (4)
        c = rmsd_of(p, -so_bb_upperbound(p%b%q, W))
        call so_bb_restart(p%b%q, W, S, cutoff=c * (RONE - RONE / (m + 1)))
      case (5); call so_bb_restart(p%b%q, W, S, ub_cutoff=RZERO)
      case (6)   ! the thresholds are 0.12 G / m and 0.1 G / m. Each is smaller than the one before
        call so_bb_restart(p%b%q, W, S, difflim=0.24_RK / m)
      case (7)
        c = SQRT(0.1_RK * p%G / (m * SIZE(p%X, 2)))
        call so_bb_restart(p%b%q, W, S, difflim=c, difflim_absolute=.true.)
      end select
      if (.not. so_bb_is_done(p%b%q, S) .and. so_bb_n_nodes(p%b%q, S) > n) n_stop(ic) = n_stop(ic) + 1
      lb = so_bb_lowerbound(p%b%q, W, S)
      res = result_of(p, W, S)
      valid = valid .and. res%valid .and. lb >= lower .and. lb <= -res%f
      lower = MAX(lower, lb)
      W2 = W; S2 = S
      W = -99.0_RK; S = -99_IK
      call MOVE_ALLOC(W2, W)
      call MOVE_ALLOC(S2, S)
      i = i + 1
    end do
    res = result_of(p, W, S)
  end subroutine solve_with_stops

  !| Result of a search, finished or stopped.
  !
  !  The solution is valid if `S` is a permutation within each kind, \( R \) is a rotation matrix, and
  !  \( f = \sum_i \max_s \mathrm{tr}[R C_{i, \sigma(i), s}] \).
  function result_of(p, W, S) result(res)
    type(problem), intent(in) :: p
    !! Problem.
    real(RK), intent(in) :: W(:)
    !! Real state.
    integer(IK), intent(in) :: S(:)
    !! Integer state.
    type(result_t) :: res
    !! Result.
    real(RK) :: R(D, D), E(D, D), f, v
    integer(IK) :: i, j, k, is, a, n0
    res%f = -so_bb_upperbound(p%b%q, W)
    res%exact = so_bb_is_exact(p%b%q, S)
    res%n_nodes = so_bb_n_nodes(p%b%q, S)
    res%R = so_bb_rotation(p%b%q, W)
    res%S = S

    res%valid = .false.
    n0 = 0
    do k = 1, p%nkind
      do j = 1, p%nmol(k)
        if (COUNT(S(n0 + 1:n0 + p%nmol(k)) == j) /= 1) return
      end do
      n0 = n0 + p%nmol(k)
    end do
    R = res%R
    E = MATMUL(R, TRANSPOSE(R))
    do a = 1, D; E(a, a) = E(a, a) - RONE; end do
    if (.not. MAXVAL(ABS(E)) <= VALUE_TOL .or. determinant(R) < RZERO) return
    f = RZERO
    n0 = 0
    do k = 1, p%nkind
      do i = 1, p%nmol(k)
        v = -RHUGE
        do is = 1, p%nsym(k)
          v = MAX(v, SUM(TRANSPOSE(R) * p%C(:, :, is, i, S(n0 + i), k)))
        end do
        f = f + v
      end do
      n0 = n0 + p%nmol(k)
    end do
    res%valid = ABS(f - res%f) <= VALUE_TOL * MAX(p%G, RONE)
  end function result_of

end module mod_so_bb_testutil
