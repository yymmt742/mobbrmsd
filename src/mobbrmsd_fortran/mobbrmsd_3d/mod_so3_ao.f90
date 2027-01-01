!| Alternating-optimisation (AO) warmstart for the \(\sigma\)-SO3 branch-and-bound (B&B).
!
!  Finds a good feasible solution, i.e. a lower bound on the maximum, of the joint problem
!
!  \[ \max_{\sigma,\, \mathbf{R} \in \mathrm{SO}(3)}
!     \sum_{i} \mathrm{tr}\left[ \mathbf{R} \mathbf{C}_{i,\sigma(i),s_i} \right] \]
!
!  where \( \sigma \) assigns each molecule \( i \) to a position of the same species and
!  \( s_i \) is an intramolecular symmetry index.
!  The B&B minimises the negated objective,
!  so the negated AO value is its initial upper bound.
!
!  With a unit quaternion \( \mathbf{q} \) (scalar first) representing \( \mathbf{R} \),
!  each term is a quadratic form of the \( 4 \times 4 \) symmetric matrix
!  \( \mathbf{K}(\mathbf{C}) \) given by `build_K`:
!
!  \[ \mathrm{tr}\left[ \mathbf{R} \mathbf{C} \right]
!     = \mathbf{q}^\top \mathbf{K}(\mathbf{C}) \mathbf{q} \]
!
!  The two sets of variables are updated alternately:
!
!  1. Fix \( \mathbf{q} \), evaluate the assignment cost matrix \( \mathbf{F} \),
!     and solve one linear assignment problem (LAP) per species to obtain \( \sigma \).
!  2. Fix \( \sigma \), accumulate
!     \( \mathbf{K}_\mathrm{tot} = \sum_i \mathbf{K}(\mathbf{C}_{i,\sigma(i),1}) \),
!     and take the eigenvector of its largest eigenvalue as the new \( \mathbf{q} \).
!
!  For species with a single symmetry operation, neither step can decrease the objective,
!  so it increases monotonically until the permutation stops changing.
!  AO is a local search: the result depends strongly on the starting point and is not
!  guaranteed to be the global optimum. To reduce this dependence, AO can be started from
!  all the elements of the rotation group of a regular polyhedron.
!
!  This module is specific to three dimensions.
!
!@note
!    Step 1 takes the maximum over the symmetry index \( s \),
!    whereas step 2 always uses \( s = 1 \).
!    The returned value is therefore attained by the returned
!    \( (\mathbf{q}, \sigma) \) with \( s_i = 1 \) for all \( i \),
!    and may be improvable by another choice of \( s_i \)
!    when a species has more than one symmetry operation.
!@endnote
!
!### Starting points
!
!  The set of starting points is selected by the optional argument `start` of `so3_ao_run`.
!  The default is `SO3_AO_START_OCTAHEDRAL`.
!  Besides the identity rotation alone, the rotation groups of the regular polyhedra, i.e. the
!  sets of all the rotations that map a polyhedron onto itself, are available.
!  Dual polyhedra share the same group, so the five regular polyhedra give three groups:
!
!  | `start`                     | Regular polyhedra         | Points | Spacing | Covering radius |
!  | :-------------------------- | :------------------------ | -----: | ------: | --------------: |
!  | `SO3_AO_START_SINGLE`       | -                         |      1 |       - |             180 |
!  | `SO3_AO_START_TETRAHEDRAL`  | tetrahedron               |     12 |     120 |              90 |
!  | `SO3_AO_START_OCTAHEDRAL`   | cube, octahedron          |     24 |      90 |              63 |
!  | `SO3_AO_START_ICOSAHEDRAL`  | dodecahedron, icosahedron |     60 |      72 |              44 |
!
!  Spacing is the rotation angle in degrees between a starting point and its nearest neighbors,
!  and covering radius is that between the farthest rotation and its nearest starting point.
!
!  Since \( \mathbf{q} \) and \( -\mathbf{q} \) represent the same rotation, a group of
!  \( N \) rotations corresponds to \( 2N \) points on the unit sphere \( S^3 \).
!  They are the vertices of the 24-cell (tetrahedral), the union of the 24-cell and its dual
!  (octahedral), and the vertices of the 600-cell (icosahedral).
!  Multiplication by a group element is an isometry that maps the set onto itself, so every
!  starting point has the same arrangement of neighbors, i.e. the points are evenly spaced.
!
!  All the groups contain the identity, and the tetrahedral group is a subgroup of the others.
!
!### Layout of `Cxcov`
!
!  The caller passes `W(W_XCOV_BASE)`, the head of the cross-covariance block of its working
!  array, so that `Cxcov(1)` is the first element of that block.
!  Species ("kinds") are stored contiguously in the order `k = 1, ..., nkind`, and kind `k`
!  occupies `kind_cl(k) * kind_nmol(k)` elements. Its 0-based offset is
!
!  \[ \mathrm{koff}_k = \sum_{j < k} \mathrm{cl}_j \, \mathrm{nmol}_j \]
!
!  with the strides
!
!  \[ \mathrm{cb}_k = 1 + 9 \, \mathrm{nsym}_k, \qquad
!     \mathrm{cl}_k = \mathrm{nmol}_k \, \mathrm{cb}_k \]
!
!  where 9 is the number of elements of a \( 3 \times 3 \) matrix (`DD`).
!  The block of molecule `ia` and position `ib` starts at the 1-based index
!  `a = koff + (ib - 1) * cl + (ia - 1) * cb + 1` and contains
!
!  - `Cxcov(a)` : autocorrelation \( G \) (not used in this module).
!  - `Cxcov(a + (s - 1) * DD + 1 : a + s * DD)` : \( \mathbf{C}_{ia,ib,s} \) for symmetry `s`,
!    a \( 3 \times 3 \) matrix in column-major order.
!
!### Working memory
!
!  The caller provides a real array `Wr` and an integer array `Wi`, whose sizes are given by
!  `so3_ao_memsize_r` and `so3_ao_memsize_i`. They need no initialization, so the B&B can lend
!  its depth-first-search stack area, which is still unused when AO runs.
!
module mod_so3_ao
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_dimspec_functions, only: DD
  use mod_constrained_rotation, only: build_K, qtKq
  use mod_eigh4, only: eigh4
  implicit none
  private
  public :: so3_ao_run
  public :: so3_ao_memsize_r
  public :: so3_ao_memsize_i
  public :: so3_ao_num_starts
  public :: so3_ao_start_quat
  public :: SO3_AO_START_SINGLE
  public :: SO3_AO_START_TETRAHEDRAL
  public :: SO3_AO_START_OCTAHEDRAL
  public :: SO3_AO_START_ICOSAHEDRAL

  integer(IK), parameter :: SO3_AO_START_SINGLE = 0_IK
  !! Start from the identity rotation only.
  integer(IK), parameter :: SO3_AO_START_TETRAHEDRAL = 1_IK
  !! Start from the 12 elements of the tetrahedral rotation group.
  integer(IK), parameter :: SO3_AO_START_OCTAHEDRAL = 2_IK
  !! Start from the 24 elements of the octahedral rotation group (default).
  integer(IK), parameter :: SO3_AO_START_ICOSAHEDRAL = 3_IK
  !! Start from the 60 elements of the icosahedral rotation group.

  integer(IK), parameter :: SO3_AO_BF_THRESH = 7_IK
  !! Largest LAP size solved by brute-force enumeration; the Hungarian method is used above it.

  real(RK), parameter :: HALF = 0.5_RK
  !! \( 1 / 2 \)
  real(RK), parameter :: SQRTH = SQRT(HALF)
  !! \( 1 / \sqrt{2} \)
  real(RK), parameter :: PHI_H = (RONE + SQRT(5.0_RK)) * 0.25_RK
  !! \( \varphi / 2 \), where \( \varphi = (1 + \sqrt{5}) / 2 \) is the golden ratio.
  real(RK), parameter :: PHI_INV_H = PHI_H - HALF
  !! \( \varphi^{-1} / 2 \)
  integer(IK), parameter :: N_START(0:3) = [1_IK, 12_IK, 24_IK, 60_IK]
  !! Number of starting points, indexed by `SO3_AO_START_*`.
  real(RK), parameter :: GROUP_QUAT(4, 72) = RESHAPE([ &
                                                     ! tetrahedral group
                                                     RONE, RZERO, RZERO, RZERO, &
                                                     RZERO, RONE, RZERO, RZERO, &
                                                     RZERO, RZERO, RONE, RZERO, &
                                                     RZERO, RZERO, RZERO, RONE, &
                                                     HALF, HALF, HALF, HALF, &
                                                     HALF, HALF, HALF, -HALF, &
                                                     HALF, HALF, -HALF, HALF, &
                                                     HALF, HALF, -HALF, -HALF, &
                                                     HALF, -HALF, HALF, HALF, &
                                                     HALF, -HALF, HALF, -HALF, &
                                                     HALF, -HALF, -HALF, HALF, &
                                                     HALF, -HALF, -HALF, -HALF, &
                                                     ! octahedral group, not in the tetrahedral group
                                                     SQRTH, SQRTH, RZERO, RZERO, &
                                                     SQRTH, -SQRTH, RZERO, RZERO, &
                                                     SQRTH, RZERO, SQRTH, RZERO, &
                                                     SQRTH, RZERO, -SQRTH, RZERO, &
                                                     SQRTH, RZERO, RZERO, SQRTH, &
                                                     SQRTH, RZERO, RZERO, -SQRTH, &
                                                     RZERO, SQRTH, SQRTH, RZERO, &
                                                     RZERO, SQRTH, -SQRTH, RZERO, &
                                                     RZERO, SQRTH, RZERO, SQRTH, &
                                                     RZERO, SQRTH, RZERO, -SQRTH, &
                                                     RZERO, RZERO, SQRTH, SQRTH, &
                                                     RZERO, RZERO, SQRTH, -SQRTH, &
                                                     ! icosahedral group, not in the tetrahedral group
                                                     PHI_H, HALF, PHI_INV_H, RZERO, &
                                                     PHI_H, HALF, -PHI_INV_H, RZERO, &
                                                     PHI_H, -HALF, PHI_INV_H, RZERO, &
                                                     PHI_H, -HALF, -PHI_INV_H, RZERO, &
                                                     PHI_H, PHI_INV_H, RZERO, HALF, &
                                                     PHI_H, PHI_INV_H, RZERO, -HALF, &
                                                     PHI_H, -PHI_INV_H, RZERO, HALF, &
                                                     PHI_H, -PHI_INV_H, RZERO, -HALF, &
                                                     PHI_H, RZERO, HALF, PHI_INV_H, &
                                                     PHI_H, RZERO, HALF, -PHI_INV_H, &
                                                     PHI_H, RZERO, -HALF, PHI_INV_H, &
                                                     PHI_H, RZERO, -HALF, -PHI_INV_H, &
                                                     HALF, PHI_H, RZERO, PHI_INV_H, &
                                                     HALF, PHI_H, RZERO, -PHI_INV_H, &
                                                     HALF, -PHI_H, RZERO, PHI_INV_H, &
                                                     HALF, -PHI_H, RZERO, -PHI_INV_H, &
                                                     HALF, PHI_INV_H, PHI_H, RZERO, &
                                                     HALF, PHI_INV_H, -PHI_H, RZERO, &
                                                     HALF, -PHI_INV_H, PHI_H, RZERO, &
                                                     HALF, -PHI_INV_H, -PHI_H, RZERO, &
                                                     HALF, RZERO, PHI_INV_H, PHI_H, &
                                                     HALF, RZERO, PHI_INV_H, -PHI_H, &
                                                     HALF, RZERO, -PHI_INV_H, PHI_H, &
                                                     HALF, RZERO, -PHI_INV_H, -PHI_H, &
                                                     PHI_INV_H, PHI_H, HALF, RZERO, &
                                                     PHI_INV_H, PHI_H, -HALF, RZERO, &
                                                     PHI_INV_H, -PHI_H, HALF, RZERO, &
                                                     PHI_INV_H, -PHI_H, -HALF, RZERO, &
                                                     PHI_INV_H, HALF, RZERO, PHI_H, &
                                                     PHI_INV_H, HALF, RZERO, -PHI_H, &
                                                     PHI_INV_H, -HALF, RZERO, PHI_H, &
                                                     PHI_INV_H, -HALF, RZERO, -PHI_H, &
                                                     PHI_INV_H, RZERO, PHI_H, HALF, &
                                                     PHI_INV_H, RZERO, PHI_H, -HALF, &
                                                     PHI_INV_H, RZERO, -PHI_H, HALF, &
                                                     PHI_INV_H, RZERO, -PHI_H, -HALF, &
                                                     RZERO, PHI_H, PHI_INV_H, HALF, &
                                                     RZERO, PHI_H, PHI_INV_H, -HALF, &
                                                     RZERO, PHI_H, -PHI_INV_H, HALF, &
                                                     RZERO, PHI_H, -PHI_INV_H, -HALF, &
                                                     RZERO, HALF, PHI_H, PHI_INV_H, &
                                                     RZERO, HALF, PHI_H, -PHI_INV_H, &
                                                     RZERO, HALF, -PHI_H, PHI_INV_H, &
                                                     RZERO, HALF, -PHI_H, -PHI_INV_H, &
                                                     RZERO, PHI_INV_H, HALF, PHI_H, &
                                                     RZERO, PHI_INV_H, HALF, -PHI_H, &
                                                     RZERO, PHI_INV_H, -HALF, PHI_H, &
                                                     RZERO, PHI_INV_H, -HALF, -PHI_H &
                                                     ], [4, 72])
  !! Unit quaternions (scalar first) of the group elements, one of \( \pm\mathbf{q} \) for each.
  !! The columns are 1 for the identity, 1-12 for the tetrahedral group, 1-24 for the octahedral
  !! group, and 1-12 and 25-72 for the icosahedral group.

contains

  !| Inquire the size of the real working memory required by `so3_ao_run`.
  !
  !  With \( m \) = `max_nmol`, the size is \( m^2 + 2m + 6 \), consisting of
  !
  !  - \( m^2 \) : cost matrix of the LAP.
  !  - \( 2m + 6 \) : working memory of the Hungarian method.
  !
  pure function so3_ao_memsize_r(max_nmol) result(sz)
    integer(IK), intent(in) :: max_nmol
    !! Maximum number of molecules in any single kind.
    integer(IK) :: sz
    !! Required number of `real(RK)` elements.
    sz = max_nmol * max_nmol + 2_IK * max_nmol + 6_IK
  end function so3_ao_memsize_r

  !| Inquire the size of the integer working memory required by `so3_ao_run`.
  !
  !  With \( m \) = `max_nmol` and \( n \) = `ntot`, the size is \( 3m + 2n \), consisting of
  !
  !  - \( 3m \) : three per-kind permutation buffers for the LAP.
  !  - \( 2n \) : the current and previous full permutations, for the convergence test.
  !
  pure function so3_ao_memsize_i(max_nmol, ntot) result(sz)
    integer(IK), intent(in) :: max_nmol
    !! Maximum number of molecules in any single kind.
    integer(IK), intent(in) :: ntot
    !! Total number of molecules across all kinds.
    integer(IK) :: sz
    !! Required number of `integer(IK)` elements.
    sz = 3_IK * max_nmol + 2_IK * ntot
  end function so3_ao_memsize_i

  !| Inquire the number of starting points.
  !
  pure function so3_ao_num_starts(start) result(res)
    integer(IK), intent(in) :: start
    !! Set of starting points, one of `SO3_AO_START_*`.
    integer(IK) :: res
    !! Number of starting points.
    res = N_START(start)
  end function so3_ao_num_starts

  !| Return the `i`-th starting point.
  !
  !  The first one is the identity rotation for every set.
  !
  pure function so3_ao_start_quat(start, i) result(res)
    integer(IK), intent(in) :: start
    !! Set of starting points, one of `SO3_AO_START_*`.
    integer(IK), intent(in) :: i
    !! Index of the starting point, `1 <= i <= so3_ao_num_starts(start)`.
    real(RK) :: res(4)
    !! Unit quaternion, scalar first, with a non-negative scalar part.
    if (start == SO3_AO_START_ICOSAHEDRAL .and. i > N_START(SO3_AO_START_TETRAHEDRAL)) then
      ! Skip the elements that belong only to the octahedral group.
      res = GROUP_QUAT(:, i + N_START(SO3_AO_START_OCTAHEDRAL) - N_START(SO3_AO_START_TETRAHEDRAL))
    else
      res = GROUP_QUAT(:, i)
    end if
  end function so3_ao_start_quat

  !| Run the alternating optimisation.
  !
  !  Starts from each of the rotations selected by `start`; see the module description.
  !  Each run stops when the permutation is the same as in the previous iteration, or after
  !  `max_ao` iterations. The best iterate over all the runs is returned.
  !
  !  The returned value satisfies
  !
  !  \[ \mathrm{val\_best} = \lambda_{\max}(\mathbf{K}_\mathrm{tot})
  !     = \sum_{i} \mathbf{q}^\top \mathbf{K}(\mathbf{C}_{i,\sigma(i),1}) \mathbf{q} \]
  !
  !  where \( \mathbf{q} \) and \( \sigma \) are `q_best` and `perm_best`.
  !
  !  If `max_ao < 1`, no iteration is performed and `val_best = -RHUGE` is returned.
  !
  pure subroutine so3_ao_run(nkind, ntot, kind_off, kind_nmol, kind_nsym, &
                             kind_cb, kind_cl, Cxcov, max_ao, &
                             q_best, perm_best, val_best, max_nmol, Wr, Wi, start)
    integer(IK), intent(in)    :: nkind
    !! Number of molecular species (kinds).
    integer(IK), intent(in)    :: ntot
    !! Total number of molecules, `SUM(kind_nmol)`.
    integer(IK), intent(in)    :: max_ao
    !! Maximum number of AO iterations for each starting point.
    integer(IK), intent(in)    :: max_nmol
    !! Maximum number of molecules in any single kind, `MAXVAL(kind_nmol)`.
    integer(IK), intent(in)    :: kind_off(nkind)
    !! 0-based offset of each kind in the global molecule index.
    integer(IK), intent(in)    :: kind_nmol(nkind)
    !! Number of molecules of each kind.
    integer(IK), intent(in)    :: kind_nsym(nkind)
    !! Number of intramolecular symmetry operations of each kind, including the identity.
    integer(IK), intent(in)    :: kind_cb(nkind)
    !! Stride in `Cxcov` between consecutive molecules, `1 + DD * kind_nsym`.
    integer(IK), intent(in)    :: kind_cl(nkind)
    !! Stride in `Cxcov` between consecutive positions, `kind_nmol * kind_cb`.
    real(RK), intent(in)       :: Cxcov(*)
    !! Cross-covariance block. See the module description for the layout.
    real(RK), intent(out)      :: q_best(4)
    !! Best unit quaternion found, scalar first, with a non-negative scalar part.
    real(RK), intent(out)      :: val_best
    !! Objective value of the best iterate (to be maximised).
    integer(IK), intent(out)   :: perm_best(ntot)
    !! Best permutation. `perm_best(kind_off(k) + ia)` is the position, 1-based within kind `k`,
    !! assigned to the `ia`-th molecule of kind `k`.
    real(RK), intent(inout)    :: Wr(*)
    !! Real working memory of size `so3_ao_memsize_r(max_nmol)`.
    integer(IK), intent(inout) :: Wi(*)
    !! Integer working memory of size `so3_ao_memsize_i(max_nmol, ntot)`.
    integer(IK), intent(in), optional :: start
    !! Set of starting points, one of `SO3_AO_START_*`. The default is
    !! `SO3_AO_START_OCTAHEDRAL`, which is also used for any other value.

    integer(IK) :: is, it, k, ia, ib, off_k, nmol_k, koff, set
    real(RK)    :: q_cur(4), q_new(4)
    real(RK)    :: K_tot(10), Kij(10), Cij(3, 3), lam4(4), V4(4, 4)
    real(RK)    :: val_new, val_lcl, W_e4(40)

    set = SO3_AO_START_OCTAHEDRAL
    if (PRESENT(start)) then
      if (start >= LBOUND(N_START, 1) .and. start <= UBOUND(N_START, 1)) set = start
    end if

    ! Partition of the working memory:
    !   Fa_k      : LAP cost matrix of the current kind, leading dimension max_nmol
    !   Wh        : working memory of the Hungarian method
    !   perm_k    : LAP solution of the current kind
    !   perm_scr  : permutation being enumerated (brute force)
    !   perm_b    : best permutation so far (brute force)
    !   perm_tmp  : full permutation of the current iteration
    !   perm_prev : full permutation of the previous iteration
    associate ( &
      Fa_k => Wr(1_IK:max_nmol * max_nmol), &
      Wh => Wr(max_nmol * max_nmol + 1_IK:max_nmol * max_nmol + 2_IK * max_nmol + 6_IK), &
      perm_k => Wi(1_IK:max_nmol), &
      perm_scr => Wi(max_nmol + 1_IK:2_IK * max_nmol), &
      perm_b => Wi(2_IK * max_nmol + 1_IK:3_IK * max_nmol), &
      perm_tmp => Wi(3_IK * max_nmol + 1_IK:3_IK * max_nmol + ntot), &
      perm_prev => Wi(3_IK * max_nmol + ntot + 1_IK:3_IK * max_nmol + 2_IK * ntot) &
      )

      q_best = [RONE, RZERO, RZERO, RZERO]
      val_lcl = -RHUGE
      ! Placeholder; overwritten in the first iteration.
      do ia = 1, ntot
        perm_best(ia) = ia
      end do

      do is = 1, so3_ao_num_starts(set)
        q_cur = so3_ao_start_quat(set, is)
        ! -1 never matches a valid permutation, so the first iteration cannot be taken as converged.
        do ia = 1, ntot
          perm_prev(ia) = -1_IK
        end do

        do it = 1, max_ao
          K_tot = RZERO
          koff = 0_IK                             ! running offset of kind k in Cxcov

          do k = 1, nkind
            off_k = kind_off(k)
            nmol_k = kind_nmol(k)

            ! --- Step 1: evaluate the cost matrix and solve the LAP for kind k ---
            call ao_fa_eval(nmol_k, max_nmol, kind_cb(k), kind_cl(k), kind_nsym(k), &
                            Cxcov(koff + 1), q_cur, Fa_k(1))
            call ao_lap_min(nmol_k, max_nmol, Fa_k(1), Wh, perm_k, perm_scr, perm_b)

            ! --- Step 2a: accumulate K_tot over the assigned pairs ---
            ! Only the first symmetry operation (s = 1) is used; "+ 2" skips the leading G.
            do ia = 1, nmol_k
              ib = perm_k(ia)
              associate (a0 => koff + (ib - 1) * kind_cl(k) + (ia - 1) * kind_cb(k) + 2)
                Cij = RESHAPE(Cxcov(a0:a0 + 8), [3, 3])
              end associate
              call build_K(Cij, Kij)
              K_tot = K_tot + Kij
            end do

            perm_tmp(off_k + 1:off_k + nmol_k) = perm_k(1:nmol_k)
            koff = koff + kind_cl(k) * nmol_k
          end do

          ! --- Step 2b: update q by the eigenvector of the largest eigenvalue ---
          ! eigh4 returns the eigenvalues in ascending order.
          ! q and -q represent the same rotation; choose the one with q(1) >= 0.
          call eigh4(K_tot, lam4, V4, W_e4)
          q_new = V4(:, 4); if (q_new(1) < RZERO) q_new = -q_new
          val_new = lam4(4)

          ! Keep the best iterate.
          if (val_new > val_lcl) then
            val_lcl = val_new
            do ia = 1, ntot
              perm_best(ia) = perm_tmp(ia)
            end do
            q_best = q_new
          end if
          ! Converged: the same permutation gives the same K_tot, hence the same q.
          if (ALL(perm_tmp(1:ntot) == perm_prev(1:ntot))) exit
          do ia = 1, ntot
            perm_prev(ia) = perm_tmp(ia)
          end do
          q_cur = q_new
        end do
      end do

    end associate

    val_best = val_lcl
  end subroutine so3_ao_run

  !---------------------------------------------------------------------
  ! Private helpers
  !---------------------------------------------------------------------

  !| Evaluate the LAP cost matrix of one kind at a fixed quaternion.
  !
  !  For all `ia, ib = 1, ..., nmol`, computes
  !
  !  \[ F_{ia,ib} = -\max_{s} \mathbf{q}_c^\top \mathbf{K}(\mathbf{C}_{ia,ib,s}) \mathbf{q}_c \]
  !
  !  The sign is reversed so that maximising the objective becomes a minimisation LAP.
  !  Elements outside the leading `nmol` by `nmol` block are not set.
  !
  pure subroutine ao_fa_eval(nmol, max_nmol, cb, cl, nsym, Ck, q_c, Fa_out)
    integer(IK), intent(in)  :: nmol
    !! Number of molecules of this kind.
    integer(IK), intent(in)  :: max_nmol
    !! Leading dimension of `Fa_out`.
    integer(IK), intent(in)  :: cb
    !! Stride in `Ck` between consecutive molecules, `1 + DD * nsym`.
    integer(IK), intent(in)  :: cl
    !! Stride in `Ck` between consecutive positions, `nmol * cb`.
    integer(IK), intent(in)  :: nsym
    !! Number of intramolecular symmetry operations, including the identity.
    real(RK), intent(in)  :: Ck(*)
    !! Cross-covariance block of this kind. `Ck(1)` is \( G \) of the first molecule-position pair.
    real(RK), intent(in)  :: q_c(4)
    !! Unit quaternion at which the cost is evaluated, scalar first.
    real(RK), intent(out) :: Fa_out(max_nmol, max_nmol)
    !! Cost matrix; rows are molecules and columns are positions.
    integer(IK) :: ia, ib, s
    real(RK)    :: Cij(3, 3), val_s, val_max

    do ib = 1, nmol
      do ia = 1, nmol
        val_max = -RHUGE
        do s = 1, nsym
          associate (a0 => (ib - 1) * cl + (ia - 1) * cb + (s - 1) * DD + 2)
            Cij = RESHAPE(Ck(a0:a0 + 8), [3, 3])
          end associate
          call ao_eval_one(Cij, q_c, val_s)
          if (val_s > val_max) val_max = val_s
        end do
        Fa_out(ia, ib) = -val_max
      end do
    end do
  end subroutine ao_fa_eval

  !| Evaluate \( \mathbf{q}_c^\top \mathbf{K}(\mathbf{C}) \mathbf{q}_c \) for a single
  !  cross-covariance matrix \( \mathbf{C} \).
  !
  pure subroutine ao_eval_one(Cij, q_c, val)
    real(RK), intent(in)  :: Cij(3, 3)
    !! Cross-covariance matrix \( \mathbf{C} \) of one (molecule, position, symmetry) triple.
    real(RK), intent(in)  :: q_c(4)
    !! Unit quaternion, scalar first.
    real(RK), intent(out) :: val
    !! Value of the quadratic form.
    real(RK)              :: Kij(10)
    call build_K(Cij, Kij)
    val = qtKq(Kij, q_c)
  end subroutine ao_eval_one

  !| Solve the minimisation LAP for the leading `nm` by `nm` block of `Fa`.
  !
  !  Finds the permutation \( \pi \) that attains
  !
  !  \[ \min_{\pi} \sum_{i=1}^{\mathrm{nm}} F_{i,\pi(i)} \]
  !
  !  For `nm <= SO3_AO_BF_THRESH`, all \( \mathrm{nm}! \) permutations are enumerated in
  !  lexicographic order (Narayana Pandita's next-permutation algorithm), and the
  !  lexicographically first one is chosen among ties. Otherwise, the Hungarian method is used.
  !
  pure subroutine ao_lap_min(nm, max_nmol, Fa, Wh, perm_out, perm_scr, perm_b)
    integer(IK), intent(in)    :: nm
    !! Problem size.
    integer(IK), intent(in)    :: max_nmol
    !! Leading dimension of `Fa`.
    real(RK), intent(inout)    :: Fa(max_nmol, max_nmol)
    !! Cost matrix. Not modified; the Hungarian method works on a contiguous copy.
    real(RK), intent(inout)    :: Wh(2 * nm + 6)
    !! Working memory of the Hungarian method. Not referenced in the brute-force path.
    integer(IK), intent(out)   :: perm_out(nm)
    !! Optimal permutation; row `i` is assigned to column `perm_out(i)`.
    integer(IK), intent(inout) :: perm_scr(nm)
    !! Working memory for the permutation being enumerated (brute force only).
    integer(IK), intent(inout) :: perm_b(nm)
    !! Working memory for the best permutation so far (brute force only).
    integer(IK) :: i, j, ia, tmp_p
    real(RK)    :: cost, best_cost
    real(RK)    :: Fa_c(nm, nm)
    logical     :: done

    ! Large problem: pack the block into a contiguous array and use the Hungarian method.
    if (nm > SO3_AO_BF_THRESH) then
      do j = 1, nm; do i = 1, nm; Fa_c(i, j) = Fa(i, j); end do; end do
      call ao_lap_perm(nm, Fa_c, Wh, perm_out)
      return
    end if

    ! Small problem: enumerate all permutations, starting from the identity.
    do ia = 1, nm; perm_scr(ia) = ia; end do
    best_cost = RHUGE; done = .false.
    do while (.not. done)
      cost = RZERO
      do ia = 1, nm; cost = cost + Fa(ia, perm_scr(ia)); end do
      if (cost < best_cost) then
        best_cost = cost; perm_b(1:nm) = perm_scr(1:nm)
      end if
      ! Next permutation: find the rightmost ascent, perm_scr(i) < perm_scr(i + 1).
      i = nm - 1
      do while (i >= 1)
        if (perm_scr(i) < perm_scr(i + 1)) exit; i = i - 1
      end do
      if (i < 1) then
        ! No ascent: this was the last permutation.
        done = .true.
      else
        ! Swap perm_scr(i) with the rightmost element larger than it.
        j = nm
        do while (perm_scr(j) <= perm_scr(i)); j = j - 1; end do
        tmp_p = perm_scr(i); perm_scr(i) = perm_scr(j); perm_scr(j) = tmp_p
        ! Reverse the tail to make it ascending.
        ia = i + 1; j = nm
        do while (ia < j)
          tmp_p = perm_scr(ia); perm_scr(ia) = perm_scr(j); perm_scr(j) = tmp_p
          ia = ia + 1; j = j - 1
        end do
      end if
    end do
    perm_out(1:nm) = perm_b(1:nm)
  end subroutine ao_lap_min

  !| Solve the minimisation LAP of a square cost matrix by the Hungarian method.
  !
  !  Unlike `Hungarian` in `mod_Hungarian`, which returns only the minimum cost,
  !  this routine also returns the optimal permutation.
  !
  !@note
  !    The solver is kept private to this module, instead of being imported from
  !    `mod_Hungarian`, to avoid a cross-module IMPLICIT_PURE bug of gfortran 10.x.
  !@endnote
  !
  pure subroutine ao_lap_perm(nm, Fa, Wh, perm_out)
    integer(IK), intent(in)  :: nm
    !! Problem size.
    real(RK), intent(inout)  :: Fa(nm, nm)
    !! Cost matrix. Not modified.
    real(RK), intent(inout)  :: Wh(2_IK * nm + 6_IK)
    !! Working memory. On exit, `Wh(1)` stores the minimum cost.
    integer(IK), intent(out) :: perm_out(nm)
    !! Optimal permutation; row `i` is assigned to column `perm_out(i)`.
    ! Automatic array holding piv, is_visited and prv, each of size nm + 1.
    ! It is safe here because no procedure is imported from another module (see the note above).
    integer(IK)              :: iw(3_IK * (nm + 1_IK))
    integer(IK)              :: j
    if (nm == 0_IK) then; Wh(1) = RZERO; return; end if
    ! Wh(1) = res, Wh(2:4) = minc, edge, cedg, Wh(5:) = y, Wh(nm+5:) = cij.
    ! y(nm+1) shares its storage with cij(1), but it is only initialized and never read.
    call ao_get_piv(nm, nm, Fa, iw(1), iw(nm + 2), iw(2_IK * nm + 3_IK), &
                    Wh(5), Wh(nm + 5), Wh(2), Wh(3), Wh(4), Wh(1))
    ! Invert the column-to-row map piv into the row-to-column permutation.
    perm_out(1:nm) = 0_IK
    do j = 1, nm
      if (iw(j) >= 1_IK .and. iw(j) <= nm) perm_out(iw(j)) = j
    end do
  end subroutine ao_lap_perm

  !| Kernel of the Hungarian method for an \( m \times n \) cost matrix with \( m \le n \).
  !
  !  Rows are added one at a time. For each row, the shortest augmenting path to an unassigned
  !  column is found by a Dijkstra-type search on the reduced costs, the column potentials
  !  \( y \) are updated, and the assignment is augmented along the path.
  !  Column `n + 1` is a virtual column from which each search starts.
  !
  !  This is a copy of `get_piv` in `mod_Hungarian`, with an additional exit for the case
  !  where no reachable column is found; see `ao_lap_perm` for the reason of the duplication.
  !
  pure subroutine ao_get_piv(m, n, C, piv, is_visited, prv, y, cij, minc, edge, cedg, res)
    integer(IK), intent(in)    :: m
    !! Number of rows, `m <= n`.
    integer(IK), intent(in)    :: n
    !! Number of columns.
    real(RK), intent(in)       :: C(m, n)
    !! Cost matrix.
    integer(IK), intent(inout) :: piv(*)
    !! Row assigned to each column, or -1 if unassigned. Size `n + 1`.
    integer(IK), intent(inout) :: is_visited(*)
    !! Flag of the columns visited in the current search (0 or 1). Size `n + 1`.
    integer(IK), intent(inout) :: prv(*)
    !! Previous column on the shortest path to each column. Size `n + 1`.
    real(RK), intent(inout)    :: y(*)
    !! Column potentials. Size `n + 1`; the last element is initialized but never read.
    real(RK), intent(inout)    :: cij(*)
    !! Shortest path length from the virtual column to each column. Size `n + 1`.
    real(RK), intent(inout)    :: minc
    !! Scratch: smallest path length among the unvisited columns.
    real(RK), intent(inout)    :: edge
    !! Scratch: reduced cost of the edge under consideration.
    real(RK), intent(inout)    :: cedg
    !! Scratch: length of the candidate path.
    real(RK), intent(inout)    :: res
    !! Minimum assignment cost, or `RHUGE` if no assignment is found.
    integer(IK)                :: l, i, j, ic, ix
    l = n + 1
    do concurrent(i=1:l); piv(i) = -1; end do
    do concurrent(i=1:l); y(i) = RZERO; end do
    res = RZERO
    j_loop: do j = 1, m
      do concurrent(i=1:l); is_visited(i) = 0; end do
      do concurrent(i=1:l); prv(i) = -1; end do
      do concurrent(i=1:n); cij(i) = RHUGE; end do
      cij(l) = RZERO
      ! Search for the shortest path from the virtual column to an unassigned column.
      ic = l; piv(ic) = j
      do while (piv(ic) /= -1)
        minc = RHUGE; is_visited(ic) = 1_IK; ix = -1_IK
        do i = 1, n
          if (is_visited(i) == 0) then
            edge = C(piv(ic), i) - y(i)
            if (ic < l) edge = edge - C(piv(ic), ic) + y(ic)
            cedg = cij(ic) + edge
            if (cij(i) > cedg) then; prv(i) = ic; cij(i) = cedg; end if
            if (minc > cij(i)) then; ix = i; minc = cij(i); end if
          end if
        end do
        ic = ix
        ! No reachable column (all path lengths are at least RHUGE, or NaN).
        if (ic == -1_IK) then; res = RHUGE; exit j_loop; end if
      end do
      ! Update the potentials with the path lengths, truncated at that of the reached column.
      do concurrent(i=1:n); if (i /= ic) cij(i) = MIN(cij(i), cij(ic)); end do
      do concurrent(i=1:n); y(i) = y(i) + cij(i); end do
      res = res + y(ic)
      ! Augment: shift the assignments back along the path.
      do while (ic /= l); i = prv(ic); piv(ic) = piv(i); ic = i; end do
    end do j_loop
  end subroutine ao_get_piv

end module mod_so3_ao
