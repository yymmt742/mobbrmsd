!| Verify: is q* geometrically near a sigma-boundary?
!
!  For nmol=3, napm=1, one test case:
!  1. Brute force: find q* (top eigenvector of K_{sigma*}), sigma*, sigma_gap
!  2. Grid over S^3: for each q, solve Hungarian (all 6 perms), collect sigma(q) distribution
!  3. Boundary analysis: for each pair (sigma_a, sigma_b) seen in grid:
!       Delta_ab = K_{a,tot} - K_{b,tot}
!       gap at q* = (q*)^T Delta_ab q*
!       tangent gradient = Delta_ab q* - gap * q*  (gradient on S^3)
!       theta_first = gap / (2 * ||grad||)   [arc-length 1st-order approx]
!       theta_exact  = binary search along optimal geodesic  [exact]
!  Hypothesis H1: theta_exact is small -> q* is near a sigma-boundary
program test_sigma_boundary
  use mod_constrained_rotation, only: build_K, eigh4
  use mod_params, only: IK, RK, RZERO
  implicit none

  integer, parameter :: NMOL = 3
  integer, parameter :: N_GRID = 2000000
  real(RK), parameter :: PI = 3.14159265358979323846_RK

  ! All 6 permutations of {1,2,3}
  integer, parameter :: PERMS(3,6) = reshape([ &
    1,2,3, 1,3,2, 2,1,3, 2,3,1, 3,1,2, 3,2,1], shape=[3,6])

  real(RK) :: X(NMOL*3), Y(NMOL*3)
  real(RK) :: COM_X(3), COM_Y(3)
  real(RK) :: C(3,3), K_pair(4,4,NMOL,NMOL), K_sigma(4,4,6)
  real(RK) :: lam(4), V(4,4), W_e4(40)
  real(RK) :: cc(6), best_cc, second_cc, q_star(4)
  integer   :: best_perm, second_perm
  real(RK) :: q4(4), qnorm, score(6)
  integer   :: sigma_count(6)
  real(RK) :: delta(4,4), gap, grad_vec(4), grad_norm
  real(RK) :: theta_1st, theta_exact, vol_tot
  integer   :: ia, ib, ic, is, ig, is2, winner, n_seen
  integer   :: seen_idx(6)
  real(RK) :: nhat(4), Dnhat(4), fa, fb, fmid, tmid, ta, tb
  real(RK) :: min_theta_deg, perm_a_min, perm_b_min

  write(*,'(A)') '=== Sigma-Boundary Distance Verification: nmol=3, napm=1 ==='

  call random_number(X); X = X*4.0_RK - 2.0_RK
  call random_number(Y); Y = Y*4.0_RK - 2.0_RK

  ! Center coordinates
  COM_X = RZERO; COM_Y = RZERO
  do ia = 1, NMOL
    do ic = 1, 3
      COM_X(ic) = COM_X(ic) + X(3*(ia-1)+ic)
      COM_Y(ic) = COM_Y(ic) + Y(3*(ia-1)+ic)
    end do
  end do
  COM_X = COM_X / NMOL; COM_Y = COM_Y / NMOL
  do ia = 1, NMOL
    do ic = 1, 3
      X(3*(ia-1)+ic) = X(3*(ia-1)+ic) - COM_X(ic)
      Y(3*(ia-1)+ic) = Y(3*(ia-1)+ic) - COM_Y(ic)
    end do
  end do

  ! Build per-pair K matrices
  do ia = 1, NMOL
    do ib = 1, NMOL
      do ic = 1, 3
        C(ic, :) = X(3*(ia-1)+ic) * Y(3*(ib-1)+1:3*ib)
      end do
      call build_K(C, K_pair(:,:,ia,ib))
    end do
  end do

  ! Build K_sigma for all 6 permutations and get max eigenvalue
  cc = -1.0E30_RK
  do is = 1, 6
    K_sigma(:,:,is) = RZERO
    do ia = 1, NMOL
      ib = PERMS(ia, is)
      K_sigma(:,:,is) = K_sigma(:,:,is) + K_pair(:,:,ia,ib)
    end do
    call eigh4(K_sigma(:,:,is), lam, V, W_e4)
    cc(is) = lam(4)
  end do

  best_cc = maxval(cc)
  best_perm = maxloc(cc, 1)
  second_cc = -1.0E30_RK; second_perm = 0
  do is = 1, 6
    if (cc(is) < best_cc - 1.0E-14_RK .and. cc(is) > second_cc) then
      second_cc = cc(is); second_perm = is
    end if
  end do

  ! q* = top eigenvector of K_{sigma*}
  call eigh4(K_sigma(:,:,best_perm), lam, V, W_e4)
  q_star = V(:,4)

  write(*,'(A,I2,A,F10.6,A,I2,A,F10.6,A,E10.3)') &
    'best_perm=', best_perm, '  best_cc=', best_cc, &
    '  second_perm=', second_perm, '  second_cc=', second_cc, &
    '  sigma_gap=', best_cc - second_cc
  write(*,'(A,4F9.5)') 'q*=', q_star

  ! --- Grid search: map sigma(q) over S^3 ---
  sigma_count = 0
  do ig = 1, N_GRID
    call random_number(q4)
    q4 = q4*2.0_RK - 1.0_RK
    qnorm = sqrt(sum(q4**2))
    if (qnorm < 1.0E-10_RK) cycle
    q4 = q4 / qnorm
    do is = 1, 6
      score(is) = dot_product(q4, matmul(K_sigma(:,:,is), q4))
    end do
    winner = maxloc(score, 1)
    sigma_count(winner) = sigma_count(winner) + 1
  end do

  write(*,*)
  write(*,'(A)') '=== Permutation volume fractions on S^3 ==='
  vol_tot = real(sum(sigma_count), RK)
  n_seen = 0
  do is = 1, 6
    if (sigma_count(is) > 0) then
      n_seen = n_seen + 1
      seen_idx(n_seen) = is
      write(*,'(A,I2,A,I8,A,F7.4)') &
        '  sigma=', is, '  count=', sigma_count(is), &
        '  vol_frac=', sigma_count(is)/vol_tot
    end if
  end do

  ! --- Boundary analysis ---
  write(*,*)
  write(*,'(A,I2,A)') '=== Sigma-boundary distances from q* (', n_seen*(n_seen-1)/2, ' pairs) ==='

  min_theta_deg = 1.0E30_RK; perm_a_min = 0; perm_b_min = 0

  do ia = 1, n_seen
    do ib = ia+1, n_seen
      is  = seen_idx(ia)
      is2 = seen_idx(ib)

      delta = K_sigma(:,:,is) - K_sigma(:,:,is2)

      ! Gap at q*
      gap = dot_product(q_star, matmul(delta, q_star))

      ! Tangent gradient: grad = Delta q* - gap * q*
      grad_vec = matmul(delta, q_star) - gap * q_star
      grad_norm = sqrt(sum(grad_vec**2))

      ! First-order arc-length distance [radians]
      if (grad_norm > 1.0E-12_RK) then
        theta_1st = abs(gap) / (2.0_RK * grad_norm)
      else
        theta_1st = 1.0E30_RK
      end if

      ! Exact arc-length via binary search along geodesic q(t) = cos(t)q* - sign(gap)*sin(t)*nhat
      ! where nhat = grad_vec/grad_norm points AWAY from boundary (toward sigma_is side)
      ! so we go in -nhat direction toward the boundary
      if (grad_norm > 1.0E-12_RK .and. theta_1st < PI) then
        nhat = grad_vec / grad_norm  ! unit tangent toward increasing gap
        ! Geodesic: q(t) = cos(t)*q* - sign(gap)*sin(t)*nhat (toward boundary)
        ! f(t) = q(t)^T Delta q(t) must cross zero
        fa = gap  ! f(0) > 0 if gap > 0
        ta = 0.0_RK; tb = PI
        ! Check f(pi): q(pi) = -q*, f(pi) = gap (same, since q^T Delta q = (-q)^T Delta (-q))
        ! Check f(pi/2): q(pi/2) = -sign(gap)*nhat, f(pi/2) = nhat^T Delta nhat
        Dnhat = matmul(delta, nhat)
        fb = dot_product(nhat, Dnhat)  ! f(pi/2) if gap > 0
        ! Binary search in [0, pi/2] if f(0)*f(pi/2) < 0, else [pi/2, pi]
        if (gap * fb < 0.0_RK) then
          ta = 0.0_RK; tb = PI / 2.0_RK
        else
          ta = PI / 2.0_RK; tb = PI
        end if
        fa = gap  ! f at ta=0 (or recalculate for ta=pi/2)
        if (ta > 0.1_RK) then
          ! ta = pi/2, nhat for direction
          fa = fb  ! f(pi/2)
        end if
        do ig = 1, 60
          tmid = (ta + tb) / 2.0_RK
          q4 = cos(tmid)*q_star - sign(1.0_RK,real(gap,RK))*sin(tmid)*nhat
          fmid = dot_product(q4, matmul(delta, q4))
          if (fmid * fa > 0.0_RK) then
            ta = tmid; fa = fmid
          else
            tb = tmid
          end if
        end do
        theta_exact = (ta + tb) / 2.0_RK
      else
        theta_exact = theta_1st
      end if

      write(*,'(A,I2,A,I2,A,F9.5,A,F9.5,A,F7.3,A,F7.3,A)') &
        '  perm(', is, ') vs perm(', is2, '): gap=', gap, &
        '  |grad|=', grad_norm, &
        '  theta_1st=', theta_1st*180.0_RK/PI, &
        '  theta_exact=', theta_exact*180.0_RK/PI, ' deg'

      if (theta_exact*180.0_RK/PI < min_theta_deg) then
        min_theta_deg = theta_exact*180.0_RK/PI
        perm_a_min = is; perm_b_min = is2
      end if
    end do
  end do

  write(*,*)
  write(*,'(A)') '=== Summary ==='
  write(*,'(A,F7.3,A,I2,A,I2,A)') &
    'Nearest sigma-boundary: theta_min=', min_theta_deg, ' deg  (sigma=', &
    int(perm_a_min), ' vs sigma=', int(perm_b_min), ')'
  write(*,'(A,F7.3,A)') &
    'sigma_gap (eigenvalue gap)=', (best_cc - second_cc), ' (for comparison)'
  write(*,'(A)') 'If theta_min is small (<10 deg): H1 supported (q* near sigma-boundary)'
  write(*,'(A)') 'If theta_min is large (>30 deg): H1 unsupported'

end program test_sigma_boundary
