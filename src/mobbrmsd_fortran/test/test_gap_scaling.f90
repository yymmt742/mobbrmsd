!| Verify: gap = LAP_bound - local_ub = C·δ + O(δ²) in a small CS around q*.
!
!  Setup:
!    nmol=3, napm=1, nsym=1 (each pair C_{i,j} = Y_j ⊗ X_i^T).
!
!  Protocol:
!    1. Find q* and σ* by brute-force (6 permutations).
!    2. Compute analytical slope C = Σᵢ ‖K_{i,σ*(i)}q* − fᵢq*‖ (tangential gradient sum).
!    3. Apply k SB bisections (cycling pairs 0,1,2) always to the child containing q*.
!    4. At each step: gap = Σᵢ maxⱼ CU(K_{i,j},CS) − CU(K_{σ*,tot},CS).
!    5. Report (k, δ_proxy, gap, gap/δ, C) → verify gap/δ → C.
!
!  δ_proxy = min over halfplanes of |axis · q*|  ≈ sin(θ_boundary) ≈ θ for small θ.
program test_gap_scaling
  use mod_constrained_rotation, only: build_K, eigh4, constrained_upper => constrained_upper_flat
  use mod_so3_axis, only: sb_init, sb_axis, sb_update
  use mod_params, only: IK, RK, RZERO, RONE
  implicit none

  integer, parameter :: NMOL = 3
  integer, parameter :: N_PERMS = 6
  integer, parameter :: PERMS(NMOL, N_PERMS) = reshape( &
    [1,2,3, 1,3,2, 2,1,3, 2,3,1, 3,1,2, 3,2,1], shape=[NMOL, N_PERMS])
  real(RK), parameter :: SO3_TOL = 1.0E-10_RK
  integer, parameter :: MAX_K = 24  ! SB bisection steps

  real(RK) :: X(3, NMOL), Y(3, NMOL)       ! atom positions (napm=1)
  real(RK) :: CX(3), CY(3)                 ! centers of mass
  real(RK) :: C_pair(3,3, NMOL,NMOL)       ! cross-covariance C_{i,j}
  real(RK) :: K_pair(4,4, NMOL,NMOL)       ! K matrices K_{i,j}
  real(RK) :: lam_pair(4, NMOL,NMOL), V_pair(4,4, NMOL,NMOL)
  real(RK) :: K_tot(4,4), lam_tot(4), V_tot(4,4)  ! K for σ*
  real(RK) :: W_e4(40)
  real(RK) :: qstar(4), ub_best
  integer  :: sigma_star(NMOL)

  real(RK) :: fi(NMOL)       ! f_i = qstar^T K_{i,σ*(i)} qstar  (individual objectives)
  real(RK) :: gi(4, NMOL)    ! gi = tangential gradient = K_{i,σ*(i)} qstar - fi*qstar
  real(RK) :: C_analytic     ! predicted slope: Σᵢ ‖gᵢ‖

  real(RK) :: CS(4, 60)      ! halfplane normals (at most MAX_NCS_E)
  integer(IK) :: ncs
  integer(IK) :: sb(4, 3)
  integer(IK) :: oct(3)

  real(RK) :: delta_proxy, gap, lap_bound, local_ub, best_cu_i
  real(RK) :: cu_ij, ub_cs, W_cu(71), cs_pad(4, 6)
  integer  :: i, j, ip, k
  integer(IK) :: pair_k
  real(RK) :: axis_new(4), ax_nrm, q2star_tmp(4)
  logical  :: go_left

  ! 1. Generate random problem; subtract center of mass.
  call random_number(X); call random_number(Y)
  X = X * 4.0_RK - 2.0_RK
  Y = Y * 4.0_RK - 2.0_RK
  CX = sum(X, dim=2) / NMOL
  CY = sum(Y, dim=2) / NMOL
  do i = 1, NMOL
    X(:, i) = X(:, i) - CX
    Y(:, i) = Y(:, i) - CY
  end do

  ! 2. Compute C_{i,j} = Yⱼ ⊗ Xᵢᵀ (outer product, α=row β=col).
  do i = 1, NMOL
    do j = 1, NMOL
      C_pair(1,:,i,j) = Y(1,j) * X(:,i)
      C_pair(2,:,i,j) = Y(2,j) * X(:,i)
      C_pair(3,:,i,j) = Y(3,j) * X(:,i)
    end do
  end do

  ! 3. Build K matrices and eigendecompositions.
  do i = 1, NMOL
    do j = 1, NMOL
      call build_K(C_pair(:,:,i,j), K_pair(:,:,i,j))
      call eigh4(K_pair(:,:,i,j), lam_pair(:,i,j), V_pair(:,:,i,j), W_e4)
    end do
  end do

  ! 4. Find σ* and q* by brute force over all 6 permutations.
  ub_best = -HUGE(RZERO)
  do ip = 1, N_PERMS
    K_tot = RZERO
    do i = 1, NMOL
      j = PERMS(i, ip)
      K_tot = K_tot + K_pair(:,:,i,j)
    end do
    call eigh4(K_tot, lam_tot, V_tot, W_e4)
    if (lam_tot(4) > ub_best) then
      ub_best = lam_tot(4)
      qstar = V_tot(:, 4)
      sigma_star = PERMS(:, ip)
    end if
  end do

  ! Recompute K_{σ*,tot} and its eigendecomposition.
  K_tot = RZERO
  do i = 1, NMOL
    j = sigma_star(i)
    K_tot = K_tot + K_pair(:,:,i,j)
  end do
  call eigh4(K_tot, lam_tot, V_tot, W_e4)

  ! 5. Compute tangential gradients gᵢ and analytical slope C.
  C_analytic = RZERO
  do i = 1, NMOL
    j = sigma_star(i)
    fi(i) = dot_product(qstar, matmul(K_pair(:,:,i,j), qstar))
    gi(:,i) = matmul(K_pair(:,:,i,j), qstar) - fi(i) * qstar
    C_analytic = C_analytic + sqrt(dot_product(gi(:,i), gi(:,i)))
  end do

  write(*,'(A,ES12.4)') 'ub_best      =', ub_best
  write(*,'(A,3I3)')    'sigma_star   =', sigma_star
  write(*,'(A,3ES12.4)') 'fi(i)        =', fi
  write(*,'(A,ES12.4)') 'C_analytic   =', C_analytic
  write(*,*)

  ! Print leading eigenvectors q_hat_{i,j}^0 for all pairs
  write(*,'(A)') '--- Leading eigenvectors q_hat(i,j)^0 and their angle from q* ---'
  write(*,'(A5,A5,A12,A12,A12,A12,A14)') 'i','j','lam_max','f_{i,j}(q*)','angle(deg)','dot(q*,v4)','in_octant'
  block
    real(RK) :: dot_v4, angle_deg
    logical  :: in_oct
    do i = 1, NMOL
      do j = 1, NMOL
        dot_v4 = dot_product(qstar, V_pair(:,4,i,j))
        angle_deg = acos(min(RONE, abs(dot_v4))) * 180.0_RK / 3.14159265358979_RK
        ! check if V_pair(:,4,i,j) is in same octant as q* (all three components same sign)
        in_oct = (sign(RONE,V_pair(2,4,i,j))==real(oct(1),RK) .and. &
                  sign(RONE,V_pair(3,4,i,j))==real(oct(2),RK) .and. &
                  sign(RONE,V_pair(4,4,i,j))==real(oct(3),RK))
        write(*,'(I5,I5,ES12.4,ES12.4,ES12.4,ES12.4,A14)') &
          i, j, lam_pair(4,i,j), dot_product(qstar,matmul(K_pair(:,:,i,j),qstar)), &
          angle_deg, dot_v4, merge('YES (same oct)', 'no            ', in_oct)
      end do
    end do
  end block
  write(*,*)
  write(*,'(A5,A12,A14,A14,A14,A14)') &
    'k', 'ncs', 'delta_proxy', 'gap', 'gap/delta', 'C_analytic'

  ! 6. Build initial octant halfplanes for q*'s octant.
  ncs = 0_IK
  oct(1) = nint(sign(RONE, qstar(2)))
  oct(2) = nint(sign(RONE, qstar(3)))
  oct(3) = nint(sign(RONE, qstar(4)))
  block
    real(RK) :: ax(4)
    integer :: ioct
    do ioct = 1, 3
      ax = RZERO
      ax(ioct+1) = real(oct(ioct), RK)
      ncs = ncs + 1_IK
      CS(:, ncs) = ax
    end do
  end block
  call sb_init(sb)

  ! 7. Measure gap at each SB bisection step.
  do k = 0, MAX_K

    ! Compute δ_proxy = min |axis · q*| over all halfplanes (≈ sin of angular distance).
    delta_proxy = HUGE(RZERO)
    block
      integer(IK) :: ihp
      real(RK) :: costh
      do ihp = 1, ncs
        costh = abs(dot_product(CS(:,ihp), qstar))
        delta_proxy = min(delta_proxy, costh)
      end do
    end block

    cs_pad = RZERO
    cs_pad(:, 1:min(ncs, 6_IK)) = CS(:, 1:min(ncs, 6_IK))

    ! Compute LAP_bound = Σᵢ maxⱼ CU(K_{i,j}, CS).
    lap_bound = RZERO
    do i = 1, NMOL
      best_cu_i = -HUGE(RZERO)
      do j = 1, NMOL
        call constrained_upper(K_pair(:,:,i,j), lam_pair(:,i,j), V_pair(:,:,i,j), &
            cs_pad(:,1), cs_pad(:,2), cs_pad(:,3), cs_pad(:,4), cs_pad(:,5), cs_pad(:,6), &
            RZERO, RONE, SO3_TOL, cu_ij, W_cu)
        if (cu_ij > best_cu_i) best_cu_i = cu_ij
      end do
      lap_bound = lap_bound + best_cu_i
    end do

    ! Compute local_ub = CU(K_{σ*,tot}, CS).
    call constrained_upper(K_tot, lam_tot, V_tot, &
        cs_pad(:,1), cs_pad(:,2), cs_pad(:,3), cs_pad(:,4), cs_pad(:,5), cs_pad(:,6), &
        RZERO, RONE, SO3_TOL, ub_cs, W_cu)
    local_ub = ub_cs

    gap = lap_bound - local_ub

    ! For k=0 also print per-pair details to diagnose C₀
    if (k == 0 .or. k == 24) then
      block
        real(RK) :: cu_star_i
        integer :: jp
        write(*,'(A,I0)') '  --- k=', k
        do i = 1, NMOL
          write(*,'(A,I0,A)', advance='no') '    pair i=', i, '  CU(K_{i,j},CS): '
          do jp = 1, NMOL
            call constrained_upper(K_pair(:,:,i,jp), lam_pair(:,i,jp), V_pair(:,:,i,jp), &
                cs_pad(:,1), cs_pad(:,2), cs_pad(:,3), cs_pad(:,4), cs_pad(:,5), cs_pad(:,6), &
                RZERO, RONE, SO3_TOL, cu_ij, W_cu)
            write(*,'(ES10.3,A)', advance='no') cu_ij, '  '
          end do
          cu_star_i = dot_product(qstar, matmul(K_pair(:,:,i,sigma_star(i)), qstar))
          write(*,'(A,ES10.3,A,ES10.3)') &
            '| f_i(q*)=', cu_star_i, '  g_i=', sqrt(dot_product(gi(:,i),gi(:,i)))
        end do
        write(*,'(A,ES12.4)') '  local_ub=CU(K_sigma*,CS)=', local_ub
        write(*,'(A,ES12.4)') '  lap_bound=', lap_bound
        write(*,'(A,ES12.4)') '  C0_actual=lap_at_q* - ub_best'
        block
          real(RK) :: lap_at_qstar
          lap_at_qstar = RZERO
          do i = 1, NMOL
            best_cu_i = -HUGE(RZERO)
            do jp = 1, NMOL
              cu_ij = dot_product(qstar, matmul(K_pair(:,:,i,jp), qstar))
              if (cu_ij > best_cu_i) best_cu_i = cu_ij
            end do
            lap_at_qstar = lap_at_qstar + best_cu_i
          end do
          write(*,'(A,ES12.4,A,ES12.4)') &
            '  Sigma_i max_j f_{i,j}(q*)=', lap_at_qstar, '  ub_best=', ub_best
          write(*,'(A,ES12.4)') '  C0=', lap_at_qstar - ub_best
        end block
      end block
    end if

    write(*,'(I5,I12,ES14.4,ES14.4,ES14.4,ES14.4)') &
      k, int(ncs), delta_proxy, gap, gap/max(delta_proxy, 1.0E-30_RK), C_analytic

    if (ncs + 1 > 60_IK) exit

    ! Add one more SB bisection (cycling pairs 0,1,2).
    pair_k = mod(int(k, IK), 3_IK)
    call sb_axis(sb, pair_k, oct, axis_new)
    ax_nrm = sqrt(dot_product(axis_new, axis_new))
    if (ax_nrm > SO3_TOL) then
      axis_new = axis_new / ax_nrm
      ! Go to the child that contains q*: add +axis if axis·q* ≥ 0, else -axis.
      go_left = (dot_product(axis_new, qstar) >= RZERO)
      if (go_left) then
        ncs = ncs + 1_IK
        CS(:, ncs) = axis_new
        call sb_update(sb, pair_k, .true., sb)   ! lo = mediant
      else
        ncs = ncs + 1_IK
        CS(:, ncs) = -axis_new
        call sb_update(sb, pair_k, .false., sb)  ! hi = mediant
      end if
    end if

  end do

end program test_gap_scaling
