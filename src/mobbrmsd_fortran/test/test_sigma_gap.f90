!| Verify hypotheses for nmol=3 DFS slowness:
!   H1: optimal rotation is near a σ-boundary (small sigma_gap)
!   H2: σ-boundary resolution is insufficient (DFS finds exact answer but can't prove it)
!
!  For each trial (nmol=3, napm=1, nsym=1):
!   1) Brute-force exact: enumerate all 6 permutations, take max eigenvalue of K_sigma
!   2) Measure sigma_gap = best_cc - second_best_cc
!   3) SO3 grid search (N_GRID random quaternions) → independent validation
!   4) Run bb_list_so3 → compare DFS result with exact, observe node count
!
!  Output summary line per trial:
!    TRIAL N  exact=X  gap=X  grid_err=X  dfs_err=X
!  Interleaved with DFS debug:
!    [dfs_so3] nodes=N  max_ncs=M
program test_sigma_gap
  use mod_constrained_rotation, only: build_K, eigh4
  use mod_bb_list_so3
  use mod_params, only: IK, RK, RZERO
  use mod_dimspec_functions, only: D
  implicit none

  integer, parameter :: NMOL = 3
  integer, parameter :: N_TRIALS = 1
  integer, parameter :: N_GRID = 0   ! <0: skip grid+DFS; 0: DFS only; >0: grid+DFS

  ! All 6 permutations of {1,2,3} in column-major order (each column = one perm)
  integer, parameter :: PERMS(3,6) = reshape([ &
    1,2,3, 1,3,2, 2,1,3, 2,3,1, 3,1,2, 3,2,1], shape=[3,6])

  real(RK), allocatable :: X(:), Y(:), W(:)
  integer(IK), allocatable :: S(:)
  real(RK) :: C(3,3), K_tot(4,4), lam(4), V(4,4)
  real(RK) :: K_pair(4,4,NMOL,NMOL)
  real(RK) :: cc(6), best_cc, second_cc, sigma_gap
  real(RK) :: grid_max, q4(4), qnorm, score
  real(RK) :: pair_score(NMOL,NMOL)
  real(RK) :: dfs_result
  real(RK) :: COM_X(3), COM_Y(3)   ! centers of mass
  integer(IK) :: natm_total
  integer :: itrial, is, ia, ib, ic, ig

  type(bb_list_so3)          :: b
  type(bb_list_so3_mol_spec) :: spec(1)

  spec(1)%nmol = int(NMOL, IK)
  spec(1)%napm = 1_IK
  spec(1)%nsym = 1_IK
  call bb_list_so3_init(b, 1_IK, spec)

  natm_total = D * bb_list_so3_total_natm(b%q)
  allocate(X(natm_total), Y(natm_total))
  allocate(W(bb_list_so3_memsize(b%q)))
  allocate(S(bb_list_so3_statsize(b%q)))

  write(*,'(A)') '=== Sigma-Boundary Verification: nmol=3, napm=1 ==='
  write(*,'(A,I0,A)') 'Grid size: ', N_GRID, ' quaternion samples'
  write(*,*)

  do itrial = 1, N_TRIALS

    call random_number(X); X = X*4.0_RK - 2.0_RK
    call random_number(Y); Y = Y*4.0_RK - 2.0_RK

    ! === 0. Center X and Y (match xcov_setup_kind which subtracts global COM) ===
    COM_X = RZERO; COM_Y = RZERO
    do ia = 1, NMOL
      do ic = 1, 3
        COM_X(ic) = COM_X(ic) + X(3*(ia-1)+ic)
        COM_Y(ic) = COM_Y(ic) + Y(3*(ia-1)+ic)
      end do
    end do
    COM_X = COM_X / NMOL
    COM_Y = COM_Y / NMOL
    do ia = 1, NMOL
      do ic = 1, 3
        X(3*(ia-1)+ic) = X(3*(ia-1)+ic) - COM_X(ic)
        Y(3*(ia-1)+ic) = Y(3*(ia-1)+ic) - COM_Y(ic)
      end do
    end do

    ! === 1. Brute-force: max eigenvalue for each of 6 permutations ===
    ! Uses centered coordinates, C[ic,j] = Σ x̃_{ia}[ic] * ỹ_{ib}[j] = X̃ Ỹ^T
    ! (DFS uses C[α,β] = Ỹ[α]*X̃[β] = Ỹ X̃^T; both give same max eigenvalue)
    cc = -1.0E30_RK
    do is = 1, 6
      C = RZERO
      do ia = 1, NMOL
        ib = PERMS(ia, is)
        do ic = 1, 3
          C(ic, :) = C(ic, :) + X(3*(ia-1)+ic) * Y(3*(ib-1)+1:3*ib)
        end do
      end do
      call build_K(C, K_tot)
      call eigh4(K_tot, lam, V)
      cc(is) = lam(4)   ! max eigenvalue = best cross-cov for this permutation
    end do

    best_cc   = maxval(cc)
    second_cc = -1.0E30_RK
    do is = 1, 6
      if (cc(is) < best_cc - 1.0E-14_RK .and. cc(is) > second_cc) &
        second_cc = cc(is)
    end do
    sigma_gap = best_cc - second_cc

    ! === 2. Build pair-wise K matrices for SO3 grid ===
    do ia = 1, NMOL
      do ib = 1, NMOL
        do ic = 1, 3
          C(ic, :) = X(3*(ia-1)+ic) * Y(3*(ib-1)+1:3*ib)
        end do
        call build_K(C, K_pair(:,:,ia,ib))
      end do
    end do

    ! === 3. SO3 grid search (skipped when N_GRID==0) ===
    grid_max = best_cc  ! placeholder
    if (N_GRID > 0) then
      grid_max = -1.0E30_RK
      do ia = 1, NMOL
        do ib = 1, NMOL
          do ic = 1, 3
            C(ic, :) = X(3*(ia-1)+ic) * Y(3*(ib-1)+1:3*ib)
          end do
          call build_K(C, K_pair(:,:,ia,ib))
        end do
      end do
      do ig = 1, N_GRID
        call random_number(q4)
        q4 = q4*2.0_RK - 1.0_RK
        qnorm = sqrt(sum(q4**2))
        if (qnorm < 1.0E-10_RK) cycle
        q4 = q4 / qnorm
        do ia = 1, NMOL
          do ib = 1, NMOL
            pair_score(ia,ib) = dot_product(q4, matmul(K_pair(:,:,ia,ib), q4))
          end do
        end do
        do is = 1, 6
          score = pair_score(1,PERMS(1,is)) + pair_score(2,PERMS(2,is)) + pair_score(3,PERMS(3,is))
          if (score > grid_max) grid_max = score
        end do
      end do
    end if

    ! Summary line (parseable: grep for "SIGMA")
    write(*,'(A,I4,A,F10.6,A,F10.6,A,E10.3)') &
      'SIGMA trial=', itrial, '  best_cc=', best_cc, &
      '  second_cc=', second_cc, '  sigma_gap=', sigma_gap
    flush(6)

    ! === 4. DFS run (skip when N_GRID<0; N_GRID=0 runs DFS without grid) ===
    if (N_GRID >= 0) then
      call bb_list_so3_setup(b%q, W, S, X, Y)
      call bb_list_so3_run(b%q, W, S)
      dfs_result = -bb_list_so3_upperbound(b%q, W)
      write(*,'(A,F10.6,A,E10.3)') &
        '  DFS: result=', dfs_result, '  error=', dfs_result - best_cc
      write(*,*)
      flush(6)
    end if

  end do

  ! === Summary: check H1 ===
  write(*,'(A)') '=== Hypotheses summary ==='
  write(*,'(A)') 'If H1: slow trials should show small sigma_gap.'
  write(*,'(A)') 'If H2: dfs_error ≈ 0 for all trials (DFS finds exact answer).'

  deallocate(X, Y, W, S)
  call bb_list_so3_destroy(b)
end program test_sigma_gap
