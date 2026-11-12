!| Termination rate + sigma-boundary 2-D slice for nmol=3 (napm=1, nsym=1).
!
!  stdout (parseable by JavaScript):
!    TERM_RATE <natural_count> <total_count>
!    INSTANCE <id> <node_count>
!    QSTAR  q1 q2 q3 q4
!    E1     e1 e2 e3 e4         (tangent vec 1)
!    E2     e1 e2 e3 e4         (tangent vec 2)
!    GRID   <N> <delta>         (NxN grid, range [-delta,delta] in tangent plane)
!    SIGMA  i1 i2 ...           (N*N integers, 1-indexed perm label, row-major)
!    VDIFF  v1 v2 ...           (N*N floats, margin between best and 2nd-best perm)
!    NNAT   n1 n2 ...           (N*N ints, 0 or 1 — natural-leaf region at this grid cell)
!    NFOR   n1 n2 ...           (N*N ints, 0 or 1 — forced-leaf region at this grid cell)
!    END
!
!  Cell (ig,jg) gets nnat=1 if the DFS leaf whose CS contains q_pt(ig,jg) was a natural leaf,
!  nfor=1 if forced (d_cur >= D_CONV_E).  Classification is done IN the DFS via streaming
!  mode (so3_debug_grid_pts / so3_debug_grid_result) — no large CS storage array needed.
!
program test_sigma_slice_nmol3
  use mod_bb_list_so3
  use mod_constrained_rotation, only: build_K, eigh4
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_dimspec_functions, only: D, DD
  implicit none

  integer, parameter :: NMOL       = 3
  integer, parameter :: N_PERMS    = 6     ! 3! permutations
  integer, parameter :: GRID_N     = 60    ! 60x60 slice grid
  integer, parameter :: N_HARD     = 3     ! number of hard instances to collect
  integer, parameter :: N_TRIALS   = 100   ! trials for termination rate
  integer, parameter :: MAX_NODES  = 30000 ! soft node cap per trial
  integer, parameter :: NODE_THRESH = 2000 ! "hard" = nodes > this
  real(RK), parameter :: DELTA     = 1.5_RK  ! tangent-plane half-range

  ! All 6 permutations of {1,2,3}: PERM_TABLE(ia, ip) = sigma_ip(ia)
  integer, parameter :: PERM_TABLE(NMOL, N_PERMS) = reshape([ &
    1,2,3, 1,3,2, 2,1,3, 2,3,1, 3,1,2, 3,2,1 ], [NMOL, N_PERMS])

  ! xcov layout constants for nmol=3, napm=1, nsym=1, 3D (D=3, DD=9)
  ! addr(1-indexed) = WOFF + CL*(ib-1) + CB*(ia-1) + 1
  ! where ia=query mol, ib=ref mol (permuted position)
  integer, parameter :: WOFF = 2   ! W_XCOV_BASE offset (W is 1-indexed)
  integer, parameter :: CB   = 10  ! 1 + DD*nsym = 1+9
  integer, parameter :: CL   = 30  ! CB * nmol   = 10*3

  type(bb_list_so3)          :: b
  type(bb_list_so3_mol_spec) :: spec(1)
  real(RK), allocatable :: W(:), X(:), Y(:)
  integer(IK), allocatable :: S(:)
  integer(IK) :: natm_xyz

  real(RK)    :: hard_X(D * NMOL, N_HARD), hard_Y(D * NMOL, N_HARD)
  integer     :: hard_nodes(N_HARD), n_hard_found
  integer     :: n_natural, itrial, ih

  spec(1)%nmol = int(NMOL, IK)
  spec(1)%napm = 1_IK
  spec(1)%nsym = 1_IK
  call bb_list_so3_init(b, 1_IK, spec)
  natm_xyz = D * bb_list_so3_total_natm(b%q)
  allocate (W(bb_list_so3_memsize(b%q)), S(bb_list_so3_statsize(b%q)))
  allocate (X(natm_xyz), Y(natm_xyz))

  so3_debug_max_nodes = int(MAX_NODES, IK)
  n_natural = 0;  n_hard_found = 0

  do itrial = 1, N_TRIALS
    call random_number(X);  call random_number(Y)
    X = X * 4.0_RK - 2.0_RK;  Y = Y * 4.0_RK - 2.0_RK
    call bb_list_so3_setup(b%q, W, S, X, Y)
    call bb_list_so3_run(b%q, W, S)
    if (so3_debug_forced_leaves == 0_IK) n_natural = n_natural + 1
    if (n_hard_found < N_HARD .and. so3_debug_last_nodes > int(NODE_THRESH, IK)) then
      n_hard_found = n_hard_found + 1
      hard_X(:, n_hard_found) = X(1:D * NMOL)
      hard_Y(:, n_hard_found) = Y(1:D * NMOL)
      hard_nodes(n_hard_found) = int(so3_debug_last_nodes)
    end if
    write (0, '(a,i0,a,i0,a,i0,a,i0)') &
      'trial ', itrial, ' nodes=', so3_debug_last_nodes, ' forced=', so3_debug_forced_leaves, &
      ' tight=', so3_debug_tight_prunes
    flush (0)
  end do

  write (*, '(a,i0,a,i0)') 'TERM_RATE ', n_natural, ' ', N_TRIALS

  ! Disable streaming during the trial runs (grid not set up yet)
  so3_debug_grid_ngrid = 0_IK

  do ih = 1, n_hard_found
    call bb_list_so3_setup(b%q, W, S, hard_X(:, ih), hard_Y(:, ih))
    call output_sigma_slice(ih, hard_nodes(ih), b, W, S)
  end do

  deallocate (W, S, X, Y)
  call bb_list_so3_destroy(b)

contains

  !| Build K matrix for permutation perm(:) from xcov data in W.
  subroutine build_K_for_perm(W_data, perm, K_out)
    real(RK), intent(in)  :: W_data(*)
    integer,  intent(in)  :: perm(NMOL)
    real(RK), intent(out) :: K_out(4, 4)
    real(RK) :: C_sigma(3, 3), C_ij(3, 3)
    integer  :: ia, pj, addr
    C_sigma = RZERO
    do ia = 1, NMOL
      pj   = perm(ia)
      addr = WOFF + CL * (pj - 1) + CB * (ia - 1) + 1
      C_ij = reshape(W_data(addr:addr + 8), [3, 3])
      C_sigma = C_sigma + C_ij
    end do
    call build_K(C_sigma, K_out)
  end subroutine build_K_for_perm

  !| Build two orthonormal tangent vectors at q on S^3 via Gram-Schmidt.
  subroutine build_tangent_frame(q, e1, e2)
    real(RK), intent(in)  :: q(4)
    real(RK), intent(out) :: e1(4), e2(4)
    real(RK) :: tmp(4), nrm
    integer  :: ibase
    real(RK), parameter :: basis(4, 4) = reshape([ &
      1.0_RK, 0.0_RK, 0.0_RK, 0.0_RK, &
      0.0_RK, 1.0_RK, 0.0_RK, 0.0_RK, &
      0.0_RK, 0.0_RK, 1.0_RK, 0.0_RK, &
      0.0_RK, 0.0_RK, 0.0_RK, 1.0_RK ], [4, 4])
    e1 = RZERO;  e2 = RZERO
    do ibase = 1, 4
      tmp = basis(:, ibase) - dot_product(basis(:, ibase), q) * q
      nrm = sqrt(dot_product(tmp, tmp))
      if (nrm > 1.0e-6_RK) then;  e1 = tmp / nrm;  exit;  end if
    end do
    do ibase = 1, 4
      tmp = basis(:, ibase) &
            - dot_product(basis(:, ibase), q) * q &
            - dot_product(basis(:, ibase), e1) * e1
      nrm = sqrt(dot_product(tmp, tmp))
      if (nrm > 1.0e-6_RK) then;  e2 = tmp / nrm;  exit;  end if
    end do
  end subroutine build_tangent_frame

  !| Compute slice and write output.
  !  b, W, S must already be set up for this instance via bb_list_so3_setup.
  subroutine output_sigma_slice(inst_id, n_nodes, b_in, W_in, S_in)
    integer,              intent(in)    :: inst_id, n_nodes
    type(bb_list_so3),    intent(inout) :: b_in
    real(RK),             intent(inout) :: W_in(:)
    integer(IK),          intent(inout) :: S_in(:)

    real(RK) :: K_all(4, 4, N_PERMS)
    real(RK) :: lam(4), Vmat(4, 4), q_star(4), e1(4), e2(4)
    real(RK) :: q_pt(4), vals(N_PERMS), lam_best, val_best, val_second
    real(RK) :: s, t, ds, dt, q_nrm
    integer  :: ip, ig, jg, ibest, sigma_opt, idx
    integer  :: sigma_flat(GRID_N * GRID_N)
    real(RK) :: vdiff_flat(GRID_N * GRID_N)
    integer  :: nnat_flat(GRID_N * GRID_N)
    integer  :: nfor_flat(GRID_N * GRID_N)
    integer  :: n_unclassified

    ! Build K for all 6 perms and find the optimal one (max max-eigenvalue)
    sigma_opt = 1
    lam_best  = -RHUGE
    do ip = 1, N_PERMS
      call build_K_for_perm(W_in, PERM_TABLE(:, ip), K_all(:, :, ip))
      call eigh4(K_all(:, :, ip), lam, Vmat)
      if (lam(4) > lam_best) then
        lam_best  = lam(4)
        sigma_opt = ip
        q_star    = Vmat(:, 4)
      end if
    end do
    ! Ensure q_star is in the DFS hemisphere (q(1) >= 0); q ≡ -q in SO(3)
    if (q_star(1) < RZERO) q_star = -q_star

    ! Tangent frame at q*
    call build_tangent_frame(q_star, e1, e2)

    ! Build the tangent-plane grid points and compute sigma/vdiff
    ds = 2.0_RK * DELTA / real(GRID_N - 1, RK)
    dt = 2.0_RK * DELTA / real(GRID_N - 1, RK)
    idx = 0
    do ig = 1, GRID_N
      s = -DELTA + (ig - 1) * ds
      do jg = 1, GRID_N
        t = -DELTA + (jg - 1) * dt
        q_pt = q_star + s * e1 + t * e2
        q_nrm = sqrt(dot_product(q_pt, q_pt))
        if (q_nrm < 1.0e-10_RK) q_nrm = RONE
        q_pt = q_pt / q_nrm
        ! Store in streaming grid-point array
        idx = idx + 1
        so3_debug_grid_pts(:, idx) = q_pt
        ! Sigma / vdiff
        do ip = 1, N_PERMS
          vals(ip) = dot_product(q_pt, matmul(K_all(:, :, ip), q_pt))
        end do
        ibest = 1
        do ip = 2, N_PERMS
          if (vals(ip) > vals(ibest)) ibest = ip
        end do
        val_best   = vals(ibest)
        val_second = -RHUGE
        do ip = 1, N_PERMS
          if (ip /= ibest .and. vals(ip) > val_second) val_second = vals(ip)
        end do
        sigma_flat(idx) = ibest
        vdiff_flat(idx) = val_best - val_second
      end do
    end do

    ! Enable streaming classification and re-run uncapped DFS
    so3_debug_grid_ngrid = int(GRID_N * GRID_N, IK)
    so3_debug_grid_result(1:so3_debug_grid_ngrid) = -1_IK

    so3_debug_max_nodes = 0_IK
    so3_debug_leaf_count = 0_IK
    write (0, '(a,i0,a)') 'instance ', inst_id, ': uncapped DFS with streaming classification...'
    flush (0)
    call bb_list_so3_run(b_in%q, W_in, S_in)
    write (0, '(a,i0,a,i0,a,i0)') 'done: ', so3_debug_last_nodes, &
      ' nodes, forced=', so3_debug_forced_leaves, ', leaf_q_traced=', so3_debug_leaf_count
    flush (0)

    so3_debug_max_nodes = int(MAX_NODES, IK)
    so3_debug_grid_ngrid = 0_IK   ! disable streaming

    ! Read classification results
    nnat_flat = 0;  nfor_flat = 0;  n_unclassified = 0
    do idx = 1, GRID_N * GRID_N
      if (so3_debug_grid_result(idx) == 0_IK) then
        nnat_flat(idx) = 1
      else if (so3_debug_grid_result(idx) == 1_IK) then
        nfor_flat(idx) = 1
      else
        n_unclassified = n_unclassified + 1
      end if
    end do
    write (0, '(a,i0,a)') 'grid: ', n_unclassified, ' cells unclassified (outside DFS hemisphere)'
    flush (0)

    ! Output
    write (*, '(a,i0,a,i0,a,i0)') 'INSTANCE ', inst_id, ' ', n_nodes, ' SIGMA_OPT ', sigma_opt
    write (*, '(a,4f14.9)') 'QSTAR ', q_star
    write (*, '(a,4f14.9)') 'E1 ', e1
    write (*, '(a,4f14.9)') 'E2 ', e2
    write (*, '(a,i0,a,f8.4)') 'GRID ', GRID_N, ' ', DELTA
    write (*, '(a)', advance='no') 'SIGMA'
    do idx = 1, GRID_N * GRID_N
      write (*, '(a,i0)', advance='no') ' ', sigma_flat(idx)
    end do
    write (*, *)
    write (*, '(a)', advance='no') 'VDIFF'
    do idx = 1, GRID_N * GRID_N
      write (*, '(a,es11.3)', advance='no') ' ', vdiff_flat(idx)
    end do
    write (*, *)
    write (*, '(a)', advance='no') 'NNAT'
    do idx = 1, GRID_N * GRID_N
      write (*, '(a,i0)', advance='no') ' ', nnat_flat(idx)
    end do
    write (*, *)
    write (*, '(a)', advance='no') 'NFOR'
    do idx = 1, GRID_N * GRID_N
      write (*, '(a,i0)', advance='no') ' ', nfor_flat(idx)
    end do
    write (*, *)
    write (*, '(a)') 'END'
  end subroutine output_sigma_slice

end program test_sigma_slice_nmol3
