!| Configure a minimum global tree with mobbrmsd. <br>
!  MST construction is based on the Kruscal algorithm,
!  but the useless calculations are reduced using the cutoff possibilities of mobbrmsd.
module mod_mobbrmsd_mst
!$ use omp_lib
  use mod_params, only: &
 &      I8, &
 &      IK, &
 &      RK, &
 &      ONE => RONE, &
 &      ZERO => RZERO, &
 &      RHUGE
  use mod_dimspec_functions, only: D
  use mod_mobbrmsd_state
  use mod_mobbrmsd
  use mod_mobbrmsd_batch_run
  use mod_so3_bb
  implicit none
  private
  public :: mobbrmsd_min_span_tree
  public :: mobbrmsd_so3_min_span_tree
  public :: mobbrmsd_so3_kruskal_mst
  public :: mobbrmsd_so3_prim_mst
  public :: mobbrmsd_so3_boruvka_mst
!
  integer(IK), parameter :: IS_FINISHED = 0
  integer(IK), parameter :: NOT_FINISHED = 1
  integer(IK), parameter :: NOT_EVALUATED = 2
!
  type heap_container
    sequence
    integer(IK) :: p, s
    real(RK)    :: lb, ub
  end type heap_container
!
contains
!| minimum spanning tree construction.
  subroutine mobbrmsd_min_span_tree(n_target&
                                 &, header &
                                 &, X &
                                 &, n_work &
                                 &, remove_com &
                                 &, sort_by_g &
                                 &, verbose &
                                 &, edges &
                                 &, weights &
                                 &, log_n_eval &
                                 &)
    integer(IK), intent(in)             :: n_target
    !! number of coordinates
    type(mobbrmsd), intent(in)          :: header
    !! mobbrmsd_header
    real(RK), intent(in)                :: X(*)
    !! coordinate sequence
    integer(IK), intent(in), optional   :: n_work
    !! Maximum memory storage area size
    logical, intent(in), optional       :: remove_com
    !! if true, remove centroids. default [.true.]
    logical, intent(in), optional       :: sort_by_g
    !! if true, row is sorted respect to G of reference coordinate. default [.true.]
    logical, intent(in), optional       :: verbose
    !! if true, enable verbose output
    integer(IK), intent(out), optional  :: edges(2, n_target - 1)
    !! minimum spanning tree edges
    real(RK), intent(out), optional     :: weights(n_target - 1)
    !! minimum spanning tree weights
    real(RK), intent(out), optional     :: log_n_eval
    !! log_n_eval
    type(heap_container)                :: core(n_target - 1) ! heap container
    integer(IK)                         :: par(n_target) ! for union find
    integer(IK)                         :: n_tri, ldw, ldx
    integer(IK)                         :: n_core, n_reco, n_thread, n_edge, n_heap
    integer(IK)                         :: i, j, k
!
    if (.not. PRESENT(edges) .and. .not. PRESENT(weights) .and. .not. PRESENT(log_n_eval)) return
!
    n_edge = n_target - 1
    n_tri = n_target * (n_target - 1) / 2
    ldw = mobbrmsd_memsize(header)
    ldx = mobbrmsd_n_dims(header) * mobbrmsd_n_atoms(header)
!
    !$omp parallel
    if (omp_get_thread_num() == 0) n_thread = omp_get_num_threads()
    !$omp end parallel
!
    n_heap = n_tri
    if (PRESENT(n_work)) then
      if (n_work > 0) n_heap = MIN(MAX(n_target * 2, n_work), n_heap)
    end if
    n_heap = MAX(n_heap, n_thread)
!
    block
      type(mobbrmsd_state), allocatable :: state(:)
      integer(IK)          :: hptr(n_heap) ! heap pointer
      integer(IK)          :: sptr(n_heap) ! sorted pointer
      type(heap_container) :: hcon(n_heap) ! heap container
      real(RK)             :: wrkmem(ldw, n_heap)
      real(RK)             :: lambda
!
      allocate (state(n_tri))
!
      call mobbrmsd_batch_tri_run(n_target &
                               &, header &
                               &, state &
                               &, X &
                               &, wrkmem &
                               &, maxeval=0 &
                               &, remove_com=remove_com &
                               &, sort_by_g=sort_by_g &
                               & )
!
      n_core = 0
      n_reco = 0
      lambda = 0.0_RK
      call init_arange(n_target, par)
!
      do while (n_core < n_edge)
!
        call reflesh_heap(n_tri &
                       &, n_target &
                       &, n_edge &
                       &, n_heap &
                       &, n_core &
                       &, lambda &
                       &, par &
                       &, core &
                       &, state &
                       &, n_reco &
                       &, hptr &
                       &, hcon &
                       &)
!
        lambda = hcon(hptr(1))%lb
        !print *, mobbrmsd_state_log_sum_n_eval(n_tri, state)
        do while (n_core < n_edge .and. n_edge - n_core <= n_reco)
          !print *, 'sort_heap'
          call sort_heap(n_edge &
                      &, n_heap &
                      &, n_reco &
                      &, n_core &
                      &, hptr &
                      &, hcon &
                      &, sptr &
                      & )
!
          !print *, 'kruscal'
          call kruscal(n_target &
                    &, n_edge &
                    &, n_heap &
                    &, lambda &
                    &, hcon &
                    &, n_reco &
                    &, n_core &
                    &, par &
                    &, sptr &
                    &, core &
                    & )
          if (n_core == n_edge .or. (n_edge - n_core > n_reco)) exit
!
          !print *, 'update_bounds'
          call update_bounds(ldx &
                          &, ldw &
                          &, n_edge &
                          &, n_core &
                          &, n_heap &
                          &, n_reco &
                          &, header &
                          &, X &
                          &, wrkmem &
                          &, sptr &
                          &, hcon &
                          &, state &
                          &, remove_com &
                          &, sort_by_g &
                          &)
!
          !print *, 'update_heap'
          call update_heap(n_reco, n_heap, hcon, sptr, hptr)
        end do
      end do
!
      if (PRESENT(edges)) then
        do concurrent(k=1:n_edge)
          call cantor_pair_inverse(core(k)%p, i, j)
          edges(1, k) = i
          edges(2, k) = j
        end do
      end if
      if (PRESENT(weights)) then
        do concurrent(k=1:n_edge)
          weights(k) = core(k)%lb
        end do
      end if
      if (PRESENT(log_n_eval)) then
        log_n_eval = mobbrmsd_state_log_sum_n_eval(n_tri, state)
      end if
    end block
!
  end subroutine mobbrmsd_min_span_tree
!
  pure subroutine reflesh_heap(n_tri &
                            &, n_target &
                            &, n_edge &
                            &, n_heap &
                            &, n_core &
                            &, lambda &
                            &, par &
                            &, core &
                            &, state &
                            &, n_reco &
                            &, hptr &
                            &, hcon &
                            &)
    integer(IK), intent(in)             :: n_tri
    integer(IK), intent(in)             :: n_target
    integer(IK), intent(in)             :: n_edge
    integer(IK), intent(in)             :: n_heap
    integer(IK), intent(in)             :: n_core
    real(RK), intent(in)                :: lambda
    integer(IK), intent(in)             :: par(n_edge)
    type(heap_container), intent(in)    :: core(n_core)
    type(mobbrmsd_state), intent(in)    :: state(n_tri)
    integer(IK), intent(inout)          :: n_reco
    integer(IK), intent(inout)          :: hptr(n_heap)
    type(heap_container), intent(inout) :: hcon(n_heap)
    real(RK)                            :: lb
    integer(IK)                         :: i, n_rem
    n_rem = MIN(n_heap, n_tri - n_core)
    i = 0
    n_reco = 0
    call init_arange(n_heap, hptr)
    do while (i < n_tri .and. n_reco < n_heap)
      i = i + 1
      if (is_same(n_target, i, par)) cycle
      n_reco = n_reco + 1
      hcon(hptr(n_reco))%p = i
      hcon(hptr(n_reco))%s = MERGE(IS_FINISHED, NOT_EVALUATED, mobbrmsd_state_is_finished(state(i)))
      hcon(hptr(n_reco))%lb = mobbrmsd_state_lowerbound_as_rmsd(state(i))
      hcon(hptr(n_reco))%ub = mobbrmsd_state_upperbound_as_rmsd(state(i))
    end do
    call make_heap(n_reco, hcon, hptr)
    do while (i < n_tri)
      i = i + 1
      if (is_same(n_target, i, par)) cycle
      lb = mobbrmsd_state_lowerbound_as_rmsd(state(i))
      if (lb < hcon(hptr(1))%lb) then
        hcon(hptr(1))%p = i
        hcon(hptr(1))%s = MERGE(IS_FINISHED, NOT_EVALUATED, mobbrmsd_state_is_finished(state(i)))
        hcon(hptr(1))%lb = lb
        hcon(hptr(1))%ub = mobbrmsd_state_lowerbound_as_rmsd(state(i))
        call down_heap(n_heap, 1, hcon, hptr)
      end if
    end do
  end subroutine reflesh_heap
!
  pure subroutine sort_heap(n_edge &
                         &, n_heap &
                         &, n_reco &
                         &, n_core &
                         &, hptr &
                         &, hcon &
                         &, sptr &
                         & )
    integer(IK), intent(in)          :: n_edge
    integer(IK), intent(in)          :: n_heap
    integer(IK), intent(in)          :: n_reco
    integer(IK), intent(in)          :: n_core
    integer(IK), intent(in)          :: hptr(n_reco)
    type(heap_container), intent(in) :: hcon(n_heap)
    integer(IK), intent(inout)       :: sptr(n_reco)
    integer(IK)                      :: k
    do concurrent(k=1:n_reco)
      sptr(k) = hptr(k)
    end do
    do k = n_reco, 2, -1
      call swap(sptr(1), sptr(k))
      call down_heap(k - 1, 1, hcon, sptr)
    end do
  end subroutine sort_heap
!
  subroutine update_bounds(ldx &
                        &, ldw &
                        &, n_edge &
                        &, n_core &
                        &, n_heap &
                        &, n_reco &
                        &, header &
                        &, X &
                        &, wrkmem &
                        &, sptr &
                        &, hcon &
                        &, state &
                        &, remove_com &
                        &, sort_by_g &
                        & )
    integer(IK), intent(in)             :: ldx
    integer(IK), intent(in)             :: ldw
    integer(IK), intent(in)             :: n_edge
    integer(IK), intent(in)             :: n_core
    integer(IK), intent(in)             :: n_heap
    integer(IK), intent(in)             :: n_reco
    type(mobbrmsd), intent(in)          :: header
    real(RK), intent(in)                :: X(*)
    real(RK), intent(inout)             :: wrkmem(ldw, n_heap)
    integer(IK), intent(in)             :: sptr(n_reco)
    type(heap_container), intent(inout) :: hcon(n_heap)
    type(mobbrmsd_state), intent(inout) :: state(*)
    logical, intent(in), optional       :: remove_com, sort_by_g
    real(RK)                            :: cutoff
    integer(IK)                         :: k, l, n_eval
    !n_eval = MIN(2 * n_edge, n_reco)
    n_eval = MIN(n_edge - n_core, n_reco)
    cutoff = hcon(sptr(n_edge - n_core))%ub * 1.00001_RK
    l = 0
    !$omp parallel private(k)
    do
      !$omp critical
      l = l + 1
      k = l
      !$omp end critical
      if (k > n_eval) exit
      associate (p => hcon(sptr(k))%p&
              &, s => hcon(sptr(k))%s&
              &, lb => hcon(sptr(k))%lb&
              &, ub => hcon(sptr(k))%ub&
              &, st => state(hcon(sptr(k))%p)&
              &, h => sptr(k)&
              & )
        if (s == IS_FINISHED) cycle
        if (s == NOT_EVALUATED) then
          block
            integer(IK) :: i, j, xpnt, ypnt
            call cantor_pair_inverse(p, i, j)
            xpnt = (j - 1) * ldx + 1
            ypnt = (i - 1) * ldx + 1
            call mobbrmsd_run(header &
                           &, st &
                           &, X(xpnt) &
                           &, X(ypnt) &
                           &, wrkmem(1, h) &
                           &, remove_com=remove_com &
                           &, sort_by_g=sort_by_g &
                           & )
          end block
        elseif (s == NOT_FINISHED) then
          call mobbrmsd_restart(header &
                             &, st &
                             &, wrkmem(1, h) &
                             & )
        end if
        lb = mobbrmsd_state_lowerbound_as_rmsd(st)
        ub = mobbrmsd_state_lowerbound_as_rmsd(st)
        s = MERGE(IS_FINISHED, NOT_FINISHED, mobbrmsd_state_is_finished(st))
      end associate
    end do
    !$omp end parallel
  end subroutine update_bounds
!
  pure subroutine kruscal(n_target &
                       &, n_edge &
                       &, n_heap &
                       &, lambda &
                       &, hcon &
                       &, n_reco &
                       &, n_core &
                       &, par &
                       &, sptr &
                       &, core &
                       &)
    integer(IK), intent(in)             :: n_target
    integer(IK), intent(in)             :: n_edge
    integer(IK), intent(in)             :: n_heap
    real(RK), intent(in)                :: lambda
    type(heap_container), intent(in)    :: hcon(n_heap)
    integer(IK), intent(inout)          :: n_reco
    integer(IK), intent(inout)          :: n_core
    integer(IK), intent(inout)          :: par(n_target)
    integer(IK), intent(inout)          :: sptr(n_heap)
    type(heap_container), intent(inout) :: core(n_edge)
    integer(IK)                         :: i, n_pack
    logical                             :: same
    n_pack = n_reco
    n_reco = 0
    i = 0
    do while (i < n_pack)
      if (hcon(sptr(i + 1))%s /= IS_FINISHED) exit
      i = i + 1
      associate (c => hcon(sptr(i)))
        if (c%lb >= lambda) return
        call unite(n_target, c%p, par, same)
        if (.not. same) then
          n_core = n_core + 1
          core(n_core) = c
        end if
      end associate
      if (n_core == n_edge) return
    end do
    do while (i < n_pack)
      i = i + 1
      associate (c => hcon(sptr(i)))
        if (c%lb >= lambda) return
        if (is_same(n_target, c%p, par)) cycle
        n_reco = n_reco + 1
        sptr(n_reco) = sptr(i)
      end associate
    end do
  end subroutine kruscal
!
  pure subroutine update_heap(n_reco, n_heap, hcon, sptr, hptr)
    integer(IK), intent(in)          :: n_reco
    integer(IK), intent(in)          :: n_heap
    type(heap_container), intent(in) :: hcon(n_heap)
    integer(IK), intent(in)          :: sptr(n_reco)
    integer(IK), intent(inout)       :: hptr(n_reco)
    integer(IK)                      :: i, j
    j = n_reco
    do i = 1, n_reco
      hptr(j) = sptr(i)
      call down_heap(n_reco, j, hcon, hptr)
      j = j - 1
    end do
  end subroutine update_heap
!
  !| exact minimum spanning tree using 2-pass SO3 B&B
  subroutine mobbrmsd_so3_min_span_tree(n_target &
                                     &, so3hdr &
                                     &, X &
                                     &, edges &
                                     &, weights &
                                     &, log_n_eval &
                                     &, n_eval_per_pair &
                                     &)
    integer(IK), intent(in)              :: n_target
    type(so3_bb), intent(in)             :: so3hdr
    real(RK), intent(in)                 :: X(*)
    integer(IK), intent(out), optional   :: edges(2, n_target - 1)
    real(RK), intent(out), optional      :: weights(n_target - 1)
    real(RK), intent(out), optional      :: log_n_eval
    integer(IK), intent(out), optional   :: n_eval_per_pair(n_target * (n_target - 1) / 2)
    integer(IK)                          :: n_tri, n_edge, ldw, nth, k, n_core
    integer(IK)                          :: par(n_target)
    type(heap_container)                 :: core(n_target - 1)
    type(mobbrmsd_state), allocatable    :: state(:)
    real(RK), allocatable                :: W(:)
    integer(IK), allocatable             :: sptr(:)
    type(heap_container), allocatable    :: hcon(:)
    real(RK)                             :: ub_lambda
    logical                              :: same
    integer(IK)                          :: i, j
!
    if (n_target < 2) return
    if (.not. PRESENT(edges) .and. .not. PRESENT(weights) .and. .not. PRESENT(log_n_eval)) return
!
    n_edge = n_target - 1
    n_tri  = n_target * (n_target - 1) / 2
    ldw    = so3_bb_memsize(so3hdr%q)
!
    nth = 1_IK
    !$omp parallel
    if (omp_get_thread_num() == 0) nth = omp_get_num_threads()
    !$omp end parallel
!
    allocate (state(n_tri))
    allocate (W(ldw * nth))
    allocate (sptr(n_tri))
    allocate (hcon(n_tri))
!
    ! Greedy pass: get approximate UB for all pairs
    call mobbrmsd_so3_batch_tri_run(n_target, so3hdr, state, X, W, greedy=.true.)
!
    ! Build hcon with greedy RMSD as lb
    do k = 1, n_tri
      hcon(k)%p  = k
      hcon(k)%lb = mobbrmsd_state_upperbound_as_rmsd(state(k))
      hcon(k)%ub = hcon(k)%lb
      hcon(k)%s  = IS_FINISHED
    end do
!
    ! Sort ascending by lb (make MAX-heap then heap-sort)
    call init_arange(n_tri, sptr)
    call make_heap(n_tri, hcon, sptr)
    do k = n_tri, 2, -1
      call swap(sptr(1), sptr(k))
      call down_heap(k - 1, 1, hcon, sptr)
    end do
!
    ! Greedy Kruskal: find ub_lambda (max greedy RMSD in greedy MST)
    call init_arange(n_target, par)
    ub_lambda = ZERO
    do k = 1, n_tri
      same = .false.
      call unite(n_target, hcon(sptr(k))%p, par, same)
      if (.not. same) ub_lambda = MAX(ub_lambda, hcon(sptr(k))%lb)
    end do
!
    ! Exact pass: pairs with proven RMSD > ub_lambda are pruned
    call mobbrmsd_so3_batch_tri_run(n_target, so3hdr, state, X, W, cutoff=ub_lambda)
!
    ! Rebuild hcon with exact RMSD as lb
    do k = 1, n_tri
      hcon(k)%lb = mobbrmsd_state_upperbound_as_rmsd(state(k))
      hcon(k)%ub = hcon(k)%lb
    end do
!
    ! Re-sort ascending by lb (exact RMSD)
    call init_arange(n_tri, sptr)
    call make_heap(n_tri, hcon, sptr)
    do k = n_tri, 2, -1
      call swap(sptr(1), sptr(k))
      call down_heap(k - 1, 1, hcon, sptr)
    end do
!
    ! Final Kruskal: build exact MST
    call init_arange(n_target, par)
    n_core = 0
    do k = 1, n_tri
      if (n_core == n_edge) exit
      same = .false.
      call unite(n_target, hcon(sptr(k))%p, par, same)
      if (.not. same) then
        n_core = n_core + 1
        core(n_core)%p  = hcon(sptr(k))%p
        core(n_core)%lb = hcon(sptr(k))%lb
      end if
    end do
!
    if (PRESENT(edges)) then
      do concurrent(k=1:n_edge)
        call cantor_pair_inverse(core(k)%p, i, j)
        edges(1, k) = i
        edges(2, k) = j
      end do
    end if
    if (PRESENT(weights)) then
      do concurrent(k=1:n_edge)
        weights(k) = core(k)%lb
      end do
    end if
    if (PRESENT(log_n_eval)) then
      log_n_eval = LOG(real(n_tri, RK))
    end if
    if (PRESENT(n_eval_per_pair)) then
      do concurrent(k=1:n_tri)
        n_eval_per_pair(k) = mobbrmsd_state_n_eval(state(k))
      end do
    end if
!
    deallocate (state, W, sptr, hcon)
!
  end subroutine mobbrmsd_so3_min_span_tree
!
  !| exact minimum spanning tree using incremental SO3 B&B (Kruskal variant).
  !
  !  Phase A: sequential exact B&B for pairs in greedy-ascending order until
  !  a spanning tree is found, tightening ub_lambda from the greedy estimate.
  !  Phase B: OMP-parallel exact B&B for the remaining pairs using the tighter
  !  ub_lambda.  Final Kruskal on all exact RMSDs gives the correct MST.
  subroutine mobbrmsd_so3_kruskal_mst(n_target &
                                   &, so3hdr &
                                   &, X &
                                   &, edges &
                                   &, weights &
                                   &, log_n_eval &
                                   &, n_eval_per_pair &
                                   &, n_piv &
                                   &)
    integer(IK), intent(in)              :: n_target
    type(so3_bb), intent(in)             :: so3hdr
    real(RK), intent(in)                 :: X(*)
    integer(IK), intent(out), optional   :: edges(2, n_target - 1)
    real(RK), intent(out), optional      :: weights(n_target - 1)
    real(RK), intent(out), optional      :: log_n_eval
    integer(IK), intent(out), optional   :: n_eval_per_pair(n_target * (n_target - 1) / 2)
    integer(IK), intent(in), optional    :: n_piv
    integer(IK)                          :: n_tri, n_edge, ldw, lds, nth, natm, ldx
    integer(IK)                          :: k, j, n_core, n_core_tmp, k_phase_a, k_piv
    integer(IK)                          :: par(n_target), par_tmp(n_target)
    type(heap_container)                 :: core(n_target - 1)
    type(heap_container)                 :: core_tmp(n_target - 1)
    type(mobbrmsd_state), allocatable    :: state(:)
    real(RK), allocatable                :: W(:)
    integer(IK), allocatable             :: Swrk(:)
    real(RK), allocatable                :: d_piv(:,:)
    integer(IK), allocatable             :: sptr(:), sptr2(:)
    type(heap_container), allocatable    :: hcon(:)
    real(RK)                             :: ub_lambda, ub_lambda_new, LB_piv
    logical                              :: same
    integer(IK)                          :: iv, jv, xpnt, ypnt, wpnt, spnt
    real(RK)                             :: g_local, ub_local, exact_rmsd
    integer(IK)                          :: l_next
!
    if (n_target < 2) return
    if (.not. PRESENT(edges) .and. .not. PRESENT(weights) .and. .not. PRESENT(log_n_eval)) return
!
    n_edge = n_target - 1
    n_tri  = n_target * (n_target - 1) / 2
    ldw    = so3_bb_memsize(so3hdr%q)
    lds    = so3_bb_statsize(so3hdr%q)
    natm   = so3_bb_total_natm(so3hdr%q)
    ldx    = D * natm
!
    nth = 1_IK
    !$omp parallel
    if (omp_get_thread_num() == 0) nth = omp_get_num_threads()
    !$omp end parallel
!
    allocate (state(n_tri))
    allocate (W(ldw * nth))
    allocate (Swrk(lds * nth))
    allocate (sptr(n_tri))
    allocate (sptr2(n_tri))
    allocate (hcon(n_tri))
!
    k_piv = 0_IK
    if (PRESENT(n_piv)) k_piv = MAX(0_IK, MIN(n_piv, n_target))
    allocate (d_piv(n_target, MAX(1_IK, k_piv)))
    if (k_piv > 0) call compute_pivot_dists(n_target, k_piv, so3hdr, X, ldx, natm, ldw, lds, d_piv)
!
    ! === Pass 1: greedy run for all pairs ===
    call mobbrmsd_so3_batch_tri_run(n_target, so3hdr, state, X, W, greedy=.true.)
!
    do k = 1, n_tri
      hcon(k)%p  = k
      hcon(k)%lb = mobbrmsd_state_upperbound_as_rmsd(state(k))
      hcon(k)%ub = hcon(k)%lb
      hcon(k)%s  = NOT_FINISHED
    end do
!
    ! Sort ascending by greedy RMSD (make MAX-heap then heap-sort)
    call init_arange(n_tri, sptr)
    call make_heap(n_tri, hcon, sptr)
    do k = n_tri, 2, -1
      call swap(sptr(1), sptr(k))
      call down_heap(k - 1, 1, hcon, sptr)
    end do
!
    ! Greedy Kruskal to find initial ub_lambda
    call init_arange(n_target, par)
    ub_lambda = ZERO
    n_core = 0
    do k = 1, n_tri
      if (n_core == n_edge) exit
      same = .false.
      call unite(n_target, hcon(sptr(k))%p, par, same)
      if (.not. same) then
        n_core = n_core + 1
        ub_lambda = MAX(ub_lambda, hcon(sptr(k))%lb)
      end if
    end do
!
    ! === Phase A: sequential exact B&B in greedy-ascending order ===
    ! Process until a spanning tree is found, then update ub_lambda.
    call init_arange(n_target, par_tmp)
    n_core_tmp = 0
    k_phase_a = 0
    do k = 1, n_tri
      call cantor_pair_inverse(hcon(sptr(k))%p, iv, jv)
      xpnt = (jv - 1_IK) * ldx + 1_IK
      ypnt = (iv - 1_IK) * ldx + 1_IK
      ! Pivot LB check (MST layer, outside B&B)
      if (k_piv > 0) then
        LB_piv = pivot_lb(k_piv, d_piv(iv,:), d_piv(jv,:))
        if (LB_piv >= ub_lambda) then
          hcon(sptr(k))%lb = LB_piv
          hcon(sptr(k))%ub = LB_piv
          hcon(sptr(k))%s  = IS_FINISHED
          if (PRESENT(n_eval_per_pair)) n_eval_per_pair(hcon(sptr(k))%p) = 0_IK
          k_phase_a = k
          cycle
        end if
      end if
      call so3_bb_setup(so3hdr%q, W(1), Swrk(1), X(xpnt), X(ypnt))
      g_local = so3_bb_gtotal(so3hdr%q, W(1))
      ! Phase A runs without cutoff to guarantee exact distances.
      ! Using ub_lambda (greedy) as cutoff here would cause non-exact results
      ! when true RMSD is slightly above the greedy bound, corrupting the MST.
      call so3_bb_run_iso(so3hdr%q, W(1), Swrk(1), X(xpnt), X(ypnt))
      ub_local = so3_bb_upperbound(so3hdr%q, W(1))
      exact_rmsd = SQRT(MAX(ZERO, (g_local + 2.0_RK * ub_local) / real(natm, RK)))
      hcon(sptr(k))%lb = exact_rmsd
      hcon(sptr(k))%ub = exact_rmsd
      hcon(sptr(k))%s  = IS_FINISHED
      if (PRESENT(n_eval_per_pair)) n_eval_per_pair(hcon(sptr(k))%p) = so3_bb_n_nodes(so3hdr%q, Swrk(1))
      k_phase_a = k
      if (n_core_tmp < n_edge) then
        same = .false.
        call unite(n_target, hcon(sptr(k))%p, par_tmp, same)
        if (.not. same) then
          n_core_tmp = n_core_tmp + 1
          core_tmp(n_core_tmp) = hcon(sptr(k))
          if (n_core_tmp == n_edge) then
            ub_lambda_new = ZERO
            do j = 1, n_core_tmp
              ub_lambda_new = MAX(ub_lambda_new, core_tmp(j)%lb)
            end do
            if (ub_lambda_new < ub_lambda) ub_lambda = ub_lambda_new
            exit
          end if
        end if
      end if
    end do
!
    ! === Phase B: OMP-parallel exact B&B for remaining pairs ===
    l_next = k_phase_a
    !$omp parallel private(k, iv, jv, xpnt, ypnt, wpnt, spnt, g_local, ub_local, exact_rmsd, LB_piv)
    do
      !$omp critical
      l_next = l_next + 1
      k = l_next
      !$omp end critical
      if (k > n_tri) exit
      call cantor_pair_inverse(hcon(sptr(k))%p, iv, jv)
      xpnt = (jv - 1_IK) * ldx + 1_IK
      ypnt = (iv - 1_IK) * ldx + 1_IK
      ! Pivot LB check (MST layer, outside B&B)
      if (k_piv > 0) then
        LB_piv = pivot_lb(k_piv, d_piv(iv,:), d_piv(jv,:))
        if (LB_piv >= ub_lambda) then
          !$omp critical
          hcon(sptr(k))%lb = LB_piv
          hcon(sptr(k))%ub = LB_piv
          hcon(sptr(k))%s  = IS_FINISHED
          if (PRESENT(n_eval_per_pair)) n_eval_per_pair(hcon(sptr(k))%p) = 0_IK
          !$omp end critical
          cycle
        end if
      end if
      wpnt = ldw * omp_get_thread_num() + 1_IK
      spnt = lds * omp_get_thread_num() + 1_IK
      call so3_bb_setup(so3hdr%q, W(wpnt), Swrk(spnt), X(xpnt), X(ypnt))
      g_local = so3_bb_gtotal(so3hdr%q, W(wpnt))
      call so3_bb_run_iso(so3hdr%q, W(wpnt), Swrk(spnt), X(xpnt), X(ypnt), cutoff=ub_lambda)
      ub_local = so3_bb_upperbound(so3hdr%q, W(wpnt))
      exact_rmsd = SQRT(MAX(ZERO, (g_local + 2.0_RK * ub_local) / real(natm, RK)))
      hcon(sptr(k))%lb = exact_rmsd
      hcon(sptr(k))%ub = exact_rmsd
      hcon(sptr(k))%s  = IS_FINISHED
      if (PRESENT(n_eval_per_pair)) n_eval_per_pair(hcon(sptr(k))%p) = so3_bb_n_nodes(so3hdr%q, Swrk(spnt))
    end do
    !$omp end parallel
!
    ! === Final Kruskal: sort by exact RMSD and find optimal MST ===
    call init_arange(n_tri, sptr2)
    call make_heap(n_tri, hcon, sptr2)
    do k = n_tri, 2, -1
      call swap(sptr2(1), sptr2(k))
      call down_heap(k - 1, 1, hcon, sptr2)
    end do
    call init_arange(n_target, par)
    n_core = 0
    do k = 1, n_tri
      if (n_core == n_edge) exit
      same = .false.
      call unite(n_target, hcon(sptr2(k))%p, par, same)
      if (.not. same) then
        n_core = n_core + 1
        core(n_core) = hcon(sptr2(k))
      end if
    end do
!
    if (PRESENT(edges)) then
      do concurrent(k=1:n_edge)
        call cantor_pair_inverse(core(k)%p, iv, jv)
        edges(1, k) = iv
        edges(2, k) = jv
      end do
    end if
    if (PRESENT(weights)) then
      do concurrent(k=1:n_edge)
        weights(k) = core(k)%lb
      end do
    end if
    if (PRESENT(log_n_eval)) then
      log_n_eval = LOG(real(n_tri, RK))
    end if
!
    deallocate (d_piv, state, W, Swrk, sptr, sptr2, hcon)
!
  end subroutine mobbrmsd_so3_kruskal_mst
!
  !| exact minimum spanning tree using sequential Prim B&B.
  !
  !  Incrementally grows the tree vertex by vertex.  At each step k, the
  !  non-tree vertex with minimum key[v] (best RMSD from v to any tree vertex)
  !  is added.  B&B for each new pair (u,v) uses key[v] as cutoff; the cutoff
  !  tightens as more vertices join and their distances are refined.
  !
  !  Total B&B calls: n*(n-1)/2 (same as Kruskal), but cutoffs evolve
  !  differently: Prim uses per-vertex cutoffs; Kruskal uses a global cutoff.
  !
  !  Optional n_piv enables pivot triangle-inequality pruning (see Borůvka).
  subroutine mobbrmsd_so3_prim_mst(n_target &
                                 &, so3hdr &
                                 &, X &
                                 &, edges &
                                 &, weights &
                                 &, log_n_eval &
                                 &, n_eval_per_pair &
                                 &, n_piv &
                                 &, use_dyn_piv &
                                 &, use_vpt &
                                 &, use_fps &
                                 &)
    integer(IK), intent(in)              :: n_target
    type(so3_bb), intent(in)             :: so3hdr
    real(RK), intent(in)                 :: X(*)
    integer(IK), intent(out), optional   :: edges(2, n_target - 1)
    real(RK), intent(out), optional      :: weights(n_target - 1)
    real(RK), intent(out), optional      :: log_n_eval
    integer(IK), intent(out), optional   :: n_eval_per_pair(n_target * (n_target - 1) / 2)
    integer(IK), intent(in), optional    :: n_piv
    logical, intent(in), optional        :: use_dyn_piv
    !! When .true., all confirmed exact RMSDs are stored and used as adaptive
    !! triangle-inequality pivots for subsequent pair evaluations (dynamic pivot).
    logical, intent(in), optional        :: use_vpt
    !! When .true. and k_piv >= 1, applies a 1-level VP-tree group-skip:
    !! non-tree vertices are split at the median d(v,vp1) where vp1 = structure 1.
    !! Entire near/far groups are skipped when the triangle inequality guarantees
    !! RMSD(u,v) >= key(v) for every member.
    logical, intent(in), optional        :: use_fps
    !! When .true., selects k_piv pivots by greedy farthest-point sampling (FPS)
    !! instead of using the first k_piv structures.  FPS maximises pivot spread,
    !! giving tighter triangle-inequality lower bounds.
    integer(IK)                          :: n_tri, n_edge, ldw, lds, natm, ldx
    integer(IK)                          :: step, u, v, n_mst, k_piv
    integer(IK)                          :: par_vtx(n_target)
    real(RK)                             :: key(n_target)
    logical                              :: in_tree(n_target)
    type(heap_container)                 :: core(n_target - 1)
    real(RK), allocatable                :: W(:)
    integer(IK), allocatable             :: Swrk(:)
    real(RK), allocatable                :: d_piv(:,:)
    integer(IK)                          :: iv, jv, xpnt, ypnt, pij
    real(RK)                             :: g_local, ub_local, rmsd_uv, LB_piv
    ! --- dynamic pivot ---
    logical                              :: do_dyn
    real(RK), allocatable                :: d_dyn(:,:)
    ! --- VP-tree group-skip ---
    logical                              :: do_vpt
    real(RK)                             :: mu_vpt, d_u1
    real(RK)                             :: mk_near, mk_far
    real(RK), allocatable                :: d1v(:)
    ! --- farthest-point sampling ---
    logical                              :: do_fps
!
    if (n_target < 2) return
    if (.not. PRESENT(edges) .and. .not. PRESENT(weights) .and. &
       & .not. PRESENT(log_n_eval) .and. .not. PRESENT(n_eval_per_pair)) return
!
    n_edge = n_target - 1
    n_tri  = n_target * (n_target - 1) / 2
    ldw    = so3_bb_memsize(so3hdr%q)
    lds    = so3_bb_statsize(so3hdr%q)
    natm   = so3_bb_total_natm(so3hdr%q)
    ldx    = D * natm
!
    allocate (W(ldw))
    allocate (Swrk(lds))
!
    k_piv = 0_IK
    if (PRESENT(n_piv)) k_piv = MAX(0_IK, MIN(n_piv, n_target))
    do_fps = .false.
    if (PRESENT(use_fps)) do_fps = use_fps
    allocate (d_piv(n_target, MAX(1_IK, k_piv)))
    if (k_piv > 0) then
      if (do_fps) then
        call compute_pivot_dists_fps(n_target, k_piv, so3hdr, X, ldx, natm, ldw, lds, d_piv)
      else
        call compute_pivot_dists(n_target, k_piv, so3hdr, X, ldx, natm, ldw, lds, d_piv)
      end if
    end if
!
    ! --- dynamic pivot setup ---
    do_dyn = .false.
    if (PRESENT(use_dyn_piv)) do_dyn = use_dyn_piv
    if (do_dyn) then
      allocate (d_dyn(n_target, n_target))
      d_dyn = -ONE
      if (k_piv > 0 .and. .not. do_fps) then
        ! Seed d_dyn from pre-computed pivot distances (confirmed by B&B).
        ! Only valid when fixed pivots (structures 1..k_piv) are used; with FPS
        ! the column index does not correspond to a structure index.
        block
          integer(IK) :: vv, pp
          do pp = 1, k_piv
            d_dyn(pp, pp) = ZERO
            do vv = 1, n_target
              d_dyn(vv, pp) = d_piv(vv, pp)
              d_dyn(pp, vv) = d_piv(vv, pp)
            end do
          end do
        end block
      end if
    end if
!
    ! --- VP-tree 1-level group-skip setup (requires k_piv >= 1) ---
    do_vpt = .false.
    if (PRESENT(use_vpt)) do_vpt = use_vpt .and. (k_piv >= 1_IK)
    allocate (d1v(n_target))
    if (do_vpt) then
      ! Use structure 1 as vantage point; d_piv(:,1) = exact d(v, structure_1)
      d1v = d_piv(:, 1)
      mu_vpt = prim_median(n_target, d1v)
    else
      d1v = ZERO
      mu_vpt = ZERO
    end if
!
    if (PRESENT(n_eval_per_pair)) n_eval_per_pair = 0_IK
!
    key     = RHUGE
    key(1)  = ZERO
    par_vtx = 0_IK
    in_tree = .false.
    n_mst   = 0
!
    do step = 1, n_target
      ! Find non-tree vertex with minimum key
      u = 0_IK
      do v = 1, n_target
        if (in_tree(v)) cycle
        if (u == 0_IK) then
          u = v
        else if (key(v) < key(u)) then
          u = v
        end if
      end do
      in_tree(u) = .true.
!
      ! Record MST edge
      if (par_vtx(u) /= 0_IK) then
        n_mst = n_mst + 1
        iv = MIN(par_vtx(u), u); jv = MAX(par_vtx(u), u)
        core(n_mst)%p  = (jv - 2_IK) * (jv - 1_IK) / 2_IK + iv
        core(n_mst)%lb = key(u)
      end if
!
      ! VP-tree: compute group-skip conditions for this outer step
      if (do_vpt) then
        d_u1    = d1v(u)
        mk_near = RHUGE
        mk_far  = RHUGE
        do v = 1, n_target
          if (in_tree(v)) cycle
          if (d1v(v) <= mu_vpt) then
            if (key(v) < mk_near) mk_near = key(v)
          else
            if (key(v) < mk_far) mk_far = key(v)
          end if
        end do
      end if
!
      ! Update key[v] for all non-tree vertices
      do v = 1, n_target
        if (in_tree(v)) cycle
        iv   = MIN(u, v); jv = MAX(u, v)
!
        ! VP-tree group-skip: triangle inequality over vantage point 1
        if (do_vpt) then
          if (d1v(v) <= mu_vpt) then
            ! Near group: d(u,v) >= |d(u,1) - d(1,v)| >= d_u1 - mu_vpt when d_u1 > mu_vpt
            if (d_u1 > mu_vpt .and. d_u1 - mu_vpt >= mk_near) cycle
          else
            ! Far group: d(u,v) >= d(1,v) - d(u,1) > mu_vpt - d_u1 when d_u1 < mu_vpt
            if (d_u1 < mu_vpt .and. mu_vpt - d_u1 >= mk_far) cycle
          end if
        end if
!
        xpnt = (jv - 1_IK) * ldx + 1_IK
        ypnt = (iv - 1_IK) * ldx + 1_IK
        ! Fixed-pivot LB check
        if (k_piv > 0) then
          LB_piv = pivot_lb(k_piv, d_piv(iv,:), d_piv(jv,:))
          if (LB_piv >= key(v)) cycle
        end if
        ! Dynamic pivot LB check (confirmed RMSDs as additional pivots)
        if (do_dyn) then
          if (dyn_piv_lb(n_target, d_dyn, iv, jv, key(v)) >= key(v)) cycle
        end if
        call so3_bb_setup(so3hdr%q, W(1), Swrk(1), X(xpnt), X(ypnt))
        g_local  = so3_bb_gtotal(so3hdr%q, W(1))
        call so3_bb_run_iso(so3hdr%q, W(1), Swrk(1), X(xpnt), X(ypnt), cutoff=key(v))
        ub_local = so3_bb_upperbound(so3hdr%q, W(1))
        rmsd_uv  = SQRT(MAX(ZERO, (g_local + 2.0_RK * ub_local) / real(natm, RK)))
        if (PRESENT(n_eval_per_pair)) then
          pij = (jv - 2_IK) * (jv - 1_IK) / 2_IK + iv
          n_eval_per_pair(pij) = n_eval_per_pair(pij) + so3_bb_n_nodes(so3hdr%q, Swrk(1))
        end if
        if (rmsd_uv < key(v)) then
          key(v)     = rmsd_uv
          par_vtx(v) = u
          ! Store confirmed exact RMSD for future dynamic-pivot LB checks
          if (do_dyn) then
            d_dyn(iv, jv) = rmsd_uv
            d_dyn(jv, iv) = rmsd_uv
          end if
        end if
      end do
    end do
!
    if (PRESENT(edges)) then
      do concurrent(step=1:n_edge)
        call cantor_pair_inverse(core(step)%p, iv, jv)
        edges(1, step) = iv
        edges(2, step) = jv
      end do
    end if
    if (PRESENT(weights)) then
      do concurrent(step=1:n_edge)
        weights(step) = core(step)%lb
      end do
    end if
    if (PRESENT(log_n_eval)) then
      log_n_eval = LOG(real(n_tri, RK))
    end if
!
    if (do_dyn) deallocate (d_dyn)
    deallocate (d1v, d_piv, W, Swrk)
!
  end subroutine mobbrmsd_so3_prim_mst
!
  !| exact minimum spanning tree using Borůvka B&B.
  !
  !  Each iteration finds the cheapest outgoing edge for every component
  !  simultaneously, using per-component B&B cutoffs.  Runs O(log n) rounds;
  !  within each round all n*(n-1)/2 cross-component pairs are evaluated
  !  sequentially with cutoff = min(cheapest_w[comp(u)], cheapest_w[comp(v)]).
  !  As cheapest_w values tighten during the scan, later evaluations in a round
  !  benefit from tighter cutoffs than a fixed global cutoff.
  !
  !  Optional n_piv > 0 enables pivot triangle-inequality pruning: exact
  !  distances to the first n_piv structures are precomputed once, then for
  !  each pair (i,j) the lower bound max_p|d(i,p)-d(j,p)| is checked before
  !  calling B&B.  This check lives entirely in the MST layer.
  !
  !  n_eval_per_pair accumulates across all rounds (same pair may be evaluated
  !  in multiple rounds if its component has not yet merged).
  subroutine mobbrmsd_so3_boruvka_mst(n_target &
                                   &, so3hdr &
                                   &, X &
                                   &, edges &
                                   &, weights &
                                   &, log_n_eval &
                                   &, n_eval_per_pair &
                                   &, n_piv &
                                   &)
    integer(IK), intent(in)              :: n_target
    type(so3_bb), intent(in)             :: so3hdr
    real(RK), intent(in)                 :: X(*)
    integer(IK), intent(out), optional   :: edges(2, n_target - 1)
    real(RK), intent(out), optional      :: weights(n_target - 1)
    real(RK), intent(out), optional      :: log_n_eval
    integer(IK), intent(out), optional   :: n_eval_per_pair(n_target * (n_target - 1) / 2)
    integer(IK), intent(in), optional    :: n_piv
    !! number of pivot structures for triangle-inequality LB pruning (default 0)
    integer(IK)                          :: n_tri, n_edge, ldw, lds, natm, ldx
    integer(IK)                          :: par(n_target), par_round(n_target)
    integer(IK)                          :: cheapest_p(n_target)
    real(RK)                             :: cheapest_w(n_target)
    type(heap_container)                 :: core(n_target - 1)
    real(RK), allocatable                :: W(:)
    integer(IK), allocatable             :: Swrk(:)
    real(RK), allocatable                :: d_piv(:,:)
    integer(IK)                          :: i, j, k, n_mst, k_piv
    integer(IK)                          :: ri, rj, r_k, li, lj, l_k
    integer(IK)                          :: iv, jv, xpnt, ypnt, pij
    real(RK)                             :: g_local, ub_bor, rmsd_ij, cutoff_ij, LB_piv
    logical                              :: same_round
!
    if (n_target < 2) return
    if (.not. PRESENT(edges) .and. .not. PRESENT(weights) .and. &
       & .not. PRESENT(log_n_eval) .and. .not. PRESENT(n_eval_per_pair)) return
!
    n_edge = n_target - 1
    n_tri  = n_target * (n_target - 1) / 2
    ldw    = so3_bb_memsize(so3hdr%q)
    lds    = so3_bb_statsize(so3hdr%q)
    natm   = so3_bb_total_natm(so3hdr%q)
    ldx    = D * natm
!
    allocate (W(ldw))
    allocate (Swrk(lds))
!
    k_piv = 0_IK
    if (PRESENT(n_piv)) k_piv = MAX(0_IK, MIN(n_piv, n_target))
    allocate (d_piv(n_target, MAX(1_IK, k_piv)))
    if (k_piv > 0) call compute_pivot_dists(n_target, k_piv, so3hdr, X, ldx, natm, ldw, lds, d_piv)
!
    if (PRESENT(n_eval_per_pair)) n_eval_per_pair = 0_IK
!
    call init_arange(n_target, par)
    n_mst = 0
!
    ! Borůvka rounds: each round halves the number of components
    do while (n_mst < n_edge)
      cheapest_w = RHUGE
      cheapest_p = -1_IK
!
      ! --- Find cheapest outgoing edge per component ---
      do i = 1_IK, n_target - 1_IK
        call findroot(n_target, i, par, ri, li)
        do j = i + 1_IK, n_target
          call findroot(n_target, j, par, rj, lj)
          if (ri == rj) cycle  ! same component: skip
!
          iv   = MIN(i, j); jv = MAX(i, j)
          pij  = (jv - 2_IK) * (jv - 1_IK) / 2_IK + iv
          xpnt = (jv - 1_IK) * ldx + 1_IK
          ypnt = (iv - 1_IK) * ldx + 1_IK
!
          ! Cutoff = current best for the WORSE component.
          ! MIN would be incorrect: B&B with cutoff=MIN terminates without finding the
          ! exact distance for the component that hasn't seen a good edge yet, allowing
          ! the returned (non-exact) UB to corrupt cheapest_w for the worse component.
          ! MAX ensures B&B runs to exact distance when d(i,j) < MAX, so both components
          ! are updated correctly.
          cutoff_ij = MAX(cheapest_w(ri), cheapest_w(rj))
!
          ! Pivot triangle-inequality lower bound (MST layer, outside B&B)
          if (k_piv > 0) then
            LB_piv = pivot_lb(k_piv, d_piv(i,:), d_piv(j,:))
            if (LB_piv >= cutoff_ij) cycle
          end if
!
          call so3_bb_setup(so3hdr%q, W(1), Swrk(1), X(xpnt), X(ypnt))
          g_local  = so3_bb_gtotal(so3hdr%q, W(1))
          call so3_bb_run_iso(so3hdr%q, W(1), Swrk(1), X(xpnt), X(ypnt), cutoff=cutoff_ij)
          ub_bor   = so3_bb_upperbound(so3hdr%q, W(1))
          rmsd_ij  = SQRT(MAX(ZERO, (g_local + 2.0_RK * ub_bor) / real(natm, RK)))
!
          if (PRESENT(n_eval_per_pair)) &
           & n_eval_per_pair(pij) = n_eval_per_pair(pij) + so3_bb_n_nodes(so3hdr%q, Swrk(1))
!
          if (rmsd_ij < cheapest_w(ri)) then
            cheapest_w(ri) = rmsd_ij; cheapest_p(ri) = pij
          end if
          if (rmsd_ij < cheapest_w(rj)) then
            cheapest_w(rj) = rmsd_ij; cheapest_p(rj) = pij
          end if
        end do
      end do
!
      ! --- Add cheapest edges (deduplication via per-round union-find) ---
      par_round = par
      do k = 1_IK, n_target
        call findroot(n_target, k, par, r_k, l_k)
        if (r_k /= k) cycle          ! not a root in original par
        if (cheapest_p(k) == -1_IK) cycle   ! isolated (shouldn't occur for connected graphs)
!
        same_round = .false.
        call unite(n_target, cheapest_p(k), par_round, same_round)
        if (same_round) cycle        ! edge already added this round
!
        n_mst = n_mst + 1
        core(n_mst)%p  = cheapest_p(k)
        core(n_mst)%lb = cheapest_w(k)
        if (n_mst == n_edge) exit
      end do
      par = par_round
    end do
!
    if (PRESENT(edges)) then
      do concurrent(k=1:n_edge)
        call cantor_pair_inverse(core(k)%p, iv, jv)
        edges(1, k) = iv
        edges(2, k) = jv
      end do
    end if
    if (PRESENT(weights)) then
      do concurrent(k=1:n_edge)
        weights(k) = core(k)%lb
      end do
    end if
    if (PRESENT(log_n_eval)) then
      log_n_eval = LOG(real(n_tri, RK))
    end if
!
    deallocate (d_piv, W, Swrk)
!
  end subroutine mobbrmsd_so3_boruvka_mst
!
!
  pure elemental subroutine swap(a, b)
    integer(IK), intent(inout) :: a, b
    integer(IK)                :: s
    s = b
    b = a
    a = s
  end subroutine swap
!
! union find
!
  pure subroutine init_arange(n, a)
    integer(IK), intent(in)    :: n
    integer(IK), intent(inout) :: a(n)
    integer(IK)                :: i
    do concurrent(i=1:n)
      a(i) = i
    end do
  end subroutine init_arange
!
  pure subroutine findroot(n, v, par, root, rank)
    integer(IK), intent(in)    :: n, v, par(n)
    integer(IK), intent(inout) :: root, rank
    root = v
    rank = 0
    do
      if (par(root) == root) exit
      root = par(root)
      rank = rank + 1
    end do
  end subroutine findroot
!
  pure subroutine reduction(n, v, root, par)
    integer(IK), intent(in)    :: n, v, root
    integer(IK), intent(inout) :: par(n)
    integer(IK)                :: p
    p = v
    do
      if (par(p) == root) exit
      p = par(p)
      par(p) = root
    end do
  end subroutine reduction
!
  pure function is_same(n, p, par)
    integer(IK), intent(in) :: n, p
    integer(IK), intent(in) :: par(n)
    logical                 :: is_same
    integer(IK)             :: v1, v2, r1, l1, r2, l2
    call cantor_pair_inverse(p, v1, v2)
    call findroot(n, v1, par, r1, l1)
    call findroot(n, v2, par, r2, l2)
    is_same = r1 == r2
  end function is_same
!
  pure subroutine unite(n, p, par, is_same)
    integer(IK), intent(in)    :: n, p
    integer(IK), intent(inout) :: par(n)
    logical, intent(inout)     :: is_same
    integer(IK)                :: v1, v2, r1, l1, r2, l2
    call cantor_pair_inverse(p, v1, v2)
    call findroot(n, v1, par, r1, l1)
    call findroot(n, v2, par, r2, l2)
    is_same = r1 == r2
    if (is_same) then
      call reduction(n, v1, r1, par)
      call reduction(n, v2, r2, par)
    else
      if (l1 > l2) then
        par(r2) = r1
        call reduction(n, v1, r1, par)
        call reduction(n, v2, r1, par)
      else
        par(r1) = r2
        call reduction(n, v2, r2, par)
        call reduction(n, v1, r2, par)
      end if
    end if
  end subroutine unite
!
! pure elemental subroutine cantor_pair(i, j, k)
!   integer(IK), intent(in)    :: i, j
!   integer(IK), intent(inout) :: k
!   if (i > j) then
!     k = (i - 2) * (i - 1) / 2 + j
!   else
!     k = (j - 2) * (j - 1) / 2 + i
!   end if
! end subroutine cantor_pair
!
  pure subroutine make_heap(n, e, h)
    integer(IK), intent(in)          :: n
    type(heap_container), intent(in) :: e(*)
    integer(IK), intent(inout)       :: h(n)
    integer(IK)                      :: i
    do i = n, 1, -1
      call down_heap(n, i, e, h)
    end do
  end subroutine make_heap
!
  pure subroutine down_heap(n, p, e, h)
    integer(IK), intent(in)          :: n, p
    type(heap_container), intent(in) :: e(*)
    integer(IK), intent(inout)       :: h(*)
    integer(IK)                      :: r, s, t
    r = p
    do while (r + r <= n)
      s = r + r
      t = s + 1
      if (t > n) then
        if (e(h(r))%lb > e(h(s))%lb) return
      else
        if (e(h(s))%lb > e(h(t))%lb) then
          if (e(h(r))%lb > e(h(s))%lb) return
        else
          if (e(h(r))%lb > e(h(t))%lb) return
          s = t
        end if
      end if
      call swap(h(r), h(s))
      r = s
    end do
  end subroutine down_heap
!
  pure elemental subroutine cantor_pair_inverse(k, i, j)
    integer(IK), intent(in)    :: k
    integer(IK), intent(inout) :: i, j
    j = (INT(SQRT(real(8 * k - 7))) - 1) / 2 + 2 ! cantor_pair_inverse
    i = k - (j - 1) * (j - 2) / 2
  end subroutine cantor_pair_inverse
!
! pivot triangle-inequality utilities
!
  !| Dynamic pivot LB with early exit.
  !  D(n,n) stores confirmed RMSDs (negative = unknown).
  !  Returns max_k |D(i,k) - D(j,k)| over known entries; exits as soon as LB >= thresh.
  pure function dyn_piv_lb(n, D, i, j, thresh) result(lb)
    integer(IK), intent(in) :: n, i, j
    real(RK), intent(in)    :: D(n, n), thresh
    real(RK)                :: lb
    integer(IK)             :: k
    real(RK)                :: dik, djk
    lb = ZERO
    do k = 1, n
      dik = D(i, k)
      if (dik < ZERO) cycle
      djk = D(j, k)
      if (djk < ZERO) cycle
      lb = MAX(lb, ABS(dik - djk))
      if (lb >= thresh) return
    end do
  end function dyn_piv_lb
!
  !| Median of an array (uses insertion sort; for small n only).
  pure function prim_median(n, a) result(med)
    integer(IK), intent(in) :: n
    real(RK), intent(in)    :: a(n)
    real(RK)                :: med
    real(RK)                :: tmp(n)
    integer(IK)             :: i, j
    real(RK)                :: t
    tmp = a
    do i = 2, n
      t = tmp(i); j = i - 1_IK
      do while (j >= 1_IK .and. tmp(j) > t)
        tmp(j + 1_IK) = tmp(j); j = j - 1_IK
      end do
      tmp(j + 1_IK) = t
    end do
    if (MOD(n, 2_IK) == 0_IK) then
      med = (tmp(n / 2_IK) + tmp(n / 2_IK + 1_IK)) * 0.5_RK
    else
      med = tmp((n + 1_IK) / 2_IK)
    end if
  end function prim_median
!
  !| Lower bound on d(i,j) via reverse triangle inequality:
  !  LB = max_p |d(i,p) - d(j,p)|.
  !  Requires exact (not approximate) pivot distances.
  pure function pivot_lb(k, dpi, dpj) result(lb)
    integer(IK), intent(in) :: k
    real(RK), intent(in)    :: dpi(k), dpj(k)
    real(RK)                :: lb
    integer(IK)             :: p
    lb = ZERO
    do p = 1, k
      lb = MAX(lb, ABS(dpi(p) - dpj(p)))
    end do
  end function pivot_lb
!
  !| Precompute exact RMSD from every structure to k_piv pivots selected by
  !  greedy farthest-point sampling (FPS).  Pivot 1 is always structure 1;
  !  each subsequent pivot is the non-pivot structure farthest from the
  !  current pivot set.  d_piv(v,p) = RMSD(v, pivot_p).
  subroutine compute_pivot_dists_fps(n_target, k_piv, so3hdr, X, ldx, natm, ldw, lds, d_piv)
    integer(IK), intent(in)  :: n_target, k_piv, ldx, natm, ldw, lds
    type(so3_bb), intent(in) :: so3hdr
    real(RK), intent(in)     :: X(*)
    real(RK), intent(out)    :: d_piv(n_target, k_piv)
    real(RK), allocatable    :: Wpiv(:), min_dist(:)
    integer(IK), allocatable :: Spiv(:)
    logical, allocatable     :: is_piv(:)
    integer(IK)              :: p, v, pv, iv, jv, xpnt, ypnt, best_v
    real(RK)                 :: g_loc, ub_loc, d_vp, best_dist
    allocate (Wpiv(ldw))
    allocate (Spiv(lds))
    allocate (min_dist(n_target))
    allocate (is_piv(n_target))
    is_piv   = .false.
    min_dist = RHUGE
    ! Pivot 1 = structure 1
    is_piv(1) = .true.
    d_piv(1, 1) = ZERO
    min_dist(1) = ZERO
    do v = 2, n_target
      xpnt = (v - 1_IK) * ldx + 1_IK
      ypnt = 1_IK
      call so3_bb_setup(so3hdr%q, Wpiv(1), Spiv(1), X(xpnt), X(ypnt))
      g_loc  = so3_bb_gtotal(so3hdr%q, Wpiv(1))
      call so3_bb_run_iso(so3hdr%q, Wpiv(1), Spiv(1), X(xpnt), X(ypnt))
      ub_loc = so3_bb_upperbound(so3hdr%q, Wpiv(1))
      d_vp = SQRT(MAX(ZERO, (g_loc + 2.0_RK * ub_loc) / real(natm, RK)))
      d_piv(v, 1) = d_vp
      min_dist(v) = d_vp
    end do
    ! Greedy FPS: select pivots 2..k_piv
    do p = 2_IK, k_piv
      best_dist = -ONE
      best_v    = 1_IK
      do v = 1, n_target
        if (is_piv(v)) cycle
        if (min_dist(v) > best_dist) then
          best_dist = min_dist(v)
          best_v    = v
        end if
      end do
      pv = best_v
      is_piv(pv) = .true.
      d_piv(pv, p) = ZERO
      do v = 1, n_target
        if (v == pv) cycle
        iv   = MIN(v, pv); jv = MAX(v, pv)
        xpnt = (jv - 1_IK) * ldx + 1_IK
        ypnt = (iv - 1_IK) * ldx + 1_IK
        call so3_bb_setup(so3hdr%q, Wpiv(1), Spiv(1), X(xpnt), X(ypnt))
        g_loc  = so3_bb_gtotal(so3hdr%q, Wpiv(1))
        call so3_bb_run_iso(so3hdr%q, Wpiv(1), Spiv(1), X(xpnt), X(ypnt))
        ub_loc = so3_bb_upperbound(so3hdr%q, Wpiv(1))
        d_vp = SQRT(MAX(ZERO, (g_loc + 2.0_RK * ub_loc) / real(natm, RK)))
        d_piv(v, p) = d_vp
        if (.not. is_piv(v)) min_dist(v) = MIN(min_dist(v), d_vp)
      end do
    end do
    deallocate (Wpiv, Spiv, min_dist, is_piv)
  end subroutine compute_pivot_dists_fps
!
  !| Precompute exact RMSD from every structure to each of the first k_piv
  !  structures (used as pivots).  d_piv(v,p) = RMSD(v, p).
  !  Called once per MST subroutine invocation when n_piv > 0.
  subroutine compute_pivot_dists(n_target, k_piv, so3hdr, X, ldx, natm, ldw, lds, d_piv)
    integer(IK), intent(in)  :: n_target, k_piv, ldx, natm, ldw, lds
    type(so3_bb), intent(in) :: so3hdr
    real(RK), intent(in)     :: X(*)
    real(RK), intent(out)    :: d_piv(n_target, k_piv)
    real(RK), allocatable    :: Wpiv(:)
    integer(IK), allocatable :: Spiv(:)
    integer(IK)              :: p, v, iv, jv, xpnt, ypnt
    real(RK)                 :: g_loc, ub_loc
    allocate (Wpiv(ldw))
    allocate (Spiv(lds))
    do p = 1, k_piv
      d_piv(p, p) = ZERO
      do v = 1, n_target
        if (v == p) cycle
        iv   = MIN(v, p); jv = MAX(v, p)
        xpnt = (jv - 1_IK) * ldx + 1_IK
        ypnt = (iv - 1_IK) * ldx + 1_IK
        call so3_bb_setup(so3hdr%q, Wpiv(1), Spiv(1), X(xpnt), X(ypnt))
        g_loc  = so3_bb_gtotal(so3hdr%q, Wpiv(1))
        call so3_bb_run_iso(so3hdr%q, Wpiv(1), Spiv(1), X(xpnt), X(ypnt))
        ub_loc = so3_bb_upperbound(so3hdr%q, Wpiv(1))
        d_piv(v, p) = SQRT(MAX(ZERO, (g_loc + 2.0_RK * ub_loc) / real(natm, RK)))
      end do
    end do
    deallocate (Wpiv, Spiv)
  end subroutine compute_pivot_dists
!
end module mod_mobbrmsd_mst

