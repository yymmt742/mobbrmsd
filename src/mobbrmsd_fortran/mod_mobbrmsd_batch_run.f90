!| molecular orientation corrected RMSD with branch-and-bound.
module mod_mobbrmsd_batch_run
!$ use omp_lib
  use mod_params, only: &
 &      IK, &
 &      RK, &
 &      ONE => RONE, &
 &      ZERO => RZERO, &
 &      RHUGE
  use mod_dimspec_functions, only: D
  use mod_mobbrmsd_state
  use mod_mobbrmsd
  use mod_so3_bb
  implicit none
  public :: mobbrmsd_batch_run
  public :: mobbrmsd_batch_tri_run
  public :: mobbrmsd_so3_batch_run
  public :: mobbrmsd_so3_batch_tri_run
!
contains
  !| batch parallel run
  subroutine mobbrmsd_batch_run( &
  &            n_reference, &
  &            n_target, &
  &            header, &
  &            state, &
  &            X, &
  &            Y, &
  &            W, &
  &            cutoff, &
  &            ub_cutoff, &
  &            difflim, &
  &            maxeval, &
  &            remove_com, &
  &            sort_by_g, &
  &            difflim_absolute, &
  &            n_lower, &
  &            n_upper &
  &          )
    integer(IK), intent(in)              :: n_reference
    !! number of reference coordinates
    integer(IK), intent(in)              :: n_target
    !! number of target coordinates
    type(mobbrmsd), intent(in)           :: header
    !! mobbrmsd_header
    type(mobbrmsd_state), intent(inout)  :: state(*)
    !! mobbrmsd_state, the result is contained in this structure.
    real(RK), intent(in)                 :: X(*)
    !! reference coordinate
    real(RK), intent(inout)              :: Y(*)
    !! target coordinate
    real(RK), intent(inout)              :: W(*)
   !! work memory, must be larger than header%memsize() * mobbrmsd_num_threads()
    real(RK), intent(in), optional       :: cutoff
    !! The search ends when lowerbound is determined to be greater than to cutoff.
    real(RK), intent(in), optional       :: ub_cutoff
    !! The search ends when upperbound is determined to be greater than to ub_cutoff.
    real(RK), intent(in), optional       :: difflim
    !! The search ends when the difference between the lower and upper bounds is less than difflim.
    integer(IK), intent(in), optional    :: maxeval
    !! The search ends when ncount exceeds maxiter.
    logical, intent(in), optional        :: remove_com
    !! if true, remove centroids. default [.true.]
    logical, intent(in), optional        :: sort_by_g
    !! if true, row is sorted respect to G of reference coordinate. default [.true.]
    logical, intent(in), optional       :: difflim_absolute
    !! if true, use absolute difflim. default [.false.]
    integer(IK), intent(in), optional    :: n_lower
    !! Specify the lower limit of the range to be calculated. Default [1].
    integer(IK), intent(in), optional    :: n_upper
    !! Specify the upper limit of the range to be calculated. Default [n_reference * n_target].
    integer(kind=IK)                     :: i, ipnt, spnt, xpnt, ypnt, wpnt, ldx, ldw, nmin, nlim
    if (n_reference < 1 .or. n_target < 1) return
    ldx = mobbrmsd_n_dims(header) * mobbrmsd_n_atoms(header)
    ldw = mobbrmsd_memsize(header)
    nmin = 0
    if (PRESENT(n_lower)) nmin = MAX(nmin, n_lower - 1)
    nlim = n_reference * n_target
    if (PRESENT(n_upper)) nlim = MIN(nlim, MAX(nmin + 1, n_upper))
    i = nmin
    !$omp parallel private(ipnt, spnt, xpnt, ypnt, wpnt)
    do
      !$omp critical
      i = i + 1
      ipnt = i
      !$omp end critical
      if (ipnt > nlim) exit
      spnt = ipnt - nmin
      xpnt = MODULO(ipnt - 1, n_reference) * ldx + 1
      ypnt = (ipnt - 1) / n_reference * ldx + 1
      wpnt = ldw * omp_get_thread_num() + 1
      call mobbrmsd_run( &
     &       header, &
     &       state(spnt), &
     &       X(xpnt), &
     &       Y(ypnt), &
     &       W(wpnt), &
     &       cutoff=cutoff, &
     &       ub_cutoff=ub_cutoff, &
     &       difflim=difflim, &
     &       maxeval=maxeval, &
     &       remove_com=remove_com, &
     &       sort_by_g=sort_by_g, &
     &       difflim_absolute=difflim_absolute &
     &      )
    end do
    !$omp end parallel
  end subroutine mobbrmsd_batch_run
!
  !| batch parallel tri run
  subroutine mobbrmsd_batch_tri_run( &
  &            n_target, &
  &            header, &
  &            state, &
  &            X, &
  &            W, &
  &            cutoff, &
  &            ub_cutoff, &
  &            difflim, &
  &            maxeval, &
  &            remove_com, &
  &            sort_by_g, &
  &            difflim_absolute, &
  &            n_lower, &
  &            n_upper &
  &          )
    integer(IK), intent(in)              :: n_target
    !! number of target coordinates
    type(mobbrmsd), intent(in)           :: header
    !! mobbrmsd_header
    type(mobbrmsd_state), intent(inout)  :: state(*)
    !! mobbrmsd_state, the result is contained in this structure.
    real(RK), intent(in)                 :: X(*)
    !! reference coordinate
    real(RK), intent(inout)              :: W(*)
   !! work memory, must be larger than header%memsize() * mobbrmsd_num_threads()
    real(RK), intent(in), optional       :: cutoff
    !! The search ends when lowerbound is determined to be greater than to cutoff.
    real(RK), intent(in), optional       :: ub_cutoff
    !! The search ends when upperbound is determined to be greater than to ub_cutoff.
    real(RK), intent(in), optional       :: difflim
    !! The search ends when the difference between the lower and upper bounds is less than difflim.
    integer(IK), intent(in), optional    :: maxeval
    !! The search ends when ncount exceeds maxiter.
    logical, intent(in), optional        :: remove_com
    !! if true, remove centroids. default [.true.]
    logical, intent(in), optional        :: sort_by_g
    !! if true, row is sorted respect to G of reference coordinate. default [.true.]
    logical, intent(in), optional        :: difflim_absolute
    !! if true, use absolute difflim. default [.false.]
    integer(IK), intent(in), optional    :: n_lower
    !! Specify the lower limit of the range to be calculated. Default [1].
    integer(IK), intent(in), optional    :: n_upper
    !! Specify the upper limit of the range to be calculated. Default [(n_target - 1) * n_target / 2].
    integer(kind=IK)                     :: i, ipnt, spnt, xpnt, ypnt, wpnt, ldx, ldw, nmin, nlim
    if (n_target < 2) return
    ldx = mobbrmsd_n_dims(header) * mobbrmsd_n_atoms(header)
    ldw = mobbrmsd_memsize(header)
    nmin = 0
    if (PRESENT(n_lower)) nmin = MAX(nmin, n_lower - 1)
    nlim = (n_target - 1) * n_target / 2
    if (PRESENT(n_upper)) nlim = MIN(nlim, MAX(nmin + 1, n_upper))
    i = nmin
    !$omp parallel private(ipnt, spnt, xpnt, ypnt, wpnt)
    do
      !$omp critical
      i = i + 1
      ipnt = i
      !$omp end critical
      if (ipnt > nlim) exit
      spnt = ipnt - nmin
      xpnt = INT(0.5_RK * (SQRT(real(8 * ipnt - 7, RK)) - ONE), IK) + 1 ! cantor_pair inverse
      ypnt = ipnt - xpnt * (xpnt - 1) / 2 - 1
      xpnt = xpnt * ldx + 1
      ypnt = ypnt * ldx + 1
      wpnt = ldw * omp_get_thread_num() + 1
      call mobbrmsd_run(header &
                     &, state(spnt) &
                     &, X(xpnt) &
                     &, X(ypnt) &
                     &, W(wpnt) &
                     &, cutoff=cutoff &
                     &, ub_cutoff=ub_cutoff &
                     &, difflim=difflim &
                     &, maxeval=maxeval &
                     &, remove_com=remove_com &
                     &, sort_by_g=sort_by_g &
                     &, difflim_absolute=difflim_absolute &
                     & )
    end do
    !$omp end parallel
  end subroutine mobbrmsd_batch_tri_run
  !| batch parallel SO3 B&B run
  subroutine mobbrmsd_so3_batch_run( &
  &            n_reference, &
  &            n_target, &
  &            so3hdr, &
  &            state, &
  &            X, &
  &            Y, &
  &            W, &
  &            greedy, &
  &            cutoff, &
  &            ub_cutoff, &
  &            difflim, &
  &            difflim_absolute, &
  &            n_lower, &
  &            n_upper &
  &          )
    integer(IK), intent(in)              :: n_reference
    integer(IK), intent(in)              :: n_target
    type(so3_bb), intent(in)             :: so3hdr
    type(mobbrmsd_state), intent(inout)  :: state(*)
    real(RK), intent(in)                 :: X(*)
    real(RK), intent(in)                 :: Y(*)
    real(RK), intent(inout)              :: W(*)
    logical, intent(in), optional        :: greedy
    real(RK), intent(in), optional       :: cutoff, ub_cutoff, difflim
    logical, intent(in), optional        :: difflim_absolute
    integer(IK), intent(in), optional    :: n_lower, n_upper
    integer(IK)              :: i, ipnt, spnt, xpnt, ypnt, wpnt, spnt_s
    integer(IK)              :: ldx, ldw, lds, nmin, nlim, natm, nth
    integer(IK), allocatable :: S_work(:)
    integer(IK)              :: s_fin(1)
    real(RK)                 :: g_local, ub_local
    if (n_reference < 1 .or. n_target < 1) return
    natm = so3_bb_total_natm(so3hdr%q)
    ldx  = D * natm
    ldw  = so3_bb_memsize(so3hdr%q)
    lds  = so3_bb_statsize(so3hdr%q)
    nmin = 0_IK
    if (PRESENT(n_lower)) nmin = MAX(nmin, n_lower - 1_IK)
    nlim = n_reference * n_target
    if (PRESENT(n_upper)) nlim = MIN(nlim, MAX(nmin + 1_IK, n_upper))
    s_fin(1) = mobbrmsd_state_IS_FINISHED_FLAG
    nth = 1_IK
    !$omp parallel
    if (omp_get_thread_num() == 0) nth = omp_get_num_threads()
    !$omp end parallel
    allocate (S_work(lds * nth))
    i = nmin
    !$omp parallel private(ipnt, spnt, xpnt, ypnt, wpnt, spnt_s, g_local, ub_local)
    do
      !$omp critical
      i = i + 1
      ipnt = i
      !$omp end critical
      if (ipnt > nlim) exit
      spnt   = ipnt - nmin
      xpnt   = MODULO(ipnt - 1_IK, n_reference) * ldx + 1_IK
      ypnt   = (ipnt - 1_IK) / n_reference * ldx + 1_IK
      wpnt   = ldw * omp_get_thread_num() + 1_IK
      spnt_s = lds * omp_get_thread_num() + 1_IK
      call so3_bb_setup(so3hdr%q, W(wpnt), S_work(spnt_s), X(xpnt), Y(ypnt))
      g_local = so3_bb_gtotal(so3hdr%q, W(wpnt))
      call so3_bb_run_iso(so3hdr%q, W(wpnt), S_work(spnt_s), X(xpnt), Y(ypnt), &
     &                    greedy=greedy, cutoff=cutoff, ub_cutoff=ub_cutoff, &
     &                    difflim=difflim, difflim_absolute=difflim_absolute)
      ub_local = so3_bb_upperbound(so3hdr%q, W(wpnt))
      call mobbrmsd_state_init(state(spnt), 0_IK, natm, s_fin)
      state(spnt)%z(mobbrmsd_state_RECIPROCAL_OF_N)       = ONE / real(natm, RK)
      state(spnt)%z(mobbrmsd_state_INDEX_TO_AUTOCORR)     = g_local
      state(spnt)%z(mobbrmsd_state_INDEX_TO_UPPERBOUND)   = ub_local
      state(spnt)%z(mobbrmsd_state_INDEX_TO_LOWERBOUND)   = ub_local
      state(spnt)%z(mobbrmsd_state_INDEX_TO_N_EVAL)       = real(so3_bb_n_nodes(so3hdr%q, S_work(spnt_s)), RK)
      state(spnt)%z(mobbrmsd_state_INDEX_TO_LOG_RATIO)    = ZERO
    end do
    !$omp end parallel
    deallocate (S_work)
  end subroutine mobbrmsd_so3_batch_run
!
  !| batch parallel triangular SO3 B&B run
  subroutine mobbrmsd_so3_batch_tri_run( &
  &            n_target, &
  &            so3hdr, &
  &            state, &
  &            X, &
  &            W, &
  &            greedy, &
  &            cutoff, &
  &            ub_cutoff, &
  &            difflim, &
  &            difflim_absolute, &
  &            n_lower, &
  &            n_upper &
  &          )
    integer(IK), intent(in)              :: n_target
    type(so3_bb), intent(in)             :: so3hdr
    type(mobbrmsd_state), intent(inout)  :: state(*)
    real(RK), intent(in)                 :: X(*)
    real(RK), intent(inout)              :: W(*)
    logical, intent(in), optional        :: greedy
    real(RK), intent(in), optional       :: cutoff, ub_cutoff, difflim
    logical, intent(in), optional        :: difflim_absolute
    integer(IK), intent(in), optional    :: n_lower, n_upper
    integer(IK)              :: i, ipnt, spnt, xpnt, ypnt, wpnt, spnt_s
    integer(IK)              :: ldx, ldw, lds, nmin, nlim, natm, nth
    integer(IK), allocatable :: S_work(:)
    integer(IK)              :: s_fin(1)
    real(RK)                 :: g_local, ub_local
    if (n_target < 2) return
    natm = so3_bb_total_natm(so3hdr%q)
    ldx  = D * natm
    ldw  = so3_bb_memsize(so3hdr%q)
    lds  = so3_bb_statsize(so3hdr%q)
    nmin = 0_IK
    if (PRESENT(n_lower)) nmin = MAX(nmin, n_lower - 1_IK)
    nlim = (n_target - 1) * n_target / 2
    if (PRESENT(n_upper)) nlim = MIN(nlim, MAX(nmin + 1_IK, n_upper))
    s_fin(1) = mobbrmsd_state_IS_FINISHED_FLAG
    nth = 1_IK
    !$omp parallel
    if (omp_get_thread_num() == 0) nth = omp_get_num_threads()
    !$omp end parallel
    allocate (S_work(lds * nth))
    i = nmin
    !$omp parallel private(ipnt, spnt, xpnt, ypnt, wpnt, spnt_s, g_local, ub_local)
    do
      !$omp critical
      i = i + 1
      ipnt = i
      !$omp end critical
      if (ipnt > nlim) exit
      spnt  = ipnt - nmin
      xpnt  = INT(0.5_RK * (SQRT(real(8 * ipnt - 7, RK)) - ONE), IK) + 1 ! cantor_pair inverse
      ypnt  = ipnt - xpnt * (xpnt - 1) / 2 - 1
      xpnt  = xpnt * ldx + 1
      ypnt  = ypnt * ldx + 1
      wpnt   = ldw * omp_get_thread_num() + 1_IK
      spnt_s = lds * omp_get_thread_num() + 1_IK
      call so3_bb_setup(so3hdr%q, W(wpnt), S_work(spnt_s), X(xpnt), X(ypnt))
      g_local = so3_bb_gtotal(so3hdr%q, W(wpnt))
      call so3_bb_run_iso(so3hdr%q, W(wpnt), S_work(spnt_s), X(xpnt), X(ypnt), &
     &                    greedy=greedy, cutoff=cutoff, ub_cutoff=ub_cutoff, &
     &                    difflim=difflim, difflim_absolute=difflim_absolute)
      ub_local = so3_bb_upperbound(so3hdr%q, W(wpnt))
      call mobbrmsd_state_init(state(spnt), 0_IK, natm, s_fin)
      state(spnt)%z(mobbrmsd_state_RECIPROCAL_OF_N)       = ONE / real(natm, RK)
      state(spnt)%z(mobbrmsd_state_INDEX_TO_AUTOCORR)     = g_local
      state(spnt)%z(mobbrmsd_state_INDEX_TO_UPPERBOUND)   = ub_local
      state(spnt)%z(mobbrmsd_state_INDEX_TO_LOWERBOUND)   = ub_local
      state(spnt)%z(mobbrmsd_state_INDEX_TO_N_EVAL)       = real(so3_bb_n_nodes(so3hdr%q, S_work(spnt_s)), RK)
      state(spnt)%z(mobbrmsd_state_INDEX_TO_LOG_RATIO)    = ZERO
    end do
    !$omp end parallel
    deallocate (S_work)
  end subroutine mobbrmsd_so3_batch_tri_run
end module mod_mobbrmsd_batch_run

