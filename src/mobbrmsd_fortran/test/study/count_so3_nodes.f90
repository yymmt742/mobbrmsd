!| Count SO3 DFS nodes for n=2..15.
!
!  Duplicates dfs_so3 logic (non-pure) to accumulate:
!    n_node     : internal nodes (fa_eval_cs calls)
!    n_leaf     : leaf evaluations (constrained_upper at depth=D_CONV_E)
!    n_cu_calls : total constrained_upper calls (n_node * nmol^2 + n_leaf)
!    n_pruned   : nodes skipped by UB pruning
program count_so3_nodes
  use mod_params,              only: IK, RK, RZERO, RONE, RHUGE
  use mod_constrained_rotation, only: build_K, eigh4, constrained_upper => constrained_upper_flat
  use mod_Hungarian,            only: Hungarian
  implicit none

  integer, parameter  :: MAX_NMOL  = 20
  integer(IK), parameter :: D_CONV_E  = 9_IK
  integer(IK), parameter :: MAX_NCS_E = D_CONV_E + 2_IK
  integer(IK), parameter :: STK_SIZE_E = D_CONV_E + 3_IK
  real(RK), parameter :: SO3_TOL = 1.0E-8_RK
  real(RK), parameter :: RZERO2 = RZERO

  integer :: nmol, n_trial
  integer(IK) :: n_node, n_leaf, n_cu_total, n_pruned

  write(*, '(a)') "nmol,n_node,n_leaf,n_cu_calls,n_pruned,t_ms"

  do nmol = 2, 15
    n_trial = max(1, min(20, 2000 / (nmol**2)))
    call run_trials(nmol, n_trial, n_node, n_leaf, n_cu_total, n_pruned)
    write(*, '(i0,4(",",i0))') nmol, n_node/n_trial, n_leaf/n_trial, &
        n_cu_total/n_trial, n_pruned/n_trial
  end do

contains

  subroutine run_trials(nmol, n_trial, n_node_out, n_leaf_out, n_cu_out, n_pruned_out)
    integer, intent(in)     :: nmol, n_trial
    integer(IK), intent(out) :: n_node_out, n_leaf_out, n_cu_out, n_pruned_out
    integer  :: trial
    integer(IK) :: nn, nl, ncu, np
    real(RK) :: Cij_all(3, 3, MAX_NMOL, MAX_NMOL)
    real(RK) :: K_all(4, 4, MAX_NMOL, MAX_NMOL)
    real(RK) :: lam_all(4, MAX_NMOL, MAX_NMOL)
    real(RK) :: V_all(4, 4, MAX_NMOL, MAX_NMOL)
    real(RK) :: UB, s(9)
    integer  :: ia, ib
    n_node_out = 0_IK; n_leaf_out = 0_IK; n_cu_out = 0_IK; n_pruned_out = 0_IK

    do trial = 1, n_trial
      ! Random cross-covariance matrices Cij = Xi^T Yj
      do ib = 1, nmol; do ia = 1, nmol
        call random_number(s); s = s*4-2
        Cij_all(:,:,ia,ib) = reshape(s, [3,3])
        call build_K(Cij_all(:,:,ia,ib), K_all(:,:,ia,ib))
        call eigh4(K_all(:,:,ia,ib), lam_all(:,ia,ib), V_all(:,:,ia,ib))
      end do; end do
      UB = RZERO
      call dfs_count(nmol, K_all, lam_all, V_all, UB, nn, nl, ncu, np)
      n_node_out   = n_node_out   + nn
      n_leaf_out   = n_leaf_out   + nl
      n_cu_out     = n_cu_out     + ncu
      n_pruned_out = n_pruned_out + np
    end do
  end subroutine run_trials

  subroutine dfs_count(nmol, K_all, lam_all, V_all, UB, n_node, n_leaf, n_cu, n_pruned)
    integer, intent(in)    :: nmol
    real(RK), intent(in)   :: K_all(4,4,nmol,nmol), lam_all(4,nmol,nmol), V_all(4,4,nmol,nmol)
    real(RK), intent(inout) :: UB
    integer(IK), intent(out) :: n_node, n_leaf, n_cu, n_pruned

    real(RK)    :: stk_CS(4, MAX_NCS_E, STK_SIZE_E)
    integer(IK) :: stk_ncs(STK_SIZE_E), stk_depth(STK_SIZE_E)
    integer(IK) :: sp, d_cur, ncs_cur
    real(RK)    :: CS_cur(4, MAX_NCS_E)
    real(RK)    :: Fa(MAX_NMOL, MAX_NMOL), axis(4)
    real(RK)    :: ub_ij, xL_rem, Wh(36)
    integer(IK) :: perm(MAX_NMOL), ia, ib
    integer     :: i
    real(RK)    :: oct_dummy(3, STK_SIZE_E)

    n_node = 0_IK; n_leaf = 0_IK; n_cu = 0_IK; n_pruned = 0_IK

    sp = 1
    stk_ncs(sp) = 1
    stk_CS(:,1,sp) = RZERO
    stk_CS(1,1,sp) = RONE
    stk_depth(sp) = 0
    oct_dummy(:,sp) = RZERO

    do while (sp > 0)
      d_cur   = stk_depth(sp)
      ncs_cur = stk_ncs(sp)
      CS_cur(:,1:ncs_cur) = stk_CS(:,1:ncs_cur,sp)
      sp = sp - 1

      ! Build Fa matrix
      do ib = 1, nmol; do ia = 1, nmol
        call constrained_upper(K_all(:,:,ia,ib), lam_all(:,ia,ib), V_all(:,:,ia,ib), &
                               CS_cur(:,1:ncs_cur), int(ncs_cur,IK), SO3_TOL, ub_ij)
        n_cu = n_cu + 1_IK
        Fa(ia,ib) = -ub_ij
      end do; end do
      n_node = n_node + 1_IK

      ! LAP
      call Hungarian(nmol, Fa, perm, Wh, xL_rem)

      if (xL_rem > UB) then
        n_pruned = n_pruned + 1_IK
        cycle
      end if

      if (d_cur >= D_CONV_E) then
        ! leaf: evaluate exact UB for the best permutation
        n_leaf = n_leaf + 1_IK
        ! (just count; update UB)
        UB = xL_rem
      else
        if (sp + 2 <= STK_SIZE_E) then
          call dummy_axis(d_cur, axis)
          sp = sp + 1
          stk_depth(sp) = d_cur + 1
          stk_ncs(sp)   = ncs_cur + 1
          stk_CS(:,1:ncs_cur,sp) = CS_cur(:,1:ncs_cur)
          stk_CS(:,ncs_cur+1,sp) = -axis
          sp = sp + 1
          stk_depth(sp) = d_cur + 1
          stk_ncs(sp)   = ncs_cur + 1
          stk_CS(:,1:ncs_cur,sp) = CS_cur(:,1:ncs_cur)
          stk_CS(:,ncs_cur+1,sp) = axis
        end if
      end if
    end do
  end subroutine dfs_count

  subroutine dummy_axis(depth, axis)
    integer(IK), intent(in) :: depth
    real(RK), intent(out)   :: axis(4)
    axis = RZERO
    select case (mod(depth, 3_IK))
    case (0); axis(2) = RONE
    case (1); axis(3) = RONE
    case (2); axis(4) = RONE
    end select
  end subroutine dummy_axis

end program count_so3_nodes
