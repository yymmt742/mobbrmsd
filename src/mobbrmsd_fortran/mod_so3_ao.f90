!| Alternating-optimisation (AO) warmstart for the σ-SO3 B&B.
!
!  Finds a good upper bound for max_{σ,R∈SO(3)} Σ_i tr[R C_{i,σ(i)}]
!  by alternating:
!    1. Fix q  → evaluate Fa(q) → solve min LAP → σ
!    2. Fix σ  → K_tot = Σ_i K[i,σ(i)] → q = top eigenvector
!
!  All routines in this module are `pure` (no I/O, no SAVE).
!  3-D specific: uses `build_K` and `eigh4` from mod_constrained_rotation.
module mod_so3_ao
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_dimspec_functions, only: DD
  use mod_Hungarian, only: Hungarian_perm
  use mod_constrained_rotation, only: build_K, eigh4
  implicit none
  private
  public :: so3_ao_run

  integer(IK), parameter :: SO3_AO_MAX_NMOL = 20_IK
  integer(IK), parameter :: SO3_AO_BF_THRESH = 7_IK  ! brute-force LAP threshold

contains

  !| Alternating-optimisation warmstart.
  !
  !  Iterates from q=[1,0,0,0] until convergence (≤ max_ao iterations).
  !
  !  W layout per (mol_i, pos_j) block for kind k:
  !    offset 0:              G value (unused here)
  !    offset 1 + DD*(s-1):  C_{mol_i, pos_j, s}  for s=1..nsym_k
  !  Address: addr = kind_woff(k) + kind_cl(k)*(pos-1) + kind_cb(k)*(mol-1) + DD*(s-1) + 1
  !
  !  kind_cb(k) = 1 + DD * kind_nsym(k)
  !  kind_cl(k) = kind_nmol(k) * kind_cb(k)
  !
  !  Returns q_best(4), perm_best(ntot), val_best.
  !  perm_best(off_k + ia) = local position (1-indexed within kind k) for global mol off_k+ia.
  pure subroutine so3_ao_run(W, nkind, ntot, kind_off, kind_nmol, &
                               kind_woff, kind_cb, kind_cl, kind_nsym, &
                               max_ao, q_best, perm_best, val_best)
    real(RK),    intent(in)  :: W(*)
    integer(IK), intent(in)  :: nkind, ntot, max_ao
    integer(IK), intent(in)  :: kind_off(nkind), kind_nmol(nkind)
    integer(IK), intent(in)  :: kind_woff(nkind), kind_cb(nkind), kind_cl(nkind)
    integer(IK), intent(in)  :: kind_nsym(nkind)
    real(RK),    intent(out) :: q_best(4), val_best
    integer(IK), intent(out) :: perm_best(ntot)

    integer(IK) :: it, k, ia, ib, off_k, nmol_k
    integer(IK) :: perm_k(SO3_AO_MAX_NMOL), perm_tmp(ntot), perm_prev(ntot)
    real(RK)    :: q_cur(4), q_new(4), q_cjg(4)
    real(RK)    :: K_tot(4, 4), Kij(4, 4), Cij(3, 3), lam4(4), V4(4, 4)
    real(RK)    :: val_new, val_lcl
    real(RK)    :: Fa_k(SO3_AO_MAX_NMOL, SO3_AO_MAX_NMOL)
    integer(IK) :: addr

    q_cur    = [RONE, RZERO, RZERO, RZERO]
    q_best   = [RONE, RZERO, RZERO, RZERO]
    val_lcl  = -RHUGE
    do ia = 1, ntot; perm_best(ia) = ia; end do
    do ia = 1, ntot; perm_prev(ia) = -1_IK; end do

    do it = 1, max_ao
      q_cjg = q_cur; q_cjg(2:4) = -q_cjg(2:4)
      K_tot = RZERO

      do k = 1, nkind
        off_k  = kind_off(k)
        nmol_k = kind_nmol(k)
        call ao_fa_eval(W, nmol_k, kind_woff(k), kind_cb(k), kind_cl(k), &
                        kind_nsym(k), q_cjg, Fa_k)
        call ao_lap_min(nmol_k, Fa_k, perm_k)

        do ia = 1, nmol_k
          ib   = perm_k(ia)
          addr = kind_woff(k) + kind_cl(k)*(ib - 1) + kind_cb(k)*(ia - 1) + 1
          Cij  = RESHAPE(W(addr:addr + 8), [3, 3])
          call build_K(Cij, Kij)
          K_tot = K_tot + Kij
        end do
        perm_tmp(off_k + 1:off_k + nmol_k) = perm_k(1:nmol_k)
      end do

      call eigh4(K_tot, lam4, V4)
      q_new   = V4(:, 4); if (q_new(1) < RZERO) q_new = -q_new
      val_new = lam4(4)

      if (val_new > val_lcl) then
        val_lcl  = val_new
        do ia = 1, ntot; perm_best(ia) = perm_tmp(ia); end do
        q_best = q_new
      end if
      if (ALL(perm_tmp(1:ntot) == perm_prev(1:ntot))) exit
      do ia = 1, ntot; perm_prev(ia) = perm_tmp(ia); end do
      q_cur = q_new
    end do

    val_best = val_lcl
  end subroutine so3_ao_run

  !| Evaluate Fa_out(ia,ib) = -max_s q_c^T K_{ia,ib,s} q_c for all ia,ib in 1..nmol.
  pure subroutine ao_fa_eval(W, nmol, woff, cb, cl, nsym, q_c, Fa_out)
    real(RK),    intent(in)  :: W(*)
    integer(IK), intent(in)  :: nmol, woff, cb, cl, nsym
    real(RK),    intent(in)  :: q_c(4)
    real(RK),    intent(out) :: Fa_out(SO3_AO_MAX_NMOL, SO3_AO_MAX_NMOL)
    integer(IK) :: ia, ib, s, addr
    real(RK)    :: Cij(3, 3), Kij(4, 4), val_s, val_max
    do ib = 1, nmol
      do ia = 1, nmol
        val_max = -RHUGE
        do s = 1, nsym
          addr  = woff + cl*(ib - 1) + cb*(ia - 1) + DD*(s - 1) + 1
          Cij   = RESHAPE(W(addr:addr + 8), [3, 3])
          call build_K(Cij, Kij)
          val_s = DOT_PRODUCT(q_c, MATMUL(Kij, q_c))
          if (val_s > val_max) val_max = val_s
        end do
        Fa_out(ia, ib) = -val_max
      end do
    end do
  end subroutine ao_fa_eval

  !| Solve minimisation LAP on Fa(1..nm, 1..nm).
  !  Brute-force (Narayana Pandita) for nm ≤ SO3_AO_BF_THRESH, Hungarian otherwise.
  pure subroutine ao_lap_min(nm, Fa, perm_out)
    integer(IK), intent(in)  :: nm
    real(RK),    intent(in)  :: Fa(SO3_AO_MAX_NMOL, SO3_AO_MAX_NMOL)
    integer(IK), intent(out) :: perm_out(SO3_AO_MAX_NMOL)
    integer(IK) :: i, j, ia, tmp_p
    integer(IK) :: perm(SO3_AO_MAX_NMOL), perm_b(SO3_AO_MAX_NMOL)
    real(RK)    :: cost, best_cost
    real(RK)    :: Fa_c(nm, nm), Wh(2*nm + 6)
    logical     :: done

    if (nm > SO3_AO_BF_THRESH) then
      do j = 1, nm; do i = 1, nm; Fa_c(i, j) = Fa(i, j); end do; end do
      call Hungarian_perm(nm, nm, Fa_c(1, 1), Wh(1), perm_out(1))
      return
    end if

    do ia = 1, nm; perm(ia) = ia; end do
    best_cost = RHUGE; done = .false.
    do while (.not. done)
      cost = RZERO
      do ia = 1, nm; cost = cost + Fa(ia, perm(ia)); end do
      if (cost < best_cost) then
        best_cost = cost; perm_b(1:nm) = perm(1:nm)
      end if
      i = nm - 1
      do while (i >= 1)
        if (perm(i) < perm(i + 1)) exit; i = i - 1
      end do
      if (i < 1) then
        done = .true.
      else
        j = nm
        do while (perm(j) <= perm(i)); j = j - 1; end do
        tmp_p = perm(i); perm(i) = perm(j); perm(j) = tmp_p
        ia = i + 1; j = nm
        do while (ia < j)
          tmp_p = perm(ia); perm(ia) = perm(j); perm(j) = tmp_p
          ia = ia + 1; j = j - 1
        end do
      end if
    end do
    perm_out(1:nm) = perm_b(1:nm)
  end subroutine ao_lap_min

end module mod_so3_ao
