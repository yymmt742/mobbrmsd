!| Alternating-optimisation (AO) warmstart for the σ-SO3 B&B.
!!
!! Finds a good upper bound for `max_{σ, R∈SO(3)} Σ_i tr[R C_{i,σ(i)}]`
!! by alternating:
!!   1. Fix q (unit quaternion) → evaluate `Fa(q)` → solve min-LAP → σ
!!   2. Fix σ → `K_tot = Σ_i K[i,σ(i)]` → q = top eigenvector of `K_tot`
!!
!! All routines in this module are `pure` (no I/O, no SAVE).
!! 3-D specific: uses `build_K` and `eigh4` from `mod_constrained_rotation`.
!!
!! **Cxcov layout** (1-indexed, C column-major):
!!
!! The caller passes `Cxcov(*) = W(W_XCOV_BASE)`, i.e. the xcov block of the
!! working array starting at index 1.  Within `Cxcov`, each molecular species
!! ("kind") k occupies `kind_cl(k) * kind_nmol(k)` consecutive reals.
!! Kinds are stored contiguously in order k = 1 … nkind.
!!
!! For kind k (with offset `koff = sum_{j<k} kind_cl(j)*kind_nmol(j)`):
!!   - `(mol ia, pos ib)` block base: `koff + (ib-1)*cl + (ia-1)*cb + 1`
!!   - Slot 0 (1-indexed position 1 of the block) = G (auto-correlation, unused here)
!!   - `Cij` for symmetry s: positions `koff + (ib-1)*cl + (ia-1)*cb + (s-1)*DD + 2`
!!     through `… + (s-1)*DD + 10`  (9 reals = 3×3, column-major)
!!
!! where `cb = kind_cb(k) = 1 + DD*kind_nsym(k)` and
!!       `cl = kind_cl(k) = kind_nmol(k) * cb`.
module mod_so3_ao
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_dimspec_functions, only: DD
  use mod_Hungarian, only: Hungarian_perm
  use mod_constrained_rotation, only: build_K, eigh4
  implicit none
  private
  public :: so3_ao_run

  !! Maximum number of molecules per kind (matches SO3_DFS_MAX_NM).
  integer(IK), parameter :: SO3_AO_MAX_NMOL = 20_IK

  !! LAP solver switch: brute-force (Narayana-Pandita) for nm ≤ this, Hungarian otherwise.
  integer(IK), parameter :: SO3_AO_BF_THRESH = 7_IK

contains

  !! Alternating-optimisation warmstart.
  !!
  !! Iterates from `q = [1,0,0,0]` until convergence or `max_ao` iterations.
  !!
  !! @param nkind    Number of molecular species (kinds).
  !! @param ntot     Total number of molecules (sum of kind_nmol).
  !! @param kind_off(nkind)  Global molecule offset for each kind (0-based).
  !! @param kind_nmol(nkind) Number of molecules of each kind.
  !! @param kind_nsym(nkind) Number of intramolecular symmetry permutations per kind.
  !! @param kind_cb(nkind)   Stride between consecutive molecules within a column in Cxcov.
  !!                         `cb = 1 + DD*nsym`.
  !! @param kind_cl(nkind)   Stride between consecutive position columns.
  !!                         `cl = nmol * cb`.
  !! @param Cxcov(*)  Xcov data block; `Cxcov(1) = W(W_XCOV_BASE)` in the caller.
  !! @param max_ao    Maximum number of AO iterations.
  !! @param q_best(4)       Output: best quaternion found.
  !! @param perm_best(ntot) Output: best local-permutation for each global molecule.
  !! @param val_best        Output: `Σ_i q^T K[i, perm(i)] q` for the best iterate.
  pure subroutine so3_ao_run(nkind, ntot, kind_off, kind_nmol, kind_nsym, &
                               kind_cb, kind_cl, Cxcov, max_ao, &
                               q_best, perm_best, val_best)
    integer(IK), intent(in)  :: nkind, ntot, max_ao
    integer(IK), intent(in)  :: kind_off(nkind), kind_nmol(nkind), kind_nsym(nkind)
    integer(IK), intent(in)  :: kind_cb(nkind), kind_cl(nkind)
    real(RK),    intent(in)  :: Cxcov(*)
    real(RK),    intent(out) :: q_best(4), val_best
    integer(IK), intent(out) :: perm_best(ntot)

    integer(IK) :: it, k, ia, ib, off_k, nmol_k, koff
    integer(IK) :: perm_k(SO3_AO_MAX_NMOL), perm_tmp(ntot), perm_prev(ntot)
    real(RK)    :: q_cur(4), q_new(4), q_cjg(4)
    real(RK)    :: K_tot(4, 4), Kij(4, 4), Cij(3, 3), lam4(4), V4(4, 4)
    real(RK)    :: val_new, val_lcl
    real(RK)    :: Fa_k(SO3_AO_MAX_NMOL, SO3_AO_MAX_NMOL)

    q_cur    = [RONE, RZERO, RZERO, RZERO]
    q_best   = [RONE, RZERO, RZERO, RZERO]
    val_lcl  = -RHUGE
    do ia = 1, ntot; perm_best(ia) = ia; end do
    do ia = 1, ntot; perm_prev(ia) = -1_IK; end do

    do it = 1, max_ao
      q_cjg = q_cur; q_cjg(2:4) = -q_cjg(2:4)   ! conjugate quaternion
      K_tot  = RZERO
      koff   = 0_IK                                ! running xcov offset for kind k

      do k = 1, nkind
        off_k  = kind_off(k)
        nmol_k = kind_nmol(k)

        ! --- Step 1: evaluate Fa and solve LAP for kind k ---
        call ao_fa_eval(nmol_k, kind_cb(k), kind_cl(k), kind_nsym(k), &
                        Cxcov(koff + 1), q_cjg, Fa_k)
        call ao_lap_min(nmol_k, Fa_k, perm_k)

        ! --- Step 2: accumulate K_tot using the best-symmetry Cij for selected perm ---
        do ia = 1, nmol_k
          ib = perm_k(ia)
          associate(a0 => koff + (ib - 1)*kind_cl(k) + (ia - 1)*kind_cb(k) + 2)
            Cij = RESHAPE(Cxcov(a0 : a0 + 8), [3, 3])
          end associate
          call build_K(Cij, Kij)
          K_tot = K_tot + Kij
        end do

        perm_tmp(off_k + 1 : off_k + nmol_k) = perm_k(1:nmol_k)
        koff = koff + kind_cl(k) * nmol_k
      end do

      call eigh4(K_tot, lam4, V4)
      q_new   = V4(:, 4); if (q_new(1) < RZERO) q_new = -q_new
      val_new = lam4(4)

      if (val_new > val_lcl) then
        val_lcl = val_new
        do ia = 1, ntot; perm_best(ia) = perm_tmp(ia); end do
        q_best = q_new
      end if
      if (ALL(perm_tmp(1:ntot) == perm_prev(1:ntot))) exit
      do ia = 1, ntot; perm_prev(ia) = perm_tmp(ia); end do
      q_cur = q_new
    end do

    val_best = val_lcl
  end subroutine so3_ao_run

  !---------------------------------------------------------------------
  ! Private helpers
  !---------------------------------------------------------------------

  !! Evaluate `Fa_out(ia, ib) = -max_s q_c^T K_{ia,ib,s} q_c` for all `ia, ib` in `1..nmol`.
  !!
  !! @param nmol       Number of molecules of this kind.
  !! @param cb         Mol stride in `Ck`: `cb = 1 + DD*nsym`.
  !! @param cl         Pos stride in `Ck`: `cl = nmol * cb`.
  !! @param nsym       Number of symmetry variants.
  !! @param Ck(*)      Kind k's xcov block (`Ck(1)` = G for the first mol-pos pair).
  !! @param q_c(4)     Conjugate quaternion for the current iterate.
  !! @param Fa_out     Output cost matrix (minimisation LAP sign convention).
  pure subroutine ao_fa_eval(nmol, cb, cl, nsym, Ck, q_c, Fa_out)
    integer(IK), intent(in)  :: nmol, cb, cl, nsym
    real(RK),    intent(in)  :: Ck(*)
    real(RK),    intent(in)  :: q_c(4)
    real(RK),    intent(out) :: Fa_out(SO3_AO_MAX_NMOL, SO3_AO_MAX_NMOL)
    integer(IK) :: ia, ib, s
    real(RK)    :: Cij(3, 3), val_s, val_max

    do ib = 1, nmol
      do ia = 1, nmol
        val_max = -RHUGE
        do s = 1, nsym
          associate(a0 => (ib - 1)*cl + (ia - 1)*cb + (s - 1)*DD + 2)
            Cij = RESHAPE(Ck(a0 : a0 + 8), [3, 3])
          end associate
          call ao_eval_one(Cij, q_c, val_s)
          if (val_s > val_max) val_max = val_s
        end do
        Fa_out(ia, ib) = -val_max
      end do
    end do
  end subroutine ao_fa_eval

  !! Evaluate `q_c^T K(Cij) q_c` for a single covariance matrix `Cij`.
  !!
  !! @param Cij(3,3)  Cross-covariance matrix for one (mol, pos, sym) triple.
  !! @param q_c(4)    Quaternion (typically the conjugate of the current iterate).
  !! @param val       Output: `q_c^T K(Cij) q_c`.
  pure subroutine ao_eval_one(Cij, q_c, val)
    real(RK), intent(in)  :: Cij(3, 3), q_c(4)
    real(RK), intent(out) :: val
    real(RK) :: Kij(4, 4)
    call build_K(Cij, Kij)
    val = DOT_PRODUCT(q_c, MATMUL(Kij, q_c))
  end subroutine ao_eval_one

  !! Solve minimisation LAP on `Fa(1..nm, 1..nm)`.
  !!
  !! Brute-force (Narayana-Pandita next-permutation) for `nm ≤ SO3_AO_BF_THRESH`,
  !! Hungarian algorithm otherwise.
  !!
  !! @param nm         Problem size.
  !! @param Fa         Cost matrix (leading dimension SO3_AO_MAX_NMOL).
  !! @param perm_out   Output: optimal permutation `perm_out(ia) = ib` (1-indexed).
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
