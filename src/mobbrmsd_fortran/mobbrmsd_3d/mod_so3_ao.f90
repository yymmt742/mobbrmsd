!| Alternating-optimisation (AO) warmstart for the σ-SO3 B&B.
!!
!! Finds a good upper bound for
!! \(\max_{\sigma, R\in\text{SO}(3)} \sum_i \text{tr}[R C_{i,\sigma(i)}]\)
!! by alternating:
!!   1. Fix q (unit quaternion) -> evaluate `Fa(q)` -> solve min-LAP -> sigma
!!   2. Fix sigma → \(K_\text{tot} = \sum_i K[i,\sigma(i)]\) -> q = top eigenvector of `K_tot`
!!
!! 3-D specific: uses `build_K` and `eigh4` from `mod_constrained_rotation`.
!!
!! **Cxcov layout** (1-indexed, C column-major):
!!
!! The caller passes `Cxcov(*) = W(W_XCOV_BASE)`,
!! i.e. the xcov block of the working array starting at index 1.
!! Within `Cxcov`, each molecular species
!! ("kind") k occupies `kind_cl(k) * kind_nmol(k)` consecutive reals.
!! Kinds are stored contiguously in order k = 1 ,..., nkind.
!!
!! For kind k (with offset `koff = sum_{j<k} kind_cl(j)*kind_nmol(j)`):
!!   - `(mol ia, pos ib)` block base: `koff + (ib-1)*cl + (ia-1)*cb + 1`
!!   - Slot 0 (1-indexed position 1 of the block) = G (auto-correlation, unused here)
!!   - `Cij` for symmetry s: positions `koff + (ib-1)*cl + (ia-1)*cb + (s-1)*DD + 2`
!!     through `… + (s-1)*DD + 10`  (9 reals = 3×3, column-major)
!!
!! where `cb = kind_cb(k) = 1 + DD*kind_nsym(k)` and
!!       `cl = kind_cl(k) = kind_nmol(k) * cb`.
!!
!! **Working memory**:
!!
!! The caller allocates real and integer working memory via the memsize functions
!! and passes them as `Wr` and `Wi`.  The DFS stack area in the caller's W/S
!! arrays is uninitialized when AO runs and can be reused directly.
!!
module mod_so3_ao
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_dimspec_functions, only: DD
  use mod_constrained_rotation, only: build_K, eigh4, qtKq
  implicit none
  private
  public :: so3_ao_run
  public :: so3_ao_memsize_r
  public :: so3_ao_memsize_i

  !! LAP solver switch: brute-force (Narayana-Pandita) for nm <= this, Hungarian otherwise.
  integer(IK), parameter :: SO3_AO_BF_THRESH = 7_IK

contains

  !! Real working memory required by `so3_ao_run`.
  !!
  !! Returns `max_nmol² + 2*max_nmol + 6`:
  !!   - `Fa_k(max_nmol*max_nmol)` cost matrix
  !!   - `Wh(2*max_nmol + 6)` Hungarian working storage
  !!
  !! @param max_nmol  Maximum number of molecules in any single kind.
  pure function so3_ao_memsize_r(max_nmol) result(sz)
    integer(IK), intent(in) :: max_nmol
    integer(IK) :: sz
    sz = max_nmol * max_nmol + 2_IK * max_nmol + 6_IK
  end function so3_ao_memsize_r

  !! Integer working memory required by `so3_ao_run`.
  !!
  !! Returns `3*max_nmol + 2*ntot`:
  !!   - `perm_k(max_nmol)`, `perm_scr(max_nmol)`, `perm_b(max_nmol)` for LAP
  !!   - `perm_tmp(ntot)`, `perm_prev(ntot)` for convergence tracking
  !!
  !! @param max_nmol  Maximum number of molecules in any single kind.
  !! @param ntot      Total number of molecules across all kinds.
  pure function so3_ao_memsize_i(max_nmol, ntot) result(sz)
    integer(IK), intent(in) :: max_nmol, ntot
    integer(IK) :: sz
    sz = 3_IK * max_nmol + 2_IK * ntot
  end function so3_ao_memsize_i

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
  !! @param max_nmol        Maximum number of molecules in any single kind.
  !! @param Wr(*)           Real working memory; size `so3_ao_memsize_r(max_nmol)`.
  !! @param Wi(*)           Integer working memory; size `so3_ao_memsize_i(max_nmol, ntot)`.
  pure subroutine so3_ao_run(nkind, ntot, kind_off, kind_nmol, kind_nsym, &
                             kind_cb, kind_cl, Cxcov, max_ao, &
                             q_best, perm_best, val_best, max_nmol, Wr, Wi)
    integer(IK), intent(in)    :: nkind, ntot, max_ao, max_nmol
    integer(IK), intent(in)    :: kind_off(nkind), kind_nmol(nkind), kind_nsym(nkind)
    integer(IK), intent(in)    :: kind_cb(nkind), kind_cl(nkind)
    real(RK), intent(in)       :: Cxcov(*)
    real(RK), intent(out)      :: q_best(4), val_best
    integer(IK), intent(out)   :: perm_best(ntot)
    real(RK), intent(inout)    :: Wr(*)
    integer(IK), intent(inout) :: Wi(*)

    integer(IK) :: it, k, ia, ib, off_k, nmol_k, koff
    real(RK)    :: q_cur(4), q_new(4), q_cjg(4)
    real(RK)    :: K_tot(10), Kij(10), Cij(3, 3), lam4(4), V4(4, 4)
    real(RK)    :: val_new, val_lcl, W_e4(40)

    associate ( &
      Fa_k => Wr(1_IK:max_nmol * max_nmol), &
      Wh => Wr(max_nmol * max_nmol + 1_IK:max_nmol * max_nmol + 2_IK * max_nmol + 6_IK), &
      perm_k => Wi(1_IK:max_nmol), &
      perm_scr => Wi(max_nmol + 1_IK:2_IK * max_nmol), &
      perm_b => Wi(2_IK * max_nmol + 1_IK:3_IK * max_nmol), &
      perm_tmp => Wi(3_IK * max_nmol + 1_IK:3_IK * max_nmol + ntot), &
      perm_prev => Wi(3_IK * max_nmol + ntot + 1_IK:3_IK * max_nmol + 2_IK * ntot) &
      )

      q_cur = [RONE, RZERO, RZERO, RZERO]
      q_best = [RONE, RZERO, RZERO, RZERO]
      val_lcl = -RHUGE
      do ia = 1, ntot; perm_best(ia) = ia; end do
      do ia = 1, ntot; perm_prev(ia) = -1_IK; end do

      do it = 1, max_ao
        q_cjg = q_cur; q_cjg(2:4) = -q_cjg(2:4) ! conjugate quaternion
        K_tot = RZERO
        koff = 0_IK                             ! running xcov offset for kind k

        do k = 1, nkind
          off_k = kind_off(k)
          nmol_k = kind_nmol(k)

          ! --- Step 1: evaluate Fa and solve LAP for kind k ---
          call ao_fa_eval(nmol_k, max_nmol, kind_cb(k), kind_cl(k), kind_nsym(k), &
                          Cxcov(koff + 1), q_cjg, Fa_k(1))
          call ao_lap_min(nmol_k, max_nmol, Fa_k(1), Wh, perm_k, perm_scr, perm_b)

          ! --- Step 2: accumulate K_tot using s=1 Cij for selected perm ---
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

        call eigh4(K_tot, lam4, V4, W_e4)
        q_new = V4(:, 4); if (q_new(1) < RZERO) q_new = -q_new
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

    end associate

    val_best = val_lcl
  end subroutine so3_ao_run

  !---------------------------------------------------------------------
  ! Private helpers
  !---------------------------------------------------------------------

  !! Evaluate `Fa_out(ia, ib) = -max_s q_c^T K_{ia,ib,s} q_c` for all `ia, ib` in `1..nmol`.
  !!
  !! @param nmol       Number of molecules of this kind.
  !! @param max_nmol   Leading dimension of Fa_out.
  !! @param cb         Mol stride in `Ck`: `cb = 1 + DD*nsym`.
  !! @param cl         Pos stride in `Ck`: `cl = nmol * cb`.
  !! @param nsym       Number of symmetry variants.
  !! @param Ck(*)      Kind k's xcov block (`Ck(1)` = G for the first mol-pos pair).
  !! @param q_c(4)     Conjugate quaternion for the current iterate.
  !! @param Fa_out     Output cost matrix, shape `(max_nmol, max_nmol)`.
  pure subroutine ao_fa_eval(nmol, max_nmol, cb, cl, nsym, Ck, q_c, Fa_out)
    integer(IK), intent(in)  :: nmol, max_nmol, cb, cl, nsym
    real(RK), intent(in)  :: Ck(*)
    real(RK), intent(in)  :: q_c(4)
    real(RK), intent(out) :: Fa_out(max_nmol, max_nmol)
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

  !! Evaluate `q_c^T K(Cij) q_c` for a single covariance matrix `Cij`.
  !!
  !! @param Cij(3,3)  Cross-covariance matrix for one (mol, pos, sym) triple.
  !! @param q_c(4)    Quaternion (typically the conjugate of the current iterate).
  !! @param val       Output: `q_c^T K(Cij) q_c`.
  pure subroutine ao_eval_one(Cij, q_c, val)
    real(RK), intent(in)  :: Cij(3, 3), q_c(4)
    real(RK), intent(out) :: val
    real(RK)              :: Kij(10)
    call build_K(Cij, Kij)
    val = qtKq(Kij, q_c)
  end subroutine ao_eval_one

  !! Solve minimisation LAP on `Fa(1..nm, 1..nm)` with leading dimension `max_nmol`.
  !!
  !! Brute-force (Narayana-Pandita next-permutation) for `nm ≤ SO3_AO_BF_THRESH`,
  !! Hungarian algorithm otherwise.
  !!
  !! @param nm         Problem size.
  !! @param max_nmol   Leading dimension of Fa.
  !! @param Fa         Cost matrix `(max_nmol, max_nmol)`; modified on Hungarian path.
  !! @param Wh(2*nm+6) Hungarian working memory from caller.
  !! @param perm_out(nm)  Output: optimal permutation `perm_out(ia) = ib` (1-indexed).
  !! @param perm_scr(nm)  Scratch permutation for brute-force enumeration.
  !! @param perm_b(nm)    Best permutation buffer for brute-force enumeration.
  pure subroutine ao_lap_min(nm, max_nmol, Fa, Wh, perm_out, perm_scr, perm_b)
    integer(IK), intent(in)    :: nm, max_nmol
    real(RK), intent(inout)    :: Fa(max_nmol, max_nmol)
    real(RK), intent(inout)    :: Wh(2 * nm + 6)
    integer(IK), intent(out)   :: perm_out(nm)
    integer(IK), intent(inout) :: perm_scr(nm), perm_b(nm)
    integer(IK) :: i, j, ia, tmp_p
    real(RK)    :: cost, best_cost
    real(RK)    :: Fa_c(nm, nm)
    logical     :: done

    if (nm > SO3_AO_BF_THRESH) then
      do j = 1, nm; do i = 1, nm; Fa_c(i, j) = Fa(i, j); end do; end do
      call ao_lap_perm(nm, Fa_c, Wh, perm_out)
      return
    end if

    do ia = 1, nm; perm_scr(ia) = ia; end do
    best_cost = RHUGE; done = .false.
    do while (.not. done)
      cost = RZERO
      do ia = 1, nm; cost = cost + Fa(ia, perm_scr(ia)); end do
      if (cost < best_cost) then
        best_cost = cost; perm_b(1:nm) = perm_scr(1:nm)
      end if
      i = nm - 1
      do while (i >= 1)
        if (perm_scr(i) < perm_scr(i + 1)) exit; i = i - 1
      end do
      if (i < 1) then
        done = .true.
      else
        j = nm
        do while (perm_scr(j) <= perm_scr(i)); j = j - 1; end do
        tmp_p = perm_scr(i); perm_scr(i) = perm_scr(j); perm_scr(j) = tmp_p
        ia = i + 1; j = nm
        do while (ia < j)
          tmp_p = perm_scr(ia); perm_scr(ia) = perm_scr(j); perm_scr(j) = tmp_p
          ia = ia + 1; j = j - 1
        end do
      end if
    end do
    perm_out(1:nm) = perm_b(1:nm)
  end subroutine ao_lap_min

  !! Hungarian LAP with permutation output for square nm×nm cost matrix.
  !! Private to this module; avoids gfortran 10.x cross-module IMPLICIT_PURE bug.
  pure subroutine ao_lap_perm(nm, Fa, Wh, perm_out)
    integer(IK), intent(in)  :: nm
    real(RK), intent(inout)  :: Fa(nm, nm)
    real(RK), intent(inout)  :: Wh(2_IK * nm + 6_IK)
    integer(IK), intent(out) :: perm_out(nm)
    ! VLA within private subroutine of same module: no cross-module import, no gfortran bug.
    integer(IK)              :: iw(3_IK * (nm + 1_IK))
    integer(IK)              :: j
    if (nm == 0_IK) then; Wh(1) = RZERO; return; end if
    call ao_get_piv(nm, nm, Fa, iw(1), iw(nm + 2), iw(2_IK * nm + 3_IK), &
                    Wh(5), Wh(nm + 5), Wh(2), Wh(3), Wh(4), Wh(1))
    perm_out(1:nm) = 0_IK
    do j = 1, nm
      if (iw(j) >= 1_IK .and. iw(j) <= nm) perm_out(iw(j)) = j
    end do
  end subroutine ao_lap_perm

  !! SSSP-based min-LAP inner kernel for m×n cost matrix (m≤n, 1-indexed columns).
  !! Pure copy of get_piv from mod_Hungarian; private to avoid cross-module import.
  pure subroutine ao_get_piv(m, n, C, piv, is_visited, prv, y, cij, minc, edge, cedg, res)
    integer(IK), intent(in)    :: m, n
    real(RK), intent(in)       :: C(m, n)
    integer(IK), intent(inout) :: piv(*), is_visited(*), prv(*)
    real(RK), intent(inout)    :: y(*), cij(*), minc, edge, cedg, res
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
        if (ic == -1_IK) then; res = RHUGE; exit j_loop; end if
      end do
      do concurrent(i=1:n); if (i /= ic) cij(i) = MIN(cij(i), cij(ic)); end do
      do concurrent(i=1:n); y(i) = y(i) + cij(i); end do
      res = res + y(ic)
      do while (ic /= l); i = prv(ic); piv(ic) = piv(i); ic = i; end do
    end do j_loop
  end subroutine ao_get_piv

end module mod_so3_ao
