!| Constraint-set (CS) operations for the σ-SO3 B&B.
!
!  The constraint set is a conjunction of halfplane constraints on S^3:
!    CS = { q ∈ S^3 : n_k · q ≥ 0  for k = 1..n_cs }
!
!  This module provides the pure subroutine `so3_cs_build_fa` which
!  computes the assignment cost matrix:
!    Fa(ia, ib) = max_s  constrained_upper(K_{rem_m(ia), rem_p(ib), s}, CS)
!  Cross-kind entries are zero (they are never valid assignments).
!
!  All routines are `pure` (no I/O, no SAVE).
!  3-D specific: uses mod_constrained_rotation.
module mod_so3_cs
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_dimspec_functions, only: DD
  use mod_constrained_rotation, only: build_K, eigh4, constrained_upper_flat
  implicit none
  private
  public :: so3_cs_build_fa
  public :: so3_cs_halfplane_nrm
  public :: so3_cs_radial_nrm

contains

  !| Build assignment matrix Fa for the given constraint set.
  !
  !  Fa_out(ia, ib) = max_{s=1..nsym_k} constrained_upper(K_{rem_m(ia), rem_p(ib), s}, CS)
  !
  !  where:
  !   - rem_m(ia): global molecule index (1-indexed, across all kinds)
  !   - rem_p(ib): global position index
  !   - flat_kind(*), flat_local(*): map global index → kind, local-within-kind index
  !   - CS is defined by n_cs halfplanes, normals(4, 1:n_cs)
  !   - fa_out(1:n_rem, 1:n_rem) is filled; only the n_ld-strided first dimension is used.
  !
  !  Cross-kind pairs (flat_kind(rem_m(ia)) /= flat_kind(rem_p(ib))) are left as RZERO.
  pure subroutine so3_cs_build_fa(n_rem, n_ld, rem_m, rem_p, normals, n_cs, &
                                    flat_kind, flat_local, nkind, &
                                    kind_woff, kind_cb, kind_cl, kind_nsym, &
                                    W, tol, fa_out)
    integer(IK), intent(in)  :: n_rem, n_ld
    integer(IK), intent(in)  :: rem_m(n_rem), rem_p(n_rem)
    real(RK),    intent(in)  :: normals(4, *)
    integer(IK), intent(in)  :: n_cs
    integer(IK), intent(in)  :: flat_kind(*), flat_local(*)
    integer(IK), intent(in)  :: nkind
    integer(IK), intent(in)  :: kind_woff(nkind), kind_cb(nkind), kind_cl(nkind)
    integer(IK), intent(in)  :: kind_nsym(nkind)
    real(RK),    intent(in)  :: W(*), tol
    real(RK),    intent(out) :: fa_out(n_ld, *)

    integer(IK) :: ia, ib, ig_m, ig_p, ka, kb, ia_loc, ib_loc
    integer(IK) :: woff, cb, cl, nsym, s, addr
    real(RK)    :: Cij(3, 3), Kij(4, 4), lam(4), V(4, 4), cu, val_max

    do ib = 1, n_rem
      fa_out(1:n_rem, ib) = RZERO
    end do

    do ib = 1, n_rem
      ig_p   = rem_p(ib)
      kb     = flat_kind(ig_p)
      ib_loc = flat_local(ig_p)
      do ia = 1, n_rem
        ig_m = rem_m(ia)
        ka   = flat_kind(ig_m)
        if (ka /= kb) cycle
        ia_loc = flat_local(ig_m)
        woff = kind_woff(ka); cb = kind_cb(ka); cl = kind_cl(ka); nsym = kind_nsym(ka)
        val_max = -RHUGE
        do s = 1, nsym
          addr = woff + cl*(ib_loc - 1) + cb*(ia_loc - 1) + DD*(s - 1) + 1
          Cij  = RESHAPE(W(addr:addr + 8), [3, 3])
          call build_K(Cij, Kij)
          call eigh4(Kij, lam, V)
          call constrained_upper_flat(Kij, lam, V, normals(1, 1), n_cs, tol, cu)
          if (cu > val_max) val_max = cu
        end do
        fa_out(ia, ib) = val_max
      end do
    end do
  end subroutine so3_cs_build_fa

  !| Compute halfplane normal for axis-aligned CS split.
  !  nrm = e_{f_ax} * (+1 if sign_plus, -1 otherwise).
  pure subroutine so3_cs_halfplane_nrm(f_ax, sign_plus, nrm)
    integer(IK), intent(in)  :: f_ax
    logical,     intent(in)  :: sign_plus
    real(RK),    intent(out) :: nrm(4)
    nrm = RZERO
    nrm(f_ax) = merge(RONE, -RONE, sign_plus)
  end subroutine so3_cs_halfplane_nrm

  !| Compute radial (SB) halfplane normal from a quaternion direction.
  !  Normalizes qdir, ensures positive first component,
  !  returns +nnrm (sign_plus=.true.) or -nnrm (sign_plus=.false.).
  pure subroutine so3_cs_radial_nrm(qdir, sign_plus, nrm)
    real(RK), intent(in)  :: qdir(4)
    logical,  intent(in)  :: sign_plus
    real(RK), intent(out) :: nrm(4)
    real(RK) :: nnrm(4), r
    nnrm = qdir
    if (nnrm(1) < RZERO) nnrm = -nnrm
    r = SQRT(SUM(nnrm**2))
    if (r > 1.0E-14_RK) nnrm = nnrm / r
    nrm = merge(nnrm, -nnrm, sign_plus)
  end subroutine so3_cs_radial_nrm

end module mod_so3_cs
