!| Constraint-set (CS) operations for the σ-SO3 B&B.
!
!  The constraint set CS is a conjunction of halfplane constraints on S^3:
!
!  \[ \mathrm{CS} = \{ q \in S^3 \mid n_k \cdot q \geq 0,\; k = 1 \ldots n_{\mathrm{cs}} \} \]
!
!  This module provides:
!    - `so3_cs_build_fa` – build the assignment cost matrix
!      \( F_a(i_a, i_b) = \max_s \mathrm{cu}(K(C_{i_a,i_b,s}), \mathrm{CS}) \)
!    - `so3_cs_halfplane_nrm` – axis-aligned halfplane normal
!    - `so3_cs_radial_nrm` – normalised radial (SB) halfplane normal
!    - `so3_cs_normals_size` – required storage for a normals array
!
!  All routines are `pure` (no I/O, no SAVE).
!  3-D specific: uses `mod_constrained_rotation`.
!
!  **Cxcov layout** (1-indexed, Fortran column-major):
!
!  `Cxcov(*)` is the cross-covariance block of the caller's working array.
!  For each molecule kind k, `kind_woff(k)` is the 1-indexed start of kind k in `Cxcov`.
!  Within kind k (`cb = kind_cb(k)`, `cl = kind_cl(k)`, `nsym = kind_nsym(k)`):
!
!  \[ C_{i_a, i_b, s} = \mathrm{Cxcov}(\mathrm{woff} + (i_b-1) \cdot \mathrm{cl}
!     + (i_a-1) \cdot \mathrm{cb} + (s-1) \cdot \mathrm{DD} + 1 : \ldots + \mathrm{DD}) \]
!
!  where `cb = 1 + DD * nsym` and `cl = nmol * cb`.
module mod_so3_cs
  use mod_params, only: IK, RK, RZERO, RONE, RHUGE
  use mod_dimspec_functions, only: DD
  use mod_constrained_rotation, only: build_K, eigh4_K10, constrained_upper_flat
  implicit none
  private
  public :: so3_cs_build_fa
  public :: so3_cs_halfplane_nrm
  public :: so3_cs_radial_nrm
  public :: so3_cs_normals_size

contains

  !| Returns the number of real elements needed for `max_n_cs` halfplane normals.
  !
  !  The normals array has layout `normals(4, max_n_cs)`.
  !  Callers pre-allocate `Wnorm(1 : so3_cs_normals_size(max_n_cs))` and use it
  !  as `normals(4, *)`.
  !
  !  @param max_n_cs  Maximum number of halfplane constraints.
  !  @return          Number of `real(RK)` elements: `4 * max_n_cs`.
  pure function so3_cs_normals_size(max_n_cs) result(sz)
    integer(IK), intent(in) :: max_n_cs
    integer(IK)             :: sz
    sz = 4_IK * max_n_cs
  end function so3_cs_normals_size

  !| Build the assignment cost matrix Fa for a given constraint set.
  !
  !  Computes
  !  \[ F_a(i_a, i_b) = \max_{s=1}^{n_{\mathrm{sym},k}}
  !     \mathrm{cu}\!\left( K\!\left( C_{i_a, i_b, s} \right), \mathrm{CS} \right) \]
  !  for every same-kind pair \((i_a, i_b)\), setting cross-kind entries to zero.
  !
  !  The inner computation is delegated to the private routine `cs_mol_pair_upper`,
  !  which receives each \( C_{i_a, i_b, s} \) as an individual flat array `Cflat(DD)`.
  !  Address arithmetic (`addr`) is performed at the call site via `associate` blocks.
  !
  !  @param n_rem      Number of remaining (unassigned) molecules.
  !  @param n_ld       Leading dimension of `fa_out`.
  !  @param rem_m      Global molecule indices for the remaining rows (1-indexed).
  !  @param rem_p      Global position indices for the remaining columns (1-indexed).
  !  @param normals    Halfplane normals `normals(4, n_cs)`.
  !  @param n_cs       Number of halfplane constraints.
  !  @param flat_kind  Map: global molecule index → kind index.
  !  @param flat_local Map: global molecule index → local-within-kind index.
  !  @param nkind      Number of molecule kinds.
  !  @param kind_woff  Per-kind starting offset in `Cxcov` (1-indexed).
  !  @param kind_cb    Per-kind column-block stride (`1 + DD * nsym`).
  !  @param kind_cl    Per-kind column length (`kind_cb * nmol`).
  !  @param kind_nsym  Per-kind number of symmetry operations.
  !  @param Cxcov      Cross-covariance block; kind k occupies `Cxcov(kind_woff(k) : ...)`.
  !  @param tol        Numerical tolerance for `constrained_upper_flat`.
  !  @param fa_out     Output `fa_out(n_ld, *)`, written for rows and cols `1..n_rem`.
  pure subroutine so3_cs_build_fa(n_rem, n_ld, rem_m, rem_p, normals, n_cs, &
                                    flat_kind, flat_local, nkind, &
                                    kind_woff, kind_cb, kind_cl, kind_nsym, &
                                    Cxcov, tol, fa_out)
    integer(IK), intent(in)  :: n_rem, n_ld
    integer(IK), intent(in)  :: rem_m(n_rem), rem_p(n_rem)
    real(RK),    intent(in)  :: normals(4, *)
    integer(IK), intent(in)  :: n_cs
    integer(IK), intent(in)  :: flat_kind(*), flat_local(*)
    integer(IK), intent(in)  :: nkind
    integer(IK), intent(in)  :: kind_woff(nkind), kind_cb(nkind), kind_cl(nkind)
    integer(IK), intent(in)  :: kind_nsym(nkind)
    real(RK),    intent(in)  :: Cxcov(*)
    real(RK),    intent(in)  :: tol
    real(RK),    intent(out) :: fa_out(n_ld, *)

    integer(IK) :: ia, ib, ig_m, ig_p, ka, kb, ia_loc, ib_loc, addr, s
    real(RK)    :: cu, val_max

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
        associate(woff => kind_woff(ka), cb => kind_cb(ka), &
                  cl   => kind_cl(ka),   nsym => kind_nsym(ka))
          val_max = -RHUGE
          do s = 1, nsym
            addr = woff + cl*(ib_loc - 1) + cb*(ia_loc - 1) + DD*(s - 1) + 1
            associate(Cflat => Cxcov(addr : addr + DD - 1))
              call cs_mol_pair_upper(Cflat, normals, n_cs, tol, cu)
            end associate
            if (cu > val_max) val_max = cu
          end do
        end associate
        fa_out(ia, ib) = val_max
      end do
    end do
  end subroutine so3_cs_build_fa

  !| Compute the halfplane normal for an axis-aligned CS split.
  !
  !  Returns \( +e_{f_{\mathrm{ax}}} \) when `sign_plus = .true.`, and
  !  \( -e_{f_{\mathrm{ax}}} \) otherwise, where \( e_j \) is the \( j \)-th
  !  standard basis vector of \( \mathbb{R}^4 \).
  !
  !  @param f_ax      Axis index (1–4) selecting the standard basis vector.
  !  @param sign_plus If `.true.`, the positive halfspace; negative otherwise.
  !  @param nrm       Output: unit halfplane normal.
  pure subroutine so3_cs_halfplane_nrm(f_ax, sign_plus, nrm)
    integer(IK), intent(in)  :: f_ax
    logical,     intent(in)  :: sign_plus
    real(RK),    intent(out) :: nrm(4)
    nrm = RZERO
    nrm(f_ax) = merge(RONE, -RONE, sign_plus)
  end subroutine so3_cs_halfplane_nrm

  !| Compute the radial (Stern-Brocot) halfplane normal from a quaternion direction.
  !
  !  Normalises `qdir`, flips it so its first component is non-negative (accounting
  !  for the antipodal identification \( q \sim -q \) on \( S^3 \)), then returns
  !  `+nnrm` (`sign_plus = .true.`) or `-nnrm` (`sign_plus = .false.`).
  !
  !  @param qdir       Input quaternion direction (need not be unit).
  !  @param sign_plus  Sign of the returned normal.
  !  @param nrm        Output: normalised halfplane normal.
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

  !| Evaluate the constrained upper bound for one molecule pair and one symmetry op.
  !
  !  Receives the flattened cross-covariance `Cflat(DD)` = \( C_{i_a, i_b, s} \)
  !  as an individual argument (no address arithmetic inside this routine).
  !  Builds the \( 4 \times 4 \) K matrix, computes its eigendecomposition, then
  !  delegates to `constrained_upper_flat`.
  !
  !  @param Cflat    Flattened \( 3 \times 3 \) cross-covariance, length `DD = 9`.
  !  @param normals  Halfplane normals `normals(4, n_cs)`.
  !  @param n_cs     Number of active halfplane constraints (0 for unconstrained).
  !  @param tol      Numerical tolerance for `constrained_upper_flat`.
  !  @param cu       Output: constrained upper bound value.
  pure subroutine cs_mol_pair_upper(Cflat, normals, n_cs, tol, cu)
    real(RK),    intent(in)  :: Cflat(DD)
    real(RK),    intent(in)  :: normals(4, *)
    integer(IK), intent(in)  :: n_cs
    real(RK),    intent(in)  :: tol
    real(RK),    intent(out) :: cu
    real(RK) :: Cij(3, 3), Kij(10), lam(4), V(4, 4), W_e4(40), W_cu(95), cs_pad(4, 6)
    Cij = RESHAPE(Cflat, [3, 3])
    call build_K(Cij, Kij)
    call eigh4_K10(Kij, lam, V, W_e4)
    cs_pad = RZERO
    cs_pad(:, 1:min(n_cs, 6_IK)) = normals(:, 1:min(n_cs, 6_IK))
    call constrained_upper_flat(Kij, lam, V, &
        cs_pad(:,1), cs_pad(:,2), cs_pad(:,3), cs_pad(:,4), cs_pad(:,5), cs_pad(:,6), &
        RZERO, RONE, tol, cu, W_cu)
  end subroutine cs_mol_pair_upper

end module mod_so3_cs
