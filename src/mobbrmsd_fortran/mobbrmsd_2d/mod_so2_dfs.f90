!| Pure DFS helper operations for the σ+θ SO2 B&B.
!!
!!  Provides stack layout constants and helper subroutines for `mod_so3_bb` (2D),
!!  mirroring `mod_so3_dfs` (3D) for the 2D setting.
!!
!!  **W/S layout (joint σ+θ DFS):**
!!
!!  Real stack: `SO2_DFS_MAX_STK` frames of `SO2_DFS_RFRAME` reals each.
!!  Frame i (1-indexed) starts at `w_dfs + (i-1)*SO2_DFS_RFRAME + 1` in W.
!!  Within a frame (all 0-based offsets):
!!    - `SO2_DFS_RO_THETA_LO` (offset 0): θ lower bound of the rotation interval
!!    - `SO2_DFS_RO_THETA_HI` (offset 1): θ upper bound
!!    - `SO2_DFS_RO_APREF`    (offset 2): A_pref = Σ A_{i,σ(i)} for assigned molecules
!!    - `SO2_DFS_RO_BPREF`    (offset 3): B_pref = Σ B_{i,σ(i)} for assigned molecules
!!    - `SO2_DFS_RO_FA`       (offset 4): Fa(n_rem, n_rem) stored column-major; unused if fa_ok=0
!!
!!  Integer stack: `S(s_dfs+1)` = stkp; then `SO2_DFS_MAX_STK` frames of `SO2_DFS_IFRAME` ints.
!!  Frame i starts at `s_dfs + 2 + (i-1)*SO2_DFS_IFRAME` in S (1-indexed).
!!  Within a frame (all 0-based offsets):
!!    - `SO2_DFS_IO_NREM` (offset 0): n_rem (remaining unassigned molecules)
!!    - `SO2_DFS_IO_SLVL` (offset 1): slvl (sigma level = number of σ-assignments made)
!!    - `SO2_DFS_IO_FAOK` (offset 2): fa_ok (1 = Fa valid, 0 = needs recompute)
!!    - `SO2_DFS_IO_THDP` (offset 3): thdp (θ-bisection depth)
!!    - `SO2_DFS_IO_REMM` (offset 4):         rem_m(SO2_DFS_MAX_NM) molecule indices
!!    - `SO2_DFS_IO_REMP` (offset 4+MAX_NM):  rem_p(SO2_DFS_MAX_NM) position indices
!!    - `SO2_DFS_IO_PERM` (offset 4+2*MAX_NM): perm(SO2_DFS_MAX_NM)  full permutation
module mod_so2_dfs
  use mod_params, only: IK, RK, RZERO, RHUGE
  implicit none
  private

  !--- DFS stack dimension parameters ---

  !! Maximum DFS stack depth.  512 gives a comfortable safety margin.
  integer(IK), parameter, public :: SO2_DFS_MAX_STK = 512_IK

  !! Maximum number of molecules (permutation slots) the DFS can handle.
  integer(IK), parameter, public :: SO2_DFS_MAX_NM  = 20_IK

  !! Real slots per DFS frame:
  !! 4 header (θ_lo, θ_hi, A_pref, B_pref) + MAX_NM² (Fa matrix) = 4 + 400 = 404
  integer(IK), parameter, public :: SO2_DFS_RFRAME = &
      4_IK + SO2_DFS_MAX_NM * SO2_DFS_MAX_NM

  !! Integer slots per DFS frame:
  !! 4 header (n_rem, slvl, fa_ok, thdp) + 3*MAX_NM (rem_m, rem_p, perm) = 4 + 60 = 64
  integer(IK), parameter, public :: SO2_DFS_IFRAME = 4_IK + 3_IK * SO2_DFS_MAX_NM

  !! Real offsets (0-based) within a frame.
  integer(IK), parameter, public :: SO2_DFS_RO_THETA_LO = 0_IK
  integer(IK), parameter, public :: SO2_DFS_RO_THETA_HI = 1_IK
  integer(IK), parameter, public :: SO2_DFS_RO_APREF    = 2_IK
  integer(IK), parameter, public :: SO2_DFS_RO_BPREF    = 3_IK
  integer(IK), parameter, public :: SO2_DFS_RO_FA       = 4_IK

  !! Integer offsets (0-based) within a frame.
  integer(IK), parameter, public :: SO2_DFS_IO_NREM = 0_IK
  integer(IK), parameter, public :: SO2_DFS_IO_SLVL = 1_IK
  integer(IK), parameter, public :: SO2_DFS_IO_FAOK = 2_IK
  integer(IK), parameter, public :: SO2_DFS_IO_THDP = 3_IK
  integer(IK), parameter, public :: SO2_DFS_IO_REMM = 4_IK
  integer(IK), parameter, public :: SO2_DFS_IO_REMP = 4_IK + SO2_DFS_MAX_NM
  integer(IK), parameter, public :: SO2_DFS_IO_PERM = 4_IK + 2_IK * SO2_DFS_MAX_NM

  public :: so2_dfs_memsize_r, so2_dfs_memsize_i
  public :: so2_interval_max
  public :: dfs_select_mol, dfs_delete_row, dfs_delete_col

contains

  !! Real workspace for DFS stack (after xcov area in W).
  !! Returns SO2_DFS_MAX_STK * SO2_DFS_RFRAME = 206848.
  pure function so2_dfs_memsize_r() result(sz)
    integer(IK) :: sz
    sz = SO2_DFS_MAX_STK * SO2_DFS_RFRAME
  end function so2_dfs_memsize_r

  !! Integer workspace for DFS stack (after best-perm area in S).
  !! Includes 1 slot for the stack pointer (stkp), then SO2_DFS_MAX_STK frames.
  !! Returns 1 + SO2_DFS_MAX_STK * SO2_DFS_IFRAME = 32769.
  pure function so2_dfs_memsize_i() result(sz)
    integer(IK) :: sz
    sz = 1_IK + SO2_DFS_MAX_STK * SO2_DFS_IFRAME
  end function so2_dfs_memsize_i

  !! Interval upper bound: max_{θ ∈ [θ₁, θ₂]} (A cosθ + B sinθ).
  !!
  !!   = √(A²+B²)                               if φ := atan2(B,A) ∈ [θ₁, θ₂] (mod 2π)
  !!     max(A cosθ₁ + B sinθ₁, A cosθ₂ + B sinθ₂)  otherwise
  pure function so2_interval_max(theta1, theta2, A, B) result(res)
    real(RK), intent(in) :: theta1, theta2, A, B
    real(RK) :: res, R, phi, phi_n, f1, f2
    real(RK), parameter :: TWO_PI = 6.283185307179586476925286766559_RK
    R = SQRT(A*A + B*B)
    if (R < TINY(R)) then; res = RZERO; return; end if
    phi = ATAN2(B, A)
    phi_n = phi
    if (phi_n < theta1) phi_n = phi_n + TWO_PI
    if (phi_n <= theta2) then
      res = R
    else
      f1 = A*COS(theta1) + B*SIN(theta1)
      f2 = A*COS(theta2) + B*SIN(theta2)
      res = MAX(f1, f2)
    end if
  end function so2_interval_max

  !! Select the row with maximum (max - min) spread across its n columns.
  !! Ties broken by lowest row index.  Returns `mol_idx` in `1..n`.
  pure subroutine dfs_select_mol(n, n_ld, fa, mol_idx)
    integer(IK), intent(in)  :: n, n_ld
    real(RK),    intent(in)  :: fa(n_ld, *)
    integer(IK), intent(out) :: mol_idx
    integer(IK) :: ia
    real(RK)    :: sprd, max_sprd
    mol_idx  = 1_IK
    max_sprd = -RHUGE
    do ia = 1, n
      sprd = MAXVAL(fa(ia, 1:n)) - MINVAL(fa(ia, 1:n))
      if (sprd > max_sprd) then
        max_sprd = sprd; mol_idx = ia
      end if
    end do
  end subroutine dfs_select_mol

  !! Delete row `mol_idx` from `fa_in(n_ld,*)[1..n, 1..n]` into `fa_out(n_ld,*)[1..n-1, 1..n]`.
  pure subroutine dfs_delete_row(n, n_ld, fa_in, mol_idx, fa_out)
    integer(IK), intent(in)  :: n, n_ld, mol_idx
    real(RK),    intent(in)  :: fa_in(n_ld, *)
    real(RK),    intent(out) :: fa_out(n_ld, *)
    integer(IK) :: ia, ia_l
    ia_l = 0_IK
    do ia = 1, n
      if (ia == mol_idx) cycle
      ia_l = ia_l + 1_IK
      fa_out(ia_l, 1:n) = fa_in(ia, 1:n)
    end do
  end subroutine dfs_delete_row

  !! Delete column `ib` from `fa_in(n_ld,*)[1..n_row, 1..n]` into `fa_out(n_ld,*)[1..n_row, 1..n-1]`.
  pure subroutine dfs_delete_col(n_row, n, n_ld, fa_in, ib, fa_out)
    integer(IK), intent(in)  :: n_row, n, n_ld, ib
    real(RK),    intent(in)  :: fa_in(n_ld, *)
    real(RK),    intent(out) :: fa_out(n_ld, *)
    integer(IK) :: jj, ib_l
    ib_l = 0_IK
    do jj = 1, n
      if (jj == ib) cycle
      ib_l = ib_l + 1_IK
      fa_out(1:n_row, ib_l) = fa_in(1:n_row, jj)
    end do
  end subroutine dfs_delete_col

end module mod_so2_dfs
