!| Pure DFS helper operations for the σ-SO3 B&B sigma-branching step.
!!
!!  These routines manipulate the assignment cost matrix Fa during sigma-DFS:
!!    - `dfs_select_mol`: choose the molecule (row) with maximum Fa spread for branching.
!!    - `dfs_delete_row`: remove a row from Fa (after selecting a molecule to branch on).
!!    - `dfs_delete_col`: remove a column from Fa (after assigning a position).
!!
!!  Also exposes DFS stack dimension parameters and W/S layout constants used by
!!  `mod_bb_list_so3` to store the DFS stack in the caller-supplied W (real) and
!!  S (integer) working-memory arrays.  The layout is:
!!
!!  **Real stack (W):** `SO3_DFS_MAX_STK` frames of `SO3_DFS_RFRAME` reals each.
!!  Frame i (1-indexed) starts at `w_dfs + (i-1)*SO3_DFS_RFRAME + 1` in W.
!!  Within a frame the sub-arrays are, in order:
!!    - normals `(4, n_cs)` — packed as `4*SO3_DFS_MAX_CS` slots (offset 0)
!!    - K_pref `(4, 4)` — 16 slots (offset `SO3_DFS_RO_KPREF`)
!!    - Fa `(n_rem, n_rem)` — up to `MAX_NM²` slots (offset `SO3_DFS_RO_FA`)
!!
!!  **Integer stack (S):** `S(s_dfs+1)` = stkp (stack pointer); then
!!  `SO3_DFS_MAX_STK` frames of `SO3_DFS_IFRAME` ints each.
!!  Frame i starts at `s_dfs + 2 + (i-1)*SO3_DFS_IFRAME` in S (1-indexed).
!!  Within a frame: `n_cs`, `so3dep`, `n_rem`, `slvl`, `fa_ok`,
!!  `rem_m(MAX_NM)`, `rem_p(MAX_NM)`, `perm(MAX_NM)`.
!!
!!  All helper subroutines are `pure` (no I/O, no SAVE).
!!  The leading-dimension `n_ld` is passed explicitly so callers can pass
!!  large fixed-size arrays (e.g., `Fa(MAX_NMOL, MAX_NMOL)`) directly.
module mod_so3_dfs
  use mod_params, only: IK, RK, RHUGE
  implicit none
  private

  !--- DFS stack dimension parameters ---

  !! Maximum DFS stack depth.  Theoretical worst case for n_mol=20 is ~246;
  !! 512 gives a comfortable safety margin at a fixed allocation cost.
  integer(IK), parameter, public :: SO3_DFS_MAX_STK = 512_IK

  !! Maximum number of constraint-set normals per DFS frame.
  !! 68 = number of vertices of the rhombicosidodecahedron used in SB subdivision.
  integer(IK), parameter, public :: SO3_DFS_MAX_CS  = 68_IK

  !! Maximum number of molecules (permutation slots) the DFS can handle.
  integer(IK), parameter, public :: SO3_DFS_MAX_NM  = 20_IK

  !! Real slots per DFS frame:
  !! `normals(4, MAX_CS)` + `K_pref(4,4)` + `Fa(MAX_NM, MAX_NM)` = 4*68 + 16 + 400 = 688
  integer(IK), parameter, public :: SO3_DFS_RFRAME = &
      4_IK*SO3_DFS_MAX_CS + 16_IK + SO3_DFS_MAX_NM*SO3_DFS_MAX_NM

  !! Integer slots per DFS frame:
  !! `n_cs(1)` + `so3dep(1)` + `n_rem(1)` + `slvl(1)` + `fa_ok(1)`
  !! + `rem_m(MAX_NM)` + `rem_p(MAX_NM)` + `perm(MAX_NM)` = 5 + 3*20 = 65
  integer(IK), parameter, public :: SO3_DFS_IFRAME = 5_IK + 3_IK*SO3_DFS_MAX_NM

  !! Real offset (0-based) of K_pref within a frame: `4*SO3_DFS_MAX_CS` = 272.
  integer(IK), parameter, public :: SO3_DFS_RO_KPREF = 4_IK*SO3_DFS_MAX_CS

  !! Real offset (0-based) of Fa within a frame: `4*SO3_DFS_MAX_CS + 16` = 288.
  integer(IK), parameter, public :: SO3_DFS_RO_FA    = 4_IK*SO3_DFS_MAX_CS + 16_IK

  !! Integer offset (0-based) of `n_cs` within a frame.
  integer(IK), parameter, public :: SO3_DFS_IO_NCS  = 0_IK

  !! Integer offset (0-based) of `so3dep` (Stern-Brocot depth) within a frame.
  integer(IK), parameter, public :: SO3_DFS_IO_SD   = 1_IK

  !! Integer offset (0-based) of `n_rem` (remaining molecules) within a frame.
  integer(IK), parameter, public :: SO3_DFS_IO_NREM = 2_IK

  !! Integer offset (0-based) of `slvl` (sigma level) within a frame.
  integer(IK), parameter, public :: SO3_DFS_IO_SLVL = 3_IK

  !! Integer offset (0-based) of `fa_ok` (Fa validity flag) within a frame.
  integer(IK), parameter, public :: SO3_DFS_IO_FAOK = 4_IK

  !! Integer offset (0-based) of the `rem_m` array start within a frame.
  integer(IK), parameter, public :: SO3_DFS_IO_REMM = 5_IK

  !! Integer offset (0-based) of the `rem_p` array start within a frame.
  integer(IK), parameter, public :: SO3_DFS_IO_REMP = 5_IK + SO3_DFS_MAX_NM

  !! Integer offset (0-based) of the `perm` array start within a frame.
  integer(IK), parameter, public :: SO3_DFS_IO_PERM = 5_IK + 2_IK*SO3_DFS_MAX_NM

  public :: dfs_select_mol, dfs_delete_row, dfs_delete_col
  public :: so3_dfs_memsize_r, so3_dfs_memsize_i

contains

  !! Real workspace needed for DFS stack (appended after xcov area in W).
  !! Returns `SO3_DFS_MAX_STK * SO3_DFS_RFRAME` = 352256.
  pure function so3_dfs_memsize_r() result(sz)
    integer(IK) :: sz
    sz = SO3_DFS_MAX_STK * SO3_DFS_RFRAME
  end function so3_dfs_memsize_r

  !! Integer workspace needed for DFS stack (appended after best-perm area in S).
  !! Includes 1 slot for the stack pointer (stkp), then `SO3_DFS_MAX_STK` frames.
  !! Returns `1 + SO3_DFS_MAX_STK * SO3_DFS_IFRAME` = 33281.
  pure function so3_dfs_memsize_i() result(sz)
    integer(IK) :: sz
    sz = 1_IK + SO3_DFS_MAX_STK * SO3_DFS_IFRAME
  end function so3_dfs_memsize_i

  !! Select the row with maximum (max - min) spread across its n columns.
  !! Ties are broken by lowest row index.  Returns `mol_idx` in `1..n`.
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
  !! Rows above `mol_idx` are copied as-is; rows below are shifted up by one.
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
  !! Columns left of `ib` are copied as-is; columns right of `ib` are shifted left by one.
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

end module mod_so3_dfs
