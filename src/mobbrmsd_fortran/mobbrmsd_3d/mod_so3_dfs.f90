!| Stack layout and assignment-matrix operations for the DFS branch-and-bound over SO(3).
!
!  The depth-first search in `mod_so3_bb` maximizes
!
!  \[ \max_{\sigma,\, \mathbf{q}} \; \sum_{i} \mathbf{q}^\top K_{i, \sigma(i)} \mathbf{q},
!     \qquad \mathbf{q} \in S^3 \]
!
!  where \( \sigma \) assigns the molecules \( i \) to the positions \( \sigma(i) \), and
!  \( K_{ij} \) is the symmetric 4-by-4 matrix of the pair. This module provides
!
!  - the constants that define the layout of the DFS stack (`SO3_DFS_*`),
!  - the size of the working memory (`so3_dfs_memsize_r`, `so3_dfs_memsize_i`), and
!  - the operations for branching on \( \sigma \)
!    (`dfs_select_mol`, `dfs_delete_row`, `dfs_delete_col`).
!
!### Assignment matrix
!
!  A node has a region \( \mathcal{C} \) of the rotations, given by halfplanes, and the lists of
!  the \( n \) molecules and the \( n \) positions that are not assigned yet. The assignment
!  matrix \( F \) (`fa`) holds an upper bound for each pair,
!
!  \[ F_{ab} \ge \max_{\mathbf{q} \in \mathcal{C}} \mathbf{q}^\top K_{ab} \mathbf{q} \]
!
!  where the row \( a \) is a remaining molecule and the column \( b \) is a remaining position.
!  The maximum is also taken over the symmetry operations of the molecule. The elements between
!  different kinds of molecules are zero. See `so3_cs_build_fa` in `mod_so3_cs`.
!  The maximum-weight assignment on \( F \) gives an upper bound for the remaining molecules.
!
!### Branching on the assignment
!
!  1. `dfs_select_mol` selects the row \( a \) to be branched.
!  2. `dfs_delete_row` removes the row \( a \). This is common to all the children.
!  3. For each position \( b \), `dfs_delete_col` removes the column \( b \).
!
!  The result is the \( (n - 1) \times (n - 1) \) matrix of the child that assigns \( a \) to
!  \( b \). Since \( \mathcal{C} \) is unchanged, the elements need not be recomputed.
!  After \( \mathcal{C} \) is split, on the other hand, \( F \) must be rebuilt.
!
!### Layout of the real stack
!
!  The stack is stored in the working array `W` supplied by the caller. Let `w_dfs` be the number
!  of the elements before the stack. The frame `i` (1-based) consists of `SO3_DFS_RFRAME` elements,
!  and the element at the 0-based offset `o` is
!
!      W(w_dfs + (i - 1) * SO3_DFS_RFRAME + 1 + o)
!
!  | Offset             | Shape            | Content                                             |
!  | :----------------- | :--------------- | :-------------------------------------------------- |
!  | 0                  | `(4, n_cs)`      | Normals of the halfplanes that define the region    |
!  | `SO3_DFS_RO_KPREF` | `(10)`           | Sum of \( K \) over the assigned pairs, packed      |
!  | `SO3_DFS_RO_FA`    | `(n_rem, n_rem)` | Assignment matrix \( F \), valid only if `fa_ok` is not 0 |
!
!  The normals and \( F \) are packed in column-major order without gaps. The space is reserved
!  for `SO3_DFS_MAX_CS` normals and `SO3_DFS_MAX_NM**2` elements, and the rest is undefined.
!
!### Layout of the integer stack
!
!  The stack is stored in the working array `S`. Let `s_dfs` be the number of the elements before
!  the stack. `S(s_dfs + 1)` is the stack pointer, i.e. the number of the frames in the stack
!  (0 if the search is completed). The element of the frame `i` at the 0-based offset `o` is
!
!      S(s_dfs + 2 + (i - 1) * SO3_DFS_IFRAME + o)
!
!  | Offset            | Name     | Content                                                       |
!  | :---------------- | :------- | :------------------------------------------------------------ |
!  | `SO3_DFS_IO_NCS`  | `n_cs`   | Number of the normals                                         |
!  | `SO3_DFS_IO_SD`   | `so3dep` | Number of the splits of the region from the root              |
!  | `SO3_DFS_IO_NREM` | `n_rem`  | Number of the remaining molecules, \( n \)                    |
!  | `SO3_DFS_IO_SLVL` | `slvl`   | Number of the molecules assigned by branching                 |
!  | `SO3_DFS_IO_FAOK` | `fa_ok`  | 1 if the stored \( F \) is valid, 0 if it must be rebuilt     |
!  | `SO3_DFS_IO_REMM` | `rem_m`  | Indices of the remaining molecules (rows of \( F \))          |
!  | `SO3_DFS_IO_REMP` | `rem_p`  | Indices of the remaining positions (columns of \( F \))       |
!  | `SO3_DFS_IO_PERM` | `perm`   | Position assigned to each molecule, or 0 if not assigned      |
!
!  `rem_m` and `rem_p` contain the indices through all the kinds of molecules, whereas `perm`
!  contains the index within the kind. Each array has `SO3_DFS_MAX_NM` elements.
!
!@note
!    `n_ld`, the leading dimension of the matrices, is passed separately from their actual size,
!    so that the upper-left part of a fixed-size array can be used directly.
!@endnote
!
module mod_so3_dfs
  use mod_params, only: IK, RK, RHUGE
  implicit none
  private

  !---------------------------------------------------------------------
  ! Dimensions of the stack
  !---------------------------------------------------------------------

  integer(IK), parameter, public :: SO3_DFS_MAX_STK = 512_IK
  !! Maximum number of the frames in the stack.
  !!
  !! A split of the region pops one frame and pushes two, and a branching on the assignment of
  !! \( n \) molecules pops one and pushes at most \( n \). For 20 molecules and at most 60 splits
  !! (`D_CONV` in `mod_so3_bb`), the number of the frames is at most
  !! \( 1 + 60 + \sum_{n=1}^{20} (n - 1) = 251 \).

  integer(IK), parameter, public :: SO3_DFS_MAX_CS  = 68_IK
  !! Maximum number of the normals in a frame.
  !!
  !! The root has one normal and each split adds one, so 61 are needed for 60 splits.

  integer(IK), parameter, public :: SO3_DFS_MAX_NM  = 20_IK
  !! Maximum number of the molecules. Must agree with `MAX_NMOL` in `mod_so3_bb`.

  integer(IK), parameter, public :: SO3_DFS_RFRAME = &
      4_IK*SO3_DFS_MAX_CS + 10_IK + SO3_DFS_MAX_NM*SO3_DFS_MAX_NM
  !! Number of the real elements in a frame, \( 4 \times 68 + 10 + 20^2 = 682 \).

  integer(IK), parameter, public :: SO3_DFS_IFRAME = 5_IK + 3_IK*SO3_DFS_MAX_NM
  !! Number of the integer elements in a frame, \( 5 + 3 \times 20 = 65 \).

  !---------------------------------------------------------------------
  ! 0-based offsets in a frame
  !---------------------------------------------------------------------

  integer(IK), parameter, public :: SO3_DFS_RO_KPREF = 4_IK*SO3_DFS_MAX_CS
  !! Real offset of the sum of \( K \) over the assigned pairs, 272.
  !! It has 10 elements, the independent elements of a symmetric 4-by-4 matrix.

  integer(IK), parameter, public :: SO3_DFS_RO_FA    = 4_IK*SO3_DFS_MAX_CS + 10_IK
  !! Real offset of the assignment matrix \( F \), 282.

  integer(IK), parameter, public :: SO3_DFS_IO_NCS  = 0_IK
  !! Integer offset of `n_cs`, the number of the normals.

  integer(IK), parameter, public :: SO3_DFS_IO_SD   = 1_IK
  !! Integer offset of `so3dep`, the number of the splits of the region.

  integer(IK), parameter, public :: SO3_DFS_IO_NREM = 2_IK
  !! Integer offset of `n_rem`, the number of the remaining molecules.

  integer(IK), parameter, public :: SO3_DFS_IO_SLVL = 3_IK
  !! Integer offset of `slvl`, the number of the molecules assigned by branching.

  integer(IK), parameter, public :: SO3_DFS_IO_FAOK = 4_IK
  !! Integer offset of `fa_ok`, the flag for the validity of \( F \).

  integer(IK), parameter, public :: SO3_DFS_IO_REMM = 5_IK
  !! Integer offset of the array `rem_m`, the remaining molecules.

  integer(IK), parameter, public :: SO3_DFS_IO_REMP = 5_IK + SO3_DFS_MAX_NM
  !! Integer offset of the array `rem_p`, the remaining positions.

  integer(IK), parameter, public :: SO3_DFS_IO_PERM = 5_IK + 2_IK*SO3_DFS_MAX_NM
  !! Integer offset of the array `perm`, the assigned positions.

  public :: dfs_select_mol, dfs_delete_row, dfs_delete_col
  public :: so3_dfs_memsize_r, so3_dfs_memsize_i

contains

  !| Return the number of the real elements needed for the stack.
  !
  !  The size does not depend on the system: \( 512 \times 682 = 349184 \).
  !
  pure function so3_dfs_memsize_r() result(sz)
    integer(IK) :: sz
    !! Number of the elements.
    sz = SO3_DFS_MAX_STK * SO3_DFS_RFRAME
  end function so3_dfs_memsize_r

  !| Return the number of the integer elements needed for the stack.
  !
  !  The size includes the stack pointer: \( 1 + 512 \times 65 = 33281 \).
  !
  pure function so3_dfs_memsize_i() result(sz)
    integer(IK) :: sz
    !! Number of the elements.
    sz = 1_IK + SO3_DFS_MAX_STK * SO3_DFS_IFRAME
  end function so3_dfs_memsize_i

  !| Select the molecule to be branched, i.e. the row of \( F \) with the largest spread.
  !
  !  \[ a^{*} = \mathrm{arg\,max}_{a} \left( \max_{b} F_{ab} - \min_{b} F_{ab} \right) \]
  !
  !  The larger the spread, the more the upper bound depends on the position of the molecule, so
  !  that the children are expected to be pruned earlier. This is a heuristic that affects only
  !  the efficiency; the search remains exact for any choice of the row.
  !  The smallest index is returned in case of a tie.
  !
  pure subroutine dfs_select_mol(n, n_ld, fa, mol_idx)
    integer(IK), intent(in)  :: n
    !! Number of the rows and columns of \( F \).
    integer(IK), intent(in)  :: n_ld
    !! Leading dimension of `fa`, `n_ld >= n`.
    real(RK),    intent(in)  :: fa(n_ld, *)
    !! Assignment matrix \( F \), stored in `fa(1:n, 1:n)`.
    integer(IK), intent(out) :: mol_idx
    !! Selected row \( a^{*} \), 1-based. This is not the index of the molecule itself, which is
    !! given by `rem_m(mol_idx)`.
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

  !| Remove a row from an \( n \times n \) matrix.
  !
  !  The rows below the removed one are shifted up. The result is stored in
  !  `fa_out(1:n-1, 1:n)`, and the other elements of `fa_out` are not assigned.
  !  `fa_in` and `fa_out` must be different arrays.
  !
  pure subroutine dfs_delete_row(n, n_ld, fa_in, mol_idx, fa_out)
    integer(IK), intent(in)  :: n
    !! Number of the rows and columns of the input.
    integer(IK), intent(in)  :: n_ld
    !! Leading dimension of `fa_in` and `fa_out`, `n_ld >= n`.
    integer(IK), intent(in)  :: mol_idx
    !! Row to be removed, 1-based.
    real(RK),    intent(in)  :: fa_in(n_ld, *)
    !! Input matrix, stored in `fa_in(1:n, 1:n)`.
    real(RK),    intent(out) :: fa_out(n_ld, *)
    !! Output matrix, stored in `fa_out(1:n-1, 1:n)`.
    integer(IK) :: ia, ia_l
    ia_l = 0_IK
    do ia = 1, n
      if (ia == mol_idx) cycle
      ia_l = ia_l + 1_IK
      fa_out(ia_l, 1:n) = fa_in(ia, 1:n)
    end do
  end subroutine dfs_delete_row

  !| Remove a column from an \( n_\mathrm{row} \times n \) matrix.
  !
  !  The columns to the right of the removed one are shifted left. The result is stored in
  !  `fa_out(1:n_row, 1:n-1)`, and the other elements of `fa_out` are not assigned.
  !  `fa_in` and `fa_out` must be different arrays.
  !
  !  The number of the rows is separate from that of the columns because this routine is applied
  !  after `dfs_delete_row`, where `n_row = n - 1`.
  !
  pure subroutine dfs_delete_col(n_row, n, n_ld, fa_in, ib, fa_out)
    integer(IK), intent(in)  :: n_row
    !! Number of the rows.
    integer(IK), intent(in)  :: n
    !! Number of the columns of the input.
    integer(IK), intent(in)  :: n_ld
    !! Leading dimension of `fa_in` and `fa_out`, `n_ld >= n_row`.
    integer(IK), intent(in)  :: ib
    !! Column to be removed, 1-based.
    real(RK),    intent(in)  :: fa_in(n_ld, *)
    !! Input matrix, stored in `fa_in(1:n_row, 1:n)`.
    real(RK),    intent(out) :: fa_out(n_ld, *)
    !! Output matrix, stored in `fa_out(1:n_row, 1:n-1)`.
    integer(IK) :: jj, ib_l
    ib_l = 0_IK
    do jj = 1, n
      if (jj == ib) cycle
      ib_l = ib_l + 1_IK
      fa_out(1:n_row, ib_l) = fa_in(1:n_row, jj)
    end do
  end subroutine dfs_delete_col

end module mod_so3_dfs
