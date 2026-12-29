!| Unit tests for `mod_so3_dfs`.
!
!  See `mod_so3_dfs` for the definition of the assignment matrix \( F \) (`fa`), whose rows are
!  molecules and whose columns are positions.
!
!  1. `dfs_select_mol` returns the row with the largest spread, and the first row in case of a tie.
!  2. `dfs_delete_row` removes the specified row and shifts up the rows below it.
!  3. `dfs_delete_col` removes the specified column and shifts left the columns to the right of it.
!  4. The three operations in succession give the matrix of a child node.
!
!  The constants for the layout of the stack and the functions for its size are not tested here.
!
program test_so3_dfs
  use mod_params, only: IK, RK, RZERO, RONE
  use mod_so3_dfs, only: dfs_select_mol, dfs_delete_row, dfs_delete_col
  use mod_unittest
  implicit none

  type(unittest) :: u
  !! Test manager.
#ifdef USE_REAL32
  integer, parameter :: place = 3
  !! Number of the decimal places to be compared.
#else
  integer, parameter :: place = 7
  !! Number of the decimal places to be compared.
#endif

  call u%init('dfs_select_mol: max-spread row selection')
  call test_select_mol()

  call u%init('dfs_delete_row: row deletion')
  call test_delete_row()

  call u%init('dfs_delete_col: column deletion')
  call test_delete_col()

  call u%init('dfs row+col compose: child Fa matrix')
  call test_compose()

  call u%finish_and_terminate()

contains

  !| Selection of the row with the largest spread.
  !
  !  \[ F = \begin{pmatrix} 3 & 0.5 & 2 \\ 1 & 1.5 & 2 \\ 0 & 2.5 & 3 \end{pmatrix} \]
  !
  !  The spreads \( \max_b F_{ab} - \min_b F_{ab} \) are 2.5, 1 and 3, so the row 3 is selected.
  !
  subroutine test_select_mol()
    real(RK) :: fa(3, 3)
    integer(IK) :: mol_idx

    fa(1, 1) = 3.0_RK; fa(1, 2) = 0.5_RK; fa(1, 3) = 2.0_RK
    fa(2, 1) = 1.0_RK; fa(2, 2) = 1.5_RK; fa(2, 3) = 2.0_RK
    fa(3, 1) = 0.0_RK; fa(3, 2) = 2.5_RK; fa(3, 3) = 3.0_RK

    call dfs_select_mol(3_IK, 3_IK, fa, mol_idx)
    call u%assert_equal(mol_idx, 3_IK, 'mol_idx = 3')

    ! All the spreads are zero: the first row is selected.
    fa = 1.0_RK
    call dfs_select_mol(3_IK, 3_IK, fa, mol_idx)
    call u%assert_equal(mol_idx, 1_IK, 'equal spread -> mol_idx = 1')
  end subroutine test_select_mol

  !| Removal of the row 2 from a 3-by-3 matrix.
  !
  !  \[ \begin{pmatrix} 1 & 2 & 3 \\ 4 & 5 & 6 \\ 7 & 8 & 9 \end{pmatrix}
  !     \to \begin{pmatrix} 1 & 2 & 3 \\ 7 & 8 & 9 \end{pmatrix} \]
  !
  subroutine test_delete_row()
    real(RK) :: fa_in(3, 3), fa_out(3, 3)

    fa_in(1,:) = [1.0_RK, 2.0_RK, 3.0_RK]
    fa_in(2,:) = [4.0_RK, 5.0_RK, 6.0_RK]
    fa_in(3,:) = [7.0_RK, 8.0_RK, 9.0_RK]
    fa_out = RZERO

    call dfs_delete_row(3_IK, 3_IK, fa_in, 2_IK, fa_out)

    call u%assert_almost_equal(fa_out(1, 1), 1.0_RK, 'fa_out(1,1)=1', place=place)
    call u%assert_almost_equal(fa_out(1, 2), 2.0_RK, 'fa_out(1,2)=2', place=place)
    call u%assert_almost_equal(fa_out(1, 3), 3.0_RK, 'fa_out(1,3)=3', place=place)
    call u%assert_almost_equal(fa_out(2, 1), 7.0_RK, 'fa_out(2,1)=7', place=place)
    call u%assert_almost_equal(fa_out(2, 2), 8.0_RK, 'fa_out(2,2)=8', place=place)
    call u%assert_almost_equal(fa_out(2, 3), 9.0_RK, 'fa_out(2,3)=9', place=place)
  end subroutine test_delete_row

  !| Removal of the column 2 from a 2-by-3 matrix.
  !
  !  \[ \begin{pmatrix} 1 & 2 & 3 \\ 4 & 5 & 6 \end{pmatrix}
  !     \to \begin{pmatrix} 1 & 3 \\ 4 & 6 \end{pmatrix} \]
  !
  subroutine test_delete_col()
    real(RK) :: fa_in(2, 3), fa_out(2, 3)

    fa_in(1,:) = [1.0_RK, 2.0_RK, 3.0_RK]
    fa_in(2,:) = [4.0_RK, 5.0_RK, 6.0_RK]
    fa_out = RZERO

    call dfs_delete_col(2_IK, 3_IK, 2_IK, fa_in, 2_IK, fa_out)

    call u%assert_almost_equal(fa_out(1, 1), 1.0_RK, 'fa_out(1,1)=1', place=place)
    call u%assert_almost_equal(fa_out(1, 2), 3.0_RK, 'fa_out(1,2)=3', place=place)
    call u%assert_almost_equal(fa_out(2, 1), 4.0_RK, 'fa_out(2,1)=4', place=place)
    call u%assert_almost_equal(fa_out(2, 2), 6.0_RK, 'fa_out(2,2)=6', place=place)
  end subroutine test_delete_col

  !| Matrix of the child node that assigns the molecule in the row 1 to the position 2.
  !
  !  \[ \begin{pmatrix} 1 & 2 & 3 \\ 4 & 5 & 6 \\ 7 & 8 & 9 \end{pmatrix}
  !     \to \begin{pmatrix} 4 & 5 & 6 \\ 7 & 8 & 9 \end{pmatrix}
  !     \to \begin{pmatrix} 4 & 6 \\ 7 & 9 \end{pmatrix} \]
  !
  !  The leading dimension is kept at 3 throughout, i.e. it is larger than the number of the rows
  !  when the column is removed, as in `mod_so3_bb`.
  !
  subroutine test_compose()
    real(RK) :: fa(3, 3), fa_no(3, 3), fa_ch(3, 3)
    integer(IK) :: mol_idx

    fa(1,:) = [1.0_RK, 2.0_RK, 3.0_RK]
    fa(2,:) = [4.0_RK, 5.0_RK, 6.0_RK]
    fa(3,:) = [7.0_RK, 8.0_RK, 9.0_RK]

    call dfs_select_mol(3_IK, 3_IK, fa, mol_idx)
    ! The spreads of all the rows are 2: the first row is selected.
    call u%assert_equal(mol_idx, 1_IK, 'mol_idx=1 for uniform spread')

    fa_no = RZERO; fa_ch = RZERO
    call dfs_delete_row(3_IK, 3_IK, fa, mol_idx, fa_no)
    ! fa_no(1:2, 1:3) = [4, 5, 6; 7, 8, 9]
    call u%assert_almost_equal(fa_no(1,1), 4.0_RK, 'fa_no(1,1)=4', place=place)
    call u%assert_almost_equal(fa_no(2,3), 9.0_RK, 'fa_no(2,3)=9', place=place)

    call dfs_delete_col(2_IK, 3_IK, 3_IK, fa_no, 2_IK, fa_ch)
    ! fa_ch(1:2, 1:2) = [4, 6; 7, 9]
    call u%assert_almost_equal(fa_ch(1,1), 4.0_RK, 'fa_ch(1,1)=4', place=place)
    call u%assert_almost_equal(fa_ch(1,2), 6.0_RK, 'fa_ch(1,2)=6', place=place)
    call u%assert_almost_equal(fa_ch(2,1), 7.0_RK, 'fa_ch(2,1)=7', place=place)
    call u%assert_almost_equal(fa_ch(2,2), 9.0_RK, 'fa_ch(2,2)=9', place=place)
  end subroutine test_compose

end program test_so3_dfs
