!| Unit tests for mod_so3_dfs: dfs_select_mol, dfs_delete_row, dfs_delete_col
!
!  Test 1: dfs_select_mol on 3×3 Fa — identifies row with max spread
!  Test 2: dfs_delete_row removes the correct row
!  Test 3: dfs_delete_col removes the correct column
!  Test 4: Composed row+col delete gives correct child Fa
program test_so3_dfs
  use mod_params, only: IK, RK, RZERO, RONE
  use mod_so3_dfs, only: dfs_select_mol, dfs_delete_row, dfs_delete_col
  use mod_unittest
  implicit none

  type(unittest) :: u
#ifdef USE_REAL32
  integer, parameter :: place = 3
#else
  integer, parameter :: place = 7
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

  subroutine test_select_mol()
    ! Fa = [[3, 0.5, 2],     spreads: row1=2.5, row2=1.0, row3=3.0
    !        [1, 1.5, 2],
    !        [0, 2.5, 3]]
    ! → mol_idx = 3 (row 3 has spread 3-0=3.0)
    real(RK) :: fa(3, 3)
    integer(IK) :: mol_idx

    fa(1, 1) = 3.0_RK; fa(1, 2) = 0.5_RK; fa(1, 3) = 2.0_RK
    fa(2, 1) = 1.0_RK; fa(2, 2) = 1.5_RK; fa(2, 3) = 2.0_RK
    fa(3, 1) = 0.0_RK; fa(3, 2) = 2.5_RK; fa(3, 3) = 3.0_RK

    call dfs_select_mol(3_IK, 3_IK, fa, mol_idx)
    call u%assert_equal(mol_idx, 3_IK, 'mol_idx = 3')

    ! Equal spread: all rows identical → first row wins
    fa = 1.0_RK
    call dfs_select_mol(3_IK, 3_IK, fa, mol_idx)
    call u%assert_equal(mol_idx, 1_IK, 'equal spread → mol_idx = 1')
  end subroutine test_select_mol

  subroutine test_delete_row()
    ! Fa(3,3), delete row 2
    ! Input:  [[1,2,3],[4,5,6],[7,8,9]]
    ! Output: [[1,2,3],[7,8,9]]  (rows 1 and 3 of input)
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

  subroutine test_delete_col()
    ! Fa(2,3), delete column 2
    ! Input:  [[1,2,3],[4,5,6]]
    ! Output: [[1,3],[4,6]]  (columns 1 and 3 of input)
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

  subroutine test_compose()
    ! Start with 3×3 Fa, branch on mol_idx=1 (row 1), pos ib=2 (column 2).
    ! Fa = [[a,b,c],[d,e,f],[g,h,i]]
    ! After delete_row(1): Fa_no = [[d,e,f],[g,h,i]]
    ! After delete_col(2): Fa_child = [[d,f],[g,i]]
    real(RK) :: fa(3, 3), fa_no(3, 3), fa_ch(3, 3)
    integer(IK) :: mol_idx

    fa(1,:) = [1.0_RK, 2.0_RK, 3.0_RK]
    fa(2,:) = [4.0_RK, 5.0_RK, 6.0_RK]
    fa(3,:) = [7.0_RK, 8.0_RK, 9.0_RK]

    call dfs_select_mol(3_IK, 3_IK, fa, mol_idx)
    ! Row spreads: row1=2, row2=2, row3=2 → all equal → mol_idx=1
    call u%assert_equal(mol_idx, 1_IK, 'mol_idx=1 for uniform spread')

    fa_no = RZERO; fa_ch = RZERO
    call dfs_delete_row(3_IK, 3_IK, fa, mol_idx, fa_no)
    ! Fa_no[1..2, 1..3] = [[4,5,6],[7,8,9]]
    call u%assert_almost_equal(fa_no(1,1), 4.0_RK, 'fa_no(1,1)=4', place=place)
    call u%assert_almost_equal(fa_no(2,3), 9.0_RK, 'fa_no(2,3)=9', place=place)

    call dfs_delete_col(2_IK, 3_IK, 3_IK, fa_no, 2_IK, fa_ch)
    ! Fa_ch[1..2, 1..2] = [[4,6],[7,9]]
    call u%assert_almost_equal(fa_ch(1,1), 4.0_RK, 'fa_ch(1,1)=4', place=place)
    call u%assert_almost_equal(fa_ch(1,2), 6.0_RK, 'fa_ch(1,2)=6', place=place)
    call u%assert_almost_equal(fa_ch(2,1), 7.0_RK, 'fa_ch(2,1)=7', place=place)
    call u%assert_almost_equal(fa_ch(2,2), 9.0_RK, 'fa_ch(2,2)=9', place=place)
  end subroutine test_compose

end program test_so3_dfs
