!| Acceptance test 3 of `so3_cuf_bb`: fewer nodes than IsometryOpt of X-GRMSD for 15 molecules.
!
!### Requirement
!
!  For \( M = 15 \), `so3_cuf_bb` needs fewer nodes than IsometryOpt
!  (<https://github.com/striwata/X-GRMSD>), a branch-and-bound over the rotations with a cubic subdivision.
!
!### Number of the nodes
!
!  The unit is a region whose bound is computed, because it takes most of the time in both of the methods.
!
!  - IsometryOpt: the cubes for which `calculate_lower_K_best` is called, 8 or less for each subdivided cube.
!  - `so3_cuf_bb`: \( 2 n + 16 \), where \( n \) is `so3_bb_n_nodes`. A processed node makes two children, and the
!    root is split into 16 regions at most.
!
!### Usage
!
!  `test_so3_bb_isometryopt <reference>` compares the results with the table of IsometryOpt, which is
!  `isometryopt_nmol15.txt` in this directory. X-GRMSD is not necessary.
!
!  `test_so3_bb_isometryopt --dump <problems>` writes the problems for remaking the table. See
!  `third_party/grmsd/CMakeLists.txt`.
!
!### Conditions
!
!  1. All the solutions are proved, and the RMSD agrees with that of IsometryOpt.
!  2. The average number of the nodes is smaller than that of IsometryOpt.
program test_so3_bb_isometryopt
  use mod_params, only: IK, RK, R8
  use mod_so3_bb_testutil
  use mod_unittest
  implicit none
  integer(IK), parameter :: NMOL = 15_IK
  !! Number of the molecules.
  integer, parameter :: N_SAMPLE = 20
  !! Number of the structures.
  integer(IK), parameter :: NODE_CAP = 1000000_IK
  !! Limit of the nodes for terminating a failed test.
  type(unittest) :: u
  type(problem) :: p
  type(result_t) :: r
  character(1024) :: arg, line
  real(R8) :: rmsd_ref, popped, evaluated, ours, sum_ref, sum_ours
  integer :: i, j, id, iu, ios, unproved, differ, wins
  integer(IK) :: finished

  call GET_COMMAND_ARGUMENT(1, arg)
  if (arg == '--dump') then
    call GET_COMMAND_ARGUMENT(2, arg)
    open (newunit=iu, file=TRIM(arg), status='replace', action='write')
    write (iu, '(2i6)') N_SAMPLE, NMOL
    do i = 1, N_SAMPLE
      call make_sample(i, p)
      do j = 1, NMOL; write (iu, '(6es25.16)') p%X(:, j), p%Y(:, j); end do
    end do
    close (iu)
    stop
  end if

  call u%init('so3_cuf_bb: number of the nodes vs IsometryOpt')
  open (newunit=iu, file=TRIM(arg), status='old', action='read')
  unproved = 0; differ = 0; wins = 0; i = 0
  sum_ref = 0.0_R8; sum_ours = 0.0_R8
  print '(a)', '#  id      IsometryOpt      so3_cuf_bb      RMSD (ref)   RMSD        proved'
  do
    read (iu, '(a)', iostat=ios) line
    if (ios /= 0) exit
    if (line(1:1) == '#' .or. LEN_TRIM(line) == 0) cycle
    read (line, *) id, popped, evaluated, rmsd_ref, finished
    if (finished /= 1) cycle   ! IsometryOpt was stopped by its own limit
    i = i + 1
    call make_sample(id, p)
    r = solve(p, NODE_CAP)
    ours = 2.0_R8 * r%n_nodes + 16.0_R8
    sum_ref = sum_ref + evaluated
    sum_ours = sum_ours + ours
    if (ours < evaluated) wins = wins + 1
    if (.not. (r%exact .and. r%valid)) unproved = unproved + 1
    if (ABS(rmsd_of(p, r%f) - rmsd_ref) > MERGE(1.0E-3_R8, 1.0E-6_R8, RK /= R8)) differ = differ + 1
    print '(a,i4,2f17.0,2f13.8,l6)', '# ', id, evaluated, ours, rmsd_ref, rmsd_of(p, r%f), r%exact
    flush (6)
  end do
  close (iu)
  print '(a,2f17.1,a,i0,a,i0)', '# mean', sum_ref / MAX(i, 1), sum_ours / MAX(i, 1), &
    '   fewer nodes in ', wins, ' of ', i
  call u%assert_true(i > 0, 'the reference has data')
  call u%assert_true(differ == 0, 'same RMSD as IsometryOpt')
  call u%assert_true(unproved == 0, 'all the solutions are proved')
  call u%assert_true(unproved == 0 .and. sum_ours < sum_ref, 'fewer nodes than IsometryOpt on average')
  call u%finish_and_terminate(passing_score=1.0_R8)

contains

  !| Make a structure. Each coordinate has the standard normal distribution.
  subroutine make_sample(id, p)
    integer, intent(in) :: id
    !! Number of the structure.
    type(problem), intent(out) :: p
    !! Problem.
    call set_seed(2000000 + id)
    call make_problem(p, [NMOL], [1_IK], [1_IK], 0)
  end subroutine make_sample

end program test_so3_bb_isometryopt
