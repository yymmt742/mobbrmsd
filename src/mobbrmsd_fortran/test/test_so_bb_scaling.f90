!| Acceptance test 2 of `so_cuf_bb`: the average number of the nodes is polynomial in that of the molecules.
!
!### Requirement
!
!  The average number of the nodes \( \bar{n}(M) \) for random structures grows as a polynomial of the number
!  of the molecules \( M \).
!
!### Measurement
!
!  One kind of monatomic molecules with the standard normal distribution, `N_SAMPLE` structures for each \( M \)
!  in `MOLS`. The same structures are always used. Two models are fitted by the least squares,
!
!  \[ \ln (\bar{n} + 1) = a + p \ln M, \qquad \ln (\bar{n} + 1) = b + c M. \]
!
!### Conditions
!
!  1. All the solutions are proved. The number of the nodes of an unfinished search has no meaning.
!  2. The power law fits better than the exponential function.
!  3. The exponent \( p \) is not larger than `MAX_EXPONENT`.
!
!@note
!    A finite number of the samples cannot prove the polynomial scaling. 2 and 3 only reject the growth that is
!    apparently faster. `MAX_EXPONENT` is a provisional value, which should be decided by the owner.
!@endnote
program test_so_bb_scaling
  use mod_params, only: IK, RK, R8
  use mod_so_bb_testutil
  use mod_unittest
  implicit none
#ifdef USE_DIM2
  integer(IK), parameter :: MOLS(8) = [5, 8, 12, 18, 25, 35, 50, 70]
#else
  integer(IK), parameter :: MOLS(8) = [3, 4, 5, 6, 8, 10, 12, 15]
#endif
  !! Numbers of the molecules. They are larger in two dimensions, where the nodes are much fewer.
  integer, parameter :: N_SAMPLE = 50
  !! Number of the structures for each \( M \). The number of the nodes is widely distributed, and the two models
  !! are confused more often with 20.
  integer(IK), parameter :: NODE_CAP = 1000000_IK
  !! Limit of the nodes for terminating a failed test.
  real(R8), parameter :: MAX_EXPONENT = 6.0_R8
  !! Maximum of the exponent.
  type(unittest) :: u
  type(problem) :: p
  type(result_t) :: r
  real(R8) :: nodes(N_SAMPLE), x(SIZE(MOLS)), y(SIZE(MOLS)), m(SIZE(MOLS)), slope, sse_pow, sse_exp, rate
  integer :: i, t, unproved, total

  call u%init('so_cuf_bb: scaling of the number of the nodes')
  print '(a)', '#    M  samples  unproved       mean nodes     median        max'
  total = 0
  do i = 1, SIZE(MOLS)
    unproved = 0
    do t = 1, N_SAMPLE
      call set_seed(1000000 + 1000 * INT(MOLS(i)) + t)
      call make_problem(p, [MOLS(i)], [1_IK], [1_IK], 0)
      r = solve(p, NODE_CAP)
      nodes(t) = REAL(r%n_nodes, R8)
      if (.not. (r%exact .and. r%valid)) unproved = unproved + 1
    end do
    call sort(nodes)
    m(i) = REAL(MOLS(i), R8)
    x(i) = LOG(m(i))
    y(i) = LOG(SUM(nodes) / N_SAMPLE + 1.0_R8)
    total = total + unproved
    print '(a,i5,2i9,f17.1,2f11.0)', '# ', MOLS(i), N_SAMPLE, unproved, SUM(nodes) / N_SAMPLE, &
      (nodes((N_SAMPLE + 1) / 2) + nodes(N_SAMPLE / 2 + 1)) / 2, nodes(N_SAMPLE)
    flush (6)
  end do
  call fit(x, y, slope, sse_pow)
  call fit(m, y, rate, sse_exp)
  print '(a,f8.3,a,f9.4)', '# power law    M**', slope, '   residual', SQRT(sse_pow / SIZE(MOLS))
  print '(a,f8.3,a,f9.4)', '# exponential  exp(M *', rate, ')  residual', SQRT(sse_exp / SIZE(MOLS))
  call u%assert_true(total == 0, 'all the solutions are proved')
  call u%assert_true(total == 0 .and. sse_pow < sse_exp, 'the power law fits better than the exponential')
  call u%assert_true(total == 0 .and. slope <= MAX_EXPONENT, 'the exponent is not larger than the limit')
  call u%finish_and_terminate(passing_score=1.0_R8)

contains

  !| Insertion sort in ascending order.
  pure subroutine sort(a)
    real(R8), intent(inout) :: a(:)
    !! Array to be sorted.
    real(R8) :: v
    integer :: i, j
    do i = 2, SIZE(a)
      v = a(i)
      j = i - 1
      do while (j >= 1)
        if (a(j) <= v) exit
        a(j + 1) = a(j)
        j = j - 1
      end do
      a(j + 1) = v
    end do
  end subroutine sort

  !| Straight line fitted by the least squares.
  pure subroutine fit(x, y, slope, sse)
    real(R8), intent(in) :: x(:)
    !! Abscissas.
    real(R8), intent(in) :: y(:)
    !! Ordinates.
    real(R8), intent(out) :: slope
    !! Slope of the line.
    real(R8), intent(out) :: sse
    !! Sum of the squared residuals.
    real(R8) :: mx, my
    mx = SUM(x) / SIZE(x)
    my = SUM(y) / SIZE(y)
    slope = SUM((x - mx) * (y - my)) / SUM((x - mx)**2)
    sse = SUM((y - my - slope * (x - mx))**2)
  end subroutine fit

end program test_so_bb_scaling
