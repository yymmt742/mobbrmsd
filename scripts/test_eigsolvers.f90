!> Quick correctness test for the refactored eigh4 (Ferrari) and eigh3 (Cardano).
!  Uses mod_rotation module compiled separately.
program test_eigsolvers
  use mod_constrained_rotation, only: eigh4, eigh3
  use mod_kinds, only: RK, IK
  implicit none

  integer, parameter :: N_TRIAL = 10000
  real(RK), parameter :: TOL = 1.0e-8_RK

  integer :: trial, i, j, fail4, fail3
  real(RK) :: A4(4,4), lam4(4), V4(4,4)
  real(RK) :: A3(3,3), lam3(3), V3(3,3)
  real(RK) :: r, res, ortho
  real(RK) :: Av(4), Av3(3)
  real(RK) :: s(12)
  real(RK) :: W3(24)

  fail4 = 0; fail3 = 0

  do trial = 1, N_TRIAL
    call random_number(s)
    s = s * 4.0_RK - 2.0_RK

    ! Traceless symmetric 4x4
    A4(1,1) = s(1);  A4(2,2) = s(2);  A4(3,3) = s(3)
    A4(4,4) = -(s(1)+s(2)+s(3))
    A4(1,2) = s(4);  A4(2,1) = s(4)
    A4(1,3) = s(5);  A4(3,1) = s(5)
    A4(1,4) = s(6);  A4(4,1) = s(6)
    A4(2,3) = s(7);  A4(3,2) = s(7)
    A4(2,4) = s(8);  A4(4,2) = s(8)
    A4(3,4) = s(9);  A4(4,3) = s(9)

    call eigh4(A4, lam4, V4)

    do i = 1, 4
      Av = matmul(A4, V4(:,i)) - lam4(i)*V4(:,i)
      res = sqrt(dot_product(Av, Av))
      if (res > TOL) then
        fail4 = fail4 + 1
        if (fail4 <= 5) write(*,'(a,i6,a,i1,a,es10.3)') &
          '  eigh4 FAIL trial=', trial, ' eig=', i, ' residual=', res
      end if
    end do
    do i = 1, 4; do j = i, 4
      ortho = dot_product(V4(:,i), V4(:,j))
      r = merge(1.0_RK, 0.0_RK, i==j)
      if (abs(ortho-r) > TOL) then
        fail4 = fail4 + 1
        if (fail4 <= 5) write(*,'(a,i6,a,2i2,a,es10.3)') &
          '  eigh4 ORTHO FAIL trial=', trial, ' (', i, j, ') err=', abs(ortho-r)
      end if
    end do; end do

    ! Symmetric 3x3
    A3(1,1) = s(10); A3(2,2) = s(11); A3(3,3) = s(12)
    A3(1,2) = s(4);  A3(2,1) = s(4)
    A3(1,3) = s(5);  A3(3,1) = s(5)
    A3(2,3) = s(7);  A3(3,2) = s(7)

    call eigh3(A3, lam3, V3, W3)

    do i = 1, 3
      Av3 = matmul(A3, V3(:,i)) - lam3(i)*V3(:,i)
      res = sqrt(dot_product(Av3, Av3))
      if (res > TOL) then
        fail3 = fail3 + 1
        if (fail3 <= 5) write(*,'(a,i6,a,i1,a,es10.3)') &
          '  eigh3 FAIL trial=', trial, ' eig=', i, ' residual=', res
      end if
    end do
    do i = 1, 3; do j = i, 3
      ortho = dot_product(V3(:,i), V3(:,j))
      r = merge(1.0_RK, 0.0_RK, i==j)
      if (abs(ortho-r) > TOL) then
        fail3 = fail3 + 1
        if (fail3 <= 5) write(*,'(a,i6,a,2i2,a,es10.3)') &
          '  eigh3 ORTHO FAIL trial=', trial, ' (', i, j, ') err=', abs(ortho-r)
      end if
    end do; end do
  end do

  write(*,'(a)',advance='no') 'eigh4 (Ferrari): '
  if (fail4 == 0) then
    write(*,'(i0,a)') N_TRIAL, ' trials PASSED'
  else
    write(*,'(i0,a,i0,a)') fail4, ' failures / ', N_TRIAL, ' trials'
  end if

  write(*,'(a)',advance='no') 'eigh3 (Cardano): '
  if (fail3 == 0) then
    write(*,'(i0,a)') N_TRIAL, ' trials PASSED'
  else
    write(*,'(i0,a,i0,a)') fail3, ' failures / ', N_TRIAL, ' trials'
  end if

  if (fail4 > 0 .or. fail3 > 0) stop 1

end program test_eigsolvers
