!| Test for `so3_bb_run` with the initial solution by a single assignment (`greedy = .true.`).
!
!  The best value is compared with the enumeration of all the permutations, for 2 to 5 molecules with one
!  atom and 10 sets of coordinates each. The difference must not exceed \( 10^{-4} \). This program does
!  not use `mod_unittest`. It prints the result of each set, and stops with the code 1 if any of them
!  fails. The coordinates are always the same, because they are made by `fill_coords`.
!
program test_so3_bb_greedy_3ddp
  use mod_params, only: IK, RK, RZERO, RHUGE
  use mod_dimspec_functions, only: D
  use mod_so3_bb
  use mod_constrained_rotation, only: build_K, eigh4
  implicit none

  integer, parameter :: N_TRIAL = 10
  !! Number of the sets of coordinates for each number of the molecules.
  integer, parameter :: BF_MAX  = 5
  !! Maximum number of the molecules.

  integer :: nmol, n_pass, n_fail, itrial
  type(so3_bb)         :: b
  type(so3_bb_mol_spec) :: spec(1)
  real(RK), allocatable :: W(:), X(:), Y(:)
  integer(IK), allocatable :: S(:)
  integer(IK) :: natm_total
  real(RK) :: bb_val, bf_val

  n_pass = 0; n_fail = 0
  do nmol = 2, BF_MAX
    spec(1)%nmol = int(nmol, IK); spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call so3_bb_init(b, 1_IK, spec)
    natm_total = D * so3_bb_total_natm(b%q)
    allocate(W(so3_bb_memsize(b%q)), S(so3_bb_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))
    do itrial = 1, N_TRIAL
      call fill_coords(nmol, itrial, X, Y)
      call so3_bb_setup(b%q, W, S, X, Y)
      call so3_bb_run(b%q, W, S, greedy=.true.)
      bb_val = -W(so3_bb_INDEX_UPPERBOUND)
      call brute_force_max(nmol, X, Y, bf_val)
      if (ABS(bf_val - bb_val) <= 1.0E-4_RK) then
        n_pass = n_pass + 1
        write(*, '(a,i2,a,i3,a)') '  greedy nmol=', nmol, ' t=', itrial, '  OK'
      else
        n_fail = n_fail + 1
        write(*, '(a,i2,a,i3,a,f10.6,a,f10.6)') &
          '  greedy nmol=', nmol, ' t=', itrial, '  FAIL bb=', bb_val, ' bf=', bf_val
      end if
    end do
    deallocate(W, S, X, Y)
    call so3_bb_destroy(b)
  end do
  write(*, '(a,i0,a,i0)') 'PASS=', n_pass, '  FAIL=', n_fail
  if (n_fail > 0) stop 1

contains

  !| Reproducible coordinates between -2 and 2, whose centroids are at the origin.
  !
  !  The linear congruential generator is
  !  \( s \leftarrow (1664525 s + 1013904223) \bmod 2^{30} \).
  subroutine fill_coords(nmol_in, seed, X, Y)
    integer, intent(in) :: nmol_in
    !! Number of the molecules.
    integer, intent(in) :: seed
    !! Seed of the sequence.
    real(RK), intent(out) :: X(*)
    !! Reference coordinates.
    real(RK), intent(out) :: Y(*)
    !! Target coordinates.
    integer :: i
    real(RK) :: s
    s = real(mod(seed * 1664525 + 1013904223, 2**30), RK)
    do i = 1, 3 * nmol_in
      s = mod(s * 1664525.0_RK + 1013904223.0_RK, 2.0_RK**30)
      X(i) = (s / 2.0_RK**30) * 4.0_RK - 2.0_RK
      s = mod(s * 1664525.0_RK + 1013904223.0_RK, 2.0_RK**30)
      Y(i) = (s / 2.0_RK**30) * 4.0_RK - 2.0_RK
    end do
    ! Move the centroids to the origin
    s = RZERO; do i = 1, nmol_in; s = s + X(3*i-2); end do; s = s / nmol_in
    do i = 1, nmol_in; X(3*i-2) = X(3*i-2) - s; end do
    s = RZERO; do i = 1, nmol_in; s = s + X(3*i-1); end do; s = s / nmol_in
    do i = 1, nmol_in; X(3*i-1) = X(3*i-1) - s; end do
    s = RZERO; do i = 1, nmol_in; s = s + X(3*i  ); end do; s = s / nmol_in
    do i = 1, nmol_in; X(3*i  ) = X(3*i  ) - s; end do
    s = RZERO; do i = 1, nmol_in; s = s + Y(3*i-2); end do; s = s / nmol_in
    do i = 1, nmol_in; Y(3*i-2) = Y(3*i-2) - s; end do
    s = RZERO; do i = 1, nmol_in; s = s + Y(3*i-1); end do; s = s / nmol_in
    do i = 1, nmol_in; Y(3*i-1) = Y(3*i-1) - s; end do
    s = RZERO; do i = 1, nmol_in; s = s + Y(3*i  ); end do; s = s / nmol_in
    do i = 1, nmol_in; Y(3*i  ) = Y(3*i  ) - s; end do
  end subroutine fill_coords

  !| Maximum of \( f \) over all the permutations, by enumeration.
  !
  !  For each permutation, \( f \) is the largest eigenvalue of \( K \) made from
  !
  !  \[ C_\sigma = \sum_i ( \mathbf{x}_i - \bar{\mathbf{x}} )
  !     ( \mathbf{y}_{\sigma(i)} - \bar{\mathbf{y}} )^\top \]
  !
  !  This is the transpose of the matrix in `mod_so3_bb`, which does not change the eigenvalues.
  subroutine brute_force_max(nmol_in, X, Y, best_lam)
    integer, intent(in) :: nmol_in
    !! Number of the molecules.
    real(RK), intent(in) :: X(*)
    !! Reference coordinates.
    real(RK), intent(in) :: Y(*)
    !! Target coordinates.
    real(RK), intent(out) :: best_lam
    !! Maximum of \( \lambda_\mathrm{max} \).
    integer(IK) :: perm(nmol_in), i, tmp, ii, jj
    real(RK)    :: CX(3), CY(3), Cmat(3, 3), Kmat(10), lam(4), V(4, 4)
    real(RK)    :: xi(3), yj(3), W_e4(40)
    integer(IK) :: ja, jb
    CX = RZERO; CY = RZERO
    do i = 1, nmol_in; CX = CX + X(3*i-2:3*i); CY = CY + Y(3*i-2:3*i); end do
    CX = CX / real(nmol_in, RK); CY = CY / real(nmol_in, RK)
    best_lam = -RHUGE
    do i = 1, nmol_in; perm(i) = i; end do
    do
      Cmat = RZERO
      do i = 1, nmol_in
        xi = X(3*i-2:3*i) - CX; yj = Y(3*perm(i)-2:3*perm(i)) - CY
        do jb = 1, 3
          do ja = 1, 3; Cmat(ja, jb) = Cmat(ja, jb) + xi(ja) * yj(jb); end do
        end do
      end do
      call build_K(Cmat, Kmat); call eigh4(Kmat, lam, V, W_e4)
      if (lam(4) > best_lam) best_lam = lam(4)
      ii = nmol_in - 1
      do while (ii >= 1); if (perm(ii) < perm(ii+1)) exit; ii = ii - 1; end do
      if (ii < 1) exit
      jj = nmol_in
      do while (perm(jj) <= perm(ii)); jj = jj - 1; end do
      tmp = perm(ii); perm(ii) = perm(jj); perm(jj) = tmp
      ii = ii + 1; jj = nmol_in
      do while (ii < jj)
        tmp = perm(ii); perm(ii) = perm(jj); perm(jj) = tmp; ii = ii + 1; jj = jj - 1
      end do
    end do
  end subroutine brute_force_max

end program test_so3_bb_greedy_3ddp
