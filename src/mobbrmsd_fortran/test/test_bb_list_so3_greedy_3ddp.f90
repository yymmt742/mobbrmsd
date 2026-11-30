!| Correctness test: greedy warmstart vs brute-force (nmol=2..5, napm=1, nsym=1).
program test_bb_list_so3_greedy_3ddp
  use mod_params, only: IK, RK, RZERO, RHUGE
  use mod_dimspec_functions, only: D
  use mod_bb_list_so3
  use mod_constrained_rotation, only: build_K, eigh4
  implicit none

  integer, parameter :: N_TRIAL = 10
  integer, parameter :: BF_MAX  = 5

  integer :: nmol, n_pass, n_fail, itrial
  type(bb_list_so3)         :: b
  type(bb_list_so3_mol_spec) :: spec(1)
  real(RK), allocatable :: W(:), X(:), Y(:)
  integer(IK), allocatable :: S(:)
  integer(IK) :: natm_total
  real(RK) :: bb_val, bf_val

  n_pass = 0; n_fail = 0
  do nmol = 2, BF_MAX
    spec(1)%nmol = int(nmol, IK); spec(1)%napm = 1_IK; spec(1)%nsym = 1_IK
    call bb_list_so3_init(b, 1_IK, spec)
    natm_total = D * bb_list_so3_total_natm(b%q)
    allocate(W(bb_list_so3_memsize(b%q)), S(bb_list_so3_statsize(b%q)))
    allocate(X(natm_total), Y(natm_total))
    do itrial = 1, N_TRIAL
      call fill_coords(nmol, itrial, X, Y)
      call bb_list_so3_setup(b%q, W, S, X, Y)
      call bb_list_so3_run(b%q, W, S, greedy=.true.)
      bb_val = -W(bb_list_so3_INDEX_UPPERBOUND)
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
    call bb_list_so3_destroy(b)
  end do
  write(*, '(a,i0,a,i0)') 'PASS=', n_pass, '  FAIL=', n_fail
  if (n_fail > 0) stop 1

contains

  subroutine fill_coords(nmol_in, seed, X, Y)
    integer, intent(in)   :: nmol_in, seed
    real(RK), intent(out) :: X(*), Y(*)
    integer :: i
    real(RK) :: s
    s = real(mod(seed * 1664525 + 1013904223, 2**30), RK)
    do i = 1, 3 * nmol_in
      s = mod(s * 1664525.0_RK + 1013904223.0_RK, 2.0_RK**30)
      X(i) = (s / 2.0_RK**30) * 4.0_RK - 2.0_RK
      s = mod(s * 1664525.0_RK + 1013904223.0_RK, 2.0_RK**30)
      Y(i) = (s / 2.0_RK**30) * 4.0_RK - 2.0_RK
    end do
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

  subroutine brute_force_max(nmol_in, X, Y, best_lam)
    integer, intent(in)   :: nmol_in
    real(RK), intent(in)  :: X(*), Y(*)
    real(RK), intent(out) :: best_lam
    integer(IK) :: perm(nmol_in), i, tmp, ii, jj
    real(RK)    :: CX(3), CY(3), Cmat(3, 3), Kmat(4, 4), lam(4), V(4, 4)
    real(RK)    :: xi(3), yj(3)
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
      call build_K(Cmat, Kmat); call eigh4(Kmat, lam, V)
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

end program test_bb_list_so3_greedy_3ddp
