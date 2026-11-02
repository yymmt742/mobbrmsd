program test_bb_list_so3
  use mod_params, only: IK, RK, RZERO
  use mod_dimspec_functions, only: D
  use mod_bb_list_so3
  use mod_unittest
  implicit none
  type(unittest) :: u
#ifdef USE_REAL32
  integer, parameter :: place = 3
#else
  integer, parameter :: place = 7
#endif

  ! single kind, no symmetry
  call u%init('bb_list_so3: single kind nsym=1, nmol=4, napm=3')
  call test_single(4_IK, 3_IK, 1_IK)

  ! single kind, with symmetry
  call u%init('bb_list_so3: single kind nsym=2, nmol=3, napm=4')
  call test_single_sym(3_IK, 4_IK)

  ! two kinds
  call u%init('bb_list_so3: two kinds {(5,3,1),(4,2,1)}')
  call test_two_kinds(5_IK, 3_IK, 1_IK, 4_IK, 2_IK, 1_IK)

  ! three kinds with symmetry in one
  call u%init('bb_list_so3: three kinds {(2,3,1),(3,4,2),(1,2,1)}')
  call test_three_kinds()

  ! memsize >= 1 and worksize >= 0 for all configs
  call u%init('bb_list_so3: memsize/worksize/statsize contract')
  call test_workspace_contract()

  ! setup zeros W; run is no-op; upperbound == 0
  call u%init('bb_list_so3: setup/run/upperbound dummy contract')
  call test_setup_run_upperbound()

  call u%finish_and_terminate()

contains

  ! ── helpers ─────────────────────────────────────────────────────────────

  subroutine make_spec_nosym(nmol, napm, nsym, s)
    integer(IK), intent(in)             :: nmol, napm, nsym
    type(bb_list_so3_mol_spec), intent(out) :: s
    s%nmol = nmol; s%napm = napm; s%nsym = nsym
  end subroutine make_spec_nosym

  ! ── test cases ──────────────────────────────────────────────────────────

  subroutine test_single(nmol, napm, nsym)
    integer(IK), intent(in) :: nmol, napm, nsym
    type(bb_list_so3) :: b
    type(bb_list_so3_mol_spec) :: spec(1)

    call make_spec_nosym(nmol, napm, nsym, spec(1))
    call bb_list_so3_init(b, 1_IK, spec)

    call u%assert_true(allocated(b%q), 'q allocated after init')
    call u%assert_true(bb_list_so3_blocksize(b) > 0_IK, 'blocksize > 0')
    call u%assert_true(bb_list_so3_statsize(b%q) >= 0_IK, 'statsize >= 0')
    call u%assert_equal(nmol, bb_list_so3_statsize(b%q), 'statsize = nmol')
    call u%assert_equal(1_IK, bb_list_so3_n_kinds(b%q), 'n_kinds = 1')
    call u%assert_equal(nmol, bb_list_so3_total_nmol(b%q), 'total_nmol')
    call u%assert_equal(nmol * napm, bb_list_so3_total_natm(b%q), 'total_natm')

    call bb_list_so3_destroy(b)
    call u%assert_false(allocated(b%q), 'q freed after destroy')
  end subroutine test_single

  subroutine test_single_sym(nmol, napm)
    integer(IK), intent(in) :: nmol, napm
    type(bb_list_so3) :: b
    type(bb_list_so3_mol_spec) :: spec(1)

    spec(1)%nmol = nmol; spec(1)%napm = napm; spec(1)%nsym = 2
    allocate (spec(1)%sym(napm, 1))
    block
      integer(IK) :: ii
      do ii = 1, napm
        spec(1)%sym(ii, 1) = napm - ii + 1
      end do
    end block

    call bb_list_so3_init(b, 1_IK, spec)
    call u%assert_true(allocated(b%q), 'q allocated (sym)')
    call u%assert_equal(nmol, bb_list_so3_statsize(b%q), 'statsize = nmol (sym)')
    call u%assert_equal(1_IK, bb_list_so3_n_kinds(b%q), 'n_kinds = 1 (sym)')
    call u%assert_equal(nmol, bb_list_so3_total_nmol(b%q), 'total_nmol (sym)')

    call bb_list_so3_destroy(b)
    deallocate (spec(1)%sym)
  end subroutine test_single_sym

  subroutine test_two_kinds(nm1, na1, ns1, nm2, na2, ns2)
    integer(IK), intent(in) :: nm1, na1, ns1, nm2, na2, ns2
    type(bb_list_so3) :: b
    type(bb_list_so3_mol_spec) :: spec(2)

    call make_spec_nosym(nm1, na1, ns1, spec(1))
    call make_spec_nosym(nm2, na2, ns2, spec(2))
    call bb_list_so3_init(b, 2_IK, spec)

    call u%assert_true(allocated(b%q), 'q allocated (2 kinds)')
    call u%assert_equal(2_IK, bb_list_so3_n_kinds(b%q), 'n_kinds = 2')
    call u%assert_equal(nm1 + nm2, bb_list_so3_total_nmol(b%q), 'total_nmol (2 kinds)')
    call u%assert_equal(nm1*na1 + nm2*na2, bb_list_so3_total_natm(b%q), 'total_natm (2 kinds)')
    call u%assert_equal(nm1 + nm2, bb_list_so3_statsize(b%q), 'statsize = total_nmol (2 kinds)')

    call bb_list_so3_destroy(b)
  end subroutine test_two_kinds

  subroutine test_three_kinds()
    type(bb_list_so3) :: b
    type(bb_list_so3_mol_spec) :: spec(3)
    ! kind 1: nmol=2, napm=3, nsym=1
    call make_spec_nosym(2_IK, 3_IK, 1_IK, spec(1))
    ! kind 2: nmol=3, napm=4, nsym=2 (with sym)
    spec(2)%nmol = 3; spec(2)%napm = 4; spec(2)%nsym = 2
    allocate (spec(2)%sym(4, 1))
    spec(2)%sym(:, 1) = [2_IK, 1_IK, 4_IK, 3_IK]
    ! kind 3: nmol=1, napm=2, nsym=1
    call make_spec_nosym(1_IK, 2_IK, 1_IK, spec(3))

    call bb_list_so3_init(b, 3_IK, spec)
    call u%assert_true(allocated(b%q), 'q allocated (3 kinds)')
    call u%assert_equal(3_IK, bb_list_so3_n_kinds(b%q), 'n_kinds = 3')
    call u%assert_equal(6_IK, bb_list_so3_total_nmol(b%q), 'total_nmol (3 kinds)')  ! 2+3+1
    call u%assert_equal(20_IK, bb_list_so3_total_natm(b%q), 'total_natm (3 kinds)') ! 2*3+3*4+1*2=20
    call u%assert_equal(6_IK, bb_list_so3_statsize(b%q), 'statsize = 6 (3 kinds)')

    call bb_list_so3_destroy(b)
    deallocate (spec(2)%sym)
  end subroutine test_three_kinds

  subroutine test_workspace_contract()
    type(bb_list_so3) :: b
    type(bb_list_so3_mol_spec) :: spec(1)
    integer(IK) :: ms, ws, ss

    call make_spec_nosym(5_IK, 3_IK, 1_IK, spec(1))
    call bb_list_so3_init(b, 1_IK, spec)
    ms = bb_list_so3_memsize(b%q)
    ws = bb_list_so3_worksize(b%q)
    ss = bb_list_so3_statsize(b%q)
    call u%assert_true(ms >= 1_IK, 'memsize >= 1')
    call u%assert_true(ws >= 0_IK, 'worksize >= 0')
    call u%assert_true(ss >= 0_IK, 'statsize >= 0')
    call u%assert_equal(5_IK, ss, 'statsize = nmol')
    call bb_list_so3_destroy(b)
  end subroutine test_workspace_contract

  subroutine test_setup_run_upperbound()
    type(bb_list_so3) :: b
    type(bb_list_so3_mol_spec) :: spec(1)
    real(RK), allocatable :: W(:), X_dummy(:), Y_dummy(:)
    integer(IK), allocatable :: S(:)
    integer(IK) :: natm_total

    call make_spec_nosym(3_IK, 2_IK, 1_IK, spec(1))
    call bb_list_so3_init(b, 1_IK, spec)

    natm_total = D * bb_list_so3_total_natm(b%q)
    allocate (W(bb_list_so3_memsize(b%q)))
    allocate (S(bb_list_so3_statsize(b%q)))
    allocate (X_dummy(natm_total), Y_dummy(natm_total))
    W = -1.0_RK
    S = -1_IK
    X_dummy = RZERO; Y_dummy = RZERO

    call bb_list_so3_setup(b%q, W, S, X_dummy, Y_dummy)
    call u%assert_almost_equal(RZERO, W(bb_list_so3_INDEX_UPPERBOUND), &
      &                        'W(UB) = 0 after setup', place=place)

    call bb_list_so3_run(b%q, W, S)
    call u%assert_almost_equal(RZERO, bb_list_so3_upperbound(b%q, W), &
      &                        'upperbound = 0 after run (dummy)', place=place)

    deallocate (W, S, X_dummy, Y_dummy)
    call bb_list_so3_destroy(b)
  end subroutine test_setup_run_upperbound

end program test_bb_list_so3
