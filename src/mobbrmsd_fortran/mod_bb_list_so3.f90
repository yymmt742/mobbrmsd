!| SO3 Branch-and-Bound interface for RMSD minimisation.
!  Pattern: init builds q(:) (header); setup/run/result take q(*) + W(*).
!  Caller allocates W(memsize) permanently and W_work(worksize) as shared scratch.
module mod_bb_list_so3
  use mod_params, only: IK, RK, RZERO => RZERO
  implicit none
  private

  public :: bb_list_so3_mol_spec
  public :: bb_list_so3
  public :: bb_list_so3_init
  public :: bb_list_so3_blocksize
  public :: bb_list_so3_memsize
  public :: bb_list_so3_worksize
  public :: bb_list_so3_setup
  public :: bb_list_so3_run
  public :: bb_list_so3_upperbound
  public :: bb_list_so3_n_kinds
  public :: bb_list_so3_total_nmol
  public :: bb_list_so3_total_natm
  public :: bb_list_so3_destroy
  public :: bb_list_so3_INDEX_UPPERBOUND

  ! W index constants
  integer(IK), parameter :: W_UPPERBOUND = 1
  integer(IK), parameter :: W_HEADER     = 1

  ! q index constants (internal layout)
  integer(IK), parameter :: QI_NKIND  = 1   ! number of molecule types
  integer(IK), parameter :: QI_TNMOL  = 2   ! sum of nmol over all kinds
  integer(IK), parameter :: QI_TNATM  = 3   ! sum of nmol*napm over all kinds
  integer(IK), parameter :: QI_HEADER = 3   ! fixed header slots

  ! Public alias for the W upper-bound slot
  integer(IK), parameter :: bb_list_so3_INDEX_UPPERBOUND = W_UPPERBOUND

!| Molecule-type specification passed to bb_list_so3_init.
!  sym(napm, nsym-1) lists atom-index permutations for symmetry ops 2..nsym
!  (op 1 is the identity and is not stored).
  type bb_list_so3_mol_spec
    integer(IK) :: nmol = 0   !! number of molecules of this type
    integer(IK) :: napm = 0   !! atoms per molecule
    integer(IK) :: nsym = 1   !! number of symmetry operations (including identity)
    integer(IK), allocatable :: sym(:, :)  !! sym(napm, nsym-1)
  end type bb_list_so3_mol_spec

!| Header type.  Used only during initialisation; setup/run/result accept q(*) directly.
  type bb_list_so3
    sequence
    integer(IK), allocatable :: q(:)
  end type bb_list_so3

contains

! ── helper ──────────────────────────────────────────────────────────────────

  pure function q_size(n_kinds, spec) result(res)
    integer(IK), intent(in)                :: n_kinds
    type(bb_list_so3_mol_spec), intent(in) :: spec(n_kinds)
    integer(IK) :: res, k
    res = QI_HEADER + 3 * n_kinds
    do k = 1, n_kinds
      if (spec(k)%nsym > 1) res = res + spec(k)%napm * (spec(k)%nsym - 1)
    end do
  end function q_size

! ── public API ──────────────────────────────────────────────────────────────

!| Initialise header q from a list of molecule-type specifications.
  pure subroutine bb_list_so3_init(this, n_kinds, spec)
    type(bb_list_so3), intent(inout)       :: this
    integer(IK), intent(in)                :: n_kinds
    type(bb_list_so3_mol_spec), intent(in) :: spec(n_kinds)
    integer(IK) :: k, j, qsz, total_nmol, total_natm, sym_size

    total_nmol = 0; total_natm = 0
    do k = 1, n_kinds
      total_nmol = total_nmol + spec(k)%nmol
      total_natm = total_natm + spec(k)%nmol * spec(k)%napm
    end do

    qsz = q_size(n_kinds, spec)
    if (allocated(this%q)) deallocate (this%q)
    allocate (this%q(qsz))
    this%q = 0

    this%q(QI_NKIND) = n_kinds
    this%q(QI_TNMOL) = total_nmol
    this%q(QI_TNATM) = total_natm

    ! per-kind scalars
    j = QI_HEADER + 1
    do k = 1, n_kinds
      this%q(j) = spec(k)%nmol; j = j + 1
      this%q(j) = spec(k)%napm; j = j + 1
      this%q(j) = spec(k)%nsym; j = j + 1
    end do

    ! sym tables (kind k: sym(napm_k, nsym_k-1), column-major)
    do k = 1, n_kinds
      if (spec(k)%nsym <= 1) cycle
      sym_size = spec(k)%napm * (spec(k)%nsym - 1)
      if (allocated(spec(k)%sym)) then
        this%q(j:j + sym_size - 1) = reshape(spec(k)%sym, [sym_size])
      end if
      j = j + sym_size
    end do
  end subroutine bb_list_so3_init

!| Size of q after init (= blocksize of the header block).
  pure function bb_list_so3_blocksize(this) result(res)
    type(bb_list_so3), intent(in) :: this
    integer(IK) :: res
    if (allocated(this%q)) then
      res = size(this%q, kind=IK)
    else
      res = 0_IK
    end if
  end function bb_list_so3_blocksize

!| Permanent real workspace size needed per problem instance.
  pure function bb_list_so3_memsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = W_HEADER  ! dummy: only the upper-bound slot
  end function bb_list_so3_memsize

!| Temporary real workspace size (may be shared across concurrent calls).
  pure function bb_list_so3_worksize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = 0_IK  ! dummy: full implementation will need DFS-stack space
  end function bb_list_so3_worksize

!| Set up W from reference coordinates X and target coordinates Y.
  pure subroutine bb_list_so3_setup(q, W, X, Y)
    integer(IK), intent(in) :: q(*)
    real(RK), intent(inout) :: W(*)
    real(RK), intent(in)    :: X(*), Y(*)
    W(W_UPPERBOUND) = RZERO  ! dummy: initialise best upper bound to zero
  end subroutine bb_list_so3_setup

!| Run branch-and-bound optimisation.
!  Dummy: no-op; the zero upper bound from setup is the returned result.
  pure subroutine bb_list_so3_run(q, W)
    integer(IK), intent(in)    :: q(*)
    real(RK), intent(inout)    :: W(*)
    ! dummy placeholder — full SO3 B&B goes here
  end subroutine bb_list_so3_run

!| Return the best upper bound found (−RMSD² convention; zero in the dummy).
  pure function bb_list_so3_upperbound(q, W) result(res)
    integer(IK), intent(in) :: q(*)
    real(RK), intent(in)    :: W(*)
    real(RK) :: res
    res = W(W_UPPERBOUND)
  end function bb_list_so3_upperbound

! ── accessor helpers (for testing / debugging) ───────────────────────────────

  pure function bb_list_so3_n_kinds(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = q(QI_NKIND)
  end function bb_list_so3_n_kinds

  pure function bb_list_so3_total_nmol(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = q(QI_TNMOL)
  end function bb_list_so3_total_nmol

  pure function bb_list_so3_total_natm(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = q(QI_TNATM)
  end function bb_list_so3_total_natm

!| Destroy: deallocate q.
  pure elemental subroutine bb_list_so3_destroy(this)
    type(bb_list_so3), intent(inout) :: this
    if (allocated(this%q)) deallocate (this%q)
  end subroutine bb_list_so3_destroy

end module mod_bb_list_so3
