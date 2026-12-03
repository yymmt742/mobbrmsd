!| SO3 Branch-and-Bound stub for D=2.
!  SO3 does not apply in 2D; run() is a no-op.  Same public API as the XD version.
module mod_bb_list_so3
  use mod_dimspec_functions, only: D, DD, compute_com
  use mod_params, only: IK, RK, RZERO
  implicit none
  private

  public :: bb_list_so3_mol_spec
  public :: bb_list_so3
  public :: bb_list_so3_init
  public :: bb_list_so3_destroy
  public :: bb_list_so3_blocksize
  public :: bb_list_so3_memsize
  public :: bb_list_so3_worksize
  public :: bb_list_so3_statsize
  public :: bb_list_so3_setup
  public :: bb_list_so3_run
  public :: bb_list_so3_run_iso
  public :: bb_list_so3_run_joint
  public :: bb_list_so3_upperbound
  public :: bb_list_so3_n_kinds
  public :: bb_list_so3_total_nmol
  public :: bb_list_so3_total_natm
  public :: bb_list_so3_gtotal
  public :: bb_list_so3_INDEX_UPPERBOUND

  integer(IK), parameter :: W_UPPERBOUND = 1_IK
  integer(IK), parameter :: W_XCOV_BASE  = 2_IK

  integer(IK), parameter :: QI_NKIND  = 1_IK
  integer(IK), parameter :: QI_TNMOL  = 2_IK
  integer(IK), parameter :: QI_TNATM  = 3_IK
  integer(IK), parameter :: QI_HEADER = 3_IK

  integer(IK), parameter :: bb_list_so3_INDEX_UPPERBOUND = W_UPPERBOUND

  type bb_list_so3_mol_spec
    integer(IK) :: nmol = 0
    integer(IK) :: napm = 0
    integer(IK) :: nsym = 1
    integer(IK), allocatable :: sym(:, :)
  end type bb_list_so3_mol_spec

  type bb_list_so3
    sequence
    integer(IK), allocatable :: q(:)
  end type bb_list_so3

contains

  pure function q_size(n_kinds, spec) result(res)
    integer(IK), intent(in) :: n_kinds
    type(bb_list_so3_mol_spec), intent(in) :: spec(n_kinds)
    integer(IK) :: res, k
    res = QI_HEADER + 3 * n_kinds
    do k = 1, n_kinds
      if (spec(k)%nsym > 1) res = res + spec(k)%napm * (spec(k)%nsym - 1)
    end do
  end function q_size

  pure function kind_nmol(q, k) result(res)
    integer(IK), intent(in) :: q(*), k
    integer(IK) :: res
    res = q(QI_HEADER + 3 * (k - 1) + 1)
  end function kind_nmol

  pure function kind_napm(q, k) result(res)
    integer(IK), intent(in) :: q(*), k
    integer(IK) :: res
    res = q(QI_HEADER + 3 * (k - 1) + 2)
  end function kind_napm

  pure function kind_nsym(q, k) result(res)
    integer(IK), intent(in) :: q(*), k
    integer(IK) :: res
    res = q(QI_HEADER + 3 * (k - 1) + 3)
  end function kind_nsym

  pure function xcov_cb(q, k) result(res)
    integer(IK), intent(in) :: q(*), k
    integer(IK) :: res
    res = 1_IK + DD * kind_nsym(q, k)
  end function xcov_cb

  pure function xcov_cl(q, k) result(res)
    integer(IK), intent(in) :: q(*), k
    integer(IK) :: res
    res = xcov_cb(q, k) * kind_nmol(q, k)
  end function xcov_cl

  pure function xcov_kind_sz(q, k) result(res)
    integer(IK), intent(in) :: q(*), k
    integer(IK) :: res
    res = xcov_cl(q, k) * kind_nmol(q, k)
  end function xcov_kind_sz

  pure subroutine bb_list_so3_init(this, n_kinds, spec)
    type(bb_list_so3), intent(inout) :: this
    integer(IK), intent(in) :: n_kinds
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
    j = QI_HEADER + 1
    do k = 1, n_kinds
      this%q(j) = spec(k)%nmol; j = j + 1
      this%q(j) = spec(k)%napm; j = j + 1
      this%q(j) = spec(k)%nsym; j = j + 1
    end do
    do k = 1, n_kinds
      if (spec(k)%nsym <= 1) cycle
      sym_size = spec(k)%napm * (spec(k)%nsym - 1)
      if (allocated(spec(k)%sym)) then
        this%q(j:j + sym_size - 1) = reshape(spec(k)%sym, [sym_size])
      end if
      j = j + sym_size
    end do
  end subroutine bb_list_so3_init

  pure function bb_list_so3_blocksize(this) result(res)
    type(bb_list_so3), intent(in) :: this
    integer(IK) :: res
    if (allocated(this%q)) then
      res = size(this%q, kind=IK)
    else
      res = 0_IK
    end if
  end function bb_list_so3_blocksize

  pure function bb_list_so3_memsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res, k
    res = W_XCOV_BASE - 1_IK
    do k = 1, q(QI_NKIND)
      res = res + xcov_kind_sz(q, k)
    end do
  end function bb_list_so3_memsize

  pure function bb_list_so3_worksize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = 0_IK
  end function bb_list_so3_worksize

  pure function bb_list_so3_statsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = q(QI_TNMOL)
  end function bb_list_so3_statsize

  pure subroutine bb_list_so3_setup(q, W, S, X, Y)
    integer(IK), intent(in)    :: q(*)
    real(RK), intent(inout)    :: W(*)
    integer(IK), intent(inout) :: S(*)
    real(RK), intent(in)       :: X(*), Y(*)
    W(W_UPPERBOUND) = RZERO
    S(1:q(QI_TNMOL)) = 0_IK
  end subroutine bb_list_so3_setup

  ! 2D: SO3 does not apply; run and iso/joint variants are all no-ops
  subroutine bb_list_so3_run_iso(q, W, S, X, Y, greedy)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(inout)        :: W(*)
    integer(IK), intent(inout)        :: S(*)
    real(RK),    intent(in)           :: X(*), Y(*)
    logical,     intent(in), optional :: greedy
  end subroutine bb_list_so3_run_iso

  subroutine bb_list_so3_run_joint(q, W, S, greedy)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(inout)        :: W(*)
    integer(IK), intent(inout)        :: S(*)
    logical,     intent(in), optional :: greedy
  end subroutine bb_list_so3_run_joint

  pure subroutine bb_list_so3_run(q, W, S)
    integer(IK), intent(in)    :: q(*)
    real(RK), intent(inout)    :: W(*)
    integer(IK), intent(inout) :: S(*)
  end subroutine bb_list_so3_run

  pure function bb_list_so3_upperbound(q, W) result(res)
    integer(IK), intent(in) :: q(*)
    real(RK), intent(in)    :: W(*)
    real(RK) :: res
    res = W(W_UPPERBOUND)
  end function bb_list_so3_upperbound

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

  pure function bb_list_so3_gtotal(q, W) result(res)
    integer(IK), intent(in) :: q(*)
    real(RK), intent(in)    :: W(*)
    real(RK) :: res
    res = RZERO
  end function bb_list_so3_gtotal

  pure elemental subroutine bb_list_so3_destroy(this)
    type(bb_list_so3), intent(inout) :: this
    if (allocated(this%q)) deallocate (this%q)
  end subroutine bb_list_so3_destroy

end module mod_bb_list_so3
