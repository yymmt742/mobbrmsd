!| SO3 Branch-and-Bound stub for D=2.
!  SO3 does not apply in 2D; run() is a no-op.  Same public API as the XD version.
module mod_so3_bb
  use mod_dimspec_functions, only: D, DD, compute_com
  use mod_params, only: IK, RK, RZERO
  implicit none
  private

  public :: so3_bb_mol_spec
  public :: so3_bb
  public :: so3_bb_init
  public :: so3_bb_destroy
  public :: so3_bb_blocksize
  public :: so3_bb_memsize
  public :: so3_bb_worksize
  public :: so3_bb_statsize
  public :: so3_bb_setup
  public :: so3_bb_run
  public :: so3_bb_run_iso
  public :: so3_bb_run_joint
  public :: so3_bb_step
  public :: so3_bb_is_done
  public :: so3_bb_upperbound
  public :: so3_bb_n_kinds
  public :: so3_bb_total_nmol
  public :: so3_bb_total_natm
  public :: so3_bb_gtotal
  public :: so3_bb_n_nodes
  public :: so3_bb_INDEX_UPPERBOUND

  integer(IK), parameter :: W_UPPERBOUND = 1_IK
  integer(IK), parameter :: W_XCOV_BASE  = 2_IK

  integer(IK), parameter :: QI_NKIND  = 1_IK
  integer(IK), parameter :: QI_TNMOL  = 2_IK
  integer(IK), parameter :: QI_TNATM  = 3_IK
  integer(IK), parameter :: QI_HEADER = 3_IK

  integer(IK), parameter :: so3_bb_INDEX_UPPERBOUND = W_UPPERBOUND

  type so3_bb_mol_spec
    integer(IK) :: nmol = 0
    integer(IK) :: napm = 0
    integer(IK) :: nsym = 1
    integer(IK), allocatable :: sym(:, :)
  end type so3_bb_mol_spec

  type so3_bb
    sequence
    integer(IK), allocatable :: q(:)
  end type so3_bb

contains

  pure function q_size(n_kinds, spec) result(res)
    integer(IK), intent(in) :: n_kinds
    type(so3_bb_mol_spec), intent(in) :: spec(n_kinds)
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

  pure subroutine so3_bb_init(this, n_kinds, spec)
    type(so3_bb), intent(inout) :: this
    integer(IK), intent(in) :: n_kinds
    type(so3_bb_mol_spec), intent(in) :: spec(n_kinds)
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
  end subroutine so3_bb_init

  pure function so3_bb_blocksize(this) result(res)
    type(so3_bb), intent(in) :: this
    integer(IK) :: res
    if (allocated(this%q)) then
      res = size(this%q, kind=IK)
    else
      res = 0_IK
    end if
  end function so3_bb_blocksize

  pure function so3_bb_memsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res, k
    res = W_XCOV_BASE - 1_IK
    do k = 1, q(QI_NKIND)
      res = res + xcov_kind_sz(q, k)
    end do
  end function so3_bb_memsize

  pure function so3_bb_worksize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = 0_IK
  end function so3_bb_worksize

  pure function so3_bb_statsize(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = q(QI_TNMOL) + 1_IK
  end function so3_bb_statsize

  pure function so3_bb_n_nodes(q, S) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK), intent(in) :: S(*)
    integer(IK)             :: res
    res = S(so3_bb_statsize(q))
  end function so3_bb_n_nodes

  pure subroutine so3_bb_setup(q, W, S, X, Y)
    integer(IK), intent(in)    :: q(*)
    real(RK), intent(inout)    :: W(*)
    integer(IK), intent(inout) :: S(*)
    real(RK), intent(in)       :: X(*), Y(*)
    W(W_UPPERBOUND) = RZERO
    S(1 : q(QI_TNMOL) + 1) = 0_IK
  end subroutine so3_bb_setup

  ! 2D: SO3 does not apply; run and iso/joint variants are all no-ops
  subroutine so3_bb_run_iso(q, W, S, X, Y, greedy, max_iter, cutoff, ub_cutoff, difflim, difflim_absolute)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(inout)        :: W(*)
    integer(IK), intent(inout)        :: S(*)
    real(RK),    intent(in)           :: X(*), Y(*)
    logical,     intent(in), optional :: greedy
    integer(IK), intent(in), optional :: max_iter
    real(RK),    intent(in), optional :: cutoff, ub_cutoff, difflim
    logical,     intent(in), optional :: difflim_absolute
  end subroutine so3_bb_run_iso

  subroutine so3_bb_run_joint(q, W, S, greedy, max_iter, cutoff, ub_cutoff, difflim, difflim_absolute)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(inout)        :: W(*)
    integer(IK), intent(inout)        :: S(*)
    logical,     intent(in), optional :: greedy
    integer(IK), intent(in), optional :: max_iter
    real(RK),    intent(in), optional :: cutoff, ub_cutoff, difflim
    logical,     intent(in), optional :: difflim_absolute
  end subroutine so3_bb_run_joint

  pure subroutine so3_bb_run(q, W, S, greedy, max_iter, cutoff, ub_cutoff, difflim, difflim_absolute)
    integer(IK), intent(in)    :: q(*)
    real(RK), intent(inout)    :: W(*)
    integer(IK), intent(inout) :: S(*)
    logical,     intent(in), optional :: greedy
    integer(IK), intent(in), optional :: max_iter
    real(RK),    intent(in), optional :: cutoff, ub_cutoff, difflim
    logical,     intent(in), optional :: difflim_absolute
  end subroutine so3_bb_run

  subroutine so3_bb_step(q, W, S, max_iter, cutoff, ub_cutoff, difflim, difflim_absolute)
    integer(IK), intent(in)           :: q(*)
    real(RK),    intent(inout)        :: W(*)
    integer(IK), intent(inout)        :: S(*)
    integer(IK), intent(in)           :: max_iter
    real(RK),    intent(in), optional :: cutoff, ub_cutoff, difflim
    logical,     intent(in), optional :: difflim_absolute
  end subroutine so3_bb_step

  pure function so3_bb_is_done(q, S) result(res)
    integer(IK), intent(in) :: q(*), S(*)
    logical :: res
    res = .true.
  end function so3_bb_is_done

  pure function so3_bb_upperbound(q, W) result(res)
    integer(IK), intent(in) :: q(*)
    real(RK), intent(in)    :: W(*)
    real(RK) :: res
    res = W(W_UPPERBOUND)
  end function so3_bb_upperbound

  pure function so3_bb_n_kinds(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = q(QI_NKIND)
  end function so3_bb_n_kinds

  pure function so3_bb_total_nmol(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = q(QI_TNMOL)
  end function so3_bb_total_nmol

  pure function so3_bb_total_natm(q) result(res)
    integer(IK), intent(in) :: q(*)
    integer(IK) :: res
    res = q(QI_TNATM)
  end function so3_bb_total_natm

  pure function so3_bb_gtotal(q, W) result(res)
    integer(IK), intent(in) :: q(*)
    real(RK), intent(in)    :: W(*)
    real(RK) :: res
    res = RZERO
  end function so3_bb_gtotal

  pure elemental subroutine so3_bb_destroy(this)
    type(so3_bb), intent(inout) :: this
    if (allocated(this%q)) deallocate (this%q)
  end subroutine so3_bb_destroy

end module mod_so3_bb
