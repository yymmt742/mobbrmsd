!| Fine-grained profiler for mod_constrained_rotation.
!
!  Uses mod_constrained_rotation_prof (same code, all subroutines public)
!  to time each private subroutine directly.
!
!  Output CSV: name,param,n_calls,ns_per_call
program profile_constrained
  use mod_constrained_rotation_prof
  use mod_params, only: IK, RK
  implicit none

  integer, parameter :: NREP    = 200000
  integer, parameter :: NCS_MAX = 11
  real(RK), parameter :: TOL   = 1.0e-10_RK

  integer  :: trial, ncs, n_roots
  real(RK) :: K(4,4), lam(4), V(4,4), C33(3,3)
  real(RK) :: A3(3,3), lam3(3), V3(3,3), W3(24)
  real(RK) :: constraints(4, NCS_MAX)
  real(RK) :: ub, c_tilde(4), roots(3)
  real(RK) :: q4(4), q_out(4)
  real(RK) :: W_try(5), W_edge(32), W_vtx(22), W_cnb_u(4,3)
  logical  :: ok
  real     :: cpu0, cpu1
  real(RK) :: t_cu(0:NCS_MAX)

  ! ── setup ────────────────────────────────────────────────────────────────
  call random_number(C33); C33 = C33*2-1
  call build_K(C33, K)
  call eigh4(K, lam, V)

  call random_number(constraints)
  constraints = constraints*2-1
  do ncs = 1, NCS_MAX
    constraints(:,ncs) = constraints(:,ncs) / sqrt(sum(constraints(:,ncs)**2))
  end do
  q4 = V(:,4)

  call random_number(A3); A3 = A3 + transpose(A3)
  call random_number(c_tilde); c_tilde = c_tilde*2-1

  write(*,'(a)') 'name,param,n_calls,ns_per_call'

  ! ── build_K ──────────────────────────────────────────────────────────────
  call cpu_time(cpu0)
  do trial = 1, NREP
    call build_K(C33, K)
  end do
  call cpu_time(cpu1)
  write(*,'(a,i0,a,f12.1)') 'build_K,,', NREP, ',', ns_per(cpu0,cpu1,NREP)

  ! ── eigh4 ─────────────────────────────────────────────────────────────────
  call cpu_time(cpu0)
  do trial = 1, NREP
    call eigh4(K, lam, V)
  end do
  call cpu_time(cpu1)
  write(*,'(a,i0,a,f12.1)') 'eigh4,,', NREP, ',', ns_per(cpu0,cpu1,NREP)

  ! ── eigh3 ─────────────────────────────────────────────────────────────────
  call cpu_time(cpu0)
  do trial = 1, NREP
    call eigh3(A3, lam3, V3, W3)
  end do
  call cpu_time(cpu1)
  write(*,'(a,i0,a,f12.1)') 'eigh3,,', NREP, ',', ns_per(cpu0,cpu1,NREP)

  ! ── feasible ──────────────────────────────────────────────────────────────
  call cpu_time(cpu0)
  do trial = 1, NREP
    call feasible(q4, constraints, int(NCS_MAX,IK), TOL, ok)
  end do
  call cpu_time(cpu1)
  write(*,'(a,i0,a,i0,a,f12.1)') 'feasible,ncs=', NCS_MAX, ',', NREP, ',', ns_per(cpu0,cpu1,NREP)

  ! ── constraint_null_basis ─────────────────────────────────────────────────
  call cpu_time(cpu0)
  do trial = 1, NREP
    call constraint_null_basis(constraints(:,1), TOL, W_cnb_u, ok)
  end do
  call cpu_time(cpu1)
  write(*,'(a,i0,a,f12.1)') 'constraint_null_basis,,', NREP, ',', ns_per(cpu0,cpu1,NREP)

  ! ── try_q ─────────────────────────────────────────────────────────────────
  ub = -huge(ub)
  call cpu_time(cpu0)
  do trial = 1, NREP
    call try_q(q4, K, constraints, int(NCS_MAX,IK), TOL, ub, W_try)
  end do
  call cpu_time(cpu1)
  write(*,'(a,i0,a,i0,a,f12.1)') 'try_q,ncs=', NCS_MAX, ',', NREP, ',', ns_per(cpu0,cpu1,NREP)

  ! ── null2 ─────────────────────────────────────────────────────────────────
  block
    real(RK) :: ns2(4,2), Wn2(21)
    call cpu_time(cpu0)
    do trial = 1, NREP
      call null2(constraints(:,1), constraints(:,2), ns2, TOL, Wn2)
    end do
    call cpu_time(cpu1)
  end block
  write(*,'(a,i0,a,f12.1)') 'null2,,', NREP, ',', ns_per(cpu0,cpu1,NREP)

  ! ── edge_candidate ────────────────────────────────────────────────────────
  call cpu_time(cpu0)
  do trial = 1, NREP
    call edge_candidate(K, constraints(:,1), constraints(:,2), TOL, q_out, W_edge)
  end do
  call cpu_time(cpu1)
  write(*,'(a,i0,a,f12.1)') 'edge_candidate,,', NREP, ',', ns_per(cpu0,cpu1,NREP)

  ! ── null3 ─────────────────────────────────────────────────────────────────
  block
    real(RK) :: ns3(4,1), Wn3(17)
    call cpu_time(cpu0)
    do trial = 1, NREP
      call null3(constraints(:,1), constraints(:,2), constraints(:,3), ns3, TOL, Wn3)
    end do
    call cpu_time(cpu1)
  end block
  write(*,'(a,i0,a,f12.1)') 'null3,,', NREP, ',', ns_per(cpu0,cpu1,NREP)

  ! ── vertex_candidate ──────────────────────────────────────────────────────
  call cpu_time(cpu0)
  do trial = 1, NREP
    call vertex_candidate(constraints(:,1), constraints(:,2), constraints(:,3), TOL, q_out, W_vtx)
  end do
  call cpu_time(cpu1)
  write(*,'(a,i0,a,f12.1)') 'vertex_candidate,,', NREP, ',', ns_per(cpu0,cpu1,NREP)

  ! ── secular_roots_newton ──────────────────────────────────────────────────
  call cpu_time(cpu0)
  do trial = 1, NREP
    call secular_roots_newton(lam, c_tilde, TOL, roots, n_roots)
  end do
  call cpu_time(cpu1)
  write(*,'(a,i0,a,f12.1)') 'secular_roots_newton,,', NREP, ',', ns_per(cpu0,cpu1,NREP)

  ! ── constrained_upper sweep ───────────────────────────────────────────────
  do ncs = 0, NCS_MAX
    call cpu_time(cpu0)
    do trial = 1, NREP
      call constrained_upper(K, lam, V, constraints, int(ncs,IK), TOL, ub)
    end do
    call cpu_time(cpu1)
    t_cu(ncs) = ns_per(cpu0,cpu1,NREP)
    write(*,'(a,i2,a,i0,a,f12.1)') 'constrained_upper,ncs=', ncs, ',', NREP, ',', t_cu(ncs)
  end do

  ! ── finite-difference phase decomposition ────────────────────────────────
  write(*,'(/,a)') '--- finite-difference phase decomposition ---'
  write(*,'(a)') '  delta(ncs=n) = t_cu(n) - t_cu(n-1)'
  write(*,'(a)') '  face cost    ≈ delta(1) = delta(2)       [O(ncs)]'
  write(*,'(a)') '  edge cost    ≈ delta(2)-delta(1)          [O(ncs^2)]'
  write(*,'(a)') '  vertex cost  ≈ delta(3)-2*delta(2)+delta(1) [O(ncs^3)]'
  write(*,*)
  write(*,'(a)') 'ncs,delta_ns,2nd_diff_ns,3rd_diff_ns'
  block
    real(RK) :: d1, d2, d3
    integer  :: n
    do n = 1, NCS_MAX
      d1 = t_cu(n)   - t_cu(n-1)
      if (n >= 2) then
        d2 = (t_cu(n) - t_cu(n-1)) - (t_cu(n-1) - t_cu(n-2))
      else
        d2 = 0.0_RK
      end if
      if (n >= 3) then
        d3 = (t_cu(n)-t_cu(n-1)) - 2*(t_cu(n-1)-t_cu(n-2)) + (t_cu(n-2)-t_cu(n-3))
      else
        d3 = 0.0_RK
      end if
      write(*,'(i3,3f12.1)') n, d1, d2, d3
    end do
  end block

contains

  pure function ns_per(c0, c1, n) result(r)
    real, intent(in)     :: c0, c1
    integer, intent(in)  :: n
    real(RK)             :: r
    r = real(c1-c0,RK)/real(n,RK)*1.0e9_RK
  end function ns_per

end program profile_constrained
