"""
Unit tests for SO3Cell and cell_mobbrmsd_lb.

Tests:
  1. SO3Cell: root_cells, halfplanes unit norm, 16-way tiling, SB mediant growth
  2. mobbrmsd_lb valid lower bound: lb <= SSD(R) for sampled R; lb >= 0
  3. Convergence: lb(cell_k) -> SSD(R*, sigma*) as cell_k shrinks to {R*}
"""

import sys
import numpy as np
from itertools import permutations

sys.path.insert(0, r'C:\Users\miyukisum\code\mobbrmsd\scripts')

from so3_cell import SO3Cell, cell_mobbrmsd_lb


def linear_sum_assignment(cost):
    """Minimise sum of selected entries (one per row/col). Brute-force for n<=8."""
    n = cost.shape[0]
    best_val = np.inf
    best_col = tuple(range(n))
    for sigma in permutations(range(n)):
        val = sum(cost[i, sigma[i]] for i in range(n))
        if val < best_val:
            best_val = val
            best_col = sigma
    return np.arange(n), np.array(best_col)


# ------------------------------------------------------------------ helpers

def q_to_R(q):
    """Unit quaternion (q0,q1,q2,q3) -> 3x3 rotation matrix."""
    q0, q1, q2, q3 = q
    return np.array([
        [q0*q0+q1*q1-q2*q2-q3*q3, 2*(q1*q2-q0*q3),         2*(q1*q3+q0*q2)],
        [2*(q1*q2+q0*q3),         q0*q0-q1*q1+q2*q2-q3*q3, 2*(q2*q3-q0*q1)],
        [2*(q1*q3-q0*q2),         2*(q2*q3+q0*q1),         q0*q0-q1*q1-q2*q2+q3*q3],
    ])


def K_from_outer(a, b):
    """
    4x4 symmetric K: q^T K q = tr[R(q) outer(a,b)] = (R a)·b
    C = outer(a,b) = a b^T  (3x3)
    """
    C = np.outer(a, b)
    K = np.zeros((4, 4))
    K[0, 0] =  C[0,0] + C[1,1] + C[2,2]
    K[0, 1] = K[1, 0] =  C[1,2] - C[2,1]
    K[0, 2] = K[2, 0] =  C[2,0] - C[0,2]
    K[0, 3] = K[3, 0] =  C[0,1] - C[1,0]
    K[1, 1] =  C[0,0] - C[1,1] - C[2,2]
    K[1, 2] = K[2, 1] =  C[0,1] + C[1,0]
    K[1, 3] = K[3, 1] =  C[2,0] + C[0,2]
    K[2, 2] = -C[0,0] + C[1,1] - C[2,2]
    K[2, 3] = K[3, 2] =  C[1,2] + C[2,1]
    K[3, 3] = -C[0,0] - C[1,1] + C[2,2]
    return K


def build_K_arr(A, B):
    """K_arr[i,j] = K_from_outer(A[i], B[j]),  shape (n,n,4,4)."""
    n = len(A)
    K_arr = np.zeros((n, n, 4, 4))
    for i in range(n):
        for j in range(n):
            K_arr[i, j] = K_from_outer(A[i], B[j])
    return K_arr


def ssd_optimal(R, A, B):
    """min_sigma ||R A - B_sigma||^2 via Hungarian (R applied row-wise to A)."""
    RA = A @ R.T                                           # (n,3)
    D  = np.sum((RA[:, None, :] - B[None, :, :])**2, axis=2)  # (n,n)
    row, col = linear_sum_assignment(D)
    return float(np.sum(D[row, col]))


def q_in_cell(q, cell, tol=1e-10):
    """Return True if unit quaternion q satisfies all constraints of cell."""
    rho = q[1]**2 + q[2]**2 + q[3]**2
    if not (cell.r1 - tol <= rho <= cell.r2 + tol):
        return False
    return all(float(np.dot(x, q)) >= -tol for x in cell.halfplanes())


def find_child_containing(q, cell):
    """
    Descend one level: return the unique child of cell that contains q.
    For each SB pair: compare ratio of q to mediant → is_left iff ratio >= mediant.
    For radial:       is_left iff |x|^2 <= r_mid.
    """
    s1, s2, s3 = cell.oct
    pairs = [(1, 2, s1, s2),   # pair 0: (q1, q2)
             (1, 3, s1, s3),   # pair 1: (q1, q3)
             (2, 3, s2, s3)]   # pair 2: (q2, q3)

    b_flags = []
    for p, (ci, cj, si, sj) in enumerate(pairs):
        mm, mn = cell._mediant(p)
        # mn >= 1 always (lo_n >= 1; hi_n >= 0; mn = lo_n + hi_n >= 1)
        med   = float(mm) / float(mn)
        q_ci  = float(q[ci]) * si       # > 0 in this octant
        q_cj  = float(q[cj]) * sj
        ratio = q_cj / q_ci if q_ci > 1e-14 else np.inf
        # is_left=True ↔ lo → mediant ↔ ratio >= mediant (larger-ratio sub-region)
        b_flags.append(ratio >= med)

    rho   = float(q[1]**2 + q[2]**2 + q[3]**2)
    r_mid = SO3Cell._rad_midpoint(cell.r1, cell.r2)
    br    = rho <= r_mid   # True → [r1, r_mid] child

    meds   = [cell._mediant(p) for p in range(3)]
    sb_new = cell.sb.copy()
    for p, b, (mm, mn) in zip(range(3), b_flags, meds):
        if b:   # lo → mediant
            sb_new[p, 0] = mm; sb_new[p, 1] = mn
        else:   # hi → mediant
            sb_new[p, 2] = mm; sb_new[p, 3] = mn

    r1_c = cell.r1  if br else r_mid
    r2_c = r_mid    if br else cell.r2
    return SO3Cell(cell.oct.copy(), sb_new, r1_c, r2_c)


# ============================================================
# Test 1: Basic SO3Cell
# ============================================================

def test_basic():
    print("=== Test 1: Basic SO3Cell ===")
    rng = np.random.default_rng(0)

    roots = SO3Cell.root_cells()
    assert len(roots) == 8, f"expected 8 roots, got {len(roots)}"

    for root in roots:
        # All halfplane normals must be unit vectors
        for v in root.halfplanes():
            n = float(np.linalg.norm(v))
            assert abs(n - 1.0) < 1e-12, f"halfplane not unit: norm={n}, v={v}"

        # children() must return exactly 16 cells
        ch = root.children()
        assert len(ch) == 16, f"expected 16 children, got {len(ch)}"

        # Every sample from parent must land in at least one child
        for _ in range(50):
            q = root.sample_quaternion(rng)
            assert any(q_in_cell(q, c) for c in ch), \
                f"sample q={q} not in any child"

    print("  root_cells OK (8 octants)")
    print("  halfplanes unit norm OK")
    print("  16-way tiling OK (every parent sample in >= 1 child)")

    # Radial midpoint: F(r*) = pi/4 for the whole interval [0,1]
    r_mid = SO3Cell._rad_midpoint(0.0, 1.0)
    err = abs(SO3Cell._F(r_mid) - np.pi / 4)
    assert err < 1e-12, f"F(r_mid) - pi/4 = {err:.2e}"
    print(f"  radial midpoint r*={r_mid:.8f}, F(r*)=pi/4 OK (err={err:.2e})")

    # SB integers grow at Fibonacci rate under alternating L/R splits.
    # Mediant numerator at step k: Fib(k+2).  After 15 alternations: Fib(17)=1597.
    cell = roots[0]
    for k in range(15):
        cell = cell.split_pair(0, k % 2 == 0)   # alternate L/R
    # _mediant(0) = (lo_m + hi_m, lo_n + hi_n)
    mm, mn = cell._mediant(0)
    assert mm > 100, f"SB Fibonacci growth too slow: med_m={mm}"
    print(f"  SB Fibonacci growth OK (mediant numerator after 15 L/R = {mm})")

    # Depth-2 produces 16^2 = 256 cells from one root
    lvl2 = [gc for c in roots[0].children() for gc in c.children()]
    assert len(lvl2) == 256
    print("  depth-2 cell count OK (256)")


# ============================================================
# Test 2: mobbrmsd_lb valid lower bound
# ============================================================

def test_lb_valid():
    print("=== Test 2: mobbrmsd_lb valid lower bound ===")
    rng = np.random.default_rng(42)
    n = 4
    A = rng.normal(size=(n, 3))
    B = rng.normal(size=(n, 3))
    sum_sq = float(np.sum(A**2) + np.sum(B**2))
    K_arr  = build_K_arr(A, B)

    # Use shallow 2-way splits so rejection sampling stays fast.
    # 16-way (children()) at depth 5 gives ~10^-7 hit prob — too slow.
    root = SO3Cell.root_cells()[0]
    test_cells = [root]
    c = root
    for p in range(3):
        c = c.split_pair(p, True)   # one SB split per pair → 1/8 angular volume
        test_cells.append(c)
    c = c.split_radial(True)        # one radial split → ~1/16 total
    test_cells.append(c)
    c = c.split_radial(False)
    test_cells.append(c)

    for depth, cell in enumerate(test_cells):
        lb = cell_mobbrmsd_lb(cell, K_arr, sum_sq)

        # Non-negativity: SSD >= 0
        assert lb >= -1e-10, f"depth={depth}: lb={lb:.8f} < 0"

        # Validity: lb <= SSD(R) for 100 samples from cell
        n_violations = 0
        for _ in range(100):
            q   = cell.sample_quaternion(rng)
            R   = q_to_R(q)
            ssd = ssd_optimal(R, A, B)
            if lb > ssd + 1e-7:
                n_violations += 1

        assert n_violations == 0, \
            f"depth={depth}: lb={lb:.8f} violated for {n_violations}/100 samples"

        print(f"  depth={depth}: lb={lb:.6f}  lb<=SSD OK (100 samples)")

    print("  lb >= 0 OK, lb <= SSD(R) for all sampled R OK")


# ============================================================
# Test 3: Convergence lb -> SSD(R*, sigma*) as cell -> 0
# ============================================================

def test_convergence():
    print("=== Test 3: lb -> SSD(R*, sigma*) as cell -> 0 ===")
    rng = np.random.default_rng(7)
    n = 3
    A = rng.normal(size=(n, 3))
    B = rng.normal(size=(n, 3))
    sum_sq = float(np.sum(A**2) + np.sum(B**2))
    K_arr  = build_K_arr(A, B)

    # q* : random quaternion in first octant interior (avoid near-boundaries)
    q_raw   = np.abs(rng.normal(size=4)) + 0.2
    q_star  = q_raw / np.linalg.norm(q_raw)
    R_star  = q_to_R(q_star)
    ssd_star = ssd_optimal(R_star, A, B)
    print(f"  q* = {q_star}")
    print(f"  SSD(R*, sigma*) = {ssd_star:.8f}")

    # Identify octant (all positive since q_raw = |.| + 0.2 > 0)
    s         = np.sign(q_star[1:4]).astype(int)
    root_cell = next(c for c in SO3Cell.root_cells() if np.all(c.oct == s))
    assert q_in_cell(q_star, root_cell), "q* not in root cell"

    # Descend and track lb
    cell    = root_cell
    lb_prev = -np.inf

    print(f"  {'depth':>5}  {'lb':>14}  {'ssd_star':>14}  {'gap':>12}  monotone")
    for depth in range(1, 21):
        cell = find_child_containing(q_star, cell)

        # q* must remain in the refined cell at every level
        assert q_in_cell(q_star, cell), \
            f"depth={depth}: q* not in cell after descent"

        lb  = cell_mobbrmsd_lb(cell, K_arr, sum_sq)
        gap = ssd_star - lb

        # LB validity: lb <= SSD(R*, sigma*)
        assert lb <= ssd_star + 1e-8, \
            f"depth={depth}: lb={lb:.8f} > ssd_star={ssd_star:.8f}"

        # Monotone non-decreasing: smaller CS -> tighter bound
        assert lb >= lb_prev - 1e-9, \
            f"depth={depth}: lb decreased from {lb_prev:.8f} to {lb:.8f}"

        if depth in (1, 5, 10, 15, 20):
            print(f"  {depth:>5}  {lb:>14.8f}  {ssd_star:>14.8f}  {gap:>12.3e}  OK")

        lb_prev = lb

    final_gap = ssd_star - lb_prev
    print(f"\n  Final gap at depth 20: {final_gap:.3e}")
    assert final_gap >= -1e-8, "LB exceeded SSD(R*, sigma*)"

    # Note: the S-procedure relaxation in constrained_upper is not tight for
    # the radial constraint when the halfplane-flat optimum's radial value
    # happens to lie inside [r1, r2].  The formula is theoretically tight
    # (LB → ssd_star as cell → {R*}) only when the exact constrained max is
    # computed.  Verify the formula itself is correct using exact F[i,j].
    n = K_arr.shape[0]
    F_exact = np.array(
        [[float(q_star @ K_arr[i, j] @ q_star) for j in range(n)]
         for i in range(n)]
    )
    row, col = linear_sum_assignment(-F_exact)
    lb_exact = sum_sq - 2.0 * float(F_exact[row, col].sum())
    print(f"  lb_exact (formula check) = {lb_exact:.8f}, ssd_star = {ssd_star:.8f}")
    assert abs(lb_exact - ssd_star) < 1e-7, \
        f"Formula incorrect: lb_exact={lb_exact:.8f} vs ssd_star={ssd_star:.8f}"
    print("  Formula convergence OK (exact F[i,j] = q*^T K[i,j] q*)")
    assert final_gap < 1e-3, f"Convergence too slow: gap={final_gap:.2e} > 1e-3"
    print(f"  Convergence OK (gap={final_gap:.2e} at depth 20)")


# ============================================================
# Main
# ============================================================

if __name__ == "__main__":
    test_basic()
    print()
    test_lb_valid()
    print()
    test_convergence()
    print("\n=== ALL TESTS PASSED ===")
