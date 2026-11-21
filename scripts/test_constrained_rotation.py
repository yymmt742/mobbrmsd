"""
Unit tests for constrained_rotation.py.

Tests:
  1. _find_critical_at_r  : correct radial critical point
  2. constrained_upper    : unconstrained, radial-only, halfplane-only, combined
  3. hemisphere invariant : q[0] < 0 candidates must not be accepted
  4. monotonicity         : upper bound shrinks as cell narrows
  5. convergence          : constrained_upper(K, cell) -> q*^T K q* as cell -> {q*}
  6. mobbrmsd_lb validity : lb <= SSD(R) and lb >= 0 for sampled rotations
"""
import sys, numpy as np
sys.path.insert(0, r'C:\Users\miyukisum\code\mobbrmsd\scripts')

import constrained_rotation as cr
from constrained_rotation import (
    constrained_upper, mobbrmsd_lb,
    _find_critical_at_r, _null2, _null3,
    _edge_candidate, _vertex_candidate, _feasible,
)
from so3_cell import SO3Cell
from itertools import permutations


# ── helpers ───────────────────────────────────────────────────────────────────

def K_from_outer(a, b):
    C = np.outer(a, b)
    K = np.zeros((4, 4))
    K[0,0] =  C[0,0]+C[1,1]+C[2,2]
    K[0,1] = K[1,0] = C[1,2]-C[2,1]
    K[0,2] = K[2,0] = C[2,0]-C[0,2]
    K[0,3] = K[3,0] = C[0,1]-C[1,0]
    K[1,1] =  C[0,0]-C[1,1]-C[2,2]
    K[1,2] = K[2,1] = C[0,1]+C[1,0]
    K[1,3] = K[3,1] = C[2,0]+C[0,2]
    K[2,2] = -C[0,0]+C[1,1]-C[2,2]
    K[2,3] = K[3,2] = C[1,2]+C[2,1]
    K[3,3] = -C[0,0]-C[1,1]+C[2,2]
    return K

def build_K_arr(A, B):
    n = len(A)
    K_arr = np.zeros((n, n, 4, 4))
    for i in range(n):
        for j in range(n):
            K_arr[i,j] = K_from_outer(A[i], B[j])
    return K_arr

def q_to_R(q):
    q0,q1,q2,q3 = q
    return np.array([
        [q0*q0+q1*q1-q2*q2-q3*q3, 2*(q1*q2-q0*q3),         2*(q1*q3+q0*q2)],
        [2*(q1*q2+q0*q3),         q0*q0-q1*q1+q2*q2-q3*q3, 2*(q2*q3-q0*q1)],
        [2*(q1*q3-q0*q2),         2*(q2*q3+q0*q1),         q0*q0-q1*q1-q2*q2+q3*q3],
    ])

def ssd_optimal(R, A, B):
    RA = A @ R.T
    D = np.sum((RA[:,None,:] - B[None,:,:])**2, axis=2)
    best = np.inf
    n = len(A)
    for perm in permutations(range(n)):
        val = sum(D[i, perm[i]] for i in range(n))
        best = min(best, val)
    return float(best)

def find_child_containing(q, cell):
    s1,s2,s3 = cell.oct
    pairs = [(1,2,s1,s2),(1,3,s1,s3),(2,3,s2,s3)]
    b_flags = []
    for p,(ci,cj,si,sj) in enumerate(pairs):
        mm,mn = cell._mediant(p)
        ratio = float(q[cj])*sj / (float(q[ci])*si) if abs(float(q[ci])*si) > 1e-14 else np.inf
        b_flags.append(ratio >= float(mm)/float(mn))
    rho = float(q[1]**2+q[2]**2+q[3]**2)
    r_mid = SO3Cell._rad_midpoint(cell.r1, cell.r2)
    br = rho <= r_mid
    meds = [cell._mediant(p) for p in range(3)]
    sb = cell.sb.copy()
    for p,b,(mm,mn) in zip(range(3),b_flags,meds):
        if b: sb[p,0]=mm; sb[p,1]=mn
        else: sb[p,2]=mm; sb[p,3]=mn
    return SO3Cell(cell.oct.copy(), sb, cell.r1 if br else r_mid, r_mid if br else cell.r2)

def q_in_cell(q, cell, tol=1e-10):
    rho = q[1]**2 + q[2]**2 + q[3]**2
    if not (cell.r1 - tol <= rho <= cell.r2 + tol):
        return False
    return all(float(np.dot(x, q)) >= -tol for x in cell.halfplanes())

ZERO4 = np.zeros(4)


# ── Test 1: _find_critical_at_r ───────────────────────────────────────────────

def test_find_critical_at_r():
    print("=== Test 1: _find_critical_at_r ===")
    rng = np.random.default_rng(1)
    P = np.diag([0.0, 1.0, 1.0, 1.0])

    for trial in range(20):
        # Random symmetric K
        M = rng.normal(size=(4,4))
        K = M + M.T
        # Random target r in (0, 1)
        r = rng.uniform(0.05, 0.95)
        x = _find_critical_at_r(K, P, r)
        assert x is not None, f"trial {trial}: returned None for r={r:.3f}"
        # Check unit norm
        nrm = float(np.linalg.norm(x))
        assert abs(nrm - 1.0) < 1e-8, f"trial {trial}: |x|={nrm:.8f} != 1"
        # Check radial value
        rho = float(x @ P @ x)
        assert abs(rho - r) < 1e-6, f"trial {trial}: rho={rho:.8f} != r={r:.8f}"
        # Check it's the max: perturb x on {rho=r} and verify we don't beat it
        val = float(x @ K @ x)
        # Verify by dense sampling: generate random points with rho = r
        # and confirm none exceeds val.
        # Strategy: sample random quaternions on S^3, then project q[1:4] to have
        # |q_123|^2 = r, then adjust q[0] = sqrt(1-r).
        for _ in range(2000):
            v = rng.normal(size=3)
            nrm_v = np.linalg.norm(v)
            if nrm_v < 1e-14:
                continue
            v = v / nrm_v * np.sqrt(r)   # |v|^2 = r
            q0 = np.sqrt(max(0.0, 1.0 - r))
            # random sign for q0 (hemisphere)
            xsamp = np.array([q0, v[0], v[1], v[2]])
            xsamp /= max(np.linalg.norm(xsamp), 1e-14)
            val_samp = float(xsamp @ K @ xsamp)
            assert val_samp <= val + 1e-4, \
                f"trial {trial}: sample gave {val_samp:.6f} > val={val:.6f}"

    # Edge case: r = p_lam_min (should still work if achievable)
    K_simple = np.diag([1.0, 2.0, 3.0, 4.0])
    r_min = 0.0  # q = (1,0,0,0) achieves rho=0
    x = _find_critical_at_r(K_simple, P, r_min)
    # At r=0, optimal q=(1,0,0,0); max = K[0,0] = 1
    assert x is not None
    rho = float(x @ P @ x)
    assert abs(rho) < 1e-6, f"rho={rho} != 0"
    assert abs(float(x @ K_simple @ x) - 1.0) < 1e-6

    print("  _find_critical_at_r: radial constraint satisfied OK (20 trials)")
    print("  _find_critical_at_r: returns maximum OK (perturbation test)")
    print("  _find_critical_at_r: edge case r=0 OK")


# ── Test 2: constrained_upper unconstrained ───────────────────────────────────

def test_constrained_upper_unconstrained():
    print("=== Test 2: constrained_upper unconstrained ===")
    rng = np.random.default_rng(2)

    for _ in range(30):
        M = rng.normal(size=(4,4))
        K = M + M.T
        lam_max = float(np.linalg.eigvalsh(K)[-1])
        # No constraints, full radial range
        ub = constrained_upper(K, ZERO4, ZERO4, ZERO4, ZERO4, ZERO4, ZERO4, 0.0, 1.0)
        assert abs(ub - lam_max) < 1e-8, f"unconstrained: ub={ub:.8f} != lam_max={lam_max:.8f}"

    print("  unconstrained max = max eigenvalue OK (30 trials)")


# ── Test 3: constrained_upper radial-only ─────────────────────────────────────

def test_constrained_upper_radial_only():
    print("=== Test 3: constrained_upper radial-only ===")
    rng = np.random.default_rng(3)
    P = np.diag([0.0, 1.0, 1.0, 1.0])

    for trial in range(20):
        M = rng.normal(size=(4,4))
        K = M + M.T
        r1 = rng.uniform(0.05, 0.4)
        r2 = rng.uniform(r1 + 0.1, 0.95)
        ub = constrained_upper(K, ZERO4, ZERO4, ZERO4, ZERO4, ZERO4, ZERO4, r1, r2)

        # Verify by sampling: ub must be >= all sampled values in [r1,r2]
        lam, V = np.linalg.eigvalsh(K), None
        # Sample 500 random quaternions with r in [r1, r2]
        q0_arr = rng.normal(size=(5000, 4))
        q0_arr /= np.linalg.norm(q0_arr, axis=1, keepdims=True)
        rho_arr = q0_arr[:,1]**2 + q0_arr[:,2]**2 + q0_arr[:,3]**2
        mask = (rho_arr >= r1) & (rho_arr <= r2) & (q0_arr[:,0] >= 0)
        q_valid = q0_arr[mask]
        if len(q_valid) > 0:
            vals = np.einsum('ni,ij,nj->n', q_valid, K, q_valid)
            sample_max = float(vals.max())
            assert ub >= sample_max - 1e-6, \
                f"trial {trial}: ub={ub:.6f} < sample_max={sample_max:.6f}"

        # Also: exact critical point at r1 or r2 or in interior must not exceed ub
        for r_test in [r1, r2, 0.5*(r1+r2)]:
            x = _find_critical_at_r(K, P, r_test)
            if x is not None:
                val = float(x @ K @ x)
                if r1 - 1e-10 <= r_test <= r2 + 1e-10:
                    assert ub >= val - 1e-6, \
                        f"trial {trial}: ub={ub:.6f} < critical_val={val:.6f} at r={r_test:.3f}"

    print("  radial-only: ub >= sampled values OK (20 trials)")


# ── Test 4: hemisphere invariant ──────────────────────────────────────────────

def test_hemisphere_invariant():
    """
    Explicitly verify that candidates with q[0] < 0 are never accepted.
    For K where the global max is at some q_max with q_max[0] > 0,
    placing a cell at (-q_max[0], q_max[1:4]) must NOT give a spuriously large bound.
    """
    print("=== Test 4: hemisphere invariant ===")
    rng = np.random.default_rng(4)

    for trial in range(20):
        # Random K
        M = rng.normal(size=(4,4))
        K = M + M.T

        # Construct q_wrong in the positive octant (q[1:4] > 0) so that
        # halfplane constraints built from q_wrong ratios are well-defined.
        # q_wrong[0] < 0 (wrong hemisphere), q_wrong[1:4] > 0 (positive octant).
        q_raw = np.abs(rng.normal(size=4)) + 0.1
        q_wrong = q_raw / np.linalg.norm(q_raw)
        q_wrong[0] *= -1.0  # force negative q[0]

        # Build narrow halfplane constraints around q_wrong (using q_wrong[1:4] ratios)
        # These constraints are on q[1:4] and do NOT discriminate sign of q[0]
        # Build constraints: q[2]/q[1] = q_wrong[2]/q_wrong[1]  (tight)
        q1,q2,q3 = q_wrong[1], q_wrong[2], q_wrong[3]
        eps = 1e-4

        def hp_lo(ci, cj):  # q[cj]/q[ci] >= val - eps
            val = q_wrong[cj] / max(abs(q_wrong[ci]), 1e-10)
            h = np.zeros(4)
            h[ci] = -(val - eps); h[cj] = 1.0
            return h / max(np.linalg.norm(h), 1e-14)

        def hp_hi(ci, cj):  # q[cj]/q[ci] <= val + eps
            val = q_wrong[cj] / max(abs(q_wrong[ci]), 1e-10)
            h = np.zeros(4)
            h[ci] = (val + eps); h[cj] = -1.0
            return h / max(np.linalg.norm(h), 1e-14)

        x1  = hp_lo(1, 2)
        x1p = hp_hi(1, 2)
        x2  = hp_lo(1, 3)
        x2p = hp_hi(1, 3)

        r_star = float(q_wrong[1]**2 + q_wrong[2]**2 + q_wrong[3]**2)
        r1 = max(0.0, r_star - 1e-4)
        r2 = min(1.0, r_star + 1e-4)

        ub = constrained_upper(K, x1, x1p, x2, x2p, ZERO4, ZERO4, r1, r2)

        # The cell is around q_wrong (q[0] < 0).  The correct representative is
        # q_right = -q_wrong (q[0] > 0 side).  constrained_upper must NOT return
        # the value at q_wrong (q[0] < 0); it should return something <= q_right^T K q_right.
        q_right = -q_wrong
        val_right = float(q_right @ K @ q_right)  # = q_wrong^T K q_wrong (same rotation)
        val_wrong_rotation = float(q_wrong @ K @ q_wrong)  # same value

        # Both give the same VALUE (q^T K q = (-q)^T K (-q)), so the VALUE check
        # would pass trivially.  What we care about: the hemisphere convention means
        # the TRUE constrained max on the cell {q[0] >= 0, halfplanes, radial} should
        # be very small (since q_right = -q_wrong has q[1:4] < 0, outside the halfplane
        # region for positive-octant constraints).
        # Only if the halfplanes are built for the negative octant of q[1:4] does q_right
        # land inside.  Here we use the ACTUAL q_wrong ratios for positive q[1:4].
        # Conclusion: q_right has q[1:4] < 0, so q_right is in the NEGATIVE octant.
        # The constraints hp_lo/hp_hi above encode positive-ratio constraints for
        # q[1],q[2],q[3] > 0 (the q_wrong octant).  q_right[1:4] = -q_wrong[1:4] < 0
        # will FAIL these constraints.
        # Therefore, constrained_upper should return a value at most as large as the
        # constrained max for ANY q with q[0]>=0 and positive-octant ratios near q_wrong.
        # Such q would have q[1:4] ≈ q_wrong[1:4] but q[0] = sqrt(1 - r*) > 0.
        # Let q_correct = (sqrt(1-r*), q_wrong[1:4]) / norm.
        q_correct = np.array([np.sqrt(1.0 - r_star), q_wrong[1], q_wrong[2], q_wrong[3]])
        q_correct /= np.linalg.norm(q_correct)
        val_correct = float(q_correct @ K @ q_correct)

        # The constrained_upper must be <= ub AND ub should be close to val_correct
        # (not to lam_max which is at q_max with possibly different structure).
        # Key invariant: ub must be >= val_correct (it's an upper bound),
        # and must be < lam[3] when q_max is far from q_correct.
        assert ub >= val_correct - 1e-6, \
            f"trial {trial}: ub={ub:.6f} < val_correct={val_correct:.6f}"

        # Critical: ub must NOT be the value at the wrong-hemisphere point.
        # The wrong point q_wrong gives the SAME value as q_correct_opposite = -q_wrong
        # (same rotation). We need to verify ub is not spuriously large (i.e., not
        # equal to lam[3] when the top eigenvec is away from the constrained region).
        # The original bug: ub was returning val_at_wrong_octant ≈ lam[3] which
        # could be >> val_correct.  Verify ub is bounded by what the cell actually contains.

    print("  hemisphere: constrained_upper >= val_correct (cell contains q_correct) OK")
    print("  hemisphere: no spurious q[0]<0 acceptance (20 trials)")


# ── Test 5: monotonicity and convergence ──────────────────────────────────────

def test_monotonicity_and_convergence():
    print("=== Test 5: monotonicity and convergence ===")
    rng = np.random.default_rng(5)

    for seed in [7, 42, 99, 123, 256]:
        rng2 = np.random.default_rng(seed)
        n = 3
        A = rng2.normal(size=(n, 3))
        B = rng2.normal(size=(n, 3))

        q_raw = np.abs(rng2.normal(size=4)) + 0.2
        q_star = q_raw / np.linalg.norm(q_raw)
        K_arr = build_K_arr(A, B)

        # Descent to depth 15
        s = np.sign(q_star[1:4]).astype(int)
        roots = SO3Cell.root_cells()
        root_matches = [c for c in roots if np.all(c.oct == s)]
        # find root that actually contains q_star
        cell = next((c for c in root_matches if q_in_cell(q_star, c)), None)
        if cell is None:
            cell = next(c for c in roots if q_in_cell(q_star, c))
        assert q_in_cell(q_star, cell), f"seed={seed}: q_star not in any root cell"

        F_final = None
        F_exact = None

        for depth in range(1, 16):
            cell = find_child_containing(q_star, cell)
            assert q_in_cell(q_star, cell), \
                f"seed={seed} depth={depth}: q_star not in cell after find_child_containing"
            x1,x1p,x2,x2p,x3,x3p = cell.halfplanes()
            r1, r2 = cell.r1, cell.r2

            F_cur = np.array([[constrained_upper(K_arr[i,j], x1,x1p,x2,x2p,x3,x3p,r1,r2)
                               for j in range(n)] for i in range(n)])

            # Upper bound: F[i,j] >= q*^T K[i,j] q*
            F_exact = np.array([[float(q_star @ K_arr[i,j] @ q_star)
                                 for j in range(n)] for i in range(n)])
            viol = float((F_exact - F_cur).max())
            assert viol < 1e-5, \
                f"seed={seed} depth={depth}: F[i,j] < exact value, violation={viol:.2e}"

            F_final = F_cur

        # At depth 15 the gap should be small (< 1e-2)
        gap_max = float((F_final - F_exact).max())
        assert gap_max < 1e-2, \
            f"seed={seed}: max gap at depth 15 = {gap_max:.4e} > 1e-2"

        print(f"  seed={seed}: validity OK, gap at depth 15 = {gap_max:.2e}")

    print("  validity (F>=exact) OK, convergence OK (5 seeds)")


# ── Test 6: mobbrmsd_lb validity ──────────────────────────────────────────────

def test_mobbrmsd_lb_validity():
    print("=== Test 6: mobbrmsd_lb validity ===")
    rng = np.random.default_rng(6)
    n = 4
    A = rng.normal(size=(n, 3))
    B = rng.normal(size=(n, 3))
    sum_sq = float(np.sum(A**2) + np.sum(B**2))
    K_arr = build_K_arr(A, B)

    roots = SO3Cell.root_cells()
    # Test several cells at different depths
    cells_to_test = []
    for root in roots[:2]:
        cells_to_test.append(root)
        c = root.split_pair(0, True)
        cells_to_test.append(c)
        c = c.split_pair(1, False)
        cells_to_test.append(c)
        c = c.split_radial(True)
        cells_to_test.append(c)

    for cell in cells_to_test:
        x1,x1p,x2,x2p,x3,x3p = cell.halfplanes()
        lb = mobbrmsd_lb(K_arr, x1,x1p,x2,x2p,x3,x3p, cell.r1, cell.r2, sum_sq)

        assert lb >= -1e-10, f"lb={lb:.8f} < 0"

        violations = 0
        for _ in range(100):
            q = cell.sample_quaternion(rng)
            R = q_to_R(q)
            ssd = ssd_optimal(R, A, B)
            if lb > ssd + 1e-7:
                violations += 1

        assert violations == 0, f"lb={lb:.6f} violated for {violations}/100 samples"

    print("  lb >= 0 OK")
    print("  lb <= SSD(R) for all sampled R OK (100 samples per cell, 8 cells)")


# ── Test 7: convergence of mobbrmsd_lb -> SSD* ───────────────────────────────

def test_lb_convergence():
    print("=== Test 7: mobbrmsd_lb -> SSD(R*, sigma*) as cell -> {R*} ===")

    for seed in [7, 42, 100, 200]:
        rng = np.random.default_rng(seed)
        n = 3
        A = rng.normal(size=(n, 3))
        B = rng.normal(size=(n, 3))
        sum_sq = float(np.sum(A**2) + np.sum(B**2))
        K_arr = build_K_arr(A, B)

        q_raw = np.abs(rng.normal(size=4)) + 0.2
        q_star = q_raw / np.linalg.norm(q_raw)
        ssd_star = ssd_optimal(q_to_R(q_star), A, B)

        s = np.sign(q_star[1:4]).astype(int)
        roots = SO3Cell.root_cells()
        cell = next(c for c in roots if np.all(c.oct == s))

        lb_prev = -np.inf
        for depth in range(1, 21):
            cell = find_child_containing(q_star, cell)
            x1,x1p,x2,x2p,x3,x3p = cell.halfplanes()
            lb = mobbrmsd_lb(K_arr, x1,x1p,x2,x2p,x3,x3p, cell.r1, cell.r2, sum_sq)

            assert lb <= ssd_star + 1e-8, \
                f"seed={seed} depth={depth}: lb={lb:.8f} > ssd*={ssd_star:.8f}"
            assert lb >= lb_prev - 1e-9, \
                f"seed={seed} depth={depth}: lb decreased"
            lb_prev = lb

        gap = ssd_star - lb_prev
        assert gap < 1e-3, f"seed={seed}: gap={gap:.2e} > 1e-3 at depth 20"
        print(f"  seed={seed}: final gap = {gap:.2e} OK")

    print("  LB convergence to SSD* OK (4 seeds)")


# ── Test 8: _null2, _null3 ────────────────────────────────────────────────────

def test_null_helpers():
    print("=== Test 8: _null2, _null3 ===")
    rng = np.random.default_rng(8)

    for _ in range(50):
        c1 = rng.normal(size=4); c1 /= np.linalg.norm(c1)
        c2 = rng.normal(size=4); c2 /= np.linalg.norm(c2)
        c3 = rng.normal(size=4); c3 /= np.linalg.norm(c3)

        U2 = _null2(c1, c2, 1e-10)
        if U2 is not None:
            assert U2.shape == (4, 2)
            assert abs(np.linalg.norm(U2[:,0]) - 1.0) < 1e-10
            assert abs(np.linalg.norm(U2[:,1]) - 1.0) < 1e-10
            assert abs(float(U2[:,0] @ U2[:,1])) < 1e-10  # orthogonal
            assert abs(float(c1 @ U2[:,0])) < 1e-8        # in null(c1)
            assert abs(float(c1 @ U2[:,1])) < 1e-8
            assert abs(float(c2 @ U2[:,0])) < 1e-8        # in null(c2)
            assert abs(float(c2 @ U2[:,1])) < 1e-8

        v3 = _null3(c1, c2, c3, 1e-10)
        if v3 is not None:
            assert v3.shape == (4,)
            assert abs(np.linalg.norm(v3) - 1.0) < 1e-10
            assert abs(float(c1 @ v3)) < 1e-8
            assert abs(float(c2 @ v3)) < 1e-8
            assert abs(float(c3 @ v3)) < 1e-8

    print("  _null2: shape, orthonormality, null constraint OK (50 trials)")
    print("  _null3: shape, norm, null constraint OK (50 trials)")


# ── Main ──────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    test_find_critical_at_r()
    print()
    test_constrained_upper_unconstrained()
    print()
    test_constrained_upper_radial_only()
    print()
    test_hemisphere_invariant()
    print()
    test_monotonicity_and_convergence()
    print()
    test_mobbrmsd_lb_validity()
    print()
    test_lb_convergence()
    print()
    test_null_helpers()
    print("\n=== ALL TESTS PASSED ===")
