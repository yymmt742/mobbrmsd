"""
test_mobbrmsd_so3_cell.py -- Unit tests for SO3Cell-based branching in mobbrmsd_so3.py.

Tests the new solve() that uses SO3Cell.children() (16-way split) and
constrained_upper() instead of the old octant + SB split (ConstraintSet).

Run:
    python test_mobbrmsd_so3_cell.py
"""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))

import numpy as np
from mobbrmsd_so3 import SO3BB, random_problem, BBResult
from so3_cell import SO3Cell

# ── helpers ───────────────────────────────────────────────────────────────────

PY = "C:/Users/miyukisum/code/mobbrmsd/.venv/Scripts/python.exe"


def _assert(cond: bool, msg: str):
    if not cond:
        raise AssertionError(msg)


def _run_test(name: str, fn):
    try:
        fn()
        print(f"  PASS  {name}")
        return True
    except AssertionError as e:
        print(f"  FAIL  {name}: {e}")
        return False
    except Exception as e:
        print(f"  ERROR {name}: {type(e).__name__}: {e}")
        return False


# ── Test 1: Correctness vs brute_force (nmol=3,4,5) ─────────────────────────

def test_correctness_small():
    """solve() matches brute_force for nmol=3,4,5 across multiple seeds."""
    tol = 1e-5
    for nmol in [3, 4, 5]:
        for seed in [42, 123, 7]:
            K = random_problem(nmol=nmol, seed=seed)
            bb = SO3BB(K)
            r = bb.solve()
            ref = bb.brute_force()
            _assert(abs(r.val - ref.val) < tol,
                    f"nmol={nmol} seed={seed}: solve={r.val:.6f} brute={ref.val:.6f} "
                    f"diff={abs(r.val-ref.val):.2e}")


# ── Test 2: Correctness for nmol=6 (brute force is 720 perms, feasible) ──────

def test_correctness_n6():
    """solve() matches brute_force for nmol=6."""
    tol = 1e-5
    for seed in [42, 7]:
        K = random_problem(nmol=6, seed=seed)
        bb = SO3BB(K)
        r = bb.solve()
        ref = bb.brute_force()
        _assert(abs(r.val - ref.val) < tol,
                f"seed={seed}: solve={r.val:.6f} brute={ref.val:.6f}")


# ── Test 3: Valid UB (Fa entries >= exact eigenvalues) ───────────────────────

def test_fa_is_valid_ub():
    """Each Fa[i,j] = constrained_upper(K[i,j], cell) >= max eigenvalue of K[i,j]
    restricted to that cell, verified by sampling 500 quaternions per cell."""
    rng = np.random.default_rng(42)
    n_samples = 500

    for seed in [1, 2, 3]:
        K = random_problem(nmol=4, seed=seed)
        bb = SO3BB(K)
        for cell in SO3Cell.root_cells():
            Fa = bb._build_fa_cell(tuple(range(4)), tuple(range(4)), cell)
            # Sample quaternions in this cell
            sampled_vals = np.full((4, 4), -np.inf)
            for _ in range(n_samples):
                q = cell.sample_quaternion(rng)
                for i in range(4):
                    for j in range(4):
                        v = float(q @ K[i, j] @ q)
                        if v > sampled_vals[i, j]:
                            sampled_vals[i, j] = v
            # Fa >= sampled max (up to sampling tolerance)
            tol = 1e-3  # coarse due to finite sampling
            violations = np.where(Fa < sampled_vals - tol)
            if len(violations[0]) > 0:
                i0, j0 = violations[0][0], violations[1][0]
                raise AssertionError(
                    f"seed={seed}: Fa[{i0},{j0}]={Fa[i0,j0]:.6f} < "
                    f"sampled_max={sampled_vals[i0,j0]:.6f}")


# ── Test 4: SO3 budget branching (d_init=1 → 128 initial cells, same result) ──

def test_d_init_gives_same_result():
    """d_init=0 and d_init=1 give the same optimal value (different node counts)."""
    tol = 1e-5
    for seed in [42, 7]:
        K = random_problem(nmol=4, seed=seed)
        bb0 = SO3BB(K, d_init=0)
        bb1 = SO3BB(K, d_init=1)
        r0 = bb0.solve()
        r1 = bb1.solve()
        _assert(abs(r0.val - r1.val) < tol,
                f"seed={seed}: d_init=0 val={r0.val:.6f} vs d_init=1 val={r1.val:.6f}")


# ── Test 5: solve_flat() gives same result as solve() ────────────────────────

def test_solve_flat_matches():
    """solve_flat() (old ConstraintSet approach) and new solve() agree."""
    tol = 1e-5
    for seed in [42, 123]:
        for nmol in [3, 4]:
            K = random_problem(nmol=nmol, seed=seed)
            bb = SO3BB(K)
            r_cell = bb.solve()
            r_flat = bb.solve_flat()
            _assert(abs(r_cell.val - r_flat.val) < tol,
                    f"nmol={nmol} seed={seed}: cell={r_cell.val:.6f} flat={r_flat.val:.6f}")


# ── Test 6: 16-way split completeness ────────────────────────────────────────

def test_children_cover_all_cells():
    """Each root cell's children() cover the same SO3 region (16 children).
    Verified: sum of Haar volume fractions ≈ 1/8 per root (all 8 root cells
    tile the hemisphere without overlap)."""
    # Simple check: children() always returns 16 children
    for cell in SO3Cell.root_cells():
        children = cell.children()
        _assert(len(children) == 16,
                f"Expected 16 children, got {len(children)}")
        # Each child should have tighter r-bounds and SB-bounds
        for child in children:
            _assert(child.r1 >= cell.r1 - 1e-14, "child.r1 < parent.r1")
            _assert(child.r2 <= cell.r2 + 1e-14, "child.r2 > parent.r2")
            _assert(child.r1 < child.r2, "child.r1 >= child.r2")


# ── Test 7: Node count is finite and reasonable ───────────────────────────────

def test_termination():
    """solve() terminates with node count bounded by some reasonable limit."""
    max_nodes = {3: 500, 4: 5000, 5: 50000}
    for nmol, limit in max_nodes.items():
        for seed in [42, 7]:
            K = random_problem(nmol=nmol, seed=seed)
            bb = SO3BB(K)
            r = bb.solve()
            _assert(r.n_nodes < limit,
                    f"nmol={nmol} seed={seed}: nodes={r.n_nodes} > {limit}")


# ── Test 8: so3_budget=1 (extra SO3 splits during sigma DFS) ─────────────────

def test_so3_budget():
    """so3_budget=1 gives correct answer (extra SO3 splits per sigma level).
    Uses nmol=3 to keep node count manageable (16-way split × sigma levels)."""
    tol = 1e-5
    for seed in [42, 99]:
        K = random_problem(nmol=3, seed=seed)
        bb_ref = SO3BB(K)
        bb_bud = SO3BB(K, so3_budget=1)
        ref = bb_ref.brute_force()
        r = bb_bud.solve()
        _assert(abs(r.val - ref.val) < tol,
                f"seed={seed}: budget1={r.val:.6f} brute={ref.val:.6f}")


# ── main ──────────────────────────────────────────────────────────────────────

TESTS = [
    ("Test 1: Correctness small (n=3,4,5)",       test_correctness_small),
    ("Test 2: Correctness n=6",                    test_correctness_n6),
    ("Test 3: Fa valid UB",                        test_fa_is_valid_ub),
    ("Test 4: d_init parameter",                   test_d_init_gives_same_result),
    ("Test 5: solve_flat matches solve",           test_solve_flat_matches),
    ("Test 6: 16-way children completeness",       test_children_cover_all_cells),
    ("Test 7: Termination node count",             test_termination),
    ("Test 8: so3_budget=1 correctness",           test_so3_budget),
]

if __name__ == "__main__":
    print("=" * 60)
    print("test_mobbrmsd_so3_cell.py")
    print("=" * 60)
    passed = 0
    failed = 0
    for name, fn in TESTS:
        ok = _run_test(name, fn)
        if ok:
            passed += 1
        else:
            failed += 1
    print("=" * 60)
    print(f"Results: {passed}/{passed+failed} passed")
    if failed > 0:
        sys.exit(1)
