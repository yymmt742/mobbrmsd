"""Test Python solve() with forced bad warmstart (val=1.287) to see if DFS still finds correct answer."""
import sys, os
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\.venv\Lib\site-packages")
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\scripts")

import numpy as np
from IsometryOpt import SO3BB, ConstraintSet, lap_maximize, BBResult

nm = 3; seed = 1
rng = np.random.default_rng(seed)
A = rng.standard_normal((nm, 3)); A -= A.mean(0)
B = rng.standard_normal((nm, 3)); B -= B.mean(0)

from IsometryOpt import build_K
K_all = np.zeros((nm, nm, 4, 4))
for i in range(nm):
    for j in range(nm):
        C = A[i].reshape(3,1) @ B[j].reshape(1,3)
        K_all[i,j] = build_K(C)

G = np.sum(A**2) + np.sum(B**2)

# Brute-force optimal
from itertools import permutations
best_val = -1e30; best_perm = None
for perm in permutations(range(nm)):
    K_tot = sum(K_all[i, perm[i]] for i in range(nm))
    val = float(np.linalg.eigvalsh(K_tot)[-1])
    if val > best_val: best_val = val; best_perm = perm
print(f"BF optimal val={best_val:.8f}, perm={best_perm}")

# Subclass SO3BB to force bad warmstart (like Fortran: val=1.287, perm=[2,1,0])
class SO3BBBadWarmstart(SO3BB):
    def warmstart_ao(self):
        """Force a bad warmstart like the Fortran: val=1.287, perm=[2,1,0]"""
        bad_perm = np.array([2, 1, 0])
        K_bad = sum(self.K[i, bad_perm[i]] for i in range(nm))
        lam, V = np.linalg.eigh(K_bad)
        val_bad = float(lam[-1])
        q_bad = V[:,-1].copy()
        print(f"[forced warmstart] val={val_bad:.8f}, perm={bad_perm}")
        return val_bad, bad_perm, q_bad

bb = SO3BBBadWarmstart(K_all, d_init=4, d_conv=60)

# Monkey-patch to add tracing to the solve
original_solve = bb.solve
def traced_solve(verbose=False):
    r = original_solve(verbose=verbose)
    return r

r = bb.solve(verbose=False)
print(f"Python solve() with bad warmstart: val={r.val:.8f}, perm={r.perm}, RMSD={np.sqrt(max(0,(G-2*r.val)/nm)):.8f}")
print(f"Correct RMSD: {np.sqrt(max(0,(G-2*best_val)/nm)):.8f}")
print(f"Match: {abs(r.val - best_val) < 1e-6}")
