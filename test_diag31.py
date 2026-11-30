"""Diagnose nm=3 s=1 failure: compare Python solve() vs Fortran dfs_so3_joint."""
import sys, os
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\.venv\Lib\site-packages")
os.add_dll_directory(r"C:\TDM-GCC-64\bin")
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\scripts")

import numpy as np
import mobbrmsd_3ddp_so3 as f90

nm = 3; seed = 1
rng = np.random.default_rng(seed)
A = rng.standard_normal((nm, 3)); A -= A.mean(0)
B = rng.standard_normal((nm, 3)); B -= B.mean(0)

# Build K matrices
from IsometryOpt import build_K
K_all = np.zeros((nm, nm, 4, 4))
for i in range(nm):
    for j in range(nm):
        C = A[i].reshape(3,1) @ B[j].reshape(1,3)
        K_all[i,j] = build_K(C)

# Python brute-force
from itertools import permutations
best_val = -1e30; best_perm = None
for perm in permutations(range(nm)):
    K_tot = sum(K_all[i, perm[i]] for i in range(nm))
    val = float(np.linalg.eigvalsh(K_tot)[-1])
    if val > best_val: best_val = val; best_perm = perm
G = np.sum(A**2) + np.sum(B**2)
print(f"BF optimal val={best_val:.8f}, perm={best_perm}, RMSD={np.sqrt((G-2*best_val)/nm):.8f}")

# Fortran
seq = np.array([1, nm, 1], dtype=np.int32)
x = A.flatten().astype(np.float64)
y = B.flatten().astype(np.float64)
rmsd_iso = float(f90.driver_so3.so3_run_rmsd(seq, x, y))
print(f"Fortran iso RMSD={rmsd_iso:.10f}")

# Python warmstart (AO from identity)
from scipy.optimize import linear_sum_assignment
def warmstart_ao(K_all, nm, max_iter=50):
    q = np.array([1.,0.,0.,0.])
    val_best = -1e30; perm_best = np.arange(nm)
    perm_prev = -np.ones(nm, dtype=int)
    for it in range(max_iter):
        q_cjg = q.copy(); q_cjg[1:] = -q_cjg[1:]
        # Fa(ia,ib) = q_cjg^T K(ia,ib) q_cjg
        Fa = np.array([[float(q_cjg @ K_all[i,j] @ q_cjg) for j in range(nm)] for i in range(nm)])
        # LAP maximize
        row_ind, col_ind = linear_sum_assignment(-Fa)
        perm = col_ind  # perm[i] = position for molecule i
        # Build K_tot
        K_tot = sum(K_all[i, perm[i]] for i in range(nm))
        lam, V = np.linalg.eigh(K_tot)
        q_new = V[:, -1];
        if q_new[0] < 0: q_new = -q_new
        val_new = float(lam[-1])
        if val_new > val_best:
            val_best = val_new; perm_best = perm.copy()
        if np.all(perm == perm_prev): break
        perm_prev = perm.copy(); q = q_new
    return val_best, perm_best

val_ws, perm_ws = warmstart_ao(K_all, nm)
print(f"Python warmstart val={val_ws:.8f}, perm={perm_ws}, RMSD={np.sqrt(max(0,(G-2*val_ws)/nm)):.8f}")

# Python DFS solve()
from IsometryOpt import SO3BB
bb = SO3BB(K_all, d_init=4, d_conv=60)
r = bb.solve(verbose=True)
print(f"Python solve() val={r.val:.8f}, perm={r.perm}, RMSD={np.sqrt(max(0,(G-2*r.val)/nm)):.8f}")
