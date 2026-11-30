import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from mobbrmsd_so3 import random_problem
from so3_cell import SO3Cell
from constrained_rotation import constrained_upper

seed = 1
K = random_problem(nmol=4, seed=seed)
cell = SO3Cell.root_cells()[0]
hps = cell.halfplanes()
print("Root cell oct:", cell.oct)
print("Halfplanes:")
for i, h in enumerate(hps):
    print(f"  hp[{i}] = {h}")

# Check K[0,1]
Ki = K[0, 1]
lam, V = np.linalg.eigh(Ki)
print(f"\nK[0,1] eigenvalues: {lam}")
print(f"K[0,1] top eigenvec: {V[:,3]}")
print(f"  -top eigenvec: {-V[:,3]}")

cu = constrained_upper(Ki, *hps, 0.0, 1.0)
print(f"\nconstrained_upper(K[0,1]) = {cu:.6f}")
print(f"max eigenvalue = {lam[-1]:.6f}")

# Try the sampled q
q_sample = np.array([0.21274382, 0.88701318, 0.05708777, 0.40581851])
v_sample = float(q_sample @ Ki @ q_sample)
print(f"q_sample^T K[0,1] q_sample = {v_sample:.6f}")

# Check if top eigenvec passes all constraints
q_top = V[:, 3].copy()
print("\nChecking top eigenvec feasibility:")
print(f"  q_top = {q_top}")
print(f"  q0 = {q_top[0]:.4f} (q0 >= 0 required)")
for i, h in enumerate(hps):
    print(f"  hp[{i}]^T q_top = {np.dot(h, q_top):.4f}")
print(f"  rho = {q_top[1]**2+q_top[2]**2+q_top[3]**2:.4f}")

# Try -top eigenvec
q_neg = -V[:, 3].copy()
print("\nChecking -top eigenvec feasibility:")
print(f"  -q_top = {q_neg}")
print(f"  q0 = {q_neg[0]:.4f}")
for i, h in enumerate(hps):
    print(f"  hp[{i}]^T (-q_top) = {np.dot(h, q_neg):.4f}")
