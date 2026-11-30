import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from mobbrmsd_so3 import random_problem
from so3_cell import SO3Cell
from constrained_rotation import constrained_upper

seed = 1
K = random_problem(nmol=4, seed=seed)
Ki = K[0, 1]
cell = SO3Cell.root_cells()[0]
hps = cell.halfplanes()
constraints = np.array([h for h in hps if float(h @ h) > 1e-20])
print("constraints shape:", constraints.shape)
print("constraints:\n", constraints)

# Brute-force sample maximum over positive octant
rng = np.random.default_rng(42)
best_v = -np.inf
best_q = None
for _ in range(100000):
    q = rng.normal(size=4)
    q[0] = abs(q[0])
    q /= np.linalg.norm(q)
    rho = q[1]**2 + q[2]**2 + q[3]**2
    if q[1] < 0 or q[2] < 0 or q[3] < 0:
        continue
    if rho < 0 or rho > 1:
        continue
    v = float(q @ Ki @ q)
    if v > best_v:
        best_v = v
        best_q = q.copy()

print(f"\nBrute-force max over positive octant (100k samples): {best_v:.6f}")
print(f"  at q = {best_q}")
print(f"  q0={best_q[0]:.4f} q1={best_q[1]:.4f} q2={best_q[2]:.4f} q3={best_q[3]:.4f}")

cu = constrained_upper(Ki, *hps, 0.0, 1.0)
print(f"\nconstrained_upper = {cu:.6f}")
print(f"max eigenvalue = {np.linalg.eigvalsh(Ki)[-1]:.6f}")
