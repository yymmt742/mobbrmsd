import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from mobbrmsd_so3 import SO3BB, random_problem
from so3_cell import SO3Cell
from constrained_rotation import constrained_upper

rng = np.random.default_rng(42)
seed = 1
K = random_problem(nmol=4, seed=seed)
bb = SO3BB(K)

for cell_idx, cell in enumerate(SO3Cell.root_cells()):
    Fa = bb._build_fa_cell(tuple(range(4)), tuple(range(4)), cell)
    for _ in range(500):
        q = cell.sample_quaternion(rng)
        for i in range(4):
            for j in range(4):
                v = float(q @ K[i, j] @ q)
                if v > Fa[i, j] + 1e-3:
                    print(f"VIOLATION cell={cell_idx} K[{i},{j}]:")
                    print(f"  Fa={Fa[i,j]:.6f}  v={v:.6f}  diff={v-Fa[i,j]:.2e}")
                    # Recompute for this specific q
                    hps = cell.halfplanes()
                    cu = constrained_upper(K[i,j], *hps, cell.r1, cell.r2)
                    print(f"  cu={cu:.6f}  r1={cell.r1:.4f} r2={cell.r2:.4f}")
                    print(f"  q={q}")
                    print(f"  rho={q[1]**2+q[2]**2+q[3]**2:.6f}")
                    # Check halfplane feasibility
                    for hi, hp in enumerate(hps):
                        dot = float(np.dot(hp, q))
                        print(f"  hp[{hi}]^T q = {dot:.6f}")
                    break
            else:
                continue
            break
print("Done")
