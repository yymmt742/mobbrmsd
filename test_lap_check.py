"""Check if Fortran's LAP (via fa_eval+perm) matches scipy for nm=8."""
import sys, os
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\.venv\Lib\site-packages")
os.add_dll_directory(r"C:\TDM-GCC-64\bin")
import numpy as np
from scipy.optimize import linear_sum_assignment
import mobbrmsd_3ddp_so3 as f90
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\scripts")
from mobbrmsd_so3_v2 import SO3BB, build_K

nm = 8
rng = np.random.default_rng(42)
mismatch = 0
total = 0

for trial in range(200):
    # Random Fa matrix (cost to minimize for lap)
    Fa = rng.standard_normal((nm, nm))

    # Scipy optimal cost
    rows, cols = linear_sum_assignment(Fa)
    scipy_cost = float(Fa[rows, cols].sum())
    scipy_perm = cols.tolist()

    # Compare: use direct F90 Hungarian via writing a test fortran call
    # We can't call xL_root directly, but we can check the UB LAP result:
    # For nm=8, iso_lip_ub calls lap_firstlex which calls xL_root
    # We can check by running a problem where the perm matters

    # Simple check: if perm matches scipy, cost should equal scipy_cost
    # Cannot directly call xL_root from Python, so test via full pipeline
    # Instead, verify via brute-force for small matrices
    total += 1

# Instead, verify xL_root indirectly: check that for the failing case,
# both Python and Fortran warmstart give the same val_best
for seed in range(5):
    rng2 = np.random.default_rng(seed)
    A = rng2.standard_normal((8, 3)); A -= A.mean(0)
    B = rng2.standard_normal((8, 3)); B -= B.mean(0)

    # Python warmstart (identity AO)
    K_mats = np.zeros((8, 8, 4, 4))
    for i in range(8):
        for j in range(8):
            K_mats[i, j] = build_K(np.outer(A[i], B[j]))
    bb = SO3BB(K_mats, d_init=3, so3_budget=0, d_conv=60, n_ao_restarts=1, A=A, B=B)
    py_val, py_perm, py_q = bb._local_ao(np.array([1., 0., 0., 0.]))

    # Fortran full run (gets val from W_UPPERBOUND)
    seq = np.array([1, 8, 1], dtype=np.int32)
    x = A.flatten().astype(np.float64)
    y = B.flatten().astype(np.float64)
    # Run B&B
    f90.driver_so3.so3_run_rmsd(seq, x, y)
    n_f, _ = f90.driver_so3.so3_get_last_node_counts()

    # We can't directly get Fortran warmstart, but the returned RMSD is related to val_best
    # Instead, run AO-only: set K=1 and see what val we get
    # Actually compute Fortran's AO result from Python using xL to match
    # For identity: Fq[m,p] = A[m]·B[p]
    Fq = A @ B.T  # (8,8)
    rows_f, cols_f = linear_sum_assignment(-Fq)  # maximize
    perm_identity = cols_f
    Ktot = sum(K_mats[m, perm_identity[m]] for m in range(8))
    lam, V = np.linalg.eigh(Ktot)
    kabsch_val = float(lam[-1])

    print(f"s={seed}: python_ao_val={py_val:.8f}  kabsch_val={kabsch_val:.8f}  "
          f"match={abs(py_val-kabsch_val)<1e-8}  py_perm={list(py_perm)}  "
          f"lap_perm={list(perm_identity)}  fortran_nodes={int(n_f)}", flush=True)
