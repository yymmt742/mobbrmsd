"""Run all 35 SO3 B&B test cases with eps_diam=0.0 (matching Fortran - no leaf AO)."""
import sys, os
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\.venv\Lib\site-packages")
os.add_dll_directory(r"C:\TDM-GCC-64\bin")
import numpy as np
import mobbrmsd_3ddp_so3 as f90
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\scripts")
from mobbrmsd_so3_v2 import SO3BB, build_K

pass_count = 0
fail_count = 0
for nmol in range(2, 9):
    for seed in range(5):
        rng = np.random.default_rng(seed)
        A = rng.standard_normal((nmol, 3)); A -= A.mean(0)
        B = rng.standard_normal((nmol, 3)); B -= B.mean(0)

        # Python: eps_diam=0.0 to disable leaf AO (matches Fortran which has no leaf AO)
        K = np.zeros((nmol, nmol, 4, 4))
        for i in range(nmol):
            for j in range(nmol):
                K[i, j] = build_K(np.outer(A[i], B[j]))
        bb = SO3BB(K, d_init=3, so3_budget=0, d_conv=60, n_ao_restarts=1, A=A, B=B)
        r_py = bb.solve_isometry_opt(eps_diam=0.0)
        n_py = r_py.n_nodes

        # Fortran
        seq = np.array([1, nmol, 1], dtype=np.int32)
        x = A.flatten().astype(np.float64)
        y = B.flatten().astype(np.float64)
        rmsd_arr = f90.driver_so3.so3_run_rmsd(seq, x, y)
        n_f, _ = f90.driver_so3.so3_get_last_node_counts()
        n_f = int(n_f)

        status = "PASS" if n_f == n_py else "FAIL"
        if status == "PASS":
            pass_count += 1
        else:
            fail_count += 1
        print(f"nm={nmol} s={seed}: {status}  Fortran={n_f:5d}  Python={n_py:5d}", flush=True)

print(f"\nSummary: {pass_count} PASS, {fail_count} FAIL out of 35", flush=True)
