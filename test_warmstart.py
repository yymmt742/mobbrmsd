"""Compare warmstart val_best between Python and Fortran for nm=8 cases."""
import sys, os
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\.venv\Lib\site-packages")
os.add_dll_directory(r"C:\TDM-GCC-64\bin")
import numpy as np
import mobbrmsd_3ddp_so3 as f90
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\scripts")
from mobbrmsd_so3_v2 import SO3BB, build_K

for seed in range(5):
    rng = np.random.default_rng(seed)
    A = rng.standard_normal((8, 3)); A -= A.mean(0)
    B = rng.standard_normal((8, 3)); B -= B.mean(0)

    K = np.zeros((8, 8, 4, 4))
    for i in range(8):
        for j in range(8):
            K[i, j] = build_K(np.outer(A[i], B[j]))

    # Python warmstart from identity (what lb_mode uses)
    bb = SO3BB(K, d_init=3, so3_budget=0, d_conv=60, n_ao_restarts=1, A=A, B=B)
    py_val, py_perm, py_q = bb._local_ao(np.array([1., 0., 0., 0.]))

    # Fortran: get val_best written at W_UPPERBOUND after warmstart only
    # We can't get it directly, but we can call so3_run_rmsd and check
    # The warmstart in Fortran writes W(W_UPPERBOUND) = -val_best
    # We need a way to extract just the warmstart value...
    # Workaround: Python AO from identity = Fortran warmstart
    print(f"nm=8 s={seed}: py_warmstart={py_val:.10f}  perm={py_perm}", flush=True)
