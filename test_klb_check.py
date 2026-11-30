"""Check max K_lb used in Python for nm=8 cases."""
import sys, os, math
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\.venv\Lib\site-packages")
os.add_dll_directory(r"C:\TDM-GCC-64\bin")
import numpy as np
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\scripts")
from mobbrmsd_so3_v2 import SO3BB, build_K

ISO_PI = math.pi

for seed in range(5):
    rng = np.random.default_rng(seed)
    A = rng.standard_normal((8, 3)); A -= A.mean(0)
    B = rng.standard_normal((8, 3)); B -= B.mean(0)

    K = np.zeros((8, 8, 4, 4))
    for i in range(8):
        for j in range(8):
            K[i, j] = build_K(np.outer(A[i], B[j]))

    bb = SO3BB(K, d_init=3, so3_budget=0, d_conv=60, n_ao_restarts=1, A=A, B=B)

    # Patch to track max K_lb
    max_klb = [0]
    orig_method = SO3BB._kbest_lap
    def patched(M, K_lb, _orig=orig_method, _mx=max_klb):
        if K_lb > _mx[0]: _mx[0] = K_lb
        return _orig(M, K_lb)
    SO3BB._kbest_lap = staticmethod(patched)

    r = bb.solve_isometry_opt(eps_diam=0.0)
    print(f"nm=8 s={seed}: nodes={r.n_nodes}, max_K_lb={max_klb[0]}", flush=True)

    # Restore
    SO3BB._kbest_lap = staticmethod(orig_method)
