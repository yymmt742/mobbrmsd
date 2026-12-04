"""Benchmark new iso_bb Fortran for nmol=13..15 (5 seeds each)."""
import sys, os, time, json
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\.venv\Lib\site-packages")
os.add_dll_directory(r"C:\TDM-GCC-64\bin")
import numpy as np
import mobbrmsd_3ddp_so3 as f90

results = {}
for nm in range(13, 16):
    for seed in range(5):
        rng = np.random.default_rng(seed)
        A = rng.standard_normal((nm, 3)); A -= A.mean(0)
        B = rng.standard_normal((nm, 3)); B -= B.mean(0)
        seq = np.array([1, nm, 1], dtype=np.int32)
        x = A.flatten().astype(np.float64)
        y = B.flatten().astype(np.float64)
        t0 = time.perf_counter()
        f90.driver_so3.so3_run_rmsd(seq, x, y)
        elapsed = time.perf_counter() - t0
        n_f, _ = f90.driver_so3.so3_get_last_node_counts()
        results[(nm, seed)] = (int(n_f), elapsed)
        print(f"nm={nm} s={seed}: nodes={int(n_f):8d}  t={elapsed*1000:.1f}ms", flush=True)

json.dump({f"{nm}_{s}": {"nodes": results[(nm,s)][0], "ms": results[(nm,s)][1]*1000}
           for (nm,s) in results}, open("bench_nm13to15.json","w"), indent=2)
print("Done. Written bench_nm13to15.json")
