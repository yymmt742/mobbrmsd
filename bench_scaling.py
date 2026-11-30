"""Fortran ISO B&B node-count scaling benchmark: nmol=2..12, seeds 0-4."""
import sys, os, time
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\.venv\Lib\site-packages")
os.add_dll_directory(r"C:\TDM-GCC-64\bin")
import numpy as np
import mobbrmsd_3ddp_so3 as f90

results = {}  # (nm, seed) -> (n_nodes, elapsed_s)

for nm in range(2, 13):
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
        print(f"nm={nm:2d} s={seed}: nodes={int(n_f):8d}  t={elapsed*1000:.1f}ms", flush=True)

print("\n=== Summary (median over seeds) ===")
print(f"{'nm':>4}  {'median_nodes':>14}  {'median_ms':>10}  {'nodes_ratio':>12}")
prev_med = None
for nm in range(2, 13):
    vals = [results[(nm, s)][0] for s in range(5)]
    times = [results[(nm, s)][1] for s in range(5)]
    med_n = sorted(vals)[2]
    med_t = sorted(times)[2]
    ratio = f"{med_n/prev_med:.2f}x" if prev_med else "—"
    prev_med = med_n
    print(f"{nm:>4}  {med_n:>14,d}  {med_t*1000:>10.1f}  {ratio:>12}")
