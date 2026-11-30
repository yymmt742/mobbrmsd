"""Quick scaling test for iso_bb after K-best removal."""
import sys
sys.path.insert(0, "C:/Users/miyukisum/code/mobbrmsd/scripts")
from mobbrmsd_so3 import SO3BB, random_problem
import time

for n in [3, 4, 5, 6, 7, 8, 10, 12, 15]:
    times = []
    nodes_list = []
    n_ok = 0
    for seed in range(5):
        K = random_problem(nmol=n, seed=seed)
        bb = SO3BB(K)
        t0 = time.perf_counter()
        r = bb.solve()
        dt = (time.perf_counter() - t0) * 1e6
        ref = bb.brute_force() if n <= 7 else None
        ok = True if ref is None else abs(r.val - ref.val) < 1e-4
        if ok:
            n_ok += 1
            times.append(dt)
            nodes_list.append(r.n_nodes)
        else:
            print(f"  n={n} seed={seed}: FAIL val={r.val:.6f} ref={ref.val:.6f}")
    
    if times:
        import statistics
        t_med = statistics.median(times)
        n_med = statistics.median(nodes_list)
        print(f"n={n:2d}: nodes_med={n_med:>8.0f}  t_med={t_med:>10.1f}us  ok={n_ok}/5")
        sys.stdout.flush()
