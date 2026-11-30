from mobbrmsd_so3 import SO3BB, random_problem
for n in [3, 4, 5]:
    for seed in [42, 123, 7]:
        K = random_problem(nmol=n, seed=seed)
        bb = SO3BB(K)
        r = bb.solve()
        ref = bb.brute_force()
        ok = abs(r.val - ref.val) < 1e-5
        print(f"n={n} seed={seed}: solve={r.val:.6f} brute={ref.val:.6f} nodes={r.n_nodes} {'OK' if ok else 'FAIL'}")
