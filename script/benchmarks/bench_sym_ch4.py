#!/usr/bin/env python
"""CH4-only crossover benchmark (continuation of bench_sym)."""
import time
import numpy as np
import mobbrmsd as mobb
from mobbrmsd import dataclass

RNG_SEED = 42
TIMEOUT_PER_CONFIG = 90.0

rng = np.random.default_rng(RNG_SEED)

METHANE_SYM = [
    [0, 1, 3, 4, 2], [0, 1, 4, 2, 3], [0, 2, 1, 4, 3],
    [0, 2, 3, 1, 4], [0, 2, 4, 3, 1], [0, 3, 1, 2, 4],
    [0, 3, 2, 4, 1], [0, 3, 4, 1, 2], [0, 4, 1, 3, 2],
    [0, 4, 2, 1, 3], [0, 4, 3, 2, 1],
]


def gen_pair(n_apm, n_mol):
    n = n_apm * n_mol
    return rng.standard_normal((n, 3)), rng.standard_normal((n, 3))


def make_mrmsd(n_apm, n_mol, sym, use_so3):
    mol = dataclass.molecules(n_apm=n_apm, n_mol=n_mol, sym=sym)
    ms = dataclass.molecular_system(mols=[mol])
    return mobb.mobbrmsd(mols=ms, use_so3=use_so3)


def n_samples_for(t_ms):
    if t_ms < 2:    return 100
    if t_ms < 20:   return 30
    if t_ms < 200:  return 10
    if t_ms < 2000: return 5
    return 3


def time_one(mrmsd, x, y):
    t0 = time.perf_counter()
    mrmsd.run(x, y)
    return (time.perf_counter() - t0) * 1e3


def bench(label, n_apm, n_mol, sym):
    try:
        van = make_mrmsd(n_apm, n_mol, sym, use_so3=False)
        so3 = make_mrmsd(n_apm, n_mol, sym, use_so3=True)
    except Exception as e:
        print(f"  {label} n_mol={n_mol}  SKIP ({e})", flush=True)
        return None

    x, y = gen_pair(n_apm, n_mol)
    t_van0 = time_one(van, x, y)
    t_so30 = time_one(so3, x, y)
    n_rep = n_samples_for(max(t_van0, t_so30))

    times_van = [t_van0]
    times_so3 = [t_so30]
    deadline = time.perf_counter() + TIMEOUT_PER_CONFIG

    for _ in range(n_rep - 1):
        if time.perf_counter() > deadline:
            break
        x, y = gen_pair(n_apm, n_mol)
        times_van.append(time_one(van, x, y))
        times_so3.append(time_one(so3, x, y))

    t_van = float(np.mean(times_van))
    t_so3 = float(np.mean(times_so3))
    ratio = t_so3 / t_van
    winner = "SO3" if ratio < 1 else "van"
    print(
        f"  {label} n_mol={n_mol:2d}  van={t_van:9.2f}ms  so3={t_so3:9.2f}ms"
        f"  ratio={ratio:.3f}x [{winner}]  n={len(times_van)}",
        flush=True,
    )
    return (n_mol, t_van, t_so3, ratio)


def main():
    print("=== CH4 A4-sym (n_apm=5, 12 perms) ===", flush=True)
    ch4_sym = []
    for m in [5, 6, 7, 8, 9, 10, 11, 12]:
        r = bench("CH4-sym", 5, m, METHANE_SYM)
        if r:
            ch4_sym.append(r)
            if r[3] < 1.0 and m >= 7:
                # already past crossover, do 2 more then stop
                extra = 0
                for m2 in range(m+1, 16):
                    r2 = bench("CH4-sym", 5, m2, METHANE_SYM)
                    if r2:
                        ch4_sym.append(r2)
                    extra += 1
                    if extra >= 2:
                        break
                break

    print("\n=== CH4 no-sym (n_apm=5, sym=None) ===", flush=True)
    ch4_nosym = []
    for m in [5, 6, 7, 8, 9, 10]:
        r = bench("CH4-nosym", 5, m, None)
        if r:
            ch4_nosym.append(r)

    print("\n=== Crossover summary ===", flush=True)
    for label, data in [("CH4-sym", ch4_sym), ("CH4-nosym", ch4_nosym)]:
        so3_wins = [(m, ratio) for m, _, _, ratio in data if ratio < 1]
        if so3_wins:
            first = min(so3_wins, key=lambda x: x[0])
            print(f"  {label}: SO3 first wins at n_mol={first[0]} (ratio={first[1]:.3f})")
        else:
            max_m = max(m for m, _, _, _ in data) if data else "?"
            print(f"  {label}: vanilla wins up to n_mol={max_m}")
    for m, t_van, t_so3, ratio in ch4_sym:
        mark = " << SO3" if ratio < 1 else ""
        print(f"  CH4-sym  n_mol={m:2d}  ratio={ratio:.3f}{mark}")
    for m, t_van, t_so3, ratio in ch4_nosym:
        mark = " << SO3" if ratio < 1 else ""
        print(f"  CH4-nosym n_mol={m:2d}  ratio={ratio:.3f}{mark}")


if __name__ == "__main__":
    main()
