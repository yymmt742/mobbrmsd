#!/usr/bin/env python
"""
bench_sym.py -- Crossover measurement for symmetric molecules.

Covers three molecular species to calibrate _dispatch.json thresholds:
  Water   H2O  n_apm=3  sym=[[0,2,1]]           (C2 rotation, 2 perms)
  HCN          n_apm=3  sym=None                 (baseline, 6 perms)
  Methane CH4  n_apm=5  sym=A4 (11 non-id perms) (12 perms proper rotation)

For each species a range of n_mol values is swept to find the SO3/vanilla
crossover.  Both ascending-n_mol sort (asc) and auto dispatch are recorded.

Output: bench_sym.pkl.gz
"""
import sys
import time
import numpy as np
import pandas as pd
import mobbrmsd as mobb
from mobbrmsd import dataclass

RNG_SEED = 42
TIMEOUT_PER_CONFIG = 90.0  # seconds wall-clock cap

rng = np.random.default_rng(RNG_SEED)

METHANE_SYM = [
    [0, 1, 3, 4, 2],
    [0, 1, 4, 2, 3],
    [0, 2, 1, 4, 3],
    [0, 2, 3, 1, 4],
    [0, 2, 4, 3, 1],
    [0, 3, 1, 2, 4],
    [0, 3, 2, 4, 1],
    [0, 3, 4, 1, 2],
    [0, 4, 1, 3, 2],
    [0, 4, 2, 1, 3],
    [0, 4, 3, 2, 1],
]


def gen_pair(n_apm, n_mol):
    n = n_apm * n_mol
    return rng.standard_normal((n, 3)), rng.standard_normal((n, 3))


def make_mrmsd(n_apm, n_mol, sym, use_so3):
    mol = dataclass.molecules(n_apm=n_apm, n_mol=n_mol, sym=sym)
    ms = dataclass.molecular_system(mols=[mol])
    return mobb.mobbrmsd(mols=ms, use_so3=use_so3)


def n_samples_for(t_ms):
    if t_ms < 2:     return 100
    if t_ms < 20:    return 30
    if t_ms < 200:   return 10
    if t_ms < 2000:  return 5
    return 3


def bench(species_label, n_apm, n_mol, sym):
    sym_label = "sym" if sym else "nosym"
    label = f"{species_label} n_mol={n_mol}"

    try:
        van = make_mrmsd(n_apm, n_mol, sym, use_so3=False)
        so3 = make_mrmsd(n_apm, n_mol, sym, use_so3=True)
    except Exception as e:
        print(f"  {label}  SKIP ({e})", flush=True)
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
    n_act = len(times_van)

    print(
        f"  {label:30s}  van={t_van:9.2f}ms  so3={t_so3:9.2f}ms"
        f"  ratio={ratio:.3f}x [{winner}]  n={n_act}",
        flush=True,
    )

    return {
        "species": species_label,
        "n_apm": n_apm,
        "n_mol": n_mol,
        "sym_perms": (1 + len(sym)) if sym else 1,
        "vanilla_ms": t_van,
        "so3_ao_ms": t_so3,
        "n_samples": n_act,
    }


def time_one(mrmsd, x, y):
    t0 = time.perf_counter()
    mrmsd.run(x, y)
    return (time.perf_counter() - t0) * 1e3


def main():
    configs = []

    # HCN: no sym, n_apm=3 — verify baseline against Phase 1 (crossover at n_mol~13 for no sym)
    print("HCN (n_apm=3, sym=None, baseline)", flush=True)
    for m in [7, 8, 9, 10, 11, 12, 13, 14, 15]:
        configs.append(("HCN", 3, m, None))

    # Water H2O: sym=[[0,2,1]], n_apm=3 — expect crossover to shift right vs HCN
    print("Water (n_apm=3, sym=[[0,2,1]])", flush=True)
    for m in [7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18]:
        configs.append(("H2O", 3, m, [[0, 2, 1]]))

    # Methane CH4: A4 sym, n_apm=5 — 12 perms (vs 120 for no sym)
    print("Methane (n_apm=5, A4 sym)", flush=True)
    for m in [5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15]:
        configs.append(("CH4", 5, m, METHANE_SYM))

    # Methane no-sym baseline (n_apm=5)
    print("Methane no-sym baseline (n_apm=5, sym=None)", flush=True)
    for m in [5, 6, 7, 8, 9, 10]:
        configs.append(("CH4_nosym", 5, m, None))

    total = len(configs)
    print(f"\nTotal configs: {total}\n", flush=True)

    rows = []
    t_start = time.perf_counter()
    for idx, (label, n_apm, n_mol, sym) in enumerate(configs, 1):
        elapsed = time.perf_counter() - t_start
        print(f"[{idx:3d}/{total}] elapsed={elapsed:.0f}s", flush=True)
        row = bench(label, n_apm, n_mol, sym)
        if row is not None:
            rows.append(row)

    df = pd.DataFrame(rows)
    out = "bench_sym.pkl.gz"
    df.to_pickle(out, compression="gzip")
    print(f"\nSaved {len(df)} rows -> {out}", flush=True)

    # Summary per species
    print("\n--- Crossover summary ---", flush=True)
    for sp in df["species"].unique():
        sub = df[df["species"] == sp].copy()
        sub["ratio"] = sub["so3_ao_ms"] / sub["vanilla_ms"]
        sub["winner"] = sub["ratio"].apply(lambda r: "SO3" if r < 1 else "van")
        # Find first n_mol where SO3 wins
        so3_wins = sub[sub["winner"] == "SO3"]
        if len(so3_wins):
            crossover = so3_wins["n_mol"].min()
            print(f"  {sp}: SO3 first wins at n_mol={crossover}  (n_apm={sub['n_apm'].iloc[0]}, sym_perms={sub['sym_perms'].iloc[0]})")
        else:
            print(f"  {sp}: vanilla wins across all tested n_mol  (max={sub['n_mol'].max()})")
        for _, r in sub.iterrows():
            mark = "<< SO3" if r["so3_ao_ms"] < r["vanilla_ms"] else ""
            print(f"    n_mol={r['n_mol']:2d}  ratio={r['so3_ao_ms']/r['vanilla_ms']:.3f}  {mark}")


if __name__ == "__main__":
    main()
