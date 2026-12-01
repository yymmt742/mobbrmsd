#!/usr/bin/env python
"""
bench_multispecies.py — vanilla vs SO3-AO timing across multi-species systems.

Experimental design (5 blocks, 83 configs):
  Block A: K=1, n_apm in {2,3,10}, n_mol in 2..8        (21 pts)
  Block B: K=2 symmetric, a in {1,2,3,10}, m in 2..6    (20 pts)
  Block C: K=3 symmetric, a in {1,2,3,10}, m in 2..5    (16 pts)
  Block D: K=2 asymmetric n_mol, a=1, m1<=m2, m1+m2<=10 (16 pts)
  Block E: K=2 cross-napm, m1=m2=4, a1<=a2              (10 pts)

Output: bench_multispecies.pkl.gz — columns:
  block, K, napms, nmols, napm_str, nmol_str,
  vanilla_ms, so3_ao_ms, n_samples
"""
import sys
import time
import numpy as np
import pandas as pd
import mobbrmsd as mobb
from mobbrmsd import dataclass

RNG_SEED = 42
PROBE_SAMPLES = 1          # initial probe to estimate time
TIMEOUT_PER_CONFIG = 90.0  # wall-clock cap per config (seconds)

NAPMS = [1, 2, 3, 10]

rng = np.random.default_rng(RNG_SEED)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def gen_pair(species):
    """Random coordinate pair for a list of (n_apm, n_mol)."""
    n_total = sum(a * m for a, m in species)
    return rng.standard_normal((n_total, 3)), rng.standard_normal((n_total, 3))


def make_mrmsd(species, use_so3=False):
    mols_list = [dataclass.molecules(n_apm=a, n_mol=m) for a, m in species]
    mols = dataclass.molecular_system(mols=mols_list)
    return mobb.mobbrmsd(mols=mols, use_so3=use_so3)


def time_one(mrmsd, x, y):
    t0 = time.perf_counter()
    mrmsd.run(x, y)
    return (time.perf_counter() - t0) * 1e3  # ms


def n_samples_for(t_ms):
    """Adaptive sample count from first-probe time."""
    if t_ms < 2.0:
        return 150
    elif t_ms < 20.0:
        return 50
    elif t_ms < 200.0:
        return 15
    elif t_ms < 2000.0:
        return 6
    else:
        return 3


def benchmark_config(block, species):
    """Return one result row or None on timeout."""
    K = len(species)
    napms = [a for a, _ in species]
    nmols = [m for _, m in species]
    napm_str = "_".join(str(a) for a in napms)
    nmol_str = "_".join(str(m) for m in nmols)

    label = f"[{block}] K={K} n_apm=({napm_str}) n_mol=({nmol_str})"

    try:
        van = make_mrmsd(species, use_so3=False)
        so3 = make_mrmsd(species, use_so3=True)
    except Exception as e:
        print(f"  {label}  SKIP (init error: {e})", flush=True)
        return None

    # probe
    x, y = gen_pair(species)
    t_van0 = time_one(van, x, y)
    t_so30 = time_one(so3, x, y)
    t_max = max(t_van0, t_so30)
    n_rep = n_samples_for(t_max)

    times_van = [t_van0]
    times_so3 = [t_so30]

    deadline = time.perf_counter() + TIMEOUT_PER_CONFIG
    for _ in range(n_rep - 1):
        if time.perf_counter() > deadline:
            break
        x, y = gen_pair(species)
        times_van.append(time_one(van, x, y))
        times_so3.append(time_one(so3, x, y))

    n_actual = len(times_van)
    t_van = float(np.mean(times_van))
    t_so3 = float(np.mean(times_so3))
    winner = "SO3" if t_so3 < t_van else "van"
    ratio = t_so3 / t_van

    print(
        f"  {label}  van={t_van:8.2f}ms  so3={t_so3:8.2f}ms"
        f"  ratio={ratio:.2f}x [{winner}]  n={n_actual}",
        flush=True,
    )

    return {
        "block": block,
        "K": K,
        "napms": str(napms),
        "nmols": str(nmols),
        "napm_str": napm_str,
        "nmol_str": nmol_str,
        "vanilla_ms": t_van,
        "so3_ao_ms": t_so3,
        "n_samples": n_actual,
    }


# ---------------------------------------------------------------------------
# Experimental design
# ---------------------------------------------------------------------------

def build_configs():
    configs = []

    # Block A — K=1, n_apm sweep
    print("Block A: K=1 n_apm sweep", flush=True)
    for a in [2, 3, 10]:
        for m in range(2, 9):
            configs.append(("A", [(a, m)]))

    # Block B — K=2 symmetric
    print("Block B: K=2 symmetric", flush=True)
    for a in NAPMS:
        for m in range(2, 7):
            configs.append(("B", [(a, m), (a, m)]))

    # Block C — K=3 symmetric
    print("Block C: K=3 symmetric", flush=True)
    for a in NAPMS:
        for m in range(2, 6):
            configs.append(("C", [(a, m), (a, m), (a, m)]))

    # Block D — K=2 asymmetric n_mol, a=1
    print("Block D: K=2 asymmetric n_mol", flush=True)
    for m1 in range(2, 6):
        for m2 in range(m1, 11):
            if m1 + m2 > 10:
                break
            configs.append(("D", [(1, m1), (1, m2)]))

    # Block E — K=2 cross-napm, m=4
    print("Block E: K=2 cross-napm", flush=True)
    for i, a1 in enumerate(NAPMS):
        for a2 in NAPMS[i:]:
            configs.append(("E", [(a1, 4), (a2, 4)]))

    return configs


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    configs = build_configs()
    total = len(configs)
    print(f"\nTotal configs: {total}\n", flush=True)

    rows = []
    t_start = time.perf_counter()

    for idx, (block, species) in enumerate(configs, 1):
        elapsed = time.perf_counter() - t_start
        napms = [a for a, _ in species]
        nmols = [m for _, m in species]
        print(
            f"[{idx:3d}/{total}] elapsed={elapsed:.0f}s  "
            f"block={block} napms={napms} nmols={nmols}",
            flush=True,
        )
        row = benchmark_config(block, species)
        if row is not None:
            rows.append(row)

    df = pd.DataFrame(rows)
    out = "bench_multispecies.pkl.gz"
    df.to_pickle(out, compression="gzip")
    print(f"\nSaved {len(df)} rows → {out}", flush=True)

    # Quick summary table
    print("\n--- Summary: configs where SO3-AO wins (ratio < 1) ---", flush=True)
    winners = df[df["so3_ao_ms"] < df["vanilla_ms"]].copy()
    winners["ratio"] = winners["so3_ao_ms"] / winners["vanilla_ms"]
    if len(winners):
        print(winners[["block", "K", "napm_str", "nmol_str", "vanilla_ms", "so3_ao_ms", "ratio"]].to_string(index=False))
    else:
        print("  (none - vanilla faster everywhere in this range)")

    print("\n--- Crossover summary by block ---", flush=True)
    for blk in ["A", "B", "C", "D", "E"]:
        sub = df[df["block"] == blk]
        if sub.empty:
            continue
        n_so3 = (sub["so3_ao_ms"] < sub["vanilla_ms"]).sum()
        print(f"  Block {blk}: {n_so3}/{len(sub)} configs SO3-AO wins")


if __name__ == "__main__":
    main()
