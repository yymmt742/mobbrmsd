#!/usr/bin/env python
"""
bench_multispecies_phase2.py -- Crossover region + ordering effect study.

Phase 2 design (46 configs, n_mol up to 15):
  Block P: K=1, n_apm in {2,3}, n_mol in {9,11,13,15}        (8 pts)
  Block Q: K=2, light+heavy n_mol, both orderings, n_apm=1   (16 pts)
           light_mol in {2,4}, heavy_mol in {8,10,12,14}
  Block R: K=2 symmetric near crossover, m in {7,8,9,10}     (8 pts)
           n_apm in {1,3}
  Block S: K=2, light=2 + heavy in {13,14,15}, n_apm in {1,3} (12 pts)
           both orderings (light-first / heavy-first)
  Block T: K=3 symmetric, n_apm=1, m in {5,6}               (2 pts)

Ordering experiment (Q and S): two variants are run for each config --
  "asc"  = light species first (ascending n_mol, standard sort)
  "desc" = heavy species first (descending n_mol)
"""
import sys
import time
import numpy as np
import pandas as pd
import mobbrmsd as mobb
from mobbrmsd import dataclass

RNG_SEED = 42
TIMEOUT_PER_CONFIG = 120.0  # seconds

rng = np.random.default_rng(RNG_SEED)


def gen_pair(species):
    n_total = sum(a * m for a, m in species)
    return rng.standard_normal((n_total, 3)), rng.standard_normal((n_total, 3))


def make_mrmsd(species, use_so3=False):
    mols_list = [dataclass.molecules(n_apm=a, n_mol=m) for a, m in species]
    mols = dataclass.molecular_system(mols=mols_list)
    return mobb.mobbrmsd(mols=mols, use_so3=use_so3)


def time_one(mrmsd, x, y):
    t0 = time.perf_counter()
    mrmsd.run(x, y)
    return (time.perf_counter() - t0) * 1e3


def n_samples_for(t_ms):
    if t_ms < 2.0:    return 100
    if t_ms < 20.0:   return 30
    if t_ms < 200.0:  return 10
    if t_ms < 2000.0: return 5
    return 3


def benchmark_config(block, species, order_label=""):
    K = len(species)
    napms = [a for a, _ in species]
    nmols = [m for _, m in species]
    napm_str = "_".join(str(a) for a in napms)
    nmol_str = "_".join(str(m) for m in nmols)
    label = f"[{block}] K={K} n_apm=({napm_str}) n_mol=({nmol_str})"
    if order_label:
        label += f" [{order_label}]"

    try:
        van = make_mrmsd(species, use_so3=False)
        so3 = make_mrmsd(species, use_so3=True)
    except Exception as e:
        print(f"  {label}  SKIP (init error: {e})", flush=True)
        return None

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
    ratio = t_so3 / t_van
    winner = "SO3" if ratio < 1 else "van"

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
        "order": order_label or "sym",
        "vanilla_ms": t_van,
        "so3_ao_ms": t_so3,
        "n_samples": n_actual,
    }


def build_configs():
    configs = []

    # Block P: K=1 extended
    print("Block P: K=1 extended (n_apm in {2,3}, n_mol in {9,11,13,15})", flush=True)
    for a in [2, 3]:
        for m in [9, 11, 13, 15]:
            configs.append(("P", [(a, m)], ""))

    # Block Q: K=2 light+heavy, both orderings
    print("Block Q: K=2 light+heavy ordering experiment", flush=True)
    for m_light in [2, 4]:
        for m_heavy in [8, 10, 12, 14]:
            # light-first (ascending n_mol)
            configs.append(("Q", [(1, m_light), (1, m_heavy)], "asc"))
            # heavy-first (descending n_mol)
            configs.append(("Q", [(1, m_heavy), (1, m_light)], "desc"))

    # Block R: K=2 symmetric near crossover
    print("Block R: K=2 symmetric near crossover m in {7,8,9,10}", flush=True)
    for a in [1, 3]:
        for m in [7, 8, 9, 10]:
            configs.append(("R", [(a, m), (a, m)], ""))

    # Block S: K=2 one heavy near/past K=1 crossover
    print("Block S: K=2 heavy in {13,14,15}, both orderings", flush=True)
    for a in [1, 3]:
        for m_heavy in [13, 14, 15]:
            configs.append(("S", [(a, 2), (a, m_heavy)], "asc"))
            configs.append(("S", [(a, m_heavy), (a, 2)], "desc"))

    # Block T: K=3 extended
    print("Block T: K=3 symmetric extended", flush=True)
    for m in [5, 6]:
        configs.append(("T", [(1, m), (1, m), (1, m)], ""))

    return configs


def main():
    configs = build_configs()
    total = len(configs)
    print(f"\nTotal configs: {total}\n", flush=True)

    rows = []
    t_start = time.perf_counter()

    for idx, (block, species, order_label) in enumerate(configs, 1):
        elapsed = time.perf_counter() - t_start
        napms = [a for a, _ in species]
        nmols = [m for _, m in species]
        print(
            f"[{idx:3d}/{total}] elapsed={elapsed:.0f}s"
            f"  block={block} napms={napms} nmols={nmols}"
            + (f" [{order_label}]" if order_label else ""),
            flush=True,
        )
        row = benchmark_config(block, species, order_label)
        if row is not None:
            rows.append(row)

    df = pd.DataFrame(rows)
    out = "bench_multispecies_phase2.pkl.gz"
    df.to_pickle(out, compression="gzip")
    print(f"\nSaved {len(df)} rows -> {out}", flush=True)

    # Summary
    print("\n--- SO3 wins ---", flush=True)
    winners = df[df["so3_ao_ms"] < df["vanilla_ms"]].copy()
    winners["ratio"] = winners["so3_ao_ms"] / winners["vanilla_ms"]
    if len(winners):
        print(winners[["block","K","napm_str","nmol_str","order","vanilla_ms","so3_ao_ms","ratio"]].to_string(index=False))
    else:
        print("  (none - vanilla faster everywhere in this range)")

    print("\n--- Ordering effect (Q and S blocks): asc vs desc for same config ---", flush=True)
    for blk in ["Q", "S"]:
        sub = df[df["block"] == blk].copy()
        if sub.empty:
            continue
        sub["ratio"] = sub["so3_ao_ms"] / sub["vanilla_ms"]
        asc = sub[sub["order"] == "asc"].set_index(["napm_str","nmol_str"])
        desc = sub[sub["order"] == "desc"].set_index(["napm_str","nmol_str"])
        common = asc.index.intersection(desc.index)
        print(f"\n  Block {blk}:")
        for idx2 in common:
            va = asc.loc[idx2, "vanilla_ms"]
            vd = desc.loc[idx2, "vanilla_ms"]
            diff_pct = (vd - va) / va * 100
            winner_order = "asc faster" if va < vd else "desc faster"
            print(f"    n_apm={idx2[0]} n_mol={idx2[1]}:"
                  f"  asc_vanilla={va:.1f}ms  desc_vanilla={vd:.1f}ms"
                  f"  diff={diff_pct:+.0f}%  [{winner_order}]")

    print("\n--- Crossover summary ---", flush=True)
    for blk in sorted(df["block"].unique()):
        sub = df[df["block"] == blk]
        n_so3 = (sub["so3_ao_ms"] < sub["vanilla_ms"]).sum()
        print(f"  Block {blk}: {n_so3}/{len(sub)} configs SO3-AO wins")


if __name__ == "__main__":
    main()
