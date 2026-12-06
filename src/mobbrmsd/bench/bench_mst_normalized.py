"""
Normalized MST benchmark: fraction of evaluations vs. no-UB-cutoff all-pairs baseline.

Baseline "no_cutoff": m.batch_run(x) calls so3_batch_run_tri — computes all C(n,2) pairs
with full SO3 B&B, no MST-based upper-bound cutoff.  m.n_eval is the total B&B node
count summed over all pairs.  This is what you'd spend if each pair's exact RMSD were
computed independently with no MST guidance.

Each MST algorithm's mst_n_eval_per_pair.sum() is divided by this baseline to show
how much work is saved vs. the no-MST reference.

New variants:
  prim_dyn    : Prim with dynamic pivot — all confirmed exact RMSDs are stored and used
                as additional triangle-inequality pivots for subsequent pair evaluations.
                Seeded with zero fixed pivots (n_piv=0); pivots grow as the MST builds.
  prim_3_dyn  : Same but seeded with 3 fixed pivots (combined fixed + dynamic).
  prim_vpt    : Same as prim_3_dyn plus 1-level VP-tree group-skip: non-tree vertices
                split at median d(v, structure_1); entire near/far groups are bypassed
                when the triangle inequality guarantees RMSD(u,v) >= key(v) for all
                members.  Requires n_piv >= 1.
"""

import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

from mobbrmsd.dataclass import molecules
from mobbrmsd.mobbrmsd import mobbrmsd


# ---------------------------------------------------------------------------
# Structure generators
# ---------------------------------------------------------------------------

def random_structures(n_target, n_mol, n_apm, seed):
    rng = np.random.default_rng(seed)
    return rng.standard_normal((n_target, n_mol * n_apm, 3))


def lj_structures(n_target, n_mol, n_apm, seed, sigma=1.0, T_std=0.15):
    rng = np.random.default_rng(seed)
    n_atoms = n_mol * n_apm
    side = int(np.ceil(n_atoms ** (1 / 3))) + 1
    grid = np.array(
        [[i, j, k] for i in range(side) for j in range(side) for k in range(side)],
        dtype=float,
    )
    center = grid.mean(axis=0)
    idx = np.argsort(np.linalg.norm(grid - center, axis=1))[:n_atoms]
    base = (grid[idx] - grid[idx].mean(axis=0)) * 2 ** (1 / 6) * sigma
    return base[np.newaxis] + rng.normal(0.0, T_std * sigma, (n_target, n_atoms, 3))


# ---------------------------------------------------------------------------
# Single benchmark
# ---------------------------------------------------------------------------

# (name, method_name, n_piv, use_dyn_piv, use_vpt)
ALGOS = [
    ("no_cutoff", None,              None, False, False),
    ("2pass",     "min_span_tree",   0,    False, False),
    ("kruskal",   "so3_kruskal_mst", 0,    False, False),
    ("prim_0",    "so3_prim_mst",    0,    False, False),
    ("prim_3",    "so3_prim_mst",    3,    False, False),
    ("prim_5",    "so3_prim_mst",    5,    False, False),
    ("boruvka",   "so3_boruvka_mst", 0,    False, False),
    ("prim_dyn",  "so3_prim_mst",    0,    True,  False),
    ("prim_3_dyn","so3_prim_mst",    3,    True,  False),
    ("prim_vpt",  "so3_prim_mst",    3,    True,  True),
]


def benchmark_one(m, x):
    results = {}
    x64 = x.astype(np.float64)

    # baseline: all C(n,2) pairs, full SO3 B&B, no MST-guided cutoff.
    # so3_batch_run_tri returns total B&B nodes in m.n_eval (after the fix).
    m.batch_run(x64, verbose=False)
    results["no_cutoff"] = int(m.n_eval)

    for name, method_name, n_piv, use_dyn_piv, use_vpt in ALGOS[1:]:
        method = getattr(m, method_name)
        kw = {}
        if n_piv:
            kw["n_piv"] = n_piv
        if use_dyn_piv and method_name == "so3_prim_mst":
            kw["use_dyn_piv"] = True
        if use_vpt and method_name == "so3_prim_mst":
            kw["use_vpt"] = True
        method(x64, **kw)
        results[name] = int(m.mst_n_eval_per_pair.sum())

    return results


# ---------------------------------------------------------------------------
# Main benchmark loop
# ---------------------------------------------------------------------------

def run_benchmark(n_values, n_mol, n_apm, n_seeds, struct_gen, label):
    mols = molecules(n_apm=n_apm, n_mol=n_mol)
    m = mobbrmsd(mols=mols, use_so3=True)

    agg = {name: [] for name, *_ in ALGOS}
    agg["n"] = n_values

    for n in n_values:
        per_seed = {name: [] for name, *_ in ALGOS}
        for seed in range(n_seeds):
            x = struct_gen(n, n_mol, n_apm, seed=seed * 100 + n)
            r = benchmark_one(m, x)
            for name, *_ in ALGOS:
                per_seed[name].append(r[name])
        for name, *_ in ALGOS:
            agg[name].append(np.mean(per_seed[name]))

        base = agg["no_cutoff"][-1]
        parts = [f"no_cut={base:.0f}"] + [
            f"{name}={agg[name][-1]/base*100:.1f}%"
            for name, *_ in ALGOS[1:]
        ]
        print(f"  {label} n={n:3d}: " + "  ".join(parts))

    return agg


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

def make_plot(agg_rand, agg_lj, out_path):
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    fig.suptitle(
        "SO3-MST evaluations relative to no-UB-cutoff all-pairs baseline\n"
        "DynPiv: confirmed RMSDs as adaptive pivots | VPT: 1-level group-skip",
        fontsize=12, fontweight="bold",
    )

    styles = {
        "2pass":     dict(color="#2166ac", ls="-",  marker="o",  label="2-pass",                    lw=1.5, markersize=5),
        "kruskal":   dict(color="#d6604d", ls="--", marker="s",  label="Kruskal",                   lw=1.5, markersize=5),
        "prim_0":    dict(color="#4dac26", ls=":",  marker="^",  label="Prim (n_piv=0)",             lw=2.0, markersize=5),
        "prim_3":    dict(color="#b8e186", ls="-.", marker="^",  label="Prim (n_piv=3)",             lw=1.5, markersize=5),
        "prim_5":    dict(color="#1a9641", ls="-",  marker="^",  label="Prim (n_piv=5)",             lw=1.5, markersize=4),
        "boruvka":   dict(color="#762a83", ls="-.", marker="D",  label="Borůvka",                   lw=1.0, markersize=5),
        "prim_dyn":  dict(color="#f4a460", ls="--", marker="v",  label="Prim+DynPiv (n_piv=0)",     lw=1.5, markersize=5),
        "prim_3_dyn":dict(color="#e08000", ls="-",  marker="v",  label="Prim+DynPiv (n_piv=3)",     lw=2.0, markersize=5),
        "prim_vpt":  dict(color="#c00000", ls="-",  marker="*",  label="Prim+DynPiv+VPT (n_piv=3)", lw=2.0, markersize=7),
    }

    for ax, agg, title in zip(axes, [agg_rand, agg_lj], ["Random normal", "LJ argon-like"]):
        ns = np.array(agg["n"])
        base = np.array(agg["no_cutoff"])

        for name, st in styles.items():
            vals = np.array(agg[name]) / base * 100
            ax.plot(ns, vals, **st)

        ax.axhline(100, color="gray", ls="--", lw=1, label="no-cutoff baseline (100%)")
        ax.set_title(f"{title}", fontsize=11)
        ax.set_xlabel("n (structures)")
        ax.set_ylabel("% of no-cutoff all-pairs evaluations")
        ax.set_ylim(0, 115)
        ax.legend(fontsize=8, loc="upper right")
        ax.grid(True, alpha=0.3)

        # annotate absolute baseline on secondary y-axis
        ax2 = ax.twinx()
        ax2.plot(ns, base, color="gray", ls=":", lw=1, alpha=0.5)
        ax2.set_ylabel("Absolute no-cutoff n_eval (gray, dotted)", fontsize=8, color="gray")
        ax2.tick_params(axis="y", labelcolor="gray", labelsize=7)
        ax2.set_yscale("log")

    plt.tight_layout()
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"Saved: {out_path}")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    N_VALUES = [4, 6, 8, 10, 12, 15, 20, 25, 30, 40]
    N_MOL = 4
    N_APM = 3
    N_SEEDS = 5
    OUT_PATH = Path(__file__).parent / "bench_mst_normalized.png"

    print("=== Random normal structures ===")
    agg_rand = run_benchmark(N_VALUES, N_MOL, N_APM, N_SEEDS, random_structures, "rand")

    print("\n=== LJ argon-like structures ===")
    agg_lj = run_benchmark(N_VALUES, N_MOL, N_APM, N_SEEDS, lj_structures, "LJ")

    make_plot(agg_rand, agg_lj, OUT_PATH)
