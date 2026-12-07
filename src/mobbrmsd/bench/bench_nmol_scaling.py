"""
nmol scaling benchmark: n=100 fixed, vary nmol 1..15.
Compares prim (k=n, all pivots), 2pass, and Borůvka.
Metric: mst_n_eval_per_pair.sum() / no_cutoff_n_eval  (%)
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
# Benchmark
# ---------------------------------------------------------------------------

ALGOS = [
    # (name, method_name)
    ("no_cutoff", None),
    ("2pass",     "min_span_tree"),
    ("boruvka",   "so3_boruvka_mst"),
    ("prim_max",  "so3_prim_mst"),   # default n_piv=None → k=n
]


def benchmark_one(m, x):
    results = {}
    x64 = x.astype(np.float64)
    n = x64.shape[0]

    m.batch_run(x64, verbose=False)
    results["no_cutoff"] = int(m.n_eval)

    for name, method_name in ALGOS[1:]:
        method = getattr(m, method_name)
        kw = {}
        if method_name == "so3_prim_mst":
            kw["n_piv"] = n   # explicit max
        method(x64, **kw)
        results[name] = int(m.mst_n_eval_per_pair.sum())

    return results


def run_benchmark(nmol_values, n_target, n_apm, n_seeds, struct_gen, label):
    agg = {name: [] for name, _ in ALGOS}
    agg["n_mol"] = nmol_values

    for nmol in nmol_values:
        mols = molecules(n_apm=n_apm, n_mol=nmol)
        m = mobbrmsd(mols=mols, use_so3=True)

        per_seed = {name: [] for name, _ in ALGOS}
        t0 = time.time()
        for seed in range(n_seeds):
            x = struct_gen(n_target, nmol, n_apm, seed=seed * 100 + nmol)
            r = benchmark_one(m, x)
            for name, _ in ALGOS:
                per_seed[name].append(r[name])
        elapsed = time.time() - t0

        for name, _ in ALGOS:
            agg[name].append(np.mean(per_seed[name]))

        base = agg["no_cutoff"][-1]
        parts = [f"no_cut={base:.0f}"] + [
            f"{name}={agg[name][-1]/base*100:.1f}%"
            for name, _ in ALGOS[1:]
        ]
        print(f"  {label} nmol={nmol:2d}: " + "  ".join(parts) + f"  ({elapsed:.1f}s)")

    return agg


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

def make_plot(agg_rand, agg_lj, out_path):
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle(
        "SO3-MST evaluations: n=100 fixed, varying nmol  (n_apm=3)\n"
        "Prim k=n (all pivots) vs 2-pass vs Borůvka",
        fontsize=12, fontweight="bold",
    )

    styles = {
        "2pass":    dict(color="#2166ac", ls="-",  marker="o", lw=2.0, markersize=6, label="2-pass"),
        "boruvka":  dict(color="#762a83", ls="-.", marker="D", lw=2.0, markersize=6, label="Borůvka"),
        "prim_max": dict(color="#00bcd4", ls="-",  marker="*", lw=2.5, markersize=9, label="Prim k=n (default)"),
    }

    nmol_vals = np.array(agg_rand["n_mol"])

    for col, (agg, label) in enumerate([(agg_rand, "Random normal"), (agg_lj, "LJ argon-like")]):
        base = np.array(agg["no_cutoff"])

        # top row: % plot
        ax_pct = axes[0, col]
        for name, st in styles.items():
            vals = np.array(agg[name]) / base * 100
            ax_pct.plot(nmol_vals, vals, **st)
        ax_pct.axhline(100, color="gray", ls="--", lw=1, label="no-cutoff (100%)")
        ax_pct.set_title(f"{label} — fraction of no-cutoff (%)", fontsize=10)
        ax_pct.set_xlabel("nmol")
        ax_pct.set_ylabel("% of no-cutoff n_eval")
        ax_pct.set_ylim(0, 115)
        ax_pct.set_xticks(nmol_vals)
        ax_pct.legend(fontsize=9)
        ax_pct.grid(True, alpha=0.3)

        # bottom row: absolute log plot
        ax_abs = axes[1, col]
        ax_abs.plot(nmol_vals, base, color="gray", ls="--", lw=1.5, marker="", label="no-cutoff")
        for name, st in styles.items():
            vals = np.array(agg[name])
            ax_abs.plot(nmol_vals, vals, **st)
        ax_abs.set_yscale("log")
        ax_abs.set_title(f"{label} — absolute B&B node count (log)", fontsize=10)
        ax_abs.set_xlabel("nmol")
        ax_abs.set_ylabel("MST inner-loop n_eval")
        ax_abs.set_xticks(nmol_vals)
        ax_abs.legend(fontsize=9)
        ax_abs.grid(True, alpha=0.3, which="both")

    plt.tight_layout()
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"Saved: {out_path}")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    N_TARGET  = 100
    N_APM     = 3
    N_SEEDS   = 3
    NMOL_VALUES = list(range(1, 11))
    OUT_PATH  = Path(__file__).parent / "bench_nmol_scaling.png"

    print(f"=== Random normal (n={N_TARGET}, n_apm={N_APM}) ===")
    agg_rand = run_benchmark(NMOL_VALUES, N_TARGET, N_APM, N_SEEDS, random_structures, "rand")

    print(f"\n=== LJ argon-like (n={N_TARGET}, n_apm={N_APM}) ===")
    agg_lj = run_benchmark(NMOL_VALUES, N_TARGET, N_APM, N_SEEDS, lj_structures, "LJ")

    make_plot(agg_rand, agg_lj, OUT_PATH)
