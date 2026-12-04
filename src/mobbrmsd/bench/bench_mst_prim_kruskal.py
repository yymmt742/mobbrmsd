"""
Asymptotic benchmark: Prim B&B MST vs Kruskal B&B MST vs 2-pass SO3 MST.

Two structure distributions:
  - Random: i.i.d. standard normal coordinates
  - LJ argon-like: atoms placed on an SC lattice (LJ equilibrium spacing) + thermal noise

Metric: total B&B node-evaluation count (sum over all pairs) and wall-clock time.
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

def random_structures(n_target: int, n_mol: int, n_apm: int, seed: int) -> np.ndarray:
    """Standard-normal random structures, shape (n_target, n_mol*n_apm, 3)."""
    rng = np.random.default_rng(seed)
    return rng.standard_normal((n_target, n_mol * n_apm, 3))


def lj_structures(
    n_target: int, n_mol: int, n_apm: int, seed: int, sigma: float = 1.0, T_std: float = 0.15
) -> np.ndarray:
    """
    LJ argon-like structures.

    Base: simple-cubic lattice with spacing 2^(1/6)*sigma (LJ equilibrium distance).
    Each structure is base + Gaussian noise with std = T_std * sigma, simulating
    thermal motion at a moderate temperature (T_std ~ 0.15 is "room temperature"
    for LJ argon in reduced units).
    """
    rng = np.random.default_rng(seed)
    n_atoms = n_mol * n_apm
    # Simple cubic lattice
    side = int(np.ceil(n_atoms ** (1 / 3))) + 1
    grid = np.array(
        [[i, j, k] for i in range(side) for j in range(side) for k in range(side)],
        dtype=float,
    )
    # Select atoms closest to the center
    center = grid.mean(axis=0)
    idx = np.argsort(np.linalg.norm(grid - center, axis=1))[:n_atoms]
    base = (grid[idx] - grid[idx].mean(axis=0)) * 2 ** (1 / 6) * sigma
    structs = base[np.newaxis] + rng.normal(0.0, T_std * sigma, (n_target, n_atoms, 3))
    return structs


# ---------------------------------------------------------------------------
# Single benchmark run
# ---------------------------------------------------------------------------

def benchmark_one(m: mobbrmsd, x: np.ndarray) -> dict:
    """Run all three MST algorithms on x; return timing and n_eval stats."""
    results = {}
    for name, method in [
        ("2pass", m.min_span_tree),
        ("kruskal", m.so3_kruskal_mst),
        ("prim", m.so3_prim_mst),
    ]:
        t0 = time.perf_counter()
        g = method(x)
        t1 = time.perf_counter()
        mst_weight = sum(w for _, _, w in g.edges(data="weight"))
        n_eval = m.mst_n_eval_per_pair.sum()
        results[name] = {"time": t1 - t0, "n_eval": int(n_eval), "weight": mst_weight}
    return results


# ---------------------------------------------------------------------------
# Main benchmark
# ---------------------------------------------------------------------------

def run_benchmark(
    n_values: list,
    n_mol: int,
    n_apm: int,
    n_seeds: int,
    struct_gen,
    struct_label: str,
) -> dict:
    """
    For each n in n_values, run benchmark over n_seeds seeds, return mean stats.
    """
    mols = molecules(n_apm=n_apm, n_mol=n_mol)
    m = mobbrmsd(mols=mols, use_so3=True)

    agg = {
        "n": n_values,
        "2pass_time": [], "kruskal_time": [], "prim_time": [],
        "2pass_neval": [], "kruskal_neval": [], "prim_neval": [],
    }

    for n in n_values:
        times = {"2pass": [], "kruskal": [], "prim": []}
        nevals = {"2pass": [], "kruskal": [], "prim": []}
        for seed in range(n_seeds):
            x = struct_gen(n, n_mol, n_apm, seed=seed * 100 + n).astype(np.float64)
            r = benchmark_one(m, x)
            for name in ("2pass", "kruskal", "prim"):
                times[name].append(r[name]["time"])
                nevals[name].append(r[name]["n_eval"])
        for name in ("2pass", "kruskal", "prim"):
            agg[f"{name}_time"].append(np.mean(times[name]))
            agg[f"{name}_neval"].append(np.mean(nevals[name]))
        print(
            f"  {struct_label} n={n:3d}: "
            f"2pass={agg['2pass_neval'][-1]:.0f}  "
            f"kruskal={agg['kruskal_neval'][-1]:.0f}  "
            f"prim={agg['prim_neval'][-1]:.0f}  "
            f"[eval, mean over {n_seeds} seeds]"
        )

    return agg


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

def make_plot(agg_rand: dict, agg_lj: dict, out_path: Path) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(10, 8))
    fig.suptitle(
        "Prim B&B vs Kruskal B&B MST — asymptotic behaviour",
        fontsize=13, fontweight="bold"
    )

    styles = {
        "2pass":   dict(color="#2166ac", ls="-",  marker="o", label="2-pass SO3"),
        "kruskal": dict(color="#d6604d", ls="--", marker="s", label="Kruskal B&B"),
        "prim":    dict(color="#4dac26", ls=":",  marker="^", label="Prim B&B"),
    }

    titles = ["Random normal", "LJ argon-like"]
    datasets = [agg_rand, agg_lj]
    ns = np.array(agg_rand["n"])
    n2 = ns * (ns - 1) // 2  # n_tri

    for col, (agg, title) in enumerate(zip(datasets, titles)):
        # --- n_eval plot (top row) ---
        ax = axes[0, col]
        for name, st in styles.items():
            vals = np.array(agg[f"{name}_neval"])
            ax.plot(ns, vals, **st, linewidth=1.5, markersize=5)
        ax.set_title(f"{title}\nTotal B&B node evaluations", fontsize=11)
        ax.set_xlabel("n (number of structures)")
        ax.set_ylabel("Σ n_eval (mean over seeds)")
        ax.set_yscale("log")
        ax.legend(fontsize=9)
        ax.grid(True, alpha=0.3)

        # --- time plot (bottom row) ---
        ax = axes[1, col]
        for name, st in styles.items():
            vals = np.array(agg[f"{name}_time"])
            ax.plot(ns, vals, **st, linewidth=1.5, markersize=5)
        ax.set_title(f"{title}\nWall-clock time", fontsize=11)
        ax.set_xlabel("n (number of structures)")
        ax.set_ylabel("Time (s, mean over seeds)")
        ax.set_yscale("log")
        ax.legend(fontsize=9)
        ax.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"Saved: {out_path}")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    N_VALUES = [4, 6, 8, 10, 12, 15, 20, 25]
    N_MOL = 4
    N_APM = 3
    N_SEEDS = 5
    OUT_PATH = Path(__file__).parent / "bench_mst_prim_kruskal.png"

    print("=== Random normal structures ===")
    agg_rand = run_benchmark(N_VALUES, N_MOL, N_APM, N_SEEDS, random_structures, "rand")

    print("\n=== LJ argon-like structures ===")
    agg_lj = run_benchmark(N_VALUES, N_MOL, N_APM, N_SEEDS, lj_structures, "LJ")

    make_plot(agg_rand, agg_lj, OUT_PATH)
