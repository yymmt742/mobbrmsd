"""
nmol scaling benchmark: n=100 fixed, vary nmol 1..15.
Tracks prim k=n (all pivots) MST inner-loop node count only.
Saves intermediate CSV so a partial run can be plotted.
"""

import csv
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

def benchmark_one_so3(m, x):
    x64 = x.astype(np.float64)
    m.so3_prim_mst(x64, n_piv=x64.shape[0])
    return int(m.mst_n_eval_per_pair.sum())


def benchmark_one_van(m, x):
    x64 = x.astype(np.float64)
    m.min_span_tree(x64)
    return int(m.mst_n_eval_per_pair.sum())


def run_benchmark(nmol_values, n_target, n_apm, n_seeds, struct_gen, label, csv_path,
                  use_so3=True):
    """Run MST benchmark and save results to CSV.

    label suffix "_van" is appended automatically when use_so3=False.
    """
    csv_label = label if use_so3 else label + "_van"
    col = "prim_max" if use_so3 else "vanilla"

    # Resume: load already-done rows
    done = {}
    if csv_path.exists():
        with open(csv_path, newline="") as f:
            for row in csv.DictReader(f):
                if row["label"] == csv_label and col in row:
                    done[int(row["nmol"])] = float(row[col])

    write_header = not csv_path.exists() or csv_path.stat().st_size == 0
    fout = open(csv_path, "a", newline="")
    writer = csv.writer(fout)
    if write_header:
        writer.writerow(["label", "nmol", col, "wall_s"])

    agg_nmol, agg_vals = [], []
    for nmol, val in sorted(done.items()):
        agg_nmol.append(nmol)
        agg_vals.append(val)

    bench_fn = benchmark_one_so3 if use_so3 else benchmark_one_van

    for nmol in nmol_values:
        if nmol in done:
            continue

        mols = molecules(n_apm=n_apm, n_mol=nmol)
        m = mobbrmsd(mols=mols, use_so3=use_so3)

        vals = []
        t0 = time.time()
        for seed in range(n_seeds):
            x = struct_gen(n_target, nmol, n_apm, seed=seed * 100 + nmol)
            vals.append(bench_fn(m, x))
        elapsed = time.time() - t0

        mean_val = np.mean(vals)
        writer.writerow([csv_label, nmol, f"{mean_val:.0f}", f"{elapsed:.1f}"])
        fout.flush()

        agg_nmol.append(nmol)
        agg_vals.append(mean_val)

        tag = "prim_max(SO3)" if use_so3 else "vanilla"
        print(f"  {csv_label} nmol={nmol:2d}: {tag}={mean_val:.0f}  ({elapsed:.1f}s)")

    fout.close()
    order = np.argsort(agg_nmol)
    return np.array(agg_nmol)[order], np.array(agg_vals)[order]


# ---------------------------------------------------------------------------
# Plot: absolute log scale
# ---------------------------------------------------------------------------

def make_plot(rand_so3, lj_so3, rand_van, lj_van, out_path):
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    fig.suptitle(
        "SO3-MST Prim k=n vs Vanilla MST: inner-loop n_eval  (n=100, n_apm=3)",
        fontsize=12, fontweight="bold",
    )

    st_so3 = dict(color="#00bcd4", ls="-",  lw=2.5, marker="*", markersize=9,
                  label="Prim k=n / SO3 B&B (nmol=1..15)")
    st_van = dict(color="#e65100", ls="--", lw=2.0, marker="o", markersize=7,
                  label="Vanilla 2-pass MST (nmol=1..10)")

    for ax, (nmol_so3, prim_so3), van_data, title in zip(
        axes,
        [rand_so3, lj_so3],
        [rand_van,  lj_van],
        ["Random normal", "LJ argon-like"],
    ):
        ax.plot(nmol_so3, prim_so3, **st_so3)
        if van_data is not None:
            nmol_van, prim_van = van_data
            ax.plot(nmol_van, prim_van, **st_van)

        ax.set_yscale("log")
        ax.set_title(title, fontsize=11)
        ax.set_xlabel("nmol")
        ax.set_ylabel("MST inner-loop n_eval (log)")
        ax.set_xticks(sorted(set(nmol_so3.tolist())))
        ax.legend(fontsize=9)
        ax.grid(True, alpha=0.3, which="both")

        # annotate SO3 growth ratio
        for i in range(1, len(nmol_so3)):
            ratio = prim_so3[i] / prim_so3[i - 1]
            ax.annotate(
                f"×{ratio:.1f}",
                xy=(nmol_so3[i], prim_so3[i]),
                xytext=(4, 4), textcoords="offset points",
                fontsize=7, color="#005f6b",
            )

    plt.tight_layout()
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"Saved: {out_path}")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    N_TARGET    = 100
    N_APM       = 3
    N_SEEDS     = 3
    NMOL_VALUES = list(range(1, 16))
    BASE        = Path(__file__).parent
    CSV_PATH    = BASE / "bench_nmol_scaling.csv"
    OUT_PATH    = BASE / "bench_nmol_scaling.png"

    # Clear stale CSV (old schema had no_cutoff column)
    if CSV_PATH.exists():
        with open(CSV_PATH, newline="") as f:
            header = next(csv.reader(f), [])
        if "no_cutoff" in header:
            CSV_PATH.unlink()
            print("(removed old CSV with no_cutoff column)")

    NMOL_VAN = list(range(1, 11))

    print(f"=== Random normal / SO3 prim k=n (n={N_TARGET}, n_apm={N_APM}) ===")
    rand_so3 = run_benchmark(
        NMOL_VALUES, N_TARGET, N_APM, N_SEEDS, random_structures, "rand", CSV_PATH,
        use_so3=True,
    )

    print(f"\n=== LJ argon-like / SO3 prim k=n (n={N_TARGET}, n_apm={N_APM}) ===")
    lj_so3 = run_benchmark(
        NMOL_VALUES, N_TARGET, N_APM, N_SEEDS, lj_structures, "LJ", CSV_PATH,
        use_so3=True,
    )

    print(f"\n=== Random normal / Vanilla 2-pass (n={N_TARGET}, n_apm={N_APM}) ===")
    rand_van = run_benchmark(
        NMOL_VAN, N_TARGET, N_APM, N_SEEDS, random_structures, "rand", CSV_PATH,
        use_so3=False,
    )

    print(f"\n=== LJ argon-like / Vanilla 2-pass (n={N_TARGET}, n_apm={N_APM}) ===")
    lj_van = run_benchmark(
        NMOL_VAN, N_TARGET, N_APM, N_SEEDS, lj_structures, "LJ", CSV_PATH,
        use_so3=False,
    )

    make_plot(rand_so3, lj_so3, rand_van, lj_van, OUT_PATH)
