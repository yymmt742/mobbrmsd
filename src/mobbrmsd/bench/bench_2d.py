"""
2D SO2 B&B benchmark
======================
Compares four solvers on 2-D coordinate data:

  so2        : mobbrmsd(d=2, use_so3=True)   - 2D SO2 B&B (this work)
  van2d      : mobbrmsd(d=2, use_so3=False)  - 2D vanilla brute-force
  so3_xy     : mobbrmsd(d=3, use_so3=True)   - 3D SO3 B&B on xy-plane (z=0)
               proxy for GRMSD / other 3D tools applied to 2D data
  van3d_xy   : mobbrmsd(d=3, use_so3=False)  - 3D vanilla on xy-plane

Metrics
-------
Part 1 - single-pair timing (us/pair) vs n_mol  (n_apm=3, n_rep=50)
Part 2 - MST n_eval fraction vs baseline  (n=50 structures, n_mol=1..8)
Part 3 - MST wall time (s) vs n_mol        (same conditions)
"""

import time
import warnings
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

from mobbrmsd.dataclass import molecules
from mobbrmsd.mobbrmsd import mobbrmsd

warnings.filterwarnings("ignore")


# ---------------------------------------------------------------------------
# Data generators
# ---------------------------------------------------------------------------

def rand2d(n_target, n_mol, n_apm, seed):
    rng = np.random.default_rng(seed)
    return rng.standard_normal((n_target, n_mol * n_apm, 2))


def to_xy_plane(x2d):
    """Embed 2D coordinates into xy-plane in 3D (append z=0)."""
    n, na, _ = x2d.shape
    out = np.zeros((n, na, 3), dtype=x2d.dtype)
    out[:, :, :2] = x2d
    return out


def lj2d(n_target, n_mol, n_apm, seed, T_std=0.15):
    """2D LJ-like: atoms on triangular lattice + noise."""
    rng = np.random.default_rng(seed)
    n_atoms = n_mol * n_apm
    # triangular lattice
    pts = []
    row, col = 0, 0
    while len(pts) < n_atoms:
        x_ = col + 0.5 * (row % 2)
        y_ = row * (3 ** 0.5 / 2)
        pts.append([x_, y_])
        col += 1
        if col >= int(np.ceil(np.sqrt(n_atoms))):
            col = 0; row += 1
    base = np.array(pts[:n_atoms], dtype=float)
    base -= base.mean(axis=0)
    return base[np.newaxis] + rng.normal(0.0, T_std, (n_target, n_atoms, 2))


# ---------------------------------------------------------------------------
# Part 1: single-pair timing vs n_mol
# ---------------------------------------------------------------------------

def bench_pair_timing(nmol_values, n_apm, n_rep, gen_fn, seed0=0):
    results = {}
    for nmol in nmol_values:
        print(f"  pair timing nmol={nmol} ...", flush=True)
        mols = molecules(n_apm=n_apm, n_mol=nmol)
        m_so2  = mobbrmsd(mols=mols, d=2, use_so3=True)
        m_van2 = mobbrmsd(mols=mols, d=2, use_so3=False)
        m_so3  = mobbrmsd(mols=mols, d=3, use_so3=True)
        m_van3 = mobbrmsd(mols=mols, d=3, use_so3=False)

        rng = np.random.default_rng(seed0 + nmol * 97)
        xs2d = rng.standard_normal((n_rep, nmol * n_apm, 2))
        ys2d = rng.standard_normal((n_rep, nmol * n_apm, 2))
        xs3d = to_xy_plane(xs2d)
        ys3d = to_xy_plane(ys2d)

        def _time(fn, xs, ys):
            fn(xs[0], ys[0])               # warm-up
            t0 = time.perf_counter()
            for x, y in zip(xs, ys):
                fn(x, y)
            return (time.perf_counter() - t0) / n_rep * 1e6  # us/pair

        results[nmol] = {
            "so2":    _time(m_so2.rmsd,  xs2d, ys2d),
            "van2d":  _time(m_van2.rmsd, xs2d, ys2d),
            "so3_xy": _time(m_so3.rmsd,  xs3d, ys3d),
            "van3d":  _time(m_van3.rmsd, xs3d, ys3d),
        }
        for k, v in results[nmol].items():
            print(f"    {k:10s}: {v:9.2f} us/pair")
    return results


# ---------------------------------------------------------------------------
# Part 2+3: MST n_eval and wall time vs n_mol
# ---------------------------------------------------------------------------

def bench_mst(nmol_values, n_apm, n_target, n_seeds, gen_fn, seed0=0):
    results = {}
    for nmol in nmol_values:
        print(f"  MST nmol={nmol} n_target={n_target} ...", flush=True)
        mols = molecules(n_apm=n_apm, n_mol=nmol)
        m_so2  = mobbrmsd(mols=mols, d=2, use_so3=True)
        m_van2 = mobbrmsd(mols=mols, d=2, use_so3=False)
        m_so3  = mobbrmsd(mols=mols, d=3, use_so3=True)
        m_van3 = mobbrmsd(mols=mols, d=3, use_so3=False)

        ev_so2, ev_van2, ev_so3, ev_van3 = [], [], [], []
        t_so2, t_van2, t_so3, t_van3     = [], [], [], []

        for seed in range(n_seeds):
            x2d = gen_fn(n_target, nmol, n_apm, seed * 100 + nmol)
            x3d = to_xy_plane(x2d)

            t0 = time.perf_counter(); m_so2.min_span_tree(x2d, n_piv=n_target)
            t_so2.append(time.perf_counter() - t0)
            ev_so2.append(int(m_so2.mst_n_eval_per_pair.sum()))

            t0 = time.perf_counter(); m_van2.min_span_tree(x2d)
            t_van2.append(time.perf_counter() - t0)
            ev_van2.append(int(m_van2.mst_n_eval_per_pair.sum()))

            t0 = time.perf_counter(); m_so3.min_span_tree(x3d, n_piv=n_target)
            t_so3.append(time.perf_counter() - t0)
            ev_so3.append(int(m_so3.mst_n_eval_per_pair.sum()))

            t0 = time.perf_counter(); m_van3.min_span_tree(x3d)
            t_van3.append(time.perf_counter() - t0)
            ev_van3.append(int(m_van3.mst_n_eval_per_pair.sum()))

        results[nmol] = {
            "ev_so2":   np.mean(ev_so2),  "t_so2":  np.mean(t_so2),
            "ev_van2":  np.mean(ev_van2), "t_van2": np.mean(t_van2),
            "ev_so3":   np.mean(ev_so3),  "t_so3":  np.mean(t_so3),
            "ev_van3":  np.mean(ev_van3), "t_van3": np.mean(t_van3),
        }
        r = results[nmol]
        print(f"    n_eval so2={r['ev_so2']:.0f}  van2d={r['ev_van2']:.0f}"
              f"  so3_xy={r['ev_so3']:.0f}  van3d_xy={r['ev_van3']:.0f}")
        print(f"    wall   so2={r['t_so2']*1e3:.1f}ms  van2d={r['t_van2']*1e3:.1f}ms"
              f"  so3_xy={r['t_so3']*1e3:.1f}ms  van3d_xy={r['t_van3']*1e3:.1f}ms")
    return results


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

STYLES = {
    "so2":    dict(color="#0097a7", ls="-",  lw=2.5, marker="*", ms=10, label="2D SO2 B&B (this work)"),
    "van2d":  dict(color="#43a047", ls="--", lw=1.8, marker="s", ms=7,  label="2D vanilla"),
    "so3_xy": dict(color="#e65100", ls="-",  lw=2.0, marker="o", ms=8,  label="3D SO3 B&B on xy-plane (GRMSD proxy)"),
    "van3d":  dict(color="#8d6e63", ls="--", lw=1.5, marker="^", ms=7,  label="3D vanilla on xy-plane"),
}


def make_figure(pair_res, mst_res, out_path, n_target):
    nmols_p = sorted(pair_res)
    nmols_m = sorted(mst_res)

    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    fig.suptitle(
        f"2D SO2 B&B Benchmark  (n_apm=3, MST: n={n_target} structures)",
        fontsize=12, fontweight="bold",
    )

    # --- (a) Pair timing ---
    ax = axes[0]
    for key in ("so2", "van2d", "so3_xy", "van3d"):
        ys = [pair_res[m][key] for m in nmols_p]
        ax.plot(nmols_p, ys, **STYLES[key])
    ax.set_yscale("log")
    ax.set_xlabel("n_mol"); ax.set_ylabel("us / pair  (log)")
    ax.set_title("(a) Single-pair RMSD timing")
    ax.set_xticks(nmols_p); ax.legend(fontsize=8); ax.grid(True, alpha=0.3, which="both")

    # --- (b) MST n_eval ---
    ax = axes[1]
    for key, ev_key in [("so2", "ev_so2"), ("van2d", "ev_van2"),
                         ("so3_xy", "ev_so3"), ("van3d", "ev_van3")]:
        ys = [mst_res[m][ev_key] for m in nmols_m]
        ax.plot(nmols_m, ys, **STYLES[key])
    ax.set_yscale("log")
    ax.set_xlabel("n_mol"); ax.set_ylabel("MST total n_eval  (log)")
    ax.set_title(f"(b) MST inner-loop evaluations  (n={n_target})")
    ax.set_xticks(nmols_m); ax.legend(fontsize=8); ax.grid(True, alpha=0.3, which="both")

    # --- (c) MST wall time ---
    ax = axes[2]
    for key, t_key in [("so2", "t_so2"), ("van2d", "t_van2"),
                        ("so3_xy", "t_so3"), ("van3d", "t_van3")]:
        ys = [mst_res[m][t_key] * 1e3 for m in nmols_m]  # ms
        ax.plot(nmols_m, ys, **STYLES[key])
    ax.set_yscale("log")
    ax.set_xlabel("n_mol"); ax.set_ylabel("MST wall time (ms, log)")
    ax.set_title(f"(c) MST wall time  (n={n_target})")
    ax.set_xticks(nmols_m); ax.legend(fontsize=8); ax.grid(True, alpha=0.3, which="both")

    plt.tight_layout()
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"\nSaved: {out_path}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    N_APM       = 3
    N_REP_PAIR  = 30     # repetitions for pair timing
    N_TARGET    = 30     # structures for MST
    N_SEEDS     = 2      # seeds averaged for MST
    # 3D SO3 B&B is exponential: limit 3D comparison to n_mol<=5
    NMOL_PAIR   = list(range(1, 8))
    NMOL_MST    = list(range(1, 8))
    BASE        = Path(__file__).parent
    OUT_PATH    = BASE / "bench_2d.png"

    print("=" * 60)
    print("Part 1: single-pair timing")
    print("=" * 60)
    pair_res = bench_pair_timing(NMOL_PAIR, N_APM, N_REP_PAIR, rand2d)

    print("\n" + "=" * 60)
    print("Part 2+3: MST  (random 2D)")
    print("=" * 60)
    mst_res = bench_mst(NMOL_MST, N_APM, N_TARGET, N_SEEDS, rand2d)

    print("\n" + "=" * 60)
    print("Summary table")
    print("=" * 60)
    print(f"{'nmol':>5}  {'so2(us)':>10}  {'van2d(us)':>10}  {'so3_xy(us)':>12}  {'van3d(us)':>11}")
    for m in NMOL_PAIR:
        r = pair_res[m]
        print(f"{m:>5}  {r['so2']:>10.2f}  {r['van2d']:>10.2f}  {r['so3_xy']:>12.2f}  {r['van3d']:>11.2f}")

    make_figure(pair_res, mst_res, OUT_PATH, N_TARGET)
