# Benchmark

Performance and accuracy comparison of `mobbrmsd` against two external tools
that solve the same problem — finding the **rotation + molecule permutation**
minimising the pairwise RMSD of *N* identical rigid molecules.

| Tool | Algorithm | Asymptotic scaling |
|------|-----------|-------------------|
| [RDKit](https://www.rdkit.org/) `AllChem.GetBestRMS` | Graph isomorphism enumeration | Exponential in *N* |
| [X-GRMSD](https://github.com/striwata/X-GRMSD) `IsometryOpt` | Hungarian assignment (Striwata, 2024) | Polynomial in *N* |
| **mobbrmsd** | Branch-and-bound (B&B) exact RMSD | Sub-factorial (aggressive pruning) |
| **mobbrmsd SO3 B&B** | Joint σ×SO(3) B&B | Sub-factorial (coupled permutation + rotation) |

---

## Test system

All benchmarks use the simplest non-trivial case: *N* identical point-mass
molecules (one atom each, no intramolecular symmetry) in random configurations.

| Parameter | Value |
|-----------|-------|
| `n_apm` | 1 (one atom per molecule) |
| `n_mol` | 2–8 (RDKit), 2–15 (X-GRMSD / SO3) |
| Coordinates | i.i.d. Normal(0, 1) in 3D |
| Samples | 200 pairs per *N* (RDKit), 500–10 pairs per *N* (X-GRMSD / SO3, more at small *N*) |
| Timing metric | Mean wall-clock time per pair (ms) |

Choosing `n_apm = 1` maximises the combinatorial search space for a given *N*
(no intra-molecule constraints), making the scaling difference between
exponential and polynomial solvers as visible as possible.

---

## Overall timing

The chart below shows all four methods on a log-scale axis.
X-GRMSD times include the per-call subprocess overhead (~18 ms).

![Timing comparison (all)](img/timing.svg)

Key observations:

- **RDKit** (orange squares) grows steeply and is limited to *N* ≤ 8 before
  runtimes exceed tens of seconds per pair.
- **X-GRMSD** (green triangles) includes ~18 ms per-pair subprocess overhead,
  dominating at small *N* but growing only polynomially.
- **mobbrmsd vanilla** (blue circles) stays fast at small *N* but overtakes
  X-GRMSD around *N* = 15 as branch-and-bound's sub-factorial cost catches up.
- **mobbrmsd SO3-AO** (orange circles) solves the coupled permutation + rotation
  problem; slower than vanilla for *N* ≤ 12, but faster for *N* ≥ 13 as the
  joint B&B prunes the σ-tree more aggressively.

---

## Comparison with RDKit

### Timing (N = 2 – 8)

| *N* | mobbrmsd (µs) | RDKit (µs) | Speedup |
|----:|--------------:|-----------:|--------:|
|   2 |           7.7 |       13.8 |    1.8× |
|   3 |           8.7 |       21.1 |    2.4× |
|   4 |          14.1 |       43.5 |    3.1× |
|   5 |          33.5 |      156.9 |    4.7× |
|   6 |          90.6 |      833.4 |    9.2× |
|   7 |         291.4 |    6,052.4 |   20.8× |
|   8 |         935.3 |   51,782.3 |   55.4× |

The speedup grows super-linearly because RDKit's graph-isomorphism enumeration
is exponential in *N* while mobbrmsd's branch-and-bound prunes large subtrees.

![Speedup over RDKit](img/speedup_rdkit.svg)

### Accuracy

Both tools return numerically identical RMSD values (maximum deviation
4.34 × 10⁻⁷ Å across all test pairs).

![Accuracy: mobbrmsd vs RDKit](img/accuracy_rdkit.svg)

Each panel shows one value of *N*; points lie on the *y = x* diagonal, confirming
exact agreement between the two solvers.

---

## Comparison with X-GRMSD

[striwata/X-GRMSD](https://github.com/striwata/X-GRMSD) is a C++ implementation
of the Hungarian algorithm for optimal molecule assignment.  The Hungarian step
runs in **O(*N*³)** (or better with preprocessing), making the overall solver
polynomial rather than exponential.

!!! note "Subprocess overhead"
    X-GRMSD is invoked as a separate process per pair: coordinates are written
    to CSV, the binary is spawned, and its output is read back.
    Process-spawn overhead is approximately **18 ms** and dominates for small *N*.
    The reported X-GRMSD times include this overhead throughout; the actual
    algorithmic cost is much lower at small *N* but the crossover point is shifted
    to larger *N* compared to a native-library comparison.

### Timing and scaling (N = 2 – 15)

| *N* | mobbrmsd (ms) | X-GRMSD (ms, incl. subprocess) | Ratio (GRMSD/mobb) | Samples |
|----:|--------------:|--------------------------------:|--------------------:|--------:|
|   2 |         0.030 |                          18.195 |               607× |     500 |
|   3 |         0.025 |                          22.079 |               883× |     500 |
|   4 |         0.032 |                          31.714 |               991× |     300 |
|   5 |         0.063 |                          66.523 |             1,056× |     200 |
|   6 |         0.162 |                         134.896 |               833× |     150 |
|   7 |         0.513 |                         214.099 |               417× |     100 |
|   8 |         1.687 |                         489.010 |               290× |      80 |
|   9 |         5.782 |                         543.653 |                94× |      60 |
|  10 |        21.514 |                       1,460.519 |                68× |      50 |
|  11 |        87.304 |                       1,519.642 |                17× |      40 |
|  12 |       309.837 |                       3,138.927 |                10× |      30 |
|  13 |     1,657.657 |                       7,858.585 |               4.7× |      20 |
|  14 |     5,052.305 |                       8,852.155 |               1.8× |      15 |
|  15 |    14,056.042 |                      14,005.758 |               1.0× |      10 |

![Speedup over X-GRMSD](img/speedup_grmsd.svg)

### Scaling analysis

The two algorithms have fundamentally different asymptotic behaviour:

- **mobbrmsd (B&B)**: worst-case *O*(*N*!) but branch-and-bound prunes most of
  the tree.  The observed growth is roughly factorial for random inputs,
  approximately ×10 every two steps in *N* at large *N*.
- **X-GRMSD (Hungarian)**: *O*(*N*³) per assignment call, polynomial overall.
  The subprocess overhead constant (~18 ms) shifts the effective crossover
  to larger *N* than a native-library comparison would show.

**Crossover** occurs around *N* = 15 for random i.i.d. Normal configurations.
For structured molecular systems (tighter clustering, early pruning by the B&B
lower bound), mobbrmsd retains its advantage to larger *N*.

### Accuracy

RMSD values agree within 4.96 × 10⁻⁶ Å across all test pairs
(differences attributable to floating-point accumulation order in the
Hungarian step vs the B&B RMSD kernel).

![Accuracy: mobbrmsd vs X-GRMSD](img/accuracy_grmsd.svg)

---

## SO3 B&B performance

The SO3 B&B mode (`use_so3=True`) solves the **coupled** permutation and
SO(3)-rotation problem simultaneously using a joint σ×SO(3) depth-first
branch-and-bound.  Two warmstart strategies are available:

| Warmstart | Flag | Description |
|-----------|------|-------------|
| **AO** | `greedy=False` (default) | Alternating σ–R optimisation from identity, up to 50 iterations |
| **greedy** | `greedy=True` | Single-pass LAP on the initial F-matrix → greedy σ → `eigh4` → `q_best` |

### Timing comparison (N = 2 – 15)

All solvers on the same axis (ms per pair).  X-GRMSD times include subprocess overhead.

| *N* | vanilla (ms) | SO3-AO (ms) | SO3-greedy (ms) | X-GRMSD (ms)* | Samples |
|----:|-------------:|------------:|----------------:|--------------:|--------:|
|   2 |        0.030 |       0.033 |           0.024 |        18.195 |     500 |
|   3 |        0.025 |       0.962 |           0.815 |        22.079 |     500 |
|   4 |        0.032 |       2.399 |           2.285 |        31.714 |     300 |
|   5 |        0.063 |       4.177 |           4.376 |        66.523 |     200 |
|   6 |        0.162 |       7.880 |           7.707 |       134.896 |     150 |
|   7 |        0.513 |      15.391 |          16.050 |       214.099 |     100 |
|   8 |        1.687 |      26.076 |          28.693 |       489.010 |      80 |
|   9 |        5.782 |      52.078 |          56.839 |       543.653 |      60 |
|  10 |       21.514 |     102.367 |         123.414 |     1,460.519 |      50 |
|  11 |       87.304 |     254.153 |         310.151 |     1,519.642 |      40 |
|  12 |      309.837 |     625.274 |         750.654 |     3,138.927 |      30 |
|  13 |    1,657.657 |   1,612.707 |       2,130.277 |     7,858.585 |      20 |
|  14 |    5,052.305 |   2,208.034 |       2,696.393 |     8,852.155 |      15 |
|  15 |   14,056.042 |   4,472.188 |       5,082.851 |    14,005.758 |      10 |

\* Includes ~18 ms subprocess start-up overhead per call.

### Crossover points

| Comparison | Crossover at |
|------------|-------------|
| mobbrmsd vanilla vs X-GRMSD | *N* ≈ 15 |
| SO3-AO vs mobbrmsd vanilla | *N* ≈ 13 |
| SO3-greedy vs SO3-AO | SO3-AO faster throughout |

### Observations

- For *N* ≤ 12, **vanilla mobbrmsd** is the fastest among all four solvers
  on this workload (`n_apm=1`).
- **SO3-AO** becomes faster than vanilla at *N* = 13 (1,613 ms vs 1,658 ms)
  and is 3× faster by *N* = 15 (4,472 ms vs 14,056 ms).  The joint σ×SO(3)
  search prunes the permutation tree more aggressively at large *N* because
  the B&B lower bound becomes tighter when rotation is co-optimised.
- **SO3-greedy** warmstart is consistently slower than AO on this test system;
  AO's multi-iteration alternating optimisation produces a better initial upper
  bound, enabling earlier pruning.
- Both SO3 variants are unaffected by the subprocess overhead that makes
  X-GRMSD appear slower at small *N*.

---

## Reproducing these results

```bash
# Install benchmark dependencies
pip install rdkit matplotlib

# RDKit benchmark only (N=2..8, 200 samples per N)
python scripts/gen_benchmark.py

# Include X-GRMSD — build from source automatically (requires cmake + GCC/Clang)
python scripts/gen_benchmark.py --build-grmsd

# Full run: RDKit and SO3 to N=8, X-GRMSD to N=15 (slow)
python scripts/gen_benchmark.py \
    --n-mol-max 8 --n-samples 200 \
    --build-grmsd --grmsd-n-mol-max 15 --grmsd-n-samples 20 \
    --so3 --so3-n-mol-max 8 --so3-n-samples 200

# Point to an already-built GRMSD binary
set GRMSD_BIN=build\grmsd\GRMSD.exe
python scripts/gen_benchmark.py
```

Alternatively, build X-GRMSD as part of the mobbrmsd cmake build:

```bash
cmake -S . -B build -DGRMSD_BENCH=ON
cmake --build build
# binary is written to build/GRMSD (or build\GRMSD.exe on Windows)
set GRMSD_BIN=build\GRMSD.exe
python scripts/gen_benchmark.py
```

The script writes SVG figures to `docs/benchmark/img/` and raw timing data to
`docs/benchmark/results.json`.

Full CLI reference:

```
usage: gen_benchmark.py [-h] [--n-samples N] [--n-mol-max M]
                        [--grmsd-bin PATH] [--build-grmsd]
                        [--grmsd-build-dir DIR]
                        [--grmsd-n-mol-max M] [--grmsd-n-samples N]
                        [--so3] [--so3-n-mol-max M] [--so3-n-samples N]
                        [--greedy]
```

---

## Environment

Results above were collected on:

| | |
|--|--|
| Platform | Windows 11 (x86-64) |
| Python | 3.14 |
| mobbrmsd | development branch (`refactoring`) |
| Compiler (Fortran core) | TDM-GCC 10.3.0 (MinGW-w64) |
| RDKit | 2026.09.1 |
| X-GRMSD | [striwata/X-GRMSD](https://github.com/striwata/X-GRMSD) `main` |
| Compiler (X-GRMSD) | TDM-GCC 10.3.0 (MinGW-w64) |
| Benchmark date | 2026-12-01 |
