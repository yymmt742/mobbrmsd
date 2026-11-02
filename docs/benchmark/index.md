# Benchmark

Performance and accuracy comparison of `mobbrmsd` against two external tools
that solve the same problem — finding the **rotation + molecule permutation**
minimising the pairwise RMSD of *N* identical rigid molecules.

| Tool | Algorithm | Asymptotic scaling |
|------|-----------|-------------------|
| [RDKit](https://www.rdkit.org/) `AllChem.GetBestRMS` | Graph isomorphism enumeration | Exponential in *N* |
| [X-GRMSD](https://github.com/striwata/X-GRMSD) `IsometryOpt` | Hungarian assignment (Striwata, 2024) | Polynomial in *N* |
| **mobbrmsd** | Branch-and-bound (B&B) exact RMSD | Sub-factorial (aggressive pruning) |

---

## Test system

All benchmarks use the simplest non-trivial case: *N* identical point-mass
molecules (one atom each, no intramolecular symmetry) in random configurations.

| Parameter | Value |
|-----------|-------|
| `n_apm` | 1 (one atom per molecule) |
| `n_mol` | 2–8 (RDKit), 2–15 (X-GRMSD) |
| Coordinates | i.i.d. Normal(0, 1) in 3D |
| Samples | 200 pairs per *N* (RDKit and SO3), 20 pairs per *N* (X-GRMSD) |
| Timing metric | Median wall-clock time per pair (µs), IQR shown as error bars |

Choosing `n_apm = 1` maximises the combinatorial search space for a given *N*
(no intra-molecule constraints), making the scaling difference between
exponential and polynomial solvers as visible as possible.

---

## Overall timing

The chart below shows the standard mobbrmsd solver, its SO3 B&B mode, and both
comparison tools on the same axis.
The mobbrmsd line extends from *N* = 2 to *N* = 15 using the higher-precision
RDKit-run timings for *N* ≤ 8 and the GRMSD-run timings for *N* ≥ 9.

![Timing comparison (all)](img/timing.svg)

Key observations:

- **RDKit** (orange squares) grows steeply and is limited to *N* ≤ 8 before
  runtimes exceed tens of seconds per pair.
- **X-GRMSD** (green triangles) includes ~15 ms per-pair subprocess overhead,
  dominating at small *N* but growing only polynomially.
- **mobbrmsd** (orange circles) stays fast at small *N* but overtakes X-GRMSD
  around *N* = 14–15 as branch-and-bound's sub-factorial cost catches up with
  the polynomial solver.
- **SO3 B&B** (blue diamonds, depth 6) is measured separately; it is slower
  than the standard solver on this one-point-per-molecule workload.

### SO3 B&B timing (depth = 6)

| *N* | Standard mobbrmsd (µs) | SO3 B&B (ms) |
|----:|-----------------------:|-------------:|
|   2 |                    7.7 |          0.9 |
|   3 |                    8.7 |          2.6 |
|   4 |                   14.1 |          9.3 |
|   5 |                   33.5 |         31.7 |
|   6 |                   90.6 |        108.7 |
|   7 |                  291.4 |        538.4 |
|   8 |                  935.3 |      1,642.9 |

The SO3 series uses the same 200-pair count and molecule range as the RDKit
comparison. It measures `use_so3=True` with `d_so3=6`; standard mobbrmsd uses
the default solver.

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
    Process-spawn overhead is approximately **15 ms** and dominates for small *N*.
    The reported X-GRMSD times include this overhead throughout; the actual
    algorithmic cost is much lower at small *N* but the subplot here shows the
    overhead amortisation as *N* grows.

### Timing and scaling (N = 2 – 15)

| *N* | mobbrmsd (ms) | X-GRMSD (ms, incl. subprocess) | Ratio (GRMSD/mobb) |
|----:|--------------:|--------------------------------:|--------------------:|
|   2 |          0.07 |                            23.2 |                322× |
|   3 |          0.07 |                            25.4 |                347× |
|   4 |          0.08 |                            37.7 |                457× |
|   5 |          0.10 |                            51.0 |                489× |
|   6 |          0.15 |                            70.1 |                483× |
|   7 |          0.42 |                           225.8 |                536× |
|   8 |          1.08 |                           301.7 |                280× |
|   9 |          3.27 |                           454.8 |                139× |
|  10 |          9.88 |                           797.3 |                 81× |
|  11 |         38.49 |                         1,029.7 |                 27× |
|  12 |        147.64 |                         2,755.6 |                 19× |
|  13 |        542.48 |                         3,207.3 |                5.9× |
|  14 |      1,267.95 |                         4,576.0 |                3.6× |
|  15 |      8,454.37 |                         7,996.6 |                0.9× |

![Speedup over X-GRMSD](img/speedup_grmsd.svg)

### Scaling analysis

The two algorithms have fundamentally different asymptotic behaviour:

- **mobbrmsd (B&B)**: worst-case *O*(*N*!) but branch-and-bound prunes most of
  the tree.  The observed growth is roughly factorial for random inputs,
  approximately ×10 every two steps in *N* at large *N*.
- **X-GRMSD (Hungarian)**: *O*(*N*³) per assignment call, polynomial overall.
  The subprocess overhead constant (~15 ms) shifts the effective crossover
  to larger *N* than a native-Python comparison would show.

**Crossover** occurs around *N* = 14–15 for random i.i.d. Normal configurations.
For structured molecular systems (tighter clustering, early pruning by the B&B
lower bound), mobbrmsd retains its advantage to larger *N*.

### Accuracy

RMSD values agree within 4.96 × 10⁻⁶ Å across all test pairs
(differences attributable to floating-point accumulation order in the
Hungarian step vs the B&B RMSD kernel).

![Accuracy: mobbrmsd vs X-GRMSD](img/accuracy_grmsd.svg)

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
    --so3 --so3-d 6 --so3-n-mol-max 8 --so3-n-samples 200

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
```

---

## Environment

Results above were collected on:

| | |
|--|--|
| Platform | Windows 11 (x86-64) |
| Python | 3.14.7 |
| mobbrmsd | development branch |
| RDKit | 2026.09.1 |
| X-GRMSD | [striwata/X-GRMSD](https://github.com/striwata/X-GRMSD) `main` |
| Compiler (X-GRMSD) | TDM-GCC 10.3.0 (MinGW-w64) |
| Benchmark date | 2026-10-18 |
