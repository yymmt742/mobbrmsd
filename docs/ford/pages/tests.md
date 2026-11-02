---
title: Test Suite
---

# Test Suite

All tests are run with CTest (81 tests total on branch `bb_rmsd`).
Build with `-DCMAKE_BUILD_TYPE=Debug` to enable the test targets.

---

## Unit-test framework (Tests 1–10)

Tests for `mod_unittest` — the TAP-compatible test helper used throughout the suite.

| # | Test name | What is checked |
|---|-----------|-----------------|
|  1 | `assert`       | Basic assertion utility |
|  2 | `bool`         | Boolean pass/fail reporting |
|  3 | `equal`        | Exact equality check |
|  4 | `almost_equal` | Floating-point near-equality |
|  5 | `compare`      | Ordered comparison |
|  6 | `allclose`     | Array-wide near-equality |
|  7 | `is_zero`      | Zero-value check |
|  8 | `is_eye`       | Identity-matrix check |
|  9 | `is_symmetric` | Matrix symmetry check |
| 10 | `tap14_yaml`   | TAP 14 YAML diagnostic output |

---

## LAPACK wrapper (Tests 11–12)

Tests for `mod_mobbrmsd_lapack` — thin LAPACK wrappers used by the rotation kernel.

| # | Test name | What is checked |
|---|-----------|-----------------|
| 11 | `test_mobbrmsd_lapack_sp` | `SGESVD`, `SGETRF` correctness (single precision) |
| 12 | `test_mobbrmsd_lapack_dp` | `DGESVD`, `DGETRF` correctness (double precision) |

---

## Dimension-independent scalar routines (Tests 13–20)

These tests do not depend on the spatial dimension `D`.

| # | Test name | What is checked |
|---|-----------|-----------------|
| 13 | `test_quartic_sp`            | Quartic-equation solver (sp) |
| 14 | `test_group_permutation_sp`  | Symmetric-group permutation utilities (sp) |
| 15 | `test_Hungarian_sp`          | Hungarian (assignment) algorithm (sp) |
| 16 | `test_tree_sp`               | B&B search-tree node operations (sp) |
| 17 | `test_quartic_dp`            | Quartic-equation solver (dp) |
| 18 | `test_group_permutation_dp`  | Symmetric-group permutation utilities (dp) |
| 19 | `test_Hungarian_dp`          | Hungarian algorithm (dp) |
| 20 | `test_tree_dp`               | B&B search-tree node operations (dp) |

---

## Dimension-specific tests (Tests 21–80)

Each module is tested at three fixed spatial dimensions (2D, 3D, xD = runtime D)
and at both precisions.  Suffix codes: `2d`/`3d`/`xd` = dimension; `sp`/`dp` = precision.

### 2D · single precision (Tests 21–30)

| # | Test name | Module under test |
|---|-----------|-------------------|
| 21 | `test_covdot_2dsp`       | `mod_dimspec_functions` — covariance dot product |
| 22 | `test_gemm_2dsp`         | `mod_dimspec_functions` — matrix-multiply helper |
| 23 | `test_bb_list_so3_2dsp`  | `mod_bb_list_so3` — SO3 B&B (2D stub: no-op) |
| 24 | `test_testutil_2dsp`     | `mod_testutil` — test utility routines |
| 25 | `test_rotation_2dsp`     | `mod_rotation` — optimal rotation (SVD path) |
| 26 | `test_c_matrix_2dsp`     | `mod_c_matrix` — covariance matrix builder |
| 27 | `test_f_matrix_2dsp`     | `mod_f_matrix` — F-bound matrix |
| 28 | `test_bb_block_2dsp`     | `mod_bb_block` — single B&B block |
| 29 | `test_bb_list_2dsp`      | `mod_bb_list` — multi-block B&B driver |
| 30 | `test_mobbrmsd_2dsp`     | `mod_mobbrmsd` — full mobbrmsd interface |

### 2D · double precision (Tests 31–40)

| # | Test name | Module under test |
|---|-----------|-------------------|
| 31 | `test_covdot_2ddp`       | `mod_dimspec_functions` |
| 32 | `test_gemm_2ddp`         | `mod_dimspec_functions` |
| 33 | `test_bb_list_so3_2ddp`  | `mod_bb_list_so3` |
| 34 | `test_testutil_2ddp`     | `mod_testutil` |
| 35 | `test_rotation_2ddp`     | `mod_rotation` |
| 36 | `test_c_matrix_2ddp`     | `mod_c_matrix` |
| 37 | `test_f_matrix_2ddp`     | `mod_f_matrix` |
| 38 | `test_bb_block_2ddp`     | `mod_bb_block` |
| 39 | `test_bb_list_2ddp`      | `mod_bb_list` |
| 40 | `test_mobbrmsd_2ddp`     | `mod_mobbrmsd` |

### 3D · single precision (Tests 41–50)

| # | Test name | Module under test |
|---|-----------|-------------------|
| 41 | `test_covdot_3dsp`       | `mod_dimspec_functions` |
| 42 | `test_gemm_3dsp`         | `mod_dimspec_functions` |
| 43 | `test_bb_list_so3_3dsp`  | `mod_bb_list_so3` — full SO3 quaternion DFS (sp) |
| 44 | `test_testutil_3dsp`     | `mod_testutil` |
| 45 | `test_rotation_3dsp`     | `mod_rotation` — includes SO3 routines: `build_K`, `eigh4`, `constrained_upper` |
| 46 | `test_c_matrix_3dsp`     | `mod_c_matrix` |
| 47 | `test_f_matrix_3dsp`     | `mod_f_matrix` |
| 48 | `test_bb_block_3dsp`     | `mod_bb_block` |
| 49 | `test_bb_list_3dsp`      | `mod_bb_list` |
| 50 | `test_mobbrmsd_3dsp`     | `mod_mobbrmsd` |

### 3D · double precision (Tests 51–60)

| # | Test name | Module under test |
|---|-----------|-------------------|
| 51 | `test_covdot_3ddp`       | `mod_dimspec_functions` |
| 52 | `test_gemm_3ddp`         | `mod_dimspec_functions` |
| 53 | `test_bb_list_so3_3ddp`  | `mod_bb_list_so3` — full SO3 quaternion DFS (dp) |
| 54 | `test_testutil_3ddp`     | `mod_testutil` |
| 55 | `test_rotation_3ddp`     | `mod_rotation` — includes SO3 routines |
| 56 | `test_c_matrix_3ddp`     | `mod_c_matrix` |
| 57 | `test_f_matrix_3ddp`     | `mod_f_matrix` |
| 58 | `test_bb_block_3ddp`     | `mod_bb_block` |
| 59 | `test_bb_list_3ddp`      | `mod_bb_list` |
| 60 | `test_mobbrmsd_3ddp`     | `mod_mobbrmsd` |

### xD · single precision (Tests 61–70)

xD tests use a runtime-configurable dimension D (currently exercised as D=4).

| # | Test name | Module under test |
|---|-----------|-------------------|
| 61 | `test_covdot_xdsp`       | `mod_dimspec_functions` |
| 62 | `test_gemm_xdsp`         | `mod_dimspec_functions` |
| 63 | `test_bb_list_so3_xdsp`  | `mod_bb_list_so3` — SO3 B&B (xD stub: no-op) |
| 64 | `test_testutil_xdsp`     | `mod_testutil` |
| 65 | `test_rotation_xdsp`     | `mod_rotation` |
| 66 | `test_c_matrix_xdsp`     | `mod_c_matrix` |
| 67 | `test_f_matrix_xdsp`     | `mod_f_matrix` |
| 68 | `test_bb_block_xdsp`     | `mod_bb_block` |
| 69 | `test_bb_list_xdsp`      | `mod_bb_list` |
| 70 | `test_mobbrmsd_xdsp`     | `mod_mobbrmsd` |

### xD · double precision (Tests 71–80)

| # | Test name | Module under test |
|---|-----------|-------------------|
| 71 | `test_covdot_xddp`       | `mod_dimspec_functions` |
| 72 | `test_gemm_xddp`         | `mod_dimspec_functions` |
| 73 | `test_bb_list_so3_xddp`  | `mod_bb_list_so3` |
| 74 | `test_testutil_xddp`     | `mod_testutil` |
| 75 | `test_rotation_xddp`     | `mod_rotation` |
| 76 | `test_c_matrix_xddp`     | `mod_c_matrix` |
| 77 | `test_f_matrix_xddp`     | `mod_f_matrix` |
| 78 | `test_bb_block_xddp`     | `mod_bb_block` |
| 79 | `test_bb_list_xddp`      | `mod_bb_list` |
| 80 | `test_mobbrmsd_xddp`     | `mod_mobbrmsd` |

---

## Integration test (Test 81)

| # | Test name | What is checked |
|---|-----------|-----------------|
| 81 | `test_driver` | End-to-end Python–Fortran driver (`mobbrmsd_3ddp` module via `test_driver.f90`) |

---

## SO3 B&B sub-test details (`test_bb_list_so3_3d*`)

`test_bb_list_so3_3dsp` and `test_bb_list_so3_3ddp` verify the full SO3 quaternion
Branch-and-Bound implemented in `mod_bb_list_so3` and the SO3-extended `mod_rotation`.
Source: `src/mobbrmsd_fortran/test/test_bb_list_so3.f90`.

| Sub | Subroutine | What is checked |
|-----|------------|-----------------|
|  1 | `test_so3_vs_vanilla`   | SO3 B&B RMSD = vanilla B&B RMSD for random single-mol pairs (tol ≤ 1e-6) |
|  2 | `test_so3_multi_mol`    | Multi-molecule SO3 RMSD matches vanilla for nmol=2,3,4 |
|  3 | `test_so3_sym`          | SO3 handles intra-molecular symmetry correctly |

The 2D and xD variants (`test_bb_list_so3_2d*`, `test_bb_list_so3_xd*`) use stub
implementations that immediately return without performing any B&B search.

## `mod_rotation` SO3 routines tested via `test_rotation_3d*`

Since `mobbrmsd_so3_fortran/` was merged into `mobbrmsd_fortran/mobbrmsd_3d/`
(branch `bb_rmsd`), the SO3 constrained-rotation routines are now part of
`mod_rotation` for the 3D dimension.  `test_rotation_3dsp` and `test_rotation_3ddp`
cover both the unconstrained SVD path and the SO3 routines:

| Subroutine | What is checked |
|------------|-----------------|
| `build_K`           | Exact element values for an analytic cross-covariance C |
| `eigh4`             | Identity, diagonal, block, random symmetric, and degenerate cases |
| `eigh3`             | Correctness on 3×3 symmetric inputs |
| `constrained_upper` | n_cs=0 returns λ_max; n_cs=2 analytic face optimum; always ≥ sampled feasible q |
| `subregion_upper`   | Consistent with manual build_K + eigh4 + constrained_upper pipeline |
| `secular_roots`     | 3 roots in correct intervals, \|f(root)\|≈0 |
| `feasible`          | Correct accept/reject for constraint half-spaces |
