---
title: Test Suite
---

# Test Suite

All tests are run with CTest (77 tests total as of 2026-10-15).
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

## Dimension-specific tests (Tests 21–74)

Each module is tested at three fixed spatial dimensions (2D, 3D, xD = runtime D)
and at both precisions.  Suffix codes: `2d`/`3d`/`xd` = dimension; `sp`/`dp` = precision.

### 2D · single precision (Tests 21–29)

| # | Test name | Module under test |
|---|-----------|-------------------|
| 21 | `test_covdot_2dsp`    | `mod_covdot` — covariance dot product |
| 22 | `test_gemm_2dsp`      | `mod_dimspec_functions` — matrix-multiply helper |
| 23 | `test_testutil_2dsp`  | `mod_testutil` — test utility routines |
| 24 | `test_rotation_2dsp`  | `mod_rotation` — optimal rotation (SVD path) |
| 25 | `test_c_matrix_2dsp`  | `mod_c_matrix` — covariance matrix builder |
| 26 | `test_f_matrix_2dsp`  | `mod_f_matrix` — F-bound matrix |
| 27 | `test_bb_block_2dsp`  | `mod_bb_block` — single B&B block |
| 28 | `test_bb_list_2dsp`   | `mod_bb_list` — multi-block B&B driver |
| 29 | `test_mobbrmsd_2dsp`  | `mod_mobbrmsd` — full mobbrmsd interface |

### 2D · double precision (Tests 30–38)

| # | Test name | Module under test |
|---|-----------|-------------------|
| 30 | `test_covdot_2ddp`    | `mod_covdot` |
| 31 | `test_gemm_2ddp`      | `mod_dimspec_functions` |
| 32 | `test_testutil_2ddp`  | `mod_testutil` |
| 33 | `test_rotation_2ddp`  | `mod_rotation` |
| 34 | `test_c_matrix_2ddp`  | `mod_c_matrix` |
| 35 | `test_f_matrix_2ddp`  | `mod_f_matrix` |
| 36 | `test_bb_block_2ddp`  | `mod_bb_block` |
| 37 | `test_bb_list_2ddp`   | `mod_bb_list` |
| 38 | `test_mobbrmsd_2ddp`  | `mod_mobbrmsd` |

### 3D · single precision (Tests 39–47)

| # | Test name | Module under test |
|---|-----------|-------------------|
| 39 | `test_covdot_3dsp`    | `mod_covdot` |
| 40 | `test_gemm_3dsp`      | `mod_dimspec_functions` |
| 41 | `test_testutil_3dsp`  | `mod_testutil` |
| 42 | `test_rotation_3dsp`  | `mod_rotation` |
| 43 | `test_c_matrix_3dsp`  | `mod_c_matrix` |
| 44 | `test_f_matrix_3dsp`  | `mod_f_matrix` |
| 45 | `test_bb_block_3dsp`  | `mod_bb_block` |
| 46 | `test_bb_list_3dsp`   | `mod_bb_list` |
| 47 | `test_mobbrmsd_3dsp`  | `mod_mobbrmsd` |

### 3D · double precision (Tests 48–56)

| # | Test name | Module under test |
|---|-----------|-------------------|
| 48 | `test_covdot_3ddp`    | `mod_covdot` |
| 49 | `test_gemm_3ddp`      | `mod_dimspec_functions` |
| 50 | `test_testutil_3ddp`  | `mod_testutil` |
| 51 | `test_rotation_3ddp`  | `mod_rotation` |
| 52 | `test_c_matrix_3ddp`  | `mod_c_matrix` |
| 53 | `test_f_matrix_3ddp`  | `mod_f_matrix` |
| 54 | `test_bb_block_3ddp`  | `mod_bb_block` |
| 55 | `test_bb_list_3ddp`   | `mod_bb_list` |
| 56 | `test_mobbrmsd_3ddp`  | `mod_mobbrmsd` |

### xD · single precision (Tests 57–65)

xD tests use a runtime-configurable dimension D (currently exercised as D=4).

| # | Test name | Module under test |
|---|-----------|-------------------|
| 57 | `test_covdot_xdsp`    | `mod_covdot` |
| 58 | `test_gemm_xdsp`      | `mod_dimspec_functions` |
| 59 | `test_testutil_xdsp`  | `mod_testutil` |
| 60 | `test_rotation_xdsp`  | `mod_rotation` |
| 61 | `test_c_matrix_xdsp`  | `mod_c_matrix` |
| 62 | `test_f_matrix_xdsp`  | `mod_f_matrix` |
| 63 | `test_bb_block_xdsp`  | `mod_bb_block` |
| 64 | `test_bb_list_xdsp`   | `mod_bb_list` |
| 65 | `test_mobbrmsd_xdsp`  | `mod_mobbrmsd` |

### xD · double precision (Tests 66–74)

| # | Test name | Module under test |
|---|-----------|-------------------|
| 66 | `test_covdot_xddp`    | `mod_covdot` |
| 67 | `test_gemm_xddp`      | `mod_dimspec_functions` |
| 68 | `test_testutil_xddp`  | `mod_testutil` |
| 69 | `test_rotation_xddp`  | `mod_rotation` |
| 70 | `test_c_matrix_xddp`  | `mod_c_matrix` |
| 71 | `test_f_matrix_xddp`  | `mod_f_matrix` |
| 72 | `test_bb_block_xddp`  | `mod_bb_block` |
| 73 | `test_bb_list_xddp`   | `mod_bb_list` |
| 74 | `test_mobbrmsd_xddp`  | `mod_mobbrmsd` |

---

## Integration test (Test 75)

| # | Test name | What is checked |
|---|-----------|-----------------|
| 75 | `test_driver` | End-to-end Python–Fortran driver (`mobbrmsd_so3` module via `test_driver.f90`) |

---

## SO3 rotation tests (Tests 76–77)

Tests for `mod_rotation` in `mobbrmsd_so3_fortran` — the SO(3)-constrained
upper-bound routines added in branch `bb_rmsd`.
Source: `src/mobbrmsd_so3_fortran/test/test_rotation_so3.f90`

| # | Test name | Sub-tests | What is checked |
|---|-----------|-----------|-----------------|
| 76 | `test_rotation_so3_sp` | 16 | `eigh4`, `secular_roots`, `constrained_upper`, `build_K`, `subregion_upper` (single precision) |
| 77 | `test_rotation_so3_dp` | 16 | Same routines (double precision) |

### Sub-test details (each precision)

| Sub | Subroutine | What is checked |
|-----|------------|-----------------|
|  1 | `test_identity`          | `eigh4` on I₄: λ=(1,1,1,1), V=I, ascending order |
|  2 | `test_diagonal`          | `eigh4` on diag(-3,1,-1,2): eigenvalues exact, V orthonormal |
|  3 | `test_known_block`       | `eigh4` on [[3,1],[1,3]]⊕[[0,2],[2,0]]: analytic eigenvalues -2,2,2,4 |
|  4 | `test_random_sym`        | `eigh4` on 20 random symmetric 4×4 matrices: VᵀV=I, reconstruction |
|  5 | `test_degenerate`        | `eigh4` with degenerate eigenvalue (λ₃=λ₄=5): reconstruction holds |
|  6 | `test_secular`           | `secular_roots`: 3 roots in correct intervals, \|f(root)\|≈0 |
|  7 | `test_null2`             | `null2` (local): unit vectors, mutually ⊥, ⊥ row space (10 trials) |
|  8 | `test_null3`             | `null3` (local): unit null vector ⊥ 3 rows, correct direction |
|  9 | `test_cu_no_constraint`  | `constrained_upper` n_cs=0: ub = λ_max exactly |
| 10 | `test_cu_known_face`     | `constrained_upper` n_cs=2: analytic face optimum = 3.5 |
| 11 | `test_cu_sampling`       | `constrained_upper`: ub ≥ all feasible samples (20×500) |
| 12 | `test_cu_lam_max`        | `constrained_upper`: ub ≤ λ_max always (20 trials) |
| 13 | `test_build_K_elements`  | `build_K`: exact element values for analytic C |
| 14 | `test_build_K_identity`  | `build_K`: tr[RC] = qᵀKq for 5 quaternion pairs |
| 15 | `test_subregion_consist` | `subregion_upper` matches manual build_K+eigh4+constrained_upper pipeline (20 trials) |
| 16 | `test_subregion_samp`    | `subregion_upper` ≥ qᵀKq for all feasible q (20×500 samples) |
