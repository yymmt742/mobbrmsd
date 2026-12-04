# SO3 reference implementations

Python reference implementations of the SO3 B&B algorithm, used for
algorithm development and cross-validation against the Fortran code.

## Core modules

- `constrained_rotation.py` — Python port of `mod_constrained_rotation.f90`
- `so3_cell.py` — SO3Cell recursive quaternion-space partitioning
- `mobbrmsd_so3.py` — Joint sigma-SO3 B&B prototype v1
- `mobbrmsd_so3_v2.py` — Joint sigma-SO3 B&B prototype v2 (Stern-Brocot division)
- `IsometryOpt.py` — Python port of the IsometryOpt C++ reference

  **Note**: `solve_isometry_opt()` in `IsometryOpt.py` must be kept in sync
  with the C++ source (see CLAUDE.md).

## Tests

- `test_constrained_rotation.py` — tests for `constrained_rotation.py`
- `test_mobbrmsd_so3_cell.py` — tests for `mobbrmsd_so3.py` + `so3_cell.py`
- `test_so3cell_lb.py` — tests for `so3_cell.py` lower bound
- `test_rmsd_vs_vanilla.py` — correctness: iso_bb result vs vanilla mobbrmsd RMSD
