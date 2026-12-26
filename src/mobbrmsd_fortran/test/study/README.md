# Study programs

Exploration and analysis programs used during algorithm development.
Not registered in CMakeLists.txt; build manually as needed.

## SO3 B&B node distribution / analysis

- `test_so3_bb_joint_large.f90` — large-scale joint SO3 B&B correctness test (nmol up to 6)
- `test_convergence_n5.f90` — convergence sanity check for nmol=5
- `test_dfs_depth3.f90` — node distribution at depth 3 for visualization
- `test_dfs_trace.f90` — step-by-step DFS trace for specific hard instances
- `test_node_distribution.f90` — node count distribution study
- `test_sigma_gap.f90` — sigma gap analysis across random instances
- `test_sigma_slice_nmol3.f90` — 2D sigma-SO3 slice for nmol=3 (visualization)
- `test_so3_nodecount.f90` — node count for hard instances
- `profile_so3_dfs.f90` — fine-grained profiler for the DFS inner loop

## Numerical routine tests

- `test_invcbrt.f90` — test for inverse cube-root approximation
- `test_invsqrt.f90` — test for inverse square-root approximation
- `cos_acos.f90` / `cos_acos.fypp` — accuracy of cos(acos(x)) identity

## Benchmarks (from scripts/)

- `bench_so3_leaf.f90` — leaf-node routine benchmark
- `count_so3_nodes.f90` — systematic node-count analysis
- `profile_constrained.f90` — fine-grained profiler for mod_constrained_rotation
- `test_eigsolvers.f90` — eigenvalue solver accuracy/speed comparison
