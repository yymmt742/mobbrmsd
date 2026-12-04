# Python unit tests

Run with:

    python -m pytest src/mobbrmsd/test/ -v
    python -m pytest src/mobbrmsd/test/ -v --run-perf   # include performance tests

## Files

- `conftest.py` — pytest fixtures (random seed, molecule helpers)
- `test_mobbrmsd.py` — core mobbrmsd API: single/batch run, MST, SO3 mode
- `test_perf_grmsd.py` — performance comparison vs gRMSD (skipped without `--run-perf`)
- `test_perf_rdkit.py` — performance comparison vs RDKit (skipped without `--run-perf`)
- `test_sym_detect.py` — symmetry detection tests
