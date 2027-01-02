# Windows DLL pre-loading is handled by mobbrmsd/__init__.py using
# kernel32.LoadLibraryExW with flags=0, which resolves Fortran runtime DLLs
# via PATH and caches them for the restricted 0x1100 import flags used by
# Python 3.8+ (and ctypes in 3.12+).  No workaround is needed here.


def pytest_addoption(parser):
    parser.addoption(
        "--run-perf",
        action="store_true",
        default=False,
        help="Run performance/accuracy comparison tests (slow, requires RDKit and/or GRMSD binary).",
    )
    group = parser.getgroup("mobbrmsd benchmark", "options of test_bench_method.py")
    group.addoption("--run-bench", action="store_true", default=False,
                    help="Run the benchmark of the methods of the search (slow).")
    group.addoption("--bench-methods", default="auto,permutation,rotation,constrained_upper",
                    help="Methods to be compared, separated by commas. `constrained_upper:2` is with constrained_depth=2.")
    group.addoption("--bench-samples", type=int, default=5, help="Number of the pairs for each condition.")
    group.addoption("--bench-limit", type=float, default=0.5, help="Limit of the time of a run in seconds.")
    group.addoption("--bench-output", default="bench_method.csv", help="CSV file of the results.")


def pytest_configure(config):
    config.addinivalue_line(
        "markers",
        "perf: external-library performance and accuracy benchmarks (skipped unless --run-perf is passed).",
    )
    config.addinivalue_line(
        "markers",
        "bench: benchmark of the methods of the search (skipped unless --run-bench is passed).",
    )


def pytest_collection_modifyitems(config, items):
    pytest = __import__("pytest")
    for option, mark in (("--run-perf", "perf"), ("--run-bench", "bench")):
        if config.getoption(option):
            continue
        skip = pytest.mark.skip(reason=f"pass {option} to run these tests")
        for item in items:
            if item.get_closest_marker(mark):
                item.add_marker(skip)
