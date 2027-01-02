"""Benchmark of the methods of the search, ``mobbrmsd(method=...)``.

Run with::

    pytest tests/test_bench_method.py --run-bench -v

or with the build option of CMake, which installs the package in the build directory and runs this file::

    cmake -S . -B build -DPYTHON_BENCH=ON
    cmake --build build --target python_bench

Options:

--bench-methods   Methods to be compared, separated by commas. `constrained_depth` is given after a colon,
                  e.g. rotation,constrained_upper:1,constrained_upper:2
--bench-samples   Number of the pairs for each condition.
--bench-limit     Limit of the time of a run in seconds. A method is not measured for the larger systems
                  if its mean time reaches the limit.
--bench-output    CSV file of the results.

The time is that of ``mobbrmsd.run`` in a single thread. The benchmark fails only if the methods give different
RMSDs. The limits for ``method="auto"``, ``so_list_MIN_LOG_N_NODES`` of ``mod_so_list.f90``, were determined
from the results: compare the times with ``log_n_nodes``.
"""
import csv
import time
from typing import NamedTuple

import numpy
import pytest

from mobbrmsd.dataclass import molecules, molecular_system
from mobbrmsd.demo._coord_generator import coord_generator
from mobbrmsd.mobbrmsd import mobbrmsd

pytestmark = pytest.mark.bench

N_MOLS = [2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 20]

# Kinds of the molecules, (number of the atoms, symmetry operations).
# The total number of the molecules is divided equally among the kinds.
SYSTEMS = {
    "atom": [(1, None)],
    "apm3": [(3, None)],
    "apm3_sym2": [(3, [[1, 0, 2]])],
    "apm4_sym6": [(4, [[0, 1, 3, 2], [0, 2, 1, 3], [0, 2, 3, 1], [0, 3, 1, 2], [0, 3, 2, 1]])],
    "apm10": [(10, None)],
    "mix": [(1, None), (3, [[1, 0, 2]])],
}

# Mixing angle of the target with the reference. The smaller it is, the more similar the structures are.
PAIRS = {"similar": 0.1, "related": 0.6, "random": 0.5 * numpy.pi}

# Number of the nodes of the first call. The time is checked between the calls.
FIRST_NODES = {"permutation": 20000, "rotation": 16, "constrained_upper": 1}


class Result(NamedTuple):
    d: int
    system: str
    pair: str
    n_mol: int
    method: str       # requested
    used: str         # used in the search
    log_n_nodes: float
    n_sample: int
    n_finished: int
    mean_ms: float    # lower bound of the mean if n_finished < n_sample
    max_ms: float
    mean_n_eval: float


@pytest.fixture(scope="module")
def results(request):
    """Results of all the conditions, which are written at the end."""
    rows = []
    yield rows
    path = request.config.getoption("--bench-output")
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(Result._fields)
        w.writerows(rows)
    with request.config.pluginmanager.getplugin("capturemanager").global_and_fixture_disabled():
        print(f"\n{len(rows)} results are written to {path}")


def make_system(system, n_mol):
    """Molecules of a system, or None if a kind has no molecules."""
    kinds = SYSTEMS[system]
    n = [(n_mol + i) // len(kinds) for i in range(len(kinds))]
    if min(n) < 1:
        return None
    return molecular_system([molecules(n_apm=a, n_mol=m, sym=s) for (a, s), m in zip(kinds, n)])


def timed_run(mrmsd, x, y, limit):
    """Time and result of a run, which is stopped after the limit."""
    n_nodes = FIRST_NODES[mrmsd.method]
    t = time.perf_counter()
    ret = mrmsd.run(x, y, maxeval=n_nodes)
    while not ret.is_finished() and time.perf_counter() - t < limit:
        n_nodes *= 2
        ret.restart(maxeval=n_nodes)
    t = time.perf_counter() - t
    if t < 1e-3:   # the time of a short run is not stable
        for _ in range(3):
            s = time.perf_counter()
            mrmsd.run(x, y, maxeval=n_nodes)
            t = min(t, time.perf_counter() - s)
    return t, ret


@pytest.mark.parametrize("pair", PAIRS)
@pytest.mark.parametrize("system", SYSTEMS)
@pytest.mark.parametrize("d", [2, 3])
def test_bench_method(d, system, pair, results, request):
    n_sample = request.config.getoption("--bench-samples")
    limit = request.config.getoption("--bench-limit")
    methods = request.config.getoption("--bench-methods").split(",")
    lines = []
    for n_mol in N_MOLS:
        mols = make_system(system, n_mol)
        if mols is None:
            continue
        cog = coord_generator(d=d)
        cog.rng = numpy.random.default_rng([d, n_mol])
        cog.sog.rng = numpy.random.default_rng([d, n_mol, 1])
        n_apm, n = zip(*[(m.n_apm, m.n_mol) for m in mols.mols])
        xys = [cog.generate_pair(n_apm, n, alpha=0.5, beta=1.0, zeta=PAIRS[pair]) for _ in range(n_sample)]
        rmsd = numpy.full([len(methods), n_sample], numpy.nan)
        line = []
        for i, method in enumerate(list(methods)):
            name, _, depth = method.partition(":")
            mrmsd = mobbrmsd(mols=mols, d=d, method=name, constrained_depth=int(depth or -1))
            times, n_eval, log_n_nodes = [], [], 0.0
            for j, (x, y) in enumerate(xys):
                t, ret = timed_run(mrmsd, x, y, limit)
                times.append(t * 1e3)
                n_eval.append(ret.n_eval())
                log_n_nodes = numpy.log(ret.n_eval()) - ret.log_eval_ratio()
                if ret.is_finished():
                    rmsd[i, j] = ret.rmsd()
            n_finished = int(numpy.isfinite(rmsd[i]).sum())
            r = Result(d, system, pair, n_mol, method, mrmsd.method, round(float(log_n_nodes), 3), n_sample,
                       n_finished, numpy.mean(times), max(times), numpy.mean(n_eval))
            results.append(r)
            line.append(f"{method}{'' if n_finished == n_sample else ' >'} {r.mean_ms:.3g}")
            if n_finished < n_sample or r.mean_ms > 1e3 * limit:
                methods.remove(method)
        lines.append(f"  n_mol={n_mol:3d} [ms]: " + ", ".join(line))
        for j in range(n_sample):
            v = rmsd[numpy.isfinite(rmsd[:, j]), j]
            assert v.size == 0 or numpy.ptp(v) < 1e-6, f"different RMSDs: n_mol={n_mol}, sample={j}, {rmsd[:, j]}"
        if not methods:
            break
    with request.config.pluginmanager.getplugin("capturemanager").global_and_fixture_disabled():
        print("\n" + "\n".join(lines))
