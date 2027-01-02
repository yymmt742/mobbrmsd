<!-- Improved compatibility of back to top link: See: https://github.com/othneildrew/Best-README-Template/pull/73 -->
<a name="readme-top"></a>

<!-- PROJECT LOGO -->
<br />

<div align="center">
  <a href="https://github.com/yymmt742/mobbrmsd">
    <img src="images/logo.png" alt="Logo" width="80" height="80">
  </a>

<h3 align="center">mobbrmsd</h3>

  <p align="center">
    An algorithm for efficient superposition and clustering of molecular assemblies using branch-and-bound method.
    <br />
    <a href="https://yymmt742.github.io/mobbrmsd/"><strong>Explore the docs »</strong></a>
    <br />
    <br />
    <a href="https://github.com/yymmt742/mobbrmsd/issues/new?labels=bug&template=bug-report---.md">Report Bug</a>
    ·
    <a href="https://github.com/yymmt742/mobbrmsd/issues/new?labels=enhancement&template=feature-request---.md">Request Feature</a>
  </p>
</div>



<!-- TABLE OF CONTENTS -->
<details>
  <summary>Table of Contents</summary>
  <ol>
    <li><a href="#about-the-project">About The Project</a></li>
    <li>
      <a href="#getting-started">Getting Started</a>
      <ul>
        <li><a href="#prerequisites">Prerequisites</a></li>
        <li><a href="#installation">Installation</a></li>
      </ul>
    </li>
    <li><a href="#simple-example">Simple Example</a></li>
    <li><a href="#usage">Usage</a></li>
    <li><a href="#roadmap">Roadmap</a></li>
    <li><a href="#license">License</a></li>
    <li><a href="#contributing">Contributing</a></li>
    <li><a href="#contact">Contact</a></li>
    <li><a href="#reference">Reference</a></li>
  </ol>
</details>


<!-- ABOUT THE PROJECT -->
# About The Project

[![CI](https://github.com/yymmt742/mobbrmsd/actions/workflows/ci.yml/badge.svg)](https://github.com/yymmt742/mobbrmsd/actions/workflows/ci.yml)
[![Docs](https://img.shields.io/badge/docs-yymmt742.github.io%2Fmobbrmsd-blue)](https://yymmt742.github.io/mobbrmsd/)

![mobbrmsd_demo_02](images/mobbrmsd_demo_02.webp)

Root mean squared deviation (RMSD) is one of the most common metrics
for comparing the similarity of three-dimensional chemical structures.
The molecular-oriented RMSD with branch-and-bound (mobbRMSD) is an RMSD-based
metric for 3D chemical structure similarity.

mobbRMSD is formulated in molecular-oriented coordinates and uses the
branch-and-bound method to obtain an exact solution.
It can handle large and complex chemical systems such as molecular liquids,
solvation of solute, and self-assembly of large molecules,
which are difficult to handle using conventional methods.

See [Theory](https://yymmt742.github.io/mobbrmsd/theory/) for the mathematical
definition and algorithmic details.

<p align="right">(<a href="#readme-top">back to top</a>)</p>

<!-- GETTING STARTED -->
## Getting Started

### Prerequisites

* gfortran >= 9.4.0
* OpenMP (optional)

Python interface additionally requires:
* Python >= 3.9
* pip

### Installation

```sh
pip install git+https://github.com/yymmt742/mobbrmsd.git
```

#### Windows (TDM-GCC / MinGW)

On Windows the CMake generator must be set explicitly:

```sh
set CMAKE_GENERATOR=MinGW Makefiles
pip install git+https://github.com/yymmt742/mobbrmsd.git
```

### Testing

```sh
pip install -e ".[test]"
python -m pytest tests/ -v
```

The search methods can be compared by the benchmark `tests/test_bench_method.py`.
The results are written to a CSV file.

```sh
python -m pytest tests/test_bench_method.py --run-bench -v
```

It can also be run with the CMake build option `PYTHON_BENCH`,
which installs the package in the build directory without changing the Python environment:

```sh
cmake -S . -B build -DPYTHON_BENCH=ON
cmake --build build --target python_bench
```

`-DPYTHON_BENCH_ARGS="--bench-samples=10;--bench-limit=1"` passes the options to pytest.

<p align="right">(<a href="#readme-top">back to top</a>)</p>

## Simple Example

The `example/` directory contains two PDB files of 7 L-alanine molecules
(13 atoms each: N, CA, C, O, OXT, CB, H1, H2, HA, HB1, HB2, HB3, HXT) in different arrangements.
`ala7_B.pdb` is a globally rotated, permuted, and slightly perturbed copy of `ala7_A.pdb`.

**CLI:**

```sh
python -m mobbrmsd run -i example/ala7.json example/ala7_A.pdb example/ala7_B.pdb
```

```
Reference frame       1 | Target    frame       1
  RMSD        :             0.576438145
  ----------
  AUTO CORR.  :         19438.744027941
  UPPER BOUND :         -9704.253231442  (as RMSD) :             0.576438145
  LOWER BOUND :         -9704.253231442  (as RMSD) :             0.576438145
  N EVAL      :                      28  (ratio)   :    0.002043944813490036
  ----------
```

mobbRMSD finds the optimal permutation + rotation in **28 evaluations out of 7! = 5040** possible
molecule assignments (0.2 % of the brute-force cost).

**Python API:**

```python
import mdtraj
from mobbrmsd.dataclass import molecular_system
from mobbrmsd.mobbrmsd import mobbrmsd

tA = mdtraj.load("example/ala7_A.pdb")
tB = mdtraj.load("example/ala7_B.pdb")
x = tA.xyz[0] * 10   # nm → Å
y = tB.xyz[0] * 10

mols = molecular_system.from_topology(tA.topology)
mrmsd = mobbrmsd(mols=mols)

result = mrmsd.run(x, y)
print(f"RMSD    = {result.rmsd():.6f} Å")
print(f"N_eval  = {result.n_eval()} / 5040  (ratio = {result.eval_ratio():.6f})")
```

```
RMSD    = 0.576445 Å
N_eval  = 28 / 5040  (ratio = 0.002044)
```

<p align="right">(<a href="#readme-top">back to top</a>)</p>

## Usage

   The input is json format, and a simple example is as follows
   ```json
   {
     "reference":"./path/to/file1.pdb",
     "target":"./path/to/file2.xyz",
     "molecules":[
       {
        "n_apm":2,
        "n_mol":1,
        "name":"HydrogenFluoride"
       },
       {
        "n_apm":3,
        "n_mol":4,
        "sym":[[ 1, 3, 2]],
        "name":"Water"
       }
     ]
   }
   ```
   In this example, the system contains one hydrogen fluoride and four waters.
   Intramolecular permutations resulting from the swapping of hydrogen positions are specified for water molecules.
   sym is a list of index arrays (list[int]) enumerating the intramolecular permutations represented by substitutions.
   Identity permutation (i.e., [0,1,... n_apm-1]) are ignored if you input it.

   The file load backend is [MDtraj](https://mdtraj.org/1.9.4/api/generated/mdtraj.load.html).
   See [documentation](https://mdtraj.org/1.9.4/api/generated/mdtraj.load.html) for supported formats.
   Only coordinates are referenced from the file; information such as residues and atom types are not used.
   The coordinates must have Cartesian coordinates in the order specified in json file as follows.
   ```sh
   > cat file1.pdb
   ATOM      1  F   HF  A   0       X.XXX   Y.YYY   Z.ZZZ  1.00  0.00           F
   ATOM      2  H   HF  A   0       X.XXX   Y.YYY   Z.ZZZ  1.00  0.00           H
   ATOM      3  OH  HF  A   1       X.XXX   Y.YYY   Z.ZZZ  1.00  0.00           O
   ATOM      4  H1  WAT A   1       X.XXX   Y.YYY   Z.ZZZ  1.00  0.00           H
   ATOM      5  H2  WAT A   1       X.XXX   Y.YYY   Z.ZZZ  1.00  0.00           H
   ATOM      6  OH  WAT A   2       X.XXX   Y.YYY   Z.ZZZ  1.00  0.00           O
   ATOM      7  H1  WAT A   2       X.XXX   Y.YYY   Z.ZZZ  1.00  0.00           H
   ATOM      8  H2  WAT A   2       X.XXX   Y.YYY   Z.ZZZ  1.00  0.00           H
   ATOM      9  OH  WAT A   3       X.XXX   Y.YYY   Z.ZZZ  1.00  0.00           O
   ATOM     10  H1  WAT A   3       X.XXX   Y.YYY   Z.ZZZ  1.00  0.00           H
   ATOM     11  H2  WAT A   3       X.XXX   Y.YYY   Z.ZZZ  1.00  0.00           H
   ATOM     12  OH  WAT A   4       X.XXX   Y.YYY   Z.ZZZ  1.00  0.00           O
   ATOM     13  H1  WAT A   4       X.XXX   Y.YYY   Z.ZZZ  1.00  0.00           H
   ATOM     14  H2  WAT A   4       X.XXX   Y.YYY   Z.ZZZ  1.00  0.00           H
   ```
Full documentation: **<https://yymmt742.github.io/mobbrmsd/>**

### Command-line interface

**Build a topology JSON from a coordinate file:**

```sh
python -m mobbrmsd build -f system.pdb -o topology.json
```

**Compute RMSD:**

```sh
# single pair
python -m mobbrmsd run -i topology.json reference.pdb target.pdb

# batch (multi-frame DCD/XTC)
python -m mobbrmsd run -i topology.json reference.dcd target.dcd -p topology=topology.pdb

# self-comparison (distance matrix)
python -m mobbrmsd run -i topology.json trajectory.dcd
```

**Save the fitted (rotated) target structure:**

```sh
python -m mobbrmsd run -i topology.json reference.pdb target.pdb -o fitted.pdb
```

When the reference has multiple frames, numbered output files are created
automatically (`fitted.001.pdb`, `fitted.002.pdb`, …).
Use `-O` to overwrite existing files.

**Select the search method** (`auto`, `permutation`, `rotation` or `constrained_upper`; see [Python API](#python-api)):

```sh
python -m mobbrmsd run -i topology.json reference.pdb target.pdb --method rotation
python -m mobbrmsd run -i topology.json reference.pdb target.pdb --method constrained_upper --constrained-depth 3
```

**Run a demo:**

```sh
python -m mobbrmsd demo
```

### Python API

```python
from mobbrmsd.dataclass import molecules, molecular_system
from mobbrmsd.mobbrmsd import mobbrmsd

# 4 water molecules; H atoms are interchangeable
mols = molecular_system([molecules(n_apm=3, n_mol=4, sym=[[0, 2, 1]])])
mrmsd = mobbrmsd(mols=mols)

result = mrmsd.run(x, y)          # single pair → mobbrmsd_result
D = mrmsd.batch_run(frames)       # distance matrix, shape [n, n]
```

The search method is selected by `method`. All of them give the minimum RMSD:

| `method`              | Search over                        | Use                                                       |
| :-------------------- | :--------------------------------- | :-------------------------------------------------------- |
| `"auto"` (default)    | Either of the following two        | Selected from the numbers of molecules and symmetry operations |
| `"permutation"`       | Permutations of the molecules      | Fast for a small number of molecules                      |
| `"rotation"`          | Rotations (d = 2, 3)               | Fast for many molecules                                   |
| `"constrained_upper"` | Rotations with tighter bounds (d = 2, 3) | For comparison. Fewer nodes, but much slower for d = 3 |

```python
mrmsd = mobbrmsd(mols=mols, method="rotation")
mrmsd.method                      # method in use; never "auto"
```

For `"constrained_upper"`, `constrained_depth=N` limits the tighter bounds to the nodes at depth N or smaller
(the children of the root are at depth 1). The default, `-1`, is not limited, and `0` is the same as `"rotation"`.

```python
mrmsd = mobbrmsd(mols=mols, method="constrained_upper", constrained_depth=3)
```

Load automatically from MDTraj:

```python
import mdtraj
from mobbrmsd.dataclass import molecular_system

traj = mdtraj.load("simulation.dcd", top="topology.pdb")
coords = traj.xyz * 10.0          # nm → Å
mols = molecular_system.from_mdtraj(traj.topology, coords)
```

<p align="right">(<a href="#readme-top">back to top</a>)</p>

## Roadmap

- [ ] Compatible with compilers (intel)
- [x] Add detail documentation
- [x] Add detail documentation (Python interface)
- [x] Add benchmarks
- [x] Python interface
- [x] MDTraj auto-detection (`from_topology`, `from_mdtraj`)
- [x] Topology builder (interactive CLI)
- [x] Variance-based species ordering
- [x] Structure output (`run -o`)
- [ ] Intel compiler support
- [ ] Detailed benchmarks

See the [open issues](https://github.com/yymmt742/mobbrmsd/issues) for a full list of proposed features and known issues.

<p align="right">(<a href="#readme-top">back to top</a>)</p>

<!-- CONTRIBUTING -->
## Contributing

This project is open source and we invite contributions.
If you have a suggestion that would make this better,
please fork the repo and create a pull request.

1. Fork the Project
2. Create your Feature Branch (`git checkout -b feature/AmazingFeature`)
3. Commit your Changes (`git commit -m 'Add some AmazingFeature'`)
4. Push to the Branch (`git push origin feature/AmazingFeature`)
5. Open a Pull Request

<p align="right">(<a href="#readme-top">back to top</a>)</p>

<!-- LICENSE -->
## License

Distributed under the MIT License.
See `LICENSE.txt` for more information.

<p align="right">(<a href="#readme-top">back to top</a>)</p>

<!-- CONTACT -->
## Contact

YYMMT742 - yymmt@kuchem.kyoto-u.ac.jp

<p align="right">(<a href="#readme-top">back to top</a>)</p>

<!-- Reference -->
## Reference

Further details are available from the following publication:

* Yamamoto, Y. "Algorithm for Efficient Superposition and Clustering of Molecular Assemblies Using the Branch-and-Bound Method", _J. Chem. Inf. Model._ **2025**. <https://doi.org/10.1021/acs.jcim.4c02217>

This project is based on the following papers:

**Molecular superposition**

* Kabsch, W. A solution for the best rotation to relate two sets of vectors. _Acta Crystallogr., Sect. A_ **1976**, 32, 922–923.
* Theobald, D. L. Rapid calculation of RMSDs using a quaternion-based characteristic polynomial. _Acta Crystallogr., Sect. A_ **2005**, 61, 478–480.
* Coutsias, E. A.; Wester, M. J. RMSD and Symmetry. _J. Comput. Chem._ **2019**, 40, 1496–1508.

**Linear assignment**

* Kuhn, H. W. The Hungarian method for the assignment problem. _Naval Res. Logistics Quarterly_ **1955**, 2, 83–97.
* Munkres, J. Algorithms for the Assignment and Transportation Problems. _J. Soc. Ind. Appl. Math._ **1957**, 5, 32–38.

<p align="right">(<a href="#readme-top">back to top</a>)</p>
