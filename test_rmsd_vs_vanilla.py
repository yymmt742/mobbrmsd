"""
Correctness check: compare new iso_bb Fortran RMSD vs vanilla mobbrmsd RMSD.
Both are exact algorithms; they should return the same global-minimum RMSD.

Strategy:
  nm=2..10, seeds 0-4  (50 cases): vanilla Fortran B&B vs iso_bb
  nm=11..15, seeds 0-4 (25 cases): iso_bb only (vanilla too slow: >38s/call)
"""
import sys, os
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\.venv\Lib\site-packages")
os.add_dll_directory(r"C:\TDM-GCC-64\bin")
import numpy as np
import mobbrmsd_3ddp_so3 as f90

PASS = 0
FAIL = 0
SKIP = 0
TOL  = 1e-6

_van_cache = {}

def vanilla_rmsd(nm, A, B):
    seq = np.array([1, nm, 1], dtype=np.int32)
    if nm not in _van_cache:
        att    = f90.driver_so3.decode_attributes(seq, 0)
        n_hdr  = int(att[2]); n_int = int(att[3])
        n_flt  = int(att[4]); n_rot = int(att[5]); n_mem = int(att[6])
        header = f90.driver_so3.decode_header(seq, 0, n_hdr)
        _van_cache[nm] = (header, n_int, n_flt, n_rot, n_mem)
    header, n_int, n_flt, n_rot, n_mem = _van_cache[nm]

    x = A.flatten().astype(np.float64)
    y = B.flatten().astype(np.float64).copy()
    w = np.zeros(n_mem, dtype=np.float64)
    ropts = np.array([1e30, 1e30, 0.0], dtype=np.float64)
    iopts = np.array([-1], dtype=np.int32)
    _, fstate, _ = f90.driver_so3.run(
        n_int, n_flt, n_rot, header, x, y, w, ropts, iopts,
        True, True, False, False, False)
    val = float(fstate[0]) * (float(fstate[1]) + 2.0 * float(fstate[2]))
    return float(np.sqrt(max(0.0, val)))


results = []

for nm in range(2, 16):
    for seed in range(5):
        rng = np.random.default_rng(seed)
        A = rng.standard_normal((nm, 3)); A -= A.mean(0)
        B = rng.standard_normal((nm, 3)); B -= B.mean(0)

        seq = np.array([1, nm, 1], dtype=np.int32)
        x   = A.flatten().astype(np.float64)
        y   = B.flatten().astype(np.float64)
        rmsd_iso = float(f90.driver_so3.so3_run_rmsd(seq, x, y))

        if nm <= 10:
            rmsd_van = vanilla_rmsd(nm, A, B)
            if rmsd_iso > 1e-15:
                rel_diff = abs(rmsd_iso - rmsd_van) / rmsd_iso
            else:
                rel_diff = abs(rmsd_iso - rmsd_van)
            ok = rel_diff < TOL
            status = "PASS" if ok else "FAIL"
            if ok: PASS += 1
            else:  FAIL += 1
            print(f"nm={nm:2d} s={seed}: iso={rmsd_iso:.10f}  van={rmsd_van:.10f}"
                  f"  reldiff={rel_diff:.2e}  {status}")
            results.append((nm, seed, rmsd_iso, rmsd_van, rel_diff, ok))
        else:
            SKIP += 1
            print(f"nm={nm:2d} s={seed}: iso={rmsd_iso:.10f}  van=---  (vanilla too slow)")
            results.append((nm, seed, rmsd_iso, None, None, None))

print()
tested = PASS + FAIL
print(f"=== vs vanilla: {PASS}/{tested} PASS, {FAIL}/{tested} FAIL | nm>=11: {SKIP} iso_bb-only ===")
if FAIL:
    print("FAILED cases:")
    for nm, seed, ri, rv, rd, ok in results:
        if ok is False:
            print(f"  nm={nm} s={seed}: iso={ri:.10f}  van={rv:.10f}  reldiff={rd:.2e}")
