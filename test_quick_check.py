"""Quick check: compare iso_bb vs vanilla for nm=2..5 only."""
import sys, os
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\.venv\Lib\site-packages")
os.add_dll_directory(r"C:\TDM-GCC-64\bin")
import numpy as np
import mobbrmsd_3ddp_so3 as f90

PASS = 0; FAIL = 0
TOL = 1e-6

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

for nm in range(2, 6):
    for seed in range(5):
        rng = np.random.default_rng(seed)
        A = rng.standard_normal((nm, 3)); A -= A.mean(0)
        B = rng.standard_normal((nm, 3)); B -= B.mean(0)
        seq = np.array([1, nm, 1], dtype=np.int32)
        x = A.flatten().astype(np.float64)
        y = B.flatten().astype(np.float64)
        rmsd_iso = float(f90.driver_so3.so3_run_rmsd(seq, x, y))
        rmsd_van = vanilla_rmsd(nm, A, B)
        rel = abs(rmsd_iso - rmsd_van) / max(rmsd_iso, 1e-15)
        ok = rel < TOL
        status = "PASS" if ok else "FAIL"
        if ok: PASS += 1
        else:  FAIL += 1
        print(f"nm={nm} s={seed}: iso={rmsd_iso:.10f} van={rmsd_van:.10f} reldiff={rel:.2e} {status}")

print(f"\n=== {PASS}/{PASS+FAIL} PASS, {FAIL}/{PASS+FAIL} FAIL ===")
