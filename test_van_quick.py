import sys, os
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\.venv\Lib\site-packages")
os.add_dll_directory(r"C:\TDM-GCC-64\bin")
import numpy as np
import mobbrmsd_3ddp_so3 as f90

nm = 4
seq = np.array([1, nm, 1], dtype=np.int32)
att = f90.driver_so3.decode_attributes(seq, 0)
print('att:', att)
n_hdr, n_int, n_flt, n_rot, n_mem = int(att[2]), int(att[3]), int(att[4]), int(att[5]), int(att[6])
header = f90.driver_so3.decode_header(seq, 0, n_hdr)
print('header dtype:', header.dtype, 'shape:', header.shape)

rng = np.random.default_rng(0)
A = rng.standard_normal((nm, 3)); A -= A.mean(0)
B = rng.standard_normal((nm, 3)); B -= B.mean(0)
x = A.flatten().astype(np.float64)
y = B.flatten().astype(np.float64).copy()
w = np.zeros(n_mem, dtype=np.float64)
ropts = np.array([1e30, 1e30, 0.0], dtype=np.float64)
iopts = np.array([-1], dtype=np.int32)

print('calling run...')
istate, fstate, rot = f90.driver_so3.run(
    n_int, n_flt, n_rot, header, x, y, w, ropts, iopts,
    True, True, False, False, False)
print('fstate[:6]:', fstate[:6])
val = float(fstate[0]) * (float(fstate[1]) + 2.0 * float(fstate[2]))
rmsd_van = (max(0.0, val))**0.5
print('vanilla RMSD:', rmsd_van)

rmsd_iso = float(f90.driver_so3.so3_run_rmsd(seq, x, B.flatten().astype(np.float64)))
print('iso_bb  RMSD:', rmsd_iso)
print('match:', abs(rmsd_iso - rmsd_van) / max(rmsd_iso, 1e-15) < 1e-9)
