"""Simulate Fortran DFS exactly: axis splits (sd=0,1,2) + radial 4th split (sd=3), bad warmstart."""
import sys, os
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\.venv\Lib\site-packages")
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\scripts")
import numpy as np
from IsometryOpt import SO3BB, ConstraintSet, lap_maximize, BBResult, Frame, build_K

nm = 3; seed = 1
rng = np.random.default_rng(seed)
A = rng.standard_normal((nm, 3)); A -= A.mean(0)
B = rng.standard_normal((nm, 3)); B -= B.mean(0)

K_all = np.zeros((nm, nm, 4, 4))
for i in range(nm):
    for j in range(nm):
        C = A[i].reshape(3,1) @ B[j].reshape(1,3)
        K_all[i,j] = build_K(C)

G = np.sum(A**2) + np.sum(B**2)

from itertools import permutations
best_val = -1e30; best_perm = None
for perm in permutations(range(nm)):
    K_tot = sum(K_all[i, perm[i]] for i in range(nm))
    val = float(np.linalg.eigvalsh(K_tot)[-1])
    if val > best_val: best_val = val; best_perm = perm
print(f"BF optimal val={best_val:.8f}, perm={best_perm}")

# Bad warmstart
bad_perm = np.array([2, 1, 0])
K_bad = sum(K_all[i, bad_perm[i]] for i in range(nm))
lam_bad, V_bad = np.linalg.eigh(K_bad)
val_ws = float(lam_bad[-1])
q_ws = V_bad[:,-1].copy()
if q_ws[0] < 0: q_ws = -q_ws
print(f"Bad warmstart val={val_ws:.8f}, q_ws={q_ws}")

# Fortran-mimicking DFS
bb = SO3BB(K_all, d_init=4, d_conv=60)

all_mols = tuple(range(nm))
all_pos  = tuple(range(nm))
perm0    = np.full(nm, -1, dtype=int)
CS_hem   = ConstraintSet.hemisphere()
Fa_init  = bb._build_fa(all_mols, all_pos, CS_hem)

result_val = val_ws   # bad warmstart
result_perm = bad_perm.copy()
q_best = q_ws.copy()

stack = [Frame(CS=CS_hem, so3_depth=0, K_pref=np.zeros((4,4)),
               rem_mols=all_mols, rem_pos=all_pos,
               perm=perm0, sigma_level=0, Fa=Fa_init)]

n_nodes = 0
D_INIT = 4

def fortran_so3_split(fr, q_best):
    """Split mimicking Fortran: axis for sd<3, radial at sd=3, SB for sd>=4."""
    d = fr.so3_depth
    if d < 3:
        axis = d + 1  # 0->q1, 1->q2, 2->q3
        CS_L = fr.CS.octant_split(axis, True)
        CS_R = fr.CS.octant_split(axis, False)
    elif d == 3:
        # Radial split along q_best (Fortran's 4th split)
        CS_L, CS_R = fr.CS.sb_split(q_best)
    else:
        # SB split (sigma leaf refinement)
        CS_L, CS_R = fr.CS.sb_split(q_best)
    def _child(cs):
        return Frame(CS=cs, so3_depth=d+1, K_pref=fr.K_pref,
                     rem_mols=fr.rem_mols, rem_pos=fr.rem_pos,
                     perm=fr.perm, sigma_level=fr.sigma_level, Fa=None)
    return _child(CS_L), _child(CS_R)

while stack:
    fr = stack.pop()
    n_nodes += 1

    if fr.Fa is None:
        fr.Fa = bb._build_fa(fr.rem_mols, fr.rem_pos, fr.CS)

    cu_pref = (fr.CS.constrained_ub(fr.K_pref) if fr.sigma_level > 0 else 0.0)
    if fr.rem_mols:
        _, xL_rem = lap_maximize(fr.Fa)
        ub = cu_pref + xL_rem
    else:
        ub = cu_pref

    if ub <= result_val + 1e-10:
        continue

    so3_thresh = D_INIT
    if fr.so3_depth < so3_thresh and fr.rem_mols:
        cL, cR = fortran_so3_split(fr, q_best)
        stack.append(cR)
        stack.append(cL)

    elif fr.rem_mols:
        Fa = fr.Fa
        mol_idx = int(np.argmax(Fa.max(axis=1) - Fa.min(axis=1)))
        mol = fr.rem_mols[mol_idx]
        rem_mols_next = tuple(m for m in fr.rem_mols if m != mol)
        Fa_no_mol = np.delete(Fa, mol_idx, axis=0)
        for ib, pos in enumerate(fr.rem_pos):
            rem_pos_next = tuple(p for p in fr.rem_pos if p != pos)
            perm_next = fr.perm.copy(); perm_next[mol] = pos
            Fa_next = np.delete(Fa_no_mol, ib, axis=1)
            stack.append(Frame(CS=fr.CS, so3_depth=fr.so3_depth,
                               K_pref=fr.K_pref + K_all[mol, pos],
                               rem_mols=rem_mols_next, rem_pos=rem_pos_next,
                               perm=perm_next, sigma_level=fr.sigma_level+1, Fa=Fa_next))

    else:
        lam, V = np.linalg.eigh(fr.K_pref)
        val_leaf = float(lam[-1])
        cu_leaf_pre = fr.CS.constrained_ub(fr.K_pref)  # = ub already computed
        pruned_pre = (cu_leaf_pre <= result_val + 1e-10)
        # Note: the UB check already passed (ub > result_val+1e-10), so not pruned
        print(f"  sigma_leaf: perm={fr.perm}, val_leaf={val_leaf:.6f}, cu={cu_leaf_pre:.6f}, result_val={result_val:.6f}, sd={fr.so3_depth}")
        if val_leaf > result_val:
            result_val = val_leaf
            result_perm = fr.perm.copy()
            q_best = V[:,-1].copy()
            if q_best[0] < 0: q_best = -q_best
            print(f"  [update] val={val_leaf:.8f}, perm={result_perm}, nodes={n_nodes}")

        cu_leaf = fr.CS.constrained_ub(fr.K_pref)
        if fr.so3_depth >= 60: continue
        if abs(cu_leaf - val_leaf) < 1e-6: continue
        if cu_leaf <= result_val + 1e-10: continue

        q_node = V[:,-1];
        cL, cR = fr.CS.sb_split(q_node)
        def _child2(cs):
            return Frame(CS=cs, so3_depth=fr.so3_depth+1, K_pref=fr.K_pref,
                         rem_mols=(), rem_pos=(), perm=fr.perm,
                         sigma_level=fr.sigma_level, Fa=None)
        stack.append(_child2(cR)); stack.append(_child2(cL))

print(f"\nFortran-mimic DFS: val={result_val:.8f}, perm={result_perm}, nodes={n_nodes}")
print(f"RMSD={np.sqrt(max(0,(G-2*result_val)/nm)):.8f}")
print(f"Match BF: {abs(result_val - best_val) < 1e-6}")
