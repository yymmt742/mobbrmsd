"""Trace Python solve_isometry_opt step by step for nmol=4, seed=2."""
import sys, os
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\.venv\Lib\site-packages")
sys.path.insert(0, r"C:\Users\miyukisum\code\mobbrmsd\scripts")
os.add_dll_directory(r"C:\TDM-GCC-64\bin")
import numpy as np, heapq, math as _math

from mobbrmsd_so3_v2 import SO3BB, lap_maximize

def build_K_single(a, b):
    C = np.outer(a, b)
    K = np.empty((4,4))
    K[0,0]=C[0,0]+C[1,1]+C[2,2]; K[1,1]=C[0,0]-C[1,1]-C[2,2]
    K[2,2]=-C[0,0]+C[1,1]-C[2,2]; K[3,3]=-C[0,0]-C[1,1]+C[2,2]
    K[0,1]=K[1,0]=C[1,2]-C[2,1]; K[0,2]=K[2,0]=C[2,0]-C[0,2]
    K[0,3]=K[3,0]=C[0,1]-C[1,0]; K[1,2]=K[2,1]=C[0,1]+C[1,0]
    K[1,3]=K[3,1]=C[2,0]+C[0,2]; K[2,3]=K[3,2]=C[1,2]+C[2,1]
    return K

DIRECTIONS = np.array([[s1,s2,s3] for s1 in (1.,-1.) for s2 in (1.,-1.) for s3 in (1.,-1.)])

nmol, seed = 4, 2
rng = np.random.default_rng(seed)
A = rng.standard_normal((nmol, 3)); A -= A.mean(0)
B = rng.standard_normal((nmol, 3)); B -= B.mean(0)
Kmats = np.zeros((nmol, nmol, 4, 4))
for i in range(nmol):
    for j in range(nmol):
        Kmats[i,j] = build_K_single(A[i], B[j])

opt = SO3BB(Kmats, A=A, B=B)

# Warmstart
val_best, perm_best, q_best = opt._local_ao(np.array([1., 0., 0., 0.]))
print(f"warmstart: val={val_best:.10f}, perm={perm_best}")
print(f"sum_sq={opt._sum_sq:.10f}")
print()

# Root
q0_root = SO3BB._rodrigues_to_quaternion(np.zeros(3))
_, ub_root = opt._rodrigues_lap_ub(q0_root, np.pi)
print(f"root UB={ub_root:.10f}")
print()

nm = nmol
result_val = val_best
counter = 0
heap = []
heapq.heappush(heap, (0.0, counter, np.zeros(3), np.pi, ub_root))
counter += 1
n_nodes = 0

max_nodes = 30  # trace first 30 node expansions

while heap and n_nodes < max_nodes:
    lb_stored, _, center, diameter, ub_stored = heapq.heappop(heap)
    if ub_stored <= result_val + 1e-10:
        continue
    best_sum_pop = opt._sum_sq - 2.0 * result_val
    if lb_stored > best_sum_pop - 1e-10:
        continue

    n_nodes += 1
    child_diam = diameter / 2.0
    depth = round(_math.log2(np.pi / diameter))
    child_centers = DIRECTIONS * child_diam + center[np.newaxis,:]

    q0s = np.array([SO3BB._rodrigues_to_quaternion(cc) for cc in child_centers])
    C0s = np.einsum('kp,mnpq,kq->kmn', q0s, opt.K, q0s)
    gamma = 2.0 * np.sin(min(np.sqrt(3) * child_diam / 2.0, np.pi / 2.0))
    Fa_all = C0s + 2.0 * gamma * opt._S

    pushed = 0
    n_ub_pruned = 0
    n_lb_pruned = 0

    for k, cc in enumerate(child_centers):
        if float(np.linalg.norm(cc)) >= child_diam + np.pi:
            continue
        q0c = q0s[k]
        C0_c = C0s[k]
        Fa_c = Fa_all[k]
        perm_c, ub_c = lap_maximize(Fa_c)
        if ub_c <= result_val + 1e-10:
            n_ub_pruned += 1
            continue

        child_depth = max(1, round(_math.log2(np.pi / child_diam)))
        K_lb = child_depth
        R_lb = SO3BB._quaternion_to_rotation(q0c)
        RA_lb = opt._A @ R_lb.T
        gamma_lb = (2.0 * np.sin(min(np.sqrt(3)*child_diam/2.0, np.pi/2.0))) * opt._A_norms
        diff_lb = opt._B[np.newaxis,:,:] - RA_lb[:,np.newaxis,:]
        dist_lb = np.linalg.norm(diff_lb, axis=2)
        M_iso = np.maximum(0.0, dist_lb - gamma_lb[:,np.newaxis])**2
        M_mobb = np.maximum(0.0, dist_lb**2 - 2.0*gamma_lb[:,np.newaxis]*opt._B_norms[np.newaxis,:])
        M_lb = np.maximum(M_iso, M_mobb)
        # perturbation
        _nm = M_lb.shape[0]
        M_lb = M_lb + 1e-10 * np.outer(np.arange(_nm), np.arange(_nm)) / max(_nm*(_nm-1), 1)
        lb_costs_arr, lb_cols_arr = SO3BB._kbest_lap(M_lb, K_lb)

        _pruned = False
        lb_child = 0.0
        for _s, (lb_s, col_s) in enumerate(zip(lb_costs_arr, lb_cols_arr)):
            best_sum = opt._sum_sq - 2.0 * result_val
            if lb_s > best_sum - 1e-10:
                _pruned = True; n_lb_pruned += 1; break
            lb_child = lb_s
            K_sigma_s = sum(opt.K[i, int(col_s[i])] for i in range(nm))
            lam_s, V_s = np.linalg.eigh(K_sigma_s)
            val_s = float(lam_s[-1])
            old_val = result_val
            if val_s > result_val + 1e-10:
                result_val = val_s
                print(f"  ** val_best updated: {old_val:.10f} -> {result_val:.10f} at node={n_nodes} child={k} s={_s} perm={col_s}")
                if ub_c <= result_val + 1e-10:
                    _pruned = True; n_lb_pruned += 1; break
        if _pruned:
            continue

        heapq.heappush(heap, (lb_child, counter, cc.copy(), child_diam, ub_c))
        counter += 1
        pushed += 1

    print(f"node={n_nodes:3d} d={depth} diam={diameter:.4f} LB={lb_stored:.8f} UB={ub_stored:.8f} val_best={result_val:.10f} pushed={pushed} ub_prune={n_ub_pruned} lb_prune={n_lb_pruned}")

print(f"\nTotal nodes traced: {n_nodes}")
print(f"Final val_best: {result_val:.10f}")
