"""
so3bb.py -- Joint sigma-SO3 B&B prototype in Python.

Port of dfs_so3_joint from mod_bb_list_so3.f90.  Designed for algorithm
exploration: easy to read, modify, and extend.

Usage
-----
    from so3bb import SO3BB, random_problem

    K = random_problem(nmol=10, seed=42)   # (nmol, nmol, 4, 4)
    bb = SO3BB(K, d_init=3, so3_budget=0, d_conv=60, n_ao_restarts=1)
    r  = bb.solve(verbose=True)
    print(f"val={r.val:.6f}  perm={r.perm}  nodes={r.n_nodes}  t={r.elapsed:.3f}s")

    # Brute-force reference (n<=8)
    ref = bb.brute_force()
    assert abs(r.val - ref.val) < 1e-6

Performance notes
-----------------
Key optimization: Fa matrix (constrained UBs for each mol-pos pair) is built
ONCE per SO3 frame and propagated through the sigma-DFS by row/column deletion.
Only when the constraint set changes (after an SO3 split) is Fa rebuilt.
"""

from __future__ import annotations

import sys
import os
import time
from dataclasses import dataclass, field
from itertools import combinations, permutations
from typing import Optional

import numpy as np
from scipy.optimize import linear_sum_assignment

# SO3Cell-based splitting (16-way: 3 SB pairs + radial)
sys.path.insert(0, os.path.dirname(__file__))
from so3_cell import SO3Cell
from constrained_rotation import constrained_upper

# ── K matrix ──────────────────────────────────────────────────────────────────

def build_K(C: np.ndarray) -> np.ndarray:
    """4×4 symmetric K from 3×3 cross-covariance C.

    For unit quaternion q, tr[R C] = q^T K q  (Coutsias et al. 2019).
    """
    K = np.empty((4, 4))
    K[0, 0] =  C[0,0] + C[1,1] + C[2,2]
    K[1, 1] =  C[0,0] - C[1,1] - C[2,2]
    K[2, 2] = -C[0,0] + C[1,1] - C[2,2]
    K[3, 3] = -C[0,0] - C[1,1] + C[2,2]
    K[0,1] = K[1,0] = C[1,2] - C[2,1]
    K[0,2] = K[2,0] = C[2,0] - C[0,2]
    K[0,3] = K[3,0] = C[0,1] - C[1,0]
    K[1,2] = K[2,1] = C[0,1] + C[1,0]
    K[1,3] = K[3,1] = C[2,0] + C[0,2]
    K[2,3] = K[3,2] = C[1,2] + C[2,1]
    return K


def random_problem(nmol: int, seed: int | None = None) -> np.ndarray:
    """Return K[i,j] (nmol, nmol, 4, 4) from random cross-covariances."""
    rng = np.random.default_rng(seed)
    C = rng.standard_normal((nmol, nmol, 3, 3))
    K = np.zeros((nmol, nmol, 4, 4))
    for i in range(nmol):
        for j in range(nmol):
            K[i, j] = build_K(C[i, j])
    return K


# ── Constraint set ─────────────────────────────────────────────────────────────

class ConstraintSet:
    """Halfspace constraint set on the unit 3-sphere.

    CS = { q in S^3 : n_k^T q >= 0  for all k }

    The hemisphere constraint q_0 >= 0 is always present (index 0).
    Additional constraints come from octant splits (axis-aligned) and
    SB-style bisections (midpoint halfspaces).
    """

    def __init__(self, normals: list[np.ndarray] | None = None):
        self.normals: list[np.ndarray] = normals if normals is not None else []
        self._A: np.ndarray = (np.array(self.normals) if self.normals
                               else np.empty((0, 4)))

    @classmethod
    def hemisphere(cls) -> "ConstraintSet":
        return cls([np.array([1., 0., 0., 0.])])

    # -- splitting ---------------------------------------------------------------

    def add(self, n: np.ndarray) -> "ConstraintSet":
        nn = np.asarray(n, float)
        norm = np.linalg.norm(nn)
        if norm < 1e-14:
            return self
        return ConstraintSet(self.normals + [nn / norm])

    def octant_split(self, axis: int, positive: bool) -> "ConstraintSet":
        n = np.zeros(4)
        n[axis] = 1.0 if positive else -1.0
        return self.add(n)

    def sb_split(self, q_ref: np.ndarray) -> tuple["ConstraintSet", "ConstraintSet"]:
        """Split along q_ref. Left child contains q_ref."""
        n = np.asarray(q_ref, float)
        n = n / np.linalg.norm(n)
        return self.add(n), self.add(-n)

    # -- query -------------------------------------------------------------------

    def contains(self, q: np.ndarray, tol: float = 1e-8) -> bool:
        if len(self.normals) == 0:
            return True
        return bool(np.all(self._A @ q >= -tol))

    def depth(self) -> int:
        """Number of constraints beyond the initial hemisphere = effective SO3 depth."""
        return max(0, len(self.normals) - 1)

    def radius(self, q_ref: np.ndarray) -> float:
        """Upper bound on max_{q in CS} ||q - q_ref||_2 (chord distance).

        Geometric fact: for a halfspace H_k = {q : n_k^T q >= 0}, if q_ref is at
        arc-distance theta_k from its boundary (theta_k = arcsin(n_k^T q_ref)),
        then any two feasible points within H_k are at most chord distance
        2*sin(pi/2 - theta_k/2) ≈ 2*cos(theta_k/2) apart.

        More practically, for the spherical cap obtained by intersecting all
        halfspaces, the inscribed sphere has radius approximately
           r ≈ min_k sin(arcsin(n_k^T q_ref)) = min_k (n_k^T q_ref)
        in the tangent space at q_ref.  The chord diameter is then approximately:
           delta ≈ 2 * sqrt(1 - r^2)   ... but this under-estimates.

        Simplest valid bound using min-dot geometry:
        Each halfspace H_k confines the arc-distance from q_ref to at most
        pi/2 + arcsin(n_k^T q_ref) = arccos(-n_k^T q_ref). But this is loose.

        Instead we use: for the TIGHTEST constraint n_k whose boundary is closest
        to q_ref (smallest n_k^T q_ref), the feasible region is roughly a cap of
        arc-radius pi/2 (bounded by that constraint in the worst case).

        Practical robust estimate:  each SB-split that added normal n_k effectively
        bisects a cap of radius ~pi/2 → half-cap ~pi/4 etc.  Approximate by:
           delta = pi / 2^(d/2)   where d = number of SB-splits (depth beyond d_init)
        But we don't track SB vs octant split type here.

        FINAL approach: the arc-radius of the feasible region is bounded by the
        minimum arc-distance from q_ref to ANY constraint boundary:
           theta = min_k arcsin(n_k^T q_ref)   (distance to boundary in DEGREES)
        Wait, arcsin(n_k^T q_ref) gives the arc-distance from q_ref to the boundary
        only when n_k^T q_ref is small (near boundary).  For large n_k^T q_ref
        the boundary is far away, the halfspace is not tight, and arcsin is large.

        Correct formula: arc-distance from q_ref to boundary {n_k^T q = 0} on S^3
        is arccos(n_k^T q_ref) if q_ref is normalised (arc to nearest boundary point).
        Feasible region extends at most pi/2 - arccos(n_k^T q_ref) beyond q_ref
        away from boundary... NO.

        Simple and correct:
        The feasible set within H_k is the spherical cap {q: n_k^T q >= 0}.
        Any q in this cap satisfies n_k^T q >= 0, so n_k^T (q - q_ref) >= -n_k^T q_ref.
        Thus ||q - q_ref||^2 <= 2 - 2*q^T q_ref <= 2 (trivially).
        A tighter bound: ||q - q_ref||^2 = 2 - 2 q_ref^T q.
        Since q_ref^T q >= -1 always, this gives chord <= 2.
        For the constraint n_k^T q >= 0: by the Cauchy-Schwarz argument, the minimum
        of q_ref^T q subject to ||q||=1, n_k^T q >= 0 is achieved when q is in the
        boundary plane and maximally anti-aligned with q_ref.  This minimum is:
           min q_ref^T q  s.t. ||q||=1, n_k^T q >= 0
           = -sqrt(1 - (n_k^T q_ref)^2)   (project q_ref onto boundary, take antipode)
        Therefore the maximum chord distance within H_k from q_ref is:
           delta_k = sqrt(2 + 2*sqrt(1 - (n_k^T q_ref)^2))
                   = 2*sqrt((1 + sqrt(1 - c_k^2)) / 2)   where c_k = n_k^T q_ref
        Taking the minimum over all constraints:
           delta = min_k delta_k = min_k 2*sqrt((1 + sqrt(1 - c_k^2)) / 2)
        """
        q = np.asarray(q_ref, float)
        q = q / np.linalg.norm(q)
        if len(self.normals) == 0:
            return 2.0
        dots = np.clip(self._A @ q, -1.0, 1.0)   # c_k = n_k^T q_ref in [-1,1]
        # delta_k = 2 * sqrt((1 + sqrt(1 - c_k^2)) / 2)
        # = 2 * cos(arccos(c_k) / 2)  (half-angle formula: cos(t/2) = sqrt((1+cos t)/2))
        # where t = arccos(c_k) = arc from q_ref to boundary
        # This is a decreasing function of c_k: c_k=0 → delta=sqrt(2), c_k=1 → delta=0
        delta_per = 2.0 * np.sqrt((1.0 + np.sqrt(np.maximum(0, 1.0 - dots**2))) / 2.0)
        return float(np.min(delta_per))

    def constrained_ub(self, K: np.ndarray, tol: float = 1e-8,
                        return_q: bool = False):
        """Upper bound: max_{q in CS} q^T K q.

        Exact via face enumeration (mirrors Fortran constrained_upper_flat):
        (i) unconstrained max, (ii) each constraint face (n-1 dim eigen),
        (iii) each pair of faces (edge), (iv) each triple (vertex).

        If return_q=True, returns (val, q_opt) instead of val.
        """
        A = self._A
        k = len(self.normals)

        lam, V = np.linalg.eigh(K)
        best = -np.inf
        best_q = V[:, -1].copy()

        def _feasible(q: np.ndarray) -> bool:
            if k == 0:
                return True
            return bool(np.all(A @ q >= -tol))

        def _try(q: np.ndarray) -> None:
            nonlocal best, best_q
            nrm = np.linalg.norm(q)
            if nrm < 1e-13:
                return
            q = q / nrm
            if _feasible(q):
                v = float(q @ K @ q)
                if v > best:
                    best = v
                    best_q = q.copy()

        # (i) unconstrained max (both signs)
        _try(V[:, -1])
        _try(-V[:, -1])
        if best >= lam[-1] - tol:
            return (lam[-1], best_q) if return_q else lam[-1]

        # (ii-iv) face / edge / vertex enumeration
        for r in range(1, min(k + 1, 4)):
            for idx in combinations(range(k), r):
                Ar = A[list(idx), :]
                _, sv, Vt = np.linalg.svd(Ar, full_matrices=True)
                rank = int(np.sum(sv > tol * max(sv[0], 1e-15)))
                if rank < r:
                    continue
                P = Vt[rank:, :].T            # (4, 4-rank) null space
                if P.shape[1] == 0:
                    continue
                Kp = P.T @ K @ P
                _, Vp = np.linalg.eigh(Kp)
                for sgn in (1, -1):
                    _try(sgn * (P @ Vp[:, -1]))
                if best >= lam[-1] - tol:
                    return (lam[-1], best_q) if return_q else lam[-1]

        val = best if best > -np.inf else float(lam[-1])
        return (val, best_q) if return_q else val


# ── LAP ───────────────────────────────────────────────────────────────────────

def lap_maximize(Fa: np.ndarray) -> tuple[np.ndarray, float]:
    """Maximize sum_i Fa[i, perm[i]].  Returns (perm, val)."""
    if Fa.size == 0:
        return np.array([], dtype=int), 0.0
    n = Fa.shape[0]
    # Fast brute-force for small n (avoids scipy overhead)
    if n <= 7:
        best_val = -np.inf
        best_perm = list(range(n))
        for perm in permutations(range(n)):
            val = sum(Fa[i, perm[i]] for i in range(n))
            if val > best_val:
                best_val = val
                best_perm = list(perm)
        return np.array(best_perm, dtype=int), best_val
    rows, cols = linear_sum_assignment(-Fa)
    perm = cols[rows.argsort()]
    return perm, float(Fa[rows, cols].sum())


# ── Result ────────────────────────────────────────────────────────────────────

@dataclass
class BBResult:
    val: float = -np.inf
    perm: Optional[np.ndarray] = None
    q_opt: Optional[np.ndarray] = None
    n_nodes: int = 0
    elapsed: float = 0.0


# ── DFS frame ─────────────────────────────────────────────────────────────────

@dataclass
class Frame:
    CS: ConstraintSet
    so3_depth: int
    K_pref: np.ndarray
    rem_mols: tuple
    rem_pos: tuple
    perm: np.ndarray
    sigma_level: int
    # Fa[ia, ib] = constrained_ub(K[rem_mols[ia], rem_pos[ib]], CS)
    # None: CS changed after SO3 split, rebuild on first access.
    Fa: Optional[np.ndarray]


@dataclass
class CellFrame:
    """DFS frame for SO3Cell-based (16-way) branching."""
    cell: SO3Cell
    so3_depth: int
    K_pref: np.ndarray
    rem_mols: tuple
    rem_pos: tuple
    perm: np.ndarray
    sigma_level: int
    # Fa[ia, ib] = constrained_upper(K[rem_mols[ia], rem_pos[ib]], *cell.halfplanes(), r1, r2)
    # None: cell changed after SO3 split, rebuild on first access.
    Fa: Optional[np.ndarray]


# ── B&B ───────────────────────────────────────────────────────────────────────

class SO3BB:
    """Joint sigma-SO3 B&B for RMSD minimisation.

    Finds  max_{sigma bijection, R in SO(3)}  sum_i tr[R C_{i,sigma(i)}]
         = max_{sigma bijection, q unit}      sum_i q^T K[i, sigma(i)] q

    Parameters
    ----------
    K : (nmol, nmol, 4, 4) array
    d_init : int
        SO3 splits before sigma-branching (default 3 -> 8 octants).
    so3_budget : int
        Extra SO3 splits per sigma-level during sigma-DFS (default 0).
    d_conv : int
        Max SO3 depth before treating a SO3-leaf as converged (default 60).
    max_iter_ao : int
        Max iterations of alternating sigma-R per AO restart.
    n_ao_restarts : int
        Number of AO restarts with different starting q (default 1).
    """

    def __init__(self, K: np.ndarray, *, d_init: int = 0, so3_budget: int = 0,
                 d_conv: int = 60, max_iter_ao: int = 10000, n_ao_restarts: int = 1,
                 var_order: str = 'max_spread', use_hybrid_ub: bool = False,
                 A: np.ndarray = None, B: np.ndarray = None):
        assert K.ndim == 4 and K.shape[0] == K.shape[1] and K.shape[2] == K.shape[3] == 4
        self.K = K
        self.nmol = K.shape[0]
        self.d_init = d_init
        self.so3_budget = so3_budget
        self.d_conv = d_conv
        self.max_iter_ao = max_iter_ao
        self.n_ao_restarts = n_ao_restarts
        self.var_order = var_order  # 'fixed' | 'max_spread' | 'max_max'
        self.use_hybrid_ub = use_hybrid_ub
        # Precompute spectral norms ||K[i,j]||_2  (used in q-coupled Lipschitz UB)
        nm = K.shape[0]
        self._S = np.empty((nm, nm))
        for i in range(nm):
            for j in range(nm):
                self._S[i, j] = float(np.linalg.eigvalsh(K[i, j])[-1])
        # Optional atom coordinates for lower-bound pruning (C++ calculate_lower_graph)
        if A is not None and B is not None:
            self._A = np.asarray(A, float)   # (n, 3)
            self._B = np.asarray(B, float)   # (n, 3)
            self._B_norms = np.linalg.norm(self._B, axis=1)  # (n,)
            self._A_norms = np.linalg.norm(self._A, axis=1)  # (n,)
            self._sum_sq = float(np.sum(self._A**2) + np.sum(self._B**2))
            # sum_sq_ij[i,j] = ||A[i]||^2 + ||B[j]||^2  (used in per-atom LB)
            self._sum_sq_ij = (self._A_norms**2)[:, np.newaxis] + (self._B_norms**2)[np.newaxis, :]
        else:
            self._A = None
            self._B = None
            self._B_norms = None
            self._A_norms = None
            self._sum_sq = None
            self._sum_sq_ij = None

    # ── helpers ────────────────────────────────────────────────────────────────

    @staticmethod
    def _quaternion_to_rotation(q: np.ndarray) -> np.ndarray:
        """Unit quaternion [w, x, y, z] → 3×3 rotation matrix."""
        w, x, y, z = q
        return np.array([
            [1 - 2*(y*y + z*z),     2*(x*y - z*w),     2*(x*z + y*w)],
            [    2*(x*y + z*w), 1 - 2*(x*x + z*z),     2*(y*z - x*w)],
            [    2*(x*z - y*w),     2*(y*z + x*w), 1 - 2*(x*x + y*y)],
        ])

    @staticmethod
    def _kbest_lap(M: np.ndarray, K: int) -> tuple[list, list]:
        """K-best LAP: returns (costs, cols) of K cheapest assignments by cost.

        For n <= 7 enumerates all n! permutations (exact).
        For n > 7 uses an edge-exclusion frontier (Murty-style).
        """
        import heapq as _hq
        from itertools import permutations as _perms
        from scipy.optimize import linear_sum_assignment as _lap
        n = M.shape[0]
        if K <= 0:
            return [], []
        if n <= 7:
            entries = sorted(
                (float(sum(M[i, p[i]] for i in range(n))), list(p))
                for p in _perms(range(n))
            )
            K_eff = min(K, len(entries))
            return (
                [e[0] for e in entries[:K_eff]],
                [np.array(e[1], dtype=int) for e in entries[:K_eff]],
            )
        # Frontier approach for larger n
        _r, col1 = _lap(M)
        cost1 = float(M[_r, col1].sum())
        best_costs = [cost1]
        best_cols  = [col1.copy()]
        if K == 1:
            return best_costs, best_cols
        frontier: list = []
        seen = {tuple(col1)}
        for i in range(n):
            M2 = M.copy()
            M2[i, int(col1[i])] = np.inf
            r2, c2 = _lap(M2)
            cost2 = float(M2[r2, c2].sum())
            c2t = tuple(c2)
            if c2t not in seen:
                _hq.heappush(frontier, (cost2, c2t, frozenset([(i, int(col1[i]))])))
        while len(best_costs) < K and frontier:
            ck, ckt, excl = _hq.heappop(frontier)
            if ckt in seen:
                continue
            seen.add(ckt)
            ck_arr = np.array(ckt, dtype=int)
            best_costs.append(ck)
            best_cols.append(ck_arr)
            for i in range(n):
                edge = (i, int(ck_arr[i]))
                if edge not in excl:
                    new_excl = excl | {edge}
                    M3 = M.copy()
                    for ei, ej in new_excl:
                        M3[ei, ej] = np.inf
                    r3, c3 = _lap(M3)
                    cost3 = float(M3[r3, c3].sum())
                    c3t = tuple(c3)
                    if c3t not in seen:
                        _hq.heappush(frontier, (cost3, c3t, new_excl))
        return best_costs, best_cols

    def _lower_bound_sum(self, q0c: np.ndarray, child_diam: float) -> float:
        """Lower bound on sum of squared distances over SO(3) cube (C++ calculate_lower_graph).

        M[i,j] = max(0, ||A[j] - R*B[i]|| - gamma_i)^2
        LB = LAP_min(M)   where R = rotation at cube center q0c
        """
        from scipy.optimize import linear_sum_assignment
        R = SO3BB._quaternion_to_rotation(q0c)      # 3×3
        RB = self._B @ R.T                           # (n, 3)
        gamma = 2.0 * np.sin(min(np.sqrt(3) * child_diam / 2.0, np.pi / 2.0)) \
                * self._B_norms                      # (n,)
        # diff[i,j] = A[j] - R*B[i],  dist[i,j] = ||diff[i,j]||
        diff = self._A[np.newaxis, :, :] - RB[:, np.newaxis, :]  # (n, n, 3)
        dist = np.linalg.norm(diff, axis=2)          # (n, n)
        M = np.maximum(0.0, dist - gamma[:, np.newaxis]) ** 2
        row, col = linear_sum_assignment(M)
        return float(M[row, col].sum())

    def _K_full(self, perm: np.ndarray) -> np.ndarray:
        return sum(self.K[i, int(perm[i])] for i in range(self.nmol))

    def _build_fa(self, rem_mols: tuple, rem_pos: tuple,
                  CS: ConstraintSet) -> np.ndarray:
        """Build Fa[ia,ib] = constrained_ub(K[rem_mols[ia], rem_pos[ib]], CS).

        Called only when CS changes (after SO3 split).  During sigma-DFS
        the same Fa is propagated by row/column deletion.
        """
        nm, np_ = len(rem_mols), len(rem_pos)
        Fa = np.empty((nm, np_))
        for ia, m in enumerate(rem_mols):
            for ib, p in enumerate(rem_pos):
                Fa[ia, ib] = CS.constrained_ub(self.K[m, p])
        return Fa

    def _build_fa_cell(self, rem_mols: tuple, rem_pos: tuple,
                       cell: SO3Cell) -> np.ndarray:
        """Build Fa[ia,ib] = constrained_upper(K[rem_mols[ia], rem_pos[ib]], cell).

        Uses the 16-way SO3Cell halfplane + radial constraint representation.
        Called only when cell changes (after SO3 split).
        """
        nm, np_ = len(rem_mols), len(rem_pos)
        Fa = np.empty((nm, np_))
        hps = cell.halfplanes()   # (x1, x1p, x2, x2p, x3, x3p)
        r1, r2 = cell.r1, cell.r2
        for ia, m in enumerate(rem_mols):
            for ib, p in enumerate(rem_pos):
                Fa[ia, ib] = constrained_upper(self.K[m, p], *hps, r1, r2)
        return Fa

    def _cu_cell(self, K: np.ndarray, cell: SO3Cell) -> float:
        """constrained_upper(K, cell) as a float."""
        hps = cell.halfplanes()
        return float(constrained_upper(K, *hps, cell.r1, cell.r2))

    def q_coupled_ub(self, rem_mols: tuple, rem_pos: tuple,
                     CS: ConstraintSet, q_ref: np.ndarray) -> float:
        """Lipschitz-corrected q-coupled upper bound.

        Derivation:
          val*(CS) = max_{q in CS, sigma} sum_i q^T K[i,sigma(i)] q
                   <= LAP(C(q_ref))  +  2*delta * LAP(S)
          where
            C(q_ref)[i,j] = q_ref^T K[i,j] q_ref   (q_ref-fixed costs)
            S[i,j]        = ||K[i,j]||_2            (spectral norm, precomputed)
            delta         = chord radius of CS from q_ref
            LAP           = maximum-weight bipartite matching

        This is a valid upper bound.  It is tighter than UB_LAP when delta is
        small (deep SO3 node) and q_ref is close to the true optimum.
        """
        if not rem_mols:
            return 0.0
        q = np.asarray(q_ref, float)
        q = q / np.linalg.norm(q)
        delta = CS.radius(q)

        # C(q_ref)[ia, ib] = q^T K[rem_mols[ia], rem_pos[ib]] q
        C_ref = np.array([[float(q @ self.K[m, p] @ q)
                           for p in rem_pos] for m in rem_mols])
        _, lap_c = lap_maximize(C_ref)

        # S[ia, ib] = ||K[rem_mols[ia], rem_pos[ib]]||_2  (from precomputed table)
        S_rem = np.array([[self._S[m, p] for p in rem_pos] for m in rem_mols])
        _, lap_s = lap_maximize(S_rem)

        return float(lap_c + 2.0 * delta * lap_s)

    def _so3_split(self, fr: Frame, q_ref: np.ndarray
                   ) -> tuple[Frame, Frame]:
        """Split SO3 region.  Children have Fa=None (CS changed, rebuild lazily)."""
        d = fr.so3_depth
        if d < self.d_init:
            axis = d % 3 + 1          # cycles q_1, q_2, q_3
            CS_L = fr.CS.octant_split(axis, True)
            CS_R = fr.CS.octant_split(axis, False)
        else:
            CS_L, CS_R = fr.CS.sb_split(q_ref)

        def _child(cs: ConstraintSet) -> Frame:
            return Frame(CS=cs, so3_depth=d + 1,
                         K_pref=fr.K_pref, rem_mols=fr.rem_mols,
                         rem_pos=fr.rem_pos, perm=fr.perm,
                         sigma_level=fr.sigma_level, Fa=None)
        return _child(CS_L), _child(CS_R)

    # ── warmstart ──────────────────────────────────────────────────────────────

    def warmstart_ao(self) -> tuple[float, np.ndarray, np.ndarray]:
        """Alternating sigma-R optimisation warmstart.

        Returns (val_best, perm_best, q_best).
        """
        nmol = self.nmol
        mols = list(range(nmol))
        pos  = list(range(nmol))

        CS_hem = ConstraintSet.hemisphere()
        Fa0 = self._build_fa(tuple(mols), tuple(pos), CS_hem)
        perm0, _ = lap_maximize(Fa0)
        lam0, V0 = np.linalg.eigh(self._K_full(perm0))

        q_starts = [V0[:, -1]] + [V0[:, i] for i in range(4)]
        if self.n_ao_restarts > 1:
            rng = np.random.default_rng()
            for _ in range(self.n_ao_restarts - 1):
                qr = rng.standard_normal(4)
                if qr[0] < 0:
                    qr = -qr
                q_starts.append(qr / np.linalg.norm(qr))

        val_best = float(lam0[-1])
        perm_best = perm0.copy()
        q_best = V0[:, -1].copy()

        for q0 in q_starts:
            if q0[0] < 0:
                q0 = -q0
            q = q0 / np.linalg.norm(q0)
            val_prev = -np.inf
            p_cur = perm0
            for _ in range(self.max_iter_ao):
                Fa = np.array([[float(q @ self.K[m, p] @ q)
                                for p in pos] for m in mols])
                p_cur, _ = lap_maximize(Fa)
                lam, V = np.linalg.eigh(self._K_full(p_cur))
                q = V[:, -1]
                val = float(lam[-1])
                if val > val_best:
                    val_best = val
                    perm_best = p_cur.copy()
                    q_best = q.copy()
                if val - val_prev < 1e-10:
                    break
                val_prev = val

        return val_best, perm_best, q_best

    # ── DFS B&B (SO3Cell 16-way split) ────────────────────────────────────────

    def solve(self, verbose: bool = False) -> BBResult:
        """Joint sigma-SO3 B&B using SO3Cell 16-way splitting.

        Each SO3 split uses SO3Cell.children() (3 Stern-Brocot pairs + 1 radial
        = 16 children).  constrained_upper() from constrained_rotation.py gives
        tighter per-cell UBs than the flat halfspace approach.

        Initial cells: SO3Cell.root_cells() (8 octant cells), equivalent to the
        old d_init=3 octant-split initialisation.
        """
        t0 = time.perf_counter()
        nmol = self.nmol
        result = BBResult()

        # Warmstart
        val_best, perm_best, q_best = self.warmstart_ao()
        result.val = val_best
        result.perm = perm_best.copy()
        result.q_opt = q_best.copy()
        if verbose:
            print(f"[warmstart] val={val_best:.6f}  perm={perm_best}", flush=True)

        all_mols = tuple(range(nmol))
        all_pos  = tuple(range(nmol))
        perm0    = np.full(nmol, -1, dtype=int)

        # Initial stack: 8 root cells covering all of SO(3)
        stack = []
        for root_cell in SO3Cell.root_cells():
            Fa = self._build_fa_cell(all_mols, all_pos, root_cell)
            stack.append(CellFrame(
                cell=root_cell, so3_depth=0, K_pref=np.zeros((4, 4)),
                rem_mols=all_mols, rem_pos=all_pos,
                perm=perm0, sigma_level=0, Fa=Fa))

        n_nodes = 0

        while stack:
            fr = stack.pop()
            n_nodes += 1

            sigma_level = fr.sigma_level
            rem_mols    = fr.rem_mols
            rem_pos     = fr.rem_pos

            # Lazy Fa rebuild after SO3 split
            if fr.Fa is None:
                fr.Fa = self._build_fa_cell(rem_mols, rem_pos, fr.cell)

            # Compute UB = cu_prefix + LAP_rem
            cu_pref = (self._cu_cell(fr.K_pref, fr.cell)
                       if sigma_level > 0 else 0.0)
            if rem_mols:
                _, xL_rem = lap_maximize(fr.Fa)
                ub = cu_pref + xL_rem
            else:
                ub = cu_pref

            if ub <= result.val + 1e-10:
                continue   # prune

            # ── Branching decision ───────────────────────────────────────────
            so3_thresh = self.d_init + self.so3_budget * sigma_level

            if fr.so3_depth < so3_thresh and rem_mols:
                # Phase 1 / budget: 16-way SO3 split.
                for child_cell in fr.cell.children():
                    stack.append(CellFrame(
                        cell=child_cell, so3_depth=fr.so3_depth + 1,
                        K_pref=fr.K_pref, rem_mols=rem_mols,
                        rem_pos=rem_pos, perm=fr.perm,
                        sigma_level=sigma_level, Fa=None))

            elif rem_mols:
                # sigma-branch: assign the chosen molecule to each remaining position.
                # Fa propagates by row/column deletion (no constrained_upper rebuild).
                Fa = fr.Fa

                # Variable ordering: pick the most discriminating molecule first.
                if self.var_order == 'max_spread':
                    mol_idx = int(np.argmax(Fa.max(axis=1) - Fa.min(axis=1)))
                elif self.var_order == 'max_max':
                    mol_idx = int(np.argmax(Fa.max(axis=1)))
                else:                       # 'fixed': always rem_mols[0]
                    mol_idx = 0

                mol = rem_mols[mol_idx]
                rem_mols_next = tuple(m for m in rem_mols if m != mol)
                Fa_no_mol = np.delete(Fa, mol_idx, axis=0)

                for ib, pos in enumerate(rem_pos):
                    rem_pos_next = tuple(p for p in rem_pos if p != pos)
                    perm_next = fr.perm.copy()
                    perm_next[mol] = pos
                    Fa_next = np.delete(Fa_no_mol, ib, axis=1)
                    stack.append(CellFrame(
                        cell=fr.cell, so3_depth=fr.so3_depth,
                        K_pref=fr.K_pref + self.K[mol, pos],
                        rem_mols=rem_mols_next,
                        rem_pos=rem_pos_next,
                        perm=perm_next,
                        sigma_level=sigma_level + 1,
                        Fa=Fa_next))

            else:
                # sigma-leaf: exact max eigenvalue for this permutation.
                # cu_pref <= val_leaf always, so result.val is updated and we prune.
                lam, V = np.linalg.eigh(fr.K_pref)
                val_leaf = float(lam[-1])

                if val_leaf > result.val:
                    result.val   = val_leaf
                    result.perm  = fr.perm.copy()
                    result.q_opt = V[:, -1].copy()
                    q_best = result.q_opt.copy()
                    if verbose:
                        print(f"[update] val={val_leaf:.6f}  nodes={n_nodes}",
                              flush=True)

        result.n_nodes = n_nodes
        result.elapsed = time.perf_counter() - t0
        return result

    def solve_flat(self, verbose: bool = False) -> BBResult:
        """Joint sigma-SO3 B&B using flat halfspace (ConstraintSet) splitting.

        Legacy version of solve() using octant splits + SB splits.
        Kept for comparison and backward compatibility.
        """
        t0 = time.perf_counter()
        nmol = self.nmol
        result = BBResult()

        val_best, perm_best, q_best = self.warmstart_ao()
        result.val = val_best
        result.perm = perm_best.copy()
        result.q_opt = q_best.copy()

        all_mols = tuple(range(nmol))
        all_pos  = tuple(range(nmol))
        perm0    = np.full(nmol, -1, dtype=int)

        CS_hem = ConstraintSet.hemisphere()
        Fa_init = self._build_fa(all_mols, all_pos, CS_hem)

        stack = [Frame(CS=CS_hem, so3_depth=0, K_pref=np.zeros((4, 4)),
                       rem_mols=all_mols, rem_pos=all_pos,
                       perm=perm0, sigma_level=0, Fa=Fa_init)]

        n_nodes = 0

        while stack:
            fr = stack.pop()
            n_nodes += 1

            sigma_level = fr.sigma_level
            rem_mols    = fr.rem_mols
            rem_pos     = fr.rem_pos

            if fr.Fa is None:
                fr.Fa = self._build_fa(rem_mols, rem_pos, fr.CS)

            cu_pref = (fr.CS.constrained_ub(fr.K_pref)
                       if sigma_level > 0 else 0.0)
            if rem_mols:
                _, xL_rem = lap_maximize(fr.Fa)
                ub = cu_pref + xL_rem
            else:
                ub = cu_pref

            if ub <= result.val + 1e-10:
                continue

            so3_thresh = 3 + self.so3_budget * sigma_level  # always d_init=3 for flat

            if fr.so3_depth < so3_thresh and rem_mols:
                cL, cR = self._so3_split(fr, q_best)
                stack.append(cR)
                stack.append(cL)
            elif rem_mols:
                Fa = fr.Fa
                if self.var_order == 'max_spread':
                    mol_idx = int(np.argmax(Fa.max(axis=1) - Fa.min(axis=1)))
                elif self.var_order == 'max_max':
                    mol_idx = int(np.argmax(Fa.max(axis=1)))
                else:
                    mol_idx = 0
                mol = rem_mols[mol_idx]
                rem_mols_next = tuple(m for m in rem_mols if m != mol)
                Fa_no_mol = np.delete(Fa, mol_idx, axis=0)
                for ib, pos in enumerate(rem_pos):
                    rem_pos_next = tuple(p for p in rem_pos if p != pos)
                    perm_next = fr.perm.copy()
                    perm_next[mol] = pos
                    stack.append(Frame(
                        CS=fr.CS, so3_depth=fr.so3_depth,
                        K_pref=fr.K_pref + self.K[mol, pos],
                        rem_mols=rem_mols_next,
                        rem_pos=rem_pos_next,
                        perm=perm_next,
                        sigma_level=sigma_level + 1,
                        Fa=np.delete(Fa_no_mol, ib, axis=1)))
            else:
                lam, V = np.linalg.eigh(fr.K_pref)
                val_leaf = float(lam[-1])
                if val_leaf > result.val:
                    result.val   = val_leaf
                    result.perm  = fr.perm.copy()
                    result.q_opt = V[:, -1].copy()
                    q_best = result.q_opt.copy()

        result.n_nodes = n_nodes
        result.elapsed = time.perf_counter() - t0
        return result

    # ── Pure SO3 B&B (IsometryOpt style with constrained_ub LB) ───────────────

    def solve_so3_pure(self, verbose: bool = False,
                       d_conv: int | None = None) -> BBResult:
        """Pure SO3 B&B.  No explicit sigma enumeration.

        Algorithm
        ---------
        UB per node = LAP(Fa)  where Fa[i,j] = constrained_ub(K[i,j], CS).

        Branching uses TRIPLET SB splits: each round consists of 3 consecutive
        SB splits along n1, n2, n3 that are mutually orthogonal (n1 = q_ao,
        n2/n3 from Gram-Schmidt).  After each triplet the cell diameter halves,
        so constrained_ub per pair converges geometrically to the value at
        q_ao.  This fixes the flat-UB problem seen with single SB splits.

        Early termination per node:
          prune     : UB <= result.val + eps          (standard)
          leaf      : so3_depth >= d_conv              (depth cap)
          converged : sigma_stable AND gap_closed
                      AND val_ao >= result.val - eps   (this CS is solved)
        """
        t0 = time.perf_counter()
        nmol = self.nmol
        result = BBResult()
        dc = self.d_conv if d_conv is None else d_conv

        val_best, perm_best, q_best = self.warmstart_ao()
        result.val = val_best
        result.perm = perm_best.copy()
        result.q_opt = q_best.copy()
        if verbose:
            print(f"[warmstart] val={val_best:.6f}  perm={perm_best}", flush=True)

        all_mols = tuple(range(nmol))
        all_pos  = tuple(range(nmol))

        def _orthonormal_complement(n: np.ndarray) -> list:
            """Return 3 unit vectors in R^4 orthogonal to n (and each other)."""
            n = np.asarray(n, float) / np.linalg.norm(n)
            vecs = []
            for i in range(4):
                v = np.eye(4)[i].copy()
                v -= n * float(np.dot(n, v))
                for u in vecs:
                    v -= u * float(np.dot(u, v))
                nrm = float(np.linalg.norm(v))
                if nrm > 1e-10:
                    vecs.append(v / nrm)
                if len(vecs) == 3:
                    break
            return vecs

        @dataclass
        class _Frame:
            CS: ConstraintSet
            so3_depth: int
            Fa: Optional[np.ndarray] = None
            split_dirs: list = field(default_factory=list)

        def q_in_cs(cs: ConstraintSet, q_hint: np.ndarray) -> np.ndarray:
            q = np.asarray(q_hint, float).copy()
            q /= np.linalg.norm(q)
            for _ in range(20):
                if cs.contains(q):
                    return q
                dots = cs._A @ q
                worst = int(np.argmin(dots))
                n_w = cs.normals[worst]
                q = q - 2.0 * np.dot(n_w, q) * n_w
                q /= np.linalg.norm(q)
            K_id = np.eye(4)
            _, q_fb = cs.constrained_ub(K_id, return_q=True)
            return q_fb

        CS_hem = ConstraintSet.hemisphere()
        stack = [_Frame(CS=CS_hem, so3_depth=0,
                        Fa=self._build_fa(all_mols, all_pos, CS_hem))]
        n_nodes = 0
        max_nodes = 200000

        while stack and n_nodes < max_nodes:
            fr = stack.pop()
            n_nodes += 1

            if fr.Fa is None:
                fr.Fa = self._build_fa(all_mols, all_pos, fr.CS)

            sigma_hint, ub = lap_maximize(fr.Fa)
            if ub <= result.val + 1e-10:
                continue

            q = q_best if fr.CS.contains(q_best) else q_in_cs(fr.CS, q_best)

            # Seed val_ao from the already-known best sigma (result.perm).
            # This guarantees val_ao >= constrained_ub(K_sigma*, CS) which equals
            # val* whenever q* is in CS (e.g. the root hemisphere and the
            # optimal octant/SB cell).  Without this seed, the AO may converge
            # to a different sigma and miss the early-termination condition.
            K_best_sigma = self._K_full(result.perm)
            val_ao_seed, q_ao_seed = fr.CS.constrained_ub(K_best_sigma, return_q=True)
            val_ao = float(val_ao_seed)
            sigma_ao = result.perm.copy()
            q_ao = q_ao_seed.copy()

            prev_sigma = None
            sigma_stable = False
            gap_closed   = False
            for _ao in range(self.max_iter_ao):
                Fq = np.array([[float(q @ self.K[m, p] @ q)
                                for p in all_pos] for m in all_mols])
                sigma_new, _ = lap_maximize(Fq)
                K_new = sum(self.K[m, int(sigma_new[m])] for m in all_mols)
                cu_new, q_new = fr.CS.constrained_ub(K_new, return_q=True)
                if cu_new > val_ao:
                    val_ao = cu_new
                    sigma_ao = sigma_new.copy()
                    q_ao = q_new.copy()
                sigma_stable = (prev_sigma is not None and
                                np.array_equal(sigma_new, prev_sigma))
                lam_new = float(np.linalg.eigvalsh(K_new)[-1])
                gap_closed   = abs(cu_new - lam_new) < 1e-6
                q = q_new
                prev_sigma = sigma_new.copy()
                if sigma_stable and gap_closed:
                    break

            if val_ao > result.val:
                result.val   = val_ao
                result.perm  = sigma_ao.copy()
                result.q_opt = q_ao.copy()
                q_best = q_ao.copy()
                if verbose:
                    print(f"[update] val={val_ao:.6f}  nodes={n_nodes}", flush=True)

            if ub <= result.val + 1e-10:
                continue

            if fr.so3_depth >= dc:
                continue

            # Early terminate when AO has found the global best in this CS.
            # Sound: val_ao = constrained_ub(K_sigma_ao, CS) ≤ max_eig(K_sigma_ao)
            # ≤ val* = result.val.  So val_ao >= result.val - eps means val_ao ≈ val*,
            # and no sigma in CS can exceed the already-known global best.
            if val_ao >= result.val - 1e-8:
                continue

            # Branch SO3.  After d_init octant splits, use TRIPLET SB splits:
            # three consecutive SB splits along mutually orthogonal directions
            # so the cell diameter halves each triplet (geometric convergence).
            if fr.so3_depth < self.d_init:
                axis = fr.so3_depth % 3 + 1
                CS_L = fr.CS.octant_split(axis, True)
                CS_R = fr.CS.octant_split(axis, False)
                stack.append(_Frame(CS=CS_R, so3_depth=fr.so3_depth + 1))
                stack.append(_Frame(CS=CS_L, so3_depth=fr.so3_depth + 1))
            else:
                if not fr.split_dirs:
                    # Start new triplet: orthogonal basis from q_ao
                    n1 = q_ao / np.linalg.norm(q_ao)
                    rest = _orthonormal_complement(n1)  # [n2, n3]
                    n_split = n1
                    remaining = rest[:2]
                else:
                    n_split = fr.split_dirs[0]
                    remaining = fr.split_dirs[1:]

                CS_L, CS_R = fr.CS.sb_split(n_split)
                stack.append(_Frame(CS=CS_R, so3_depth=fr.so3_depth + 1,
                                    split_dirs=list(remaining)))
                stack.append(_Frame(CS=CS_L, so3_depth=fr.so3_depth + 1,
                                    split_dirs=list(remaining)))

        result.n_nodes = n_nodes
        result.elapsed = time.perf_counter() - t0
        return result

    # ── IsometryOpt-style B&B (Rodrigues cube + q-coupled UB) ─────────────────

    @staticmethod
    def _cap_ub(K: np.ndarray, n: np.ndarray, c: float,
                tol: float = 1e-10) -> float:
        """max_{||q||=1, q^T n >= c} q^T K q   (K: 4×4 sym, n: unit 4-vec, c in [0,1)).

        Computes constrained_ub for a spherical cap {q: q^T n >= c}.
        Uses direct max-eigvec check then TRP (Trust Region Problem) on boundary.
        """
        lam, V = np.linalg.eigh(K)
        v_max = V[:, -1]
        # Unconstrained max feasible?
        if abs(float(v_max @ n)) >= c - tol:
            return float(lam[-1])

        # TRP on boundary {q^T n = c, ||q||=1}:
        # q = c*n + sqrt(1-c^2)*u,  u ⊥ n, ||u||=1
        # q^T K q = c^2(n^T K n) + 2cs(n^T K u) + s^2(u^T K u)
        # max over u = TRP: max_{||w||=1} w^T (s^2 V3^T K V3) w + 2(cs V3^T K n)^T w
        s = np.sqrt(max(1.0 - c * c, 0.0))
        h_const = c * c * float(n @ K @ n)

        # Orthonormal basis of span(n)^perp via SVD
        _, _, Vt = np.linalg.svd(n.reshape(1, 4), full_matrices=True)
        V3 = Vt[1:, :].T          # (4, 3)

        A3 = s * s * (V3.T @ K @ V3)      # (3, 3)
        b3 = c * s * (V3.T @ (K @ n))     # (3,)

        d, Q = np.linalg.eigh(A3)
        h = Q.T @ b3

        d_max = d[-1]
        # Secular equation: phi(mu) = sum h_i^2/(mu-d_i)^2 = 1 for mu > d_max
        # Binary search with bracketing
        mu_lo = d_max + 1e-12
        mu_hi = d_max + float(np.linalg.norm(h)) + 1.0
        # Ensure phi(mu_hi) < 1
        for _ in range(60):
            phi = sum(h[i] ** 2 / (mu_hi - d[i]) ** 2 for i in range(3))
            if phi <= 1.0:
                break
            mu_hi *= 2.0

        for _ in range(60):
            mu_mid = 0.5 * (mu_lo + mu_hi)
            phi = sum(h[i] ** 2 / (mu_mid - d[i]) ** 2 for i in range(3))
            if phi > 1.0:
                mu_lo = mu_mid
            else:
                mu_hi = mu_mid

        mu = 0.5 * (mu_lo + mu_hi)
        val_bdy = h_const + mu + sum(h[i] ** 2 / (mu - d[i]) for i in range(3))
        return float(val_bdy)

    @staticmethod
    def _rodrigues_to_quaternion(r: np.ndarray) -> np.ndarray:
        """Rodrigues vector → unit quaternion (q[0] >= 0 hemisphere)."""
        theta = float(np.linalg.norm(r))
        if theta < 1e-12:
            q = np.array([1., 0., 0., 0.])
        else:
            q = np.empty(4)
            q[0] = np.cos(theta / 2.0)
            q[1:] = np.sin(theta / 2.0) / theta * r
        if q[0] < 0:
            q = -q
        return q

    def _rodrigues_lap_ub(self, q0: np.ndarray, diameter: float) -> tuple[np.ndarray, float]:
        """q-coupled UB on val* for a Rodrigues cube.

        For any rotation in cube: q^T K[i,j] q <= q0^T K[i,j] q0 + 2*gamma*||K[i,j]||_2
        where gamma = 2*sin(min(sqrt(3)*diameter/2, pi/2)) is the max chord distance.
        LAP of this per-pair UB is a valid upper bound on val*(cube).
        """
        gamma = 2.0 * np.sin(min(np.sqrt(3) * diameter / 2.0, np.pi / 2.0))
        nm = self.nmol
        C0 = np.array([[float(q0 @ self.K[m, p] @ q0) for p in range(nm)]
                       for m in range(nm)])
        Fa = C0 + 2.0 * gamma * self._S
        return lap_maximize(Fa)

    def _local_ao(self, q_start: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        """Unconstrained AO from q_start. Returns (val, perm, q_opt)."""
        nmol = self.nmol
        mols = list(range(nmol))
        pos  = list(range(nmol))
        q = np.asarray(q_start, float).copy()
        if q[0] < 0:
            q = -q
        q /= np.linalg.norm(q)

        val_best = -np.inf
        perm_best = np.arange(nmol)
        q_best_local = q.copy()
        perm_prev = None

        for _ in range(self.max_iter_ao):
            Fq = np.array([[float(q @ self.K[m, p] @ q) for p in pos] for m in mols])
            perm, _ = lap_maximize(Fq)
            K_sum = sum(self.K[m, int(perm[m])] for m in mols)
            lam, V = np.linalg.eigh(K_sum)
            q_new = V[:, -1].copy()
            if q_new[0] < 0:
                q_new = -q_new
            val = float(lam[-1])
            if val > val_best:
                val_best = val
                perm_best = perm.copy()
                q_best_local = q_new.copy()
            # C++ local_AO_same_size convergence: stop when assignment unchanged
            if perm_prev is not None and np.array_equal(perm, perm_prev):
                break
            perm_prev = perm.copy()
            q = q_new
        return val_best, perm_best, q_best_local

    def solve_isometry_opt(self, verbose: bool = False,
                           max_iter: int = 1_000_000,
                           eps_diam: float = 0.1) -> BBResult:
        """IsometryOpt-style B&B ported to Python.

        Uses Rodrigues parametrization (3D ball of radius pi) for SO(3),
        8-way cube subdivision (IsometryOpt's divide()), and q-coupled
        Lipschitz UB.  Best-first search (priority queue by UB, descending).

        Termination is guaranteed by the leaf check: when child_diam < eps_diam
        the cube is treated as a leaf (AO is run from q0 and the cube is NOT
        subdivided further), so the search tree has bounded depth
        log2(pi/eps_diam) and always terminates.

        The q-coupled UB:
            Fa[i,j] = q0^T K[i,j] q0 + 2*gamma*||K[i,j]||_2
            gamma   = 2*sin(min(sqrt(3)*diam/2, pi/2))
        Far cubes are pruned once  2*gamma*LAP(S) < val* - val(q0).
        Near-q* cubes are explored until they reach the leaf threshold.
        """
        import heapq
        t0 = time.perf_counter()
        result = BBResult()

        lb_mode = self._A is not None
        if lb_mode:
            # C++-equivalent: identity warmstart (single AO from R=I)
            val_best, perm_best, q_best = self._local_ao(np.array([1., 0., 0., 0.]))
        else:
            val_best, perm_best, q_best = self.warmstart_ao()
        result.val  = val_best
        result.perm = perm_best.copy()
        result.q_opt = q_best.copy()
        if verbose:
            print(f"[warmstart] val={val_best:.6f}  perm={perm_best}", flush=True)

        nm = self.nmol

        counter = 0
        heap: list = []

        # LB mode: heap = (lb, counter, center, diam, ub)  min-heap by lb
        # UB mode: heap = (-ub, counter, center, diam)     max-heap by ub
        q0_root = SO3BB._rodrigues_to_quaternion(np.zeros(3))
        _, ub_root = self._rodrigues_lap_ub(q0_root, np.pi)
        if lb_mode:
            heapq.heappush(heap, (0.0, counter, np.zeros(3), np.pi, ub_root))
        else:
            if ub_root > result.val + 1e-10:
                heapq.heappush(heap, (-ub_root, counter, np.zeros(3), np.pi))
        counter += 1

        n_nodes = 0
        DIRECTIONS = np.array([[s1, s2, s3]
                                for s1 in (1., -1.)
                                for s2 in (1., -1.)
                                for s3 in (1., -1.)])  # 8 x 3

        while heap and n_nodes < max_iter:
            if lb_mode:
                lb_stored, _, center, diameter, ub_stored = heapq.heappop(heap)
                if ub_stored <= result.val + 1e-10:
                    continue   # UB stale
                best_sum_pop = self._sum_sq - 2.0 * result.val
                if lb_stored > best_sum_pop - 1e-10:
                    continue   # LB stale (best_sum tightened since push)
            else:
                neg_ub, _, center, diameter = heapq.heappop(heap)
                if -neg_ub <= result.val + 1e-10:
                    continue   # stale entry

            n_nodes += 1

            child_diam = diameter / 2.0
            child_centers = DIRECTIONS * child_diam + center[np.newaxis, :]

            q0s = np.array([SO3BB._rodrigues_to_quaternion(cc)
                            for cc in child_centers])  # (8, 4)
            C0s = np.einsum('kp,mnpq,kq->kmn', q0s, self.K, q0s)  # (8, nm, nm)
            gamma = 2.0 * np.sin(min(np.sqrt(3) * child_diam / 2.0, np.pi / 2.0))
            Fa_all = C0s + gamma * self._S   # (8, nm, nm); bound: max_{R∈CS} tr[R*C_ij] ≤ C0 + ||R-R0||_op*||A||||B|| ≤ C0 + gamma*S

            for k, cc in enumerate(child_centers):
                if float(np.linalg.norm(cc)) >= child_diam + np.pi:
                    continue

                Fa_c = Fa_all[k]
                perm_c, ub_c = lap_maximize(Fa_c)

                if ub_c <= result.val + 1e-10:
                    continue   # UB prune

                q0c = q0s[k]

                # LB prune + K-best Kabsch (IsometryOpt-style per-atom SSD lower bound)
                # M_lb[i,j] = max(0, ||R0c*A[i]-B[j]|| - gamma*||A[i]||)^2  (always >= 0)
                # lb_s = sum_i M_lb[i, sigma_s(i)] -> prune if lb_s > result_SSD.
                # (mobbrmsd_so3 is tighter than IsometryOpt via UB=C0+gamma*S vs C0+2*gamma*S)
                lb_child = 0.0
                if lb_mode:
                    import math as _math
                    child_depth = max(1, round(_math.log2(np.pi / child_diam)))
                    K_lb = child_depth

                    if K_lb > 0:
                        R_lb = SO3BB._quaternion_to_rotation(q0c)
                        RA_lb = self._A @ R_lb.T  # (nm, 3)
                        gamma_lb = gamma * self._A_norms  # (nm,)
                        diff_lb = self._B[np.newaxis, :, :] - RA_lb[:, np.newaxis, :]  # (nm, nm, 3)
                        dist_lb = np.linalg.norm(diff_lb, axis=2)  # (nm, nm)
                        # IsometryOpt bound: (d - gamma*||A||)^2  (tighter for d < ||B||+gamma*||A||/2)
                        M_iso = np.maximum(0.0, dist_lb - gamma_lb[:, np.newaxis]) ** 2
                        # mobbrmsd bound: d^2 - 2*gamma*||A||*||B||  (tighter for d > ||B||+gamma*||A||/2)
                        M_mobb = np.maximum(0.0, dist_lb**2 - 2.0 * gamma_lb[:, np.newaxis] * self._B_norms[np.newaxis, :])
                        # Combined: take element-wise max → valid LB tighter than either alone
                        M_lb = np.maximum(M_iso, M_mobb)
                        lb_costs, lb_cols = SO3BB._kbest_lap(M_lb, K_lb)

                        result_SSD = self._sum_sq - 2.0 * result.val
                        _pruned = False
                        for _s, (lb_s, col_s) in enumerate(zip(lb_costs, lb_cols)):
                            lb_s = float(lb_s)  # always >= 0
                            if lb_s > result_SSD - 1e-10:
                                _pruned = True
                                break
                            lb_child = lb_s
                            K_sigma_s = sum(self.K[i, int(col_s[i])] for i in range(nm))
                            lam_s, V_s = np.linalg.eigh(K_sigma_s)
                            val_s = float(lam_s[-1])
                            if val_s > result.val + 1e-10:
                                q_s = V_s[:, -1]
                                if q_s[0] < 0:
                                    q_s = -q_s
                                result.val  = val_s
                                result.perm = col_s.astype(int).copy()
                                result.q_opt = q_s
                                result_SSD = self._sum_sq - 2.0 * result.val
                                if verbose:
                                    print(f"[lb-kabsch] val={val_s:.6f}  nodes={n_nodes}",
                                          flush=True)
                                if ub_c <= result.val + 1e-10:
                                    _pruned = True
                                    break
                        if _pruned:
                            continue

                # --- leaf check: small cube → evaluate AO, do NOT subdivide ---
                if child_diam < eps_diam:
                    val_ao, perm_ao, q_ao = self._local_ao(q0c)
                    if val_ao > result.val:
                        result.val   = val_ao
                        result.perm  = perm_ao.copy()
                        result.q_opt = q_ao.copy()
                        if verbose:
                            print(f"[leaf] val={val_ao:.6f}  nodes={n_nodes}",
                                  flush=True)
                    continue  # do not subdivide further

                if lb_mode:
                    heapq.heappush(heap, (lb_child, counter, cc.copy(), child_diam, ub_c))
                else:
                    heapq.heappush(heap, (-ub_c, counter, cc.copy(), child_diam))
                counter += 1

        result.n_nodes = n_nodes
        result.elapsed = time.perf_counter() - t0
        return result

    # ── brute force ────────────────────────────────────────────────────────────

    def brute_force(self) -> BBResult:
        """O(n!) reference solution.  Practical for n <= 8."""
        t0 = time.perf_counter()
        best_val = -np.inf
        best_perm = None
        best_q = None
        for perm in permutations(range(self.nmol)):
            perm_arr = np.array(perm)
            lam, V = np.linalg.eigh(self._K_full(perm_arr))
            val = float(lam[-1])
            if val > best_val:
                best_val = val
                best_perm = perm_arr.copy()
                best_q = V[:, -1].copy()
        return BBResult(val=best_val, perm=best_perm, q_opt=best_q,
                        elapsed=time.perf_counter() - t0)


# ── quick self-test ───────────────────────────────────────────────────────────

if __name__ == "__main__":
    print("=== so3bb correctness test ===", flush=True)
    all_ok = True

    for nmol in [3, 4, 5, 6]:
        for seed in range(3):
            K = random_problem(nmol, seed=seed * 7 + nmol)
            bb = SO3BB(K, d_init=3, so3_budget=0, d_conv=40, n_ao_restarts=1)
            r  = bb.solve()
            ref = bb.brute_force()
            ok = abs(r.val - ref.val) < 1e-5
            status = "OK" if ok else "FAIL"
            print(f"  nmol={nmol} seed={seed}  bb={r.val:.5f}  bf={ref.val:.5f}"
                  f"  t={r.elapsed:.3f}s  nodes={r.n_nodes}  [{status}]",
                  flush=True)
            if not ok:
                all_ok = False

    print("=== so3bb timing (no brute-force reference) ===", flush=True)
    for nmol in [8, 10]:
        K = random_problem(nmol, seed=42)
        bb = SO3BB(K, d_init=3, so3_budget=0, d_conv=60, n_ao_restarts=1)
        r  = bb.solve()
        print(f"  nmol={nmol}  val={r.val:.5f}  t={r.elapsed:.3f}s  nodes={r.n_nodes}",
              flush=True)

    # ── q-coupled UB analysis ──────────────────────────────────────────────────
    print("\n=== q-coupled UB gap analysis ===", flush=True)
    print("Compare UB_LAP vs UB_hybrid at each B&B node (sample, nmol=8, seed=42)")
    print(flush=True)

    def _analyze_ub_gap(nmol=8, seed=42, max_nodes=5000):
        K = random_problem(nmol, seed=seed)
        bb = SO3BB(K, d_init=3, so3_budget=0, d_conv=60, n_ao_restarts=3)
        val_best, perm_best, q_best = bb.warmstart_ao()

        CS_hem = ConstraintSet.hemisphere()
        all_mols = tuple(range(nmol))
        all_pos  = tuple(range(nmol))
        Fa_init  = bb._build_fa(all_mols, all_pos, CS_hem)
        stack = [Frame(CS=CS_hem, so3_depth=0, K_pref=np.zeros((4, 4)),
                       rem_mols=all_mols, rem_pos=all_pos,
                       perm=np.full(nmol, -1, int), sigma_level=0, Fa=Fa_init)]

        # Collect (UB_LAP, UB_hybrid, sigma_level, so3_depth, delta)
        samples = []
        n_nodes = 0
        while stack and n_nodes < max_nodes:
            fr = stack.pop()
            n_nodes += 1
            if fr.Fa is None:
                fr.Fa = bb._build_fa(fr.rem_mols, fr.rem_pos, fr.CS)

            rem_mols = fr.rem_mols
            rem_pos  = fr.rem_pos
            cu_pref  = fr.CS.constrained_ub(fr.K_pref) if fr.sigma_level > 0 else 0.0

            if rem_mols:
                _, xL_rem = lap_maximize(fr.Fa)
                ub_lap = cu_pref + xL_rem
                ub_h   = cu_pref + bb.q_coupled_ub(rem_mols, rem_pos, fr.CS, q_best)
                delta  = fr.CS.radius(q_best)
                samples.append((ub_lap, ub_h, fr.sigma_level, fr.so3_depth, delta))

                if ub_lap <= val_best + 1e-10:
                    continue

                so3_thresh = bb.d_init
                if fr.so3_depth < so3_thresh:
                    cL, cR = bb._so3_split(fr, q_best)
                    stack.append(cR); stack.append(cL)
                else:
                    Fa = fr.Fa
                    mol_idx = int(np.argmax(Fa.max(axis=1) - Fa.min(axis=1)))
                    mol = rem_mols[mol_idx]
                    rem_mols_next = tuple(m for m in rem_mols if m != mol)
                    Fa_no_mol = np.delete(Fa, mol_idx, axis=0)
                    for ib, pos in enumerate(rem_pos):
                        perm_next = fr.perm.copy(); perm_next[mol] = pos
                        Fa_next = np.delete(Fa_no_mol, ib, axis=1)
                        stack.append(Frame(CS=fr.CS, so3_depth=fr.so3_depth,
                            K_pref=fr.K_pref + K[mol, pos],
                            rem_mols=rem_mols_next,
                            rem_pos=tuple(p for p in rem_pos if p != pos),
                            perm=perm_next, sigma_level=fr.sigma_level+1,
                            Fa=Fa_next))
            else:
                lam, V = np.linalg.eigh(fr.K_pref)
                vl = float(lam[-1])
                if vl > val_best:
                    val_best = vl; q_best = V[:,-1].copy()

        return samples, val_best

    samples, val_star = _analyze_ub_gap(nmol=8, seed=42)
    if samples:
        # Bucket by delta range
        import math
        buckets = {}
        hybrid_wins = 0
        for ub_lap, ub_h, slvl, sdepth, delta in samples:
            d_bucket = round(math.floor(math.log2(max(delta, 1e-9)) * 2) / 2)
            key = (slvl, d_bucket)
            if key not in buckets:
                buckets[key] = {'n': 0, 'lap_sum': 0, 'hyb_sum': 0, 'win': 0}
            b = buckets[key]
            b['n'] += 1
            b['lap_sum'] += ub_lap
            b['hyb_sum'] += ub_h
            if ub_h < ub_lap - 1e-6:
                hybrid_wins += 1
                b['win'] += 1

        print(f"  val* = {val_star:.5f}  (AO lower bound)")
        print(f"  total non-leaf nodes sampled: {len(samples)}")
        print(f"  nodes where UB_hybrid < UB_LAP: {hybrid_wins} ({100*hybrid_wins/len(samples):.1f}%)")
        print(f"\n  sigma_level | delta_bucket | n  | avg_lap/val* | avg_hyb/val* | win%")
        for key in sorted(buckets.keys()):
            slvl, db = key
            b = buckets[key]
            n = b['n']
            avg_lap = b['lap_sum'] / n / val_star
            avg_hyb = b['hyb_sum'] / n / val_star
            win_pct = 100 * b['win'] / n
            print(f"  sigma={slvl:2d}  delta~2^{db:.1f}  n={n:5d}  "
                  f"lap/v*={avg_lap:.3f}  hyb/v*={avg_hyb:.3f}  win={win_pct:.0f}%")

    print(flush=True)

    # ── timing comparison: baseline vs hybrid ─────────────────────────────────
    print("=== timing: baseline vs hybrid UB (nmol=8) ===", flush=True)
    for seed in range(5):
        K = random_problem(8, seed=seed * 13 + 1)
        bb0 = SO3BB(K, d_init=3, so3_budget=0, d_conv=60, n_ao_restarts=1,
                    use_hybrid_ub=False)
        bb1 = SO3BB(K, d_init=3, so3_budget=0, d_conv=60, n_ao_restarts=1,
                    use_hybrid_ub=True)
        r0 = bb0.solve()
        r1 = bb1.solve()
        ok = abs(r0.val - r1.val) < 1e-5
        print(f"  seed={seed}  baseline: nodes={r0.n_nodes:7d} t={r0.elapsed:.3f}s  "
              f"hybrid: nodes={r1.n_nodes:7d} t={r1.elapsed:.3f}s  "
              f"ratio={r0.n_nodes/max(r1.n_nodes,1):.2f}x  {'OK' if ok else 'FAIL'}",
              flush=True)

    sys.exit(0 if all_ok else 1)
