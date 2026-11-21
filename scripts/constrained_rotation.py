"""
constrained_rotation.py -- Python port of mod_constrained_rotation.f90.

Provides:
  constrained_upper(K, x1,x1p, x2,x2p, x3,x3p, r1, r2, tol) -> ub
    Exact upper bound on max_{q in CS} q^T K q, where CS is defined by:
      half-plane pairs (x1,x1'), (x2,x2'), (x3,x3') : {q : xi^T q >= 0}
      radial interval  (r1, r2)                       : {q : r1 <= |x|^2 <= r2}
    with |x|^2 = q[1]^2 + q[2]^2 + q[3]^2 = sin^2(theta/2).

  mobbrmsd_lb(K_arr, x1,x1p, x2,x2p, x3,x3p, r1, r2, sum_sq, tol) -> lb
    Exact mobbrmsd lower bound:
      lb = sum_sq - 2 * LAP_max(F)
    where F[i,j] = constrained_upper(K_arr[i,j], ...) for each atom pair.
"""
from __future__ import annotations
import numpy as np
from scipy.optimize import linear_sum_assignment

TOL_DEFAULT = 1e-10


# ── helpers ───────────────────────────────────────────────────────────────────

def _feasible(q: np.ndarray, constraints: np.ndarray, tol: float) -> bool:
    """True if c_k^T q >= -tol for all constraint rows c_k."""
    return bool(np.all(constraints @ q >= -tol))


def _qTKq(K: np.ndarray, q: np.ndarray) -> float:
    return float(q @ K @ q)


def _try_q(q_in: np.ndarray, K: np.ndarray, constraints: np.ndarray,
           tol: float, best: float) -> tuple[float, np.ndarray | None]:
    """Try both ±q_in; return updated (best, best_q)."""
    best_q = None
    for sgn in (1.0, -1.0):
        q = sgn * q_in
        if _feasible(q, constraints, tol):
            v = _qTKq(K, q)
            if v > best:
                best = v
                best_q = q.copy()
    return best, best_q


def _constraint_null_basis(c: np.ndarray, tol: float) -> np.ndarray | None:
    """
    Given unit vector c in R^4, return U (4,3) whose columns span c^perp
    and are orthonormal.  Uses the Householder construction from the Fortran.
    Returns None if c is too small.
    """
    nrm2 = float(c @ c)
    if nrm2 < tol * tol:
        return None
    v = c / np.sqrt(nrm2)
    # Householder: reflect e1 onto v (or -e1 depending on sign)
    sgn = 1.0 if v[0] >= 0.0 else -1.0
    v2 = v.copy()
    v2[0] += sgn
    v2nrm2 = float(v2 @ v2)
    # Build U(:,k) = e_{k+1} - (2 v2[k] / v2nrm2) * v2  for k=0,1,2
    # (The k-th standard basis vector in the last 3 coordinates)
    U = np.zeros((4, 3))
    for k in range(3):
        ek = np.zeros(4)
        ek[k + 1] = 1.0
        U[:, k] = ek - (2.0 * v2[k + 1] / v2nrm2) * v2
    return U


def _null2(ci: np.ndarray, cj: np.ndarray, tol: float) -> np.ndarray | None:
    """
    Orthonormal basis (4,2) for the null space of [ci, cj]^T in R^4.
    Returns None if rank < 2.
    """
    A = np.stack([ci, cj], axis=0)  # (2,4)
    _, s, Vt = np.linalg.svd(A, full_matrices=True)
    if len(s) < 1 or s[0] < tol:
        return None
    rank = int(np.sum(s > tol))
    if 4 - rank < 2:
        return None
    return Vt[rank:rank + 2, :].T  # Always (4,2)


def _null3(ci: np.ndarray, cj: np.ndarray, ck: np.ndarray,
           tol: float) -> np.ndarray | None:
    """
    Orthonormal null vector (4,) for [ci,cj,ck]^T in R^4.
    Returns None if rank < 3.
    """
    A = np.stack([ci, cj, ck], axis=0)  # (3,4)
    _, s, Vt = np.linalg.svd(A, full_matrices=True)
    rank = int(np.sum(s > tol))
    if 4 - rank < 1:
        return None
    return Vt[rank, :]  # first null vector


def _edge_candidate(K: np.ndarray, ci: np.ndarray, cj: np.ndarray,
                    tol: float) -> np.ndarray | None:
    """
    q on the intersection of constraints ci and cj that maximises q^T K q.
    Parametrises the intersection as q(t) = cos(t)*u + sin(t)*v and finds
    the sinusoidal maximum.
    """
    ns = _null2(ci, cj, tol)
    if ns is None:
        return None
    u, v = ns[:, 0], ns[:, 1]
    if float(u @ u) < 0.5:
        return None
    # f(t) = B*cos(2t) + C*sin(2t) + const
    # B = 0.5*(u^T K u - v^T K v),  C = u^T K v
    B_coef = 0.5 * (_qTKq(K, u) - _qTKq(K, v))
    C_coef = float(u @ K @ v)
    t_star = 0.5 * np.arctan2(C_coef, B_coef)
    q = np.cos(t_star) * u + np.sin(t_star) * v
    return q


def _vertex_candidate(ci: np.ndarray, cj: np.ndarray, ck: np.ndarray,
                      tol: float) -> np.ndarray | None:
    """Unit vector in null({ci,cj,ck}), or None."""
    ns = _null3(ci, cj, ck, tol)
    if ns is None:
        return None
    nrm = float(np.sqrt(ns @ ns))
    if nrm < tol:
        return None
    return ns / nrm


# ── constrained_upper_flat ────────────────────────────────────────────────────

def constrained_upper_flat(K: np.ndarray,
                           lam: np.ndarray,
                           V: np.ndarray,
                           constraints: np.ndarray,
                           tol: float = TOL_DEFAULT) -> tuple[float, np.ndarray]:
    """
    max_{q in S^3: c_k^T q >= 0 for all k} q^T K q.

    K    : (4,4) symmetric
    lam  : eigenvalues sorted ascending (shape 4,)
    V    : eigenvectors V[:,k] for lam[k] (shape 4,4)
    constraints : (n_cs, 4) or (4,) for n_cs=1; each row c_k defines {c_k^T q >= 0}

    Returns (ub, q_opt).
    """
    if constraints.ndim == 1:
        constraints = constraints[np.newaxis, :]
    n_cs = constraints.shape[0]

    ub = -np.inf
    q_best = V[:, 3].copy()

    # 1. Unconstrained critical points (all eigenvecs are KKT interior pts)
    for _ei in range(3, -1, -1):
        ub, q_b = _try_q(V[:, _ei], K, constraints, tol, ub)
        if q_b is not None:
            q_best = q_b
    if ub >= lam[3] - tol:
        return ub, q_best

    face_max = -np.inf

    # 2. Face candidates: for each constraint j, project K to null(c_j)
    for j in range(n_cs):
        U = _constraint_null_basis(constraints[j], tol)
        if U is None:
            continue
        # B = U^T K U  (3×3)
        B = U.T @ K @ U
        b_lam, b_V = np.linalg.eigh(B)
        face_max = max(face_max, b_lam[2])
        for i in range(3):
            q_face = U @ b_V[:, i]
            ub, q_b = _try_q(q_face, K, constraints, tol, ub)
            if q_b is not None:
                q_best = q_b
            if ub >= lam[3] - tol:
                return ub, q_best

    # Early exit: face bound not better than current ub
    if face_max != -np.inf and ub >= face_max - tol:
        return ub, q_best

    # 3. Edge candidates: intersections of two constraints
    if n_cs >= 2:
        for j in range(n_cs - 1):
            for k in range(j + 1, n_cs):
                q_edge = _edge_candidate(K, constraints[j], constraints[k], tol)
                if q_edge is not None and float(q_edge @ q_edge) > 0.5:
                    ub, q_b = _try_q(q_edge, K, constraints, tol, ub)
                    if q_b is not None:
                        q_best = q_b
                    if ub >= lam[3] - tol:
                        return ub, q_best

    # 4. Vertex candidates: intersections of three constraints
    if n_cs >= 3:
        for j in range(n_cs - 2):
            for k in range(j + 1, n_cs - 1):
                for l in range(k + 1, n_cs):
                    q_vtx = _vertex_candidate(
                        constraints[j], constraints[k], constraints[l], tol)
                    if q_vtx is not None:
                        ub, q_b = _try_q(q_vtx, K, constraints, tol, ub)
                        if q_b is not None:
                            q_best = q_b
                        if ub >= lam[3] - tol:
                            return ub, q_best

    return ub, q_best


# ── exact radial critical-point finder ───────────────────────────────────────

def _find_critical_at_r(K_m: np.ndarray, P_m: np.ndarray, r: float,
                         tol: float = TOL_DEFAULT) -> np.ndarray | None:
    """
    Find unit x (m-dim) maximising x^T K_m x subject to x^T P_m x = r.

    Uses: find μ s.t. top eigenvec of (K_m - μ P_m) has x^T P_m x = r.
    r(μ) is monotone decreasing in μ.
    Returns None when r is outside the achievable range [λ_min(P_m), λ_max(P_m)].
    """
    p_lam = np.linalg.eigvalsh(P_m)
    if r < float(p_lam[0]) - tol * 10 or r > float(p_lam[-1]) + tol * 10:
        return None

    # Degenerate case: r at max eigenvalue of P → project K to that eigenspace.
    # (The μ-bracket search can't converge when it needs μ→-∞ to reach r.)
    max_pev = float(p_lam[-1])
    if r >= max_pev - tol * 10:
        _, Vp = np.linalg.eigh(P_m)
        E = Vp[:, p_lam >= max_pev - tol]
        K_sub = E.T @ K_m @ E
        _, Vs = np.linalg.eigh(K_sub)
        return E @ Vs[:, -1]

    _lam, V = np.linalg.eigh(K_m)
    x = V[:, -1]
    r0 = float(x @ P_m @ x)

    if abs(r0 - r) < tol * 10:
        return x

    if r0 > r:
        # r(0) > r  → need μ > 0  to push r down
        mu_lo, mu_hi = 0.0, 1.0
        for _ in range(60):
            Kt = K_m - mu_hi * P_m
            _lt, Vt = np.linalg.eigh(Kt)
            if float(Vt[:, -1] @ P_m @ Vt[:, -1]) <= r:
                break
            mu_hi *= 2.0
        else:
            return None
    else:
        # r(0) < r  → need μ < 0  to push r up
        mu_lo, mu_hi = -1.0, 0.0
        for _ in range(60):
            Kt = K_m - mu_lo * P_m
            _lt, Vt = np.linalg.eigh(Kt)
            if float(Vt[:, -1] @ P_m @ Vt[:, -1]) >= r:
                break
            mu_lo *= 2.0  # more negative
        else:
            return None

    for _ in range(80):
        mu_mid = 0.5 * (mu_lo + mu_hi)
        Kt = K_m - mu_mid * P_m
        _lt, Vt = np.linalg.eigh(Kt)
        rt = float(Vt[:, -1] @ P_m @ Vt[:, -1])
        if abs(rt - r) < tol:
            break
        if rt > r:
            mu_lo = mu_mid
        else:
            mu_hi = mu_mid

    return Vt[:, -1]


# ── radial S-procedure helpers (kept for reference) ───────────────────────────

def _find_lam_uncons(K: np.ndarray, r_star: float) -> float:
    """
    Find lambda >= 0 s.t. top eigenvec of K - lambda*P has |x|^2 = r_star,
    where P = diag(0,1,1,1).  Monotonically decreasing in lambda.
    """
    P_diag = np.array([0.0, 1.0, 1.0, 1.0])
    lam0, V0 = np.linalg.eigh(K)
    r0 = float(V0[1, 3]**2 + V0[2, 3]**2 + V0[3, 3]**2)
    if r0 <= r_star:
        return 0.0

    # Find upper bracket
    lam_hi = 1.0
    for _ in range(32):
        Ktmp = K.copy()
        Ktmp[1, 1] -= lam_hi; Ktmp[2, 2] -= lam_hi; Ktmp[3, 3] -= lam_hi
        lt, Vt = np.linalg.eigh(Ktmp)
        r_top = float(Vt[1, 3]**2 + Vt[2, 3]**2 + Vt[3, 3]**2)
        if r_top <= r_star:
            break
        lam_hi *= 2.0

    lam_lo = 0.0
    for _ in range(20):
        lam_mid = 0.5 * (lam_lo + lam_hi)
        Ktmp = K.copy()
        Ktmp[1, 1] -= lam_mid; Ktmp[2, 2] -= lam_mid; Ktmp[3, 3] -= lam_mid
        lt, Vt = np.linalg.eigh(Ktmp)
        r_top = float(Vt[1, 3]**2 + Vt[2, 3]**2 + Vt[3, 3]**2)
        if abs(r_top - r_star) < 1e-6:
            break
        if r_top > r_star:
            lam_lo = lam_mid
        else:
            lam_hi = lam_mid
    return lam_mid


def _find_lam_lower(K: np.ndarray, r1: float) -> float:
    """
    Find mu >= 0 s.t. top eigenvec of K + mu*P has |x|^2 = r1.
    Monotonically increasing in mu.
    """
    lam0, V0 = np.linalg.eigh(K)
    r0 = float(V0[1, 3]**2 + V0[2, 3]**2 + V0[3, 3]**2)
    if r0 >= r1:
        return 0.0

    lam_hi = 1.0
    for _ in range(32):
        Ktmp = K.copy()
        Ktmp[1, 1] += lam_hi; Ktmp[2, 2] += lam_hi; Ktmp[3, 3] += lam_hi
        lt, Vt = np.linalg.eigh(Ktmp)
        r_top = float(Vt[1, 3]**2 + Vt[2, 3]**2 + Vt[3, 3]**2)
        if r_top >= r1:
            break
        lam_hi *= 2.0

    lam_lo = 0.0
    for _ in range(20):
        lam_mid = 0.5 * (lam_lo + lam_hi)
        Ktmp = K.copy()
        Ktmp[1, 1] += lam_mid; Ktmp[2, 2] += lam_mid; Ktmp[3, 3] += lam_mid
        lt, Vt = np.linalg.eigh(Ktmp)
        r_top = float(Vt[1, 3]**2 + Vt[2, 3]**2 + Vt[3, 3]**2)
        if abs(r_top - r1) < 1e-6:
            break
        if r_top < r1:
            lam_lo = lam_mid
        else:
            lam_hi = lam_mid
    return lam_mid


# ── constrained_upper_rad_full ────────────────────────────────────────────────

def constrained_upper_rad_full(K: np.ndarray,
                               lam: np.ndarray,
                               V: np.ndarray,
                               constraints: np.ndarray,
                               r1: float,
                               r2: float,
                               tol: float = TOL_DEFAULT) -> tuple[float, np.ndarray]:
    """
    Exact max_{q in CS} q^T K q,  CS = halfplanes ∩ {r1 ≤ |q_123|² ≤ r2}.

    Enumerates every KKT active-set type:
      - Interior (top eigenvec)
      - Halfplane faces / edges / vertices          (sections 3-5)
      - Radial surfaces r=r1, r=r2:
          unconstrained, one halfplane, two halfplanes  (section 2)
    All candidates are checked for feasibility against every constraint.
    """
    P = np.diag([0.0, 1.0, 1.0, 1.0])
    n_cs = constraints.shape[0]

    ub = -np.inf
    q_best = V[:, 3].copy()

    def try_q_in(q_in: np.ndarray | None) -> None:
        nonlocal ub, q_best
        if q_in is None:
            return
        for sgn in (1.0, -1.0):
            q = sgn * q_in
            nrm = float(np.linalg.norm(q))
            if nrm < 0.5:
                continue
            q = q / nrm
            if float(q[0]) < -tol:  # hemisphere convention: q[0] >= 0
                continue
            rho = float(q[1] ** 2 + q[2] ** 2 + q[3] ** 2)
            if rho < r1 - tol or rho > r2 + tol:
                continue
            if n_cs > 0 and not _feasible(q, constraints, tol):
                continue
            v = _qTKq(K, q)
            if v > ub:
                ub = v
                q_best = q.copy()

    # ── 1. Unconstrained critical points (all eigenvecs are KKT interior pts) ──
    for _ei in range(3, -1, -1):
        try_q_in(V[:, _ei])

    # ── 2. Radial surfaces r = r1 and r = r2 ─────────────────────────────────
    r_surfaces = ([r1] if r1 > tol else []) + [r2]
    for r_surf in r_surfaces:

        # 2a. No halfplane: critical point on {|q_123|² = r_surf}
        try_q_in(_find_critical_at_r(K, P, r_surf, tol))

        # 2b. One halfplane j active + radial surface
        for j in range(n_cs):
            U = _constraint_null_basis(constraints[j], tol)
            if U is None:
                continue
            K_p = U.T @ K @ U              # (3,3)
            P_p = U[1:4, :].T @ U[1:4, :]  # (3,3), |q_123|² = x^T P_p x
            x = _find_critical_at_r(K_p, P_p, r_surf, tol)
            if x is not None:
                try_q_in(U @ x)

        # 2c. Two halfplanes j,k active + radial surface
        # Parametrise null(h_j, h_k) as q(θ) = u cosθ + v sinθ.
        # |q(θ)_123|² = center + amp*cos(2θ − φ) = r_surf → 2 solutions for θ.
        for j in range(n_cs):
            for k in range(j + 1, n_cs):
                U2 = _null2(constraints[j], constraints[k], tol)
                if U2 is None:
                    continue
                u = U2[:, 0]; v = U2[:, 1]
                a_ = float(u[1]**2 + u[2]**2 + u[3]**2)
                b_ = float(u[1]*v[1] + u[2]*v[2] + u[3]*v[3])
                c_ = float(v[1]**2 + v[2]**2 + v[3]**2)
                center = 0.5 * (a_ + c_)
                amp = float(np.sqrt(((a_ - c_) / 2.0)**2 + b_**2))
                if amp < 1e-14:
                    continue
                rhs = (r_surf - center) / amp
                if abs(rhs) > 1.0 + tol:
                    continue
                phi = float(np.arctan2(b_, (a_ - c_) / 2.0))
                for sgn_a in (+1.0, -1.0):
                    theta_2 = sgn_a * float(np.arccos(float(np.clip(rhs, -1.0, 1.0)))) + phi
                    theta = theta_2 / 2.0
                    try_q_in(U2 @ np.array([np.cos(theta), np.sin(theta)]))

    # ── 3. Halfplane faces (radial feasibility checked in try_q_in) ───────────
    for j in range(n_cs):
        U = _constraint_null_basis(constraints[j], tol)
        if U is None:
            continue
        B = U.T @ K @ U
        b_lam_ev, b_V = np.linalg.eigh(B)
        for i in range(3):
            try_q_in(U @ b_V[:, i])

    # ── 4. Halfplane edges ────────────────────────────────────────────────────
    for j in range(n_cs):
        for k in range(j + 1, n_cs):
            try_q_in(_edge_candidate(K, constraints[j], constraints[k], tol))

    # ── 5. Halfplane vertices ─────────────────────────────────────────────────
    for j in range(n_cs):
        for k in range(j + 1, n_cs):
            for l in range(k + 1, n_cs):
                try_q_in(_vertex_candidate(
                    constraints[j], constraints[k], constraints[l], tol))

    return ub, q_best


# ── public API ────────────────────────────────────────────────────────────────

def constrained_upper(K: np.ndarray,
                      x1:  np.ndarray, x1p: np.ndarray,
                      x2:  np.ndarray, x2p: np.ndarray,
                      x3:  np.ndarray, x3p: np.ndarray,
                      r1:  float,
                      r2:  float,
                      tol: float = TOL_DEFAULT) -> float:
    """
    max_{q in CS} q^T K q.

    CS = {q in S^3 :
          x1^T q >= 0, x1p^T q >= 0,
          x2^T q >= 0, x2p^T q >= 0,
          x3^T q >= 0, x3p^T q >= 0,
          r1 <= |x|^2 <= r2 }

    x_k, x_kp : 4D unit vectors defining the half-plane pair (zero vector = inactive)
    r1, r2    : bounds on |x|^2 = q[1]^2+q[2]^2+q[3]^2 = sin^2(theta/2)
                 (use r1=0, r2=1 for no radial constraint)

    Returns the upper bound on max_{R in CS} tr[R C] for K = build_K(C).
    """
    lam, V = np.linalg.eigh(K)

    # Collect active half-plane constraints
    cs_list = []
    tol2 = tol * tol
    for vec in (x1, x1p, x2, x2p, x3, x3p):
        if vec is not None and float(vec @ vec) > tol2:
            cs_list.append(vec)

    if not cs_list:
        # No half-plane constraints: unconstrained max = top eigenvalue
        if r1 <= tol and r2 >= 1.0 - tol:
            return float(lam[3])
        constraints = np.zeros((0, 4))
    else:
        constraints = np.array(cs_list)  # (n_cs, 4)

    ub, _ = constrained_upper_rad_full(K, lam, V, constraints, r1, r2, tol)
    return ub


def mobbrmsd_lb(K_arr:  np.ndarray,
                x1:     np.ndarray, x1p: np.ndarray,
                x2:     np.ndarray, x2p: np.ndarray,
                x3:     np.ndarray, x3p: np.ndarray,
                r1:     float,
                r2:     float,
                sum_sq: float,
                tol:    float = TOL_DEFAULT) -> float:
    """
    Exact mobbrmsd lower bound for constraint set CS.

    LB = sum_sq - 2 * LAP_max(F)
    where F[i,j] = max_{R in CS} tr[R C_{ij}] = constrained_upper(K_arr[i,j], ...)

    K_arr  : (n, n, 4, 4)  per-atom-pair K matrices (K[i,j] = build_K(outer(A[i],B[j])))
    sum_sq : ||A||_F^2 + ||B||_F^2
    """
    n = K_arr.shape[0]
    F = np.empty((n, n))
    for i in range(n):
        for j in range(n):
            F[i, j] = constrained_upper(K_arr[i, j], x1, x1p, x2, x2p, x3, x3p,
                                        r1, r2, tol)
    # LAP_max(F) = max_sigma sum_i F[i, sigma(i)]
    row, col = linear_sum_assignment(-F)   # minimize -F = maximize F
    lap_max = float(F[row, col].sum())
    return sum_sq - 2.0 * lap_max
