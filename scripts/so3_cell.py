"""
SO3Cell: recursive quaternion-space partitioning for SO(3) B&B.

Quaternion convention: q = (q0, q1, q2, q3), q0 >= 0 (hemisphere).
Three Stern-Brocot pairs track ratios between vector components:
  pair 0 : q2*s2 / (q1*s1)   components (q1, q2)
  pair 1 : q3*s3 / (q1*s1)   components (q1, q3)
  pair 2 : q3*s3 / (q2*s2)   components (q2, q3)
where (s1, s2, s3) = signs of (q1, q2, q3) fixed per octant.

One call to children() produces 2^4 = 16 children by bisecting all four
dimensions simultaneously (3 SB pairs + 1 radial).
"""

from __future__ import annotations
import numpy as np
from typing import List, Tuple


class SO3Cell:
    """
    A rectangular cell in SO(3) defined by:

      oct : ndarray (3,) int ±1 — signs of (q1, q2, q3) (fixed per octant)
      sb  : ndarray (3, 4) int — Stern-Brocot state per pair
                sb[p] = (lo_m, lo_n, hi_m, hi_n)
                ratio p ∈ [lo_m/lo_n, hi_m/hi_n]  (hi_n=0 means ∞)
                Initial root: lo=(0,1)=0, hi=(1,0)=∞
      r1, r2 : float — |x|^2 = sin^2(θ/2) ∈ [r1, r2]
    """

    __slots__ = ("oct", "sb", "r1", "r2")

    def __init__(
        self,
        oct: np.ndarray,
        sb: np.ndarray,
        r1: float,
        r2: float,
    ) -> None:
        self.oct = np.asarray(oct, dtype=int)  # (3,) ±1
        self.sb  = np.asarray(sb,  dtype=int)  # (3, 4)
        self.r1  = float(r1)
        self.r2  = float(r2)

    # ------------------------------------------------------------------
    # Factory
    # ------------------------------------------------------------------

    @classmethod
    def root_cells(cls) -> List[SO3Cell]:
        """
        Return the 8 root cells covering SO(3), one per octant.
        Each starts with sb = lo=(0,1), hi=(1,0) (whole octant) and r=[0,1].
        The 8 cells tile the hemisphere q0 >= 0 without overlap.
        """
        sb0 = np.array([[0, 1, 1, 0],
                        [0, 1, 1, 0],
                        [0, 1, 1, 0]], dtype=int)
        cells = []
        for s1 in (+1, -1):
            for s2 in (+1, -1):
                for s3 in (+1, -1):
                    cells.append(cls(
                        oct=np.array([s1, s2, s3], dtype=int),
                        sb=sb0.copy(),
                        r1=0.0,
                        r2=1.0,
                    ))
        return cells

    # ------------------------------------------------------------------
    # Derived geometry
    # ------------------------------------------------------------------

    def halfplanes(self) -> Tuple[np.ndarray, ...]:
        """
        Return (x1, x1p, x2, x2p, x3, x3p): six unit 4-vectors.
        The cell's angular constraint set is
          CS = {q : xi^T q >= 0  AND  xip^T q >= 0, i=1,2,3}.

        Pair-to-component mapping (Python 0-based quaternion indices):
          pair 0 → (q[1], q[2]) with signs (s1, s2)
          pair 1 → (q[1], q[3]) with signs (s1, s3)
          pair 2 → (q[2], q[3]) with signs (s2, s3)

        From the SB state (lo_m, lo_n, hi_m, hi_n) for pair p with
        component indices (ci, cj) and signs (si, sj):
          h1[ci] = -lo_m * si,  h1[cj] =  lo_n * sj   → ratio >= lo_m/lo_n
          h2[ci] =  hi_m * si,  h2[cj] = -hi_n * sj   → ratio <= hi_m/hi_n
        """
        s1, s2, s3 = self.oct
        # (ci, cj, si, sj) for each pair
        pairs = [
            (1, 2, s1, s2),
            (1, 3, s1, s3),
            (2, 3, s2, s3),
        ]
        result = []
        for p, (ci, cj, si, sj) in enumerate(pairs):
            lo_m, lo_n, hi_m, hi_n = self.sb[p]
            h1 = np.zeros(4)
            h1[ci] = -float(lo_m) * si
            h1[cj] =  float(lo_n) * sj
            h2 = np.zeros(4)
            h2[ci] =  float(hi_m) * si
            h2[cj] = -float(hi_n) * sj
            for v in (h1, h2):
                n = np.linalg.norm(v)
                result.append(v / n if n > 1e-15 else v.copy())
        return tuple(result)  # (x1, x1p, x2, x2p, x3, x3p)

    def ratio_bounds(self, pair: int) -> Tuple[float, float]:
        """Return (lo, hi) ratio bounds for pair p as floats (hi=inf if hi_n=0)."""
        lo_m, lo_n, hi_m, hi_n = self.sb[pair]
        lo = float(lo_m) / float(lo_n) if lo_n != 0 else np.inf
        hi = float(hi_m) / float(hi_n) if hi_n != 0 else np.inf
        return lo, hi

    # ------------------------------------------------------------------
    # Radial CDF and midpoint
    # ------------------------------------------------------------------

    @staticmethod
    def _F(r: float) -> float:
        """
        Haar-measure radial CDF:
          F(r) = arcsin(√r) − √(r·(1−r)),  r ∈ [0, 1]
        Volume element: dV ∝ √r/√(1−r) dr.  F(0)=0, F(1)=π/2.
        """
        if r <= 0.0:
            return 0.0
        if r >= 1.0:
            return float(np.pi / 2.0)
        return float(np.arcsin(np.sqrt(r)) - np.sqrt(r * (1.0 - r)))

    @classmethod
    def _rad_midpoint(cls, r1: float, r2: float) -> float:
        """
        Volume-bisecting midpoint r* of [r1, r2]:
          F(r*) = (F(r1) + F(r2)) / 2
        Solved by 60 bisection iterations (~18 digits of precision).
        """
        target = 0.5 * (cls._F(r1) + cls._F(r2))
        lo, hi = r1, r2
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if cls._F(mid) < target:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    # ------------------------------------------------------------------
    # Stern-Brocot mediant
    # ------------------------------------------------------------------

    def _mediant(self, pair: int) -> Tuple[int, int]:
        """
        Stern-Brocot mediant for pair p:
          med = (lo_m + hi_m) / (lo_n + hi_n)
        Returns (med_m, med_n) as integers.
        """
        lo_m, lo_n, hi_m, hi_n = self.sb[pair]
        return int(lo_m + hi_m), int(lo_n + hi_n)

    # ------------------------------------------------------------------
    # Splitting
    # ------------------------------------------------------------------

    def children(self) -> List[SO3Cell]:
        """
        Split into 2^4 = 16 children by bisecting all four dimensions at once:
          pair p (SB):  left  → lo → mediant  (larger-ratio sub-region)
                        right → hi → mediant  (smaller-ratio sub-region)
          radial:       left  → [r1, r*]
                        right → [r*, r2]

        Children are enumerated in (b0, b1, b2, br) order where True=left.
        Each pair of sibling cells tiles the parent without overlap.
        """
        meds  = [self._mediant(p) for p in range(3)]
        r_mid = self._rad_midpoint(self.r1, self.r2)

        result = []
        for b0 in (True, False):
            for b1 in (True, False):
                for b2 in (True, False):
                    for br in (True, False):
                        sb_new = self.sb.copy()
                        for p, b, (mm, mn) in zip(range(3), (b0, b1, b2), meds):
                            if b:   # left: lo → mediant (tighter lower bound)
                                sb_new[p, 0] = mm
                                sb_new[p, 1] = mn
                            else:   # right: hi → mediant (tighter upper bound)
                                sb_new[p, 2] = mm
                                sb_new[p, 3] = mn
                        r1_c = self.r1  if br else r_mid
                        r2_c = r_mid    if br else self.r2
                        result.append(SO3Cell(
                            oct=self.oct.copy(),
                            sb=sb_new,
                            r1=r1_c,
                            r2=r2_c,
                        ))
        return result

    def split_pair(self, pair: int, is_left: bool) -> SO3Cell:
        """
        Single SB split (2-way) on one pair.
          is_left=True  → lo → mediant (larger ratio)
          is_left=False → hi → mediant (smaller ratio)
        """
        sb_new = self.sb.copy()
        mm, mn = self._mediant(pair)
        if is_left:
            sb_new[pair, 0] = mm
            sb_new[pair, 1] = mn
        else:
            sb_new[pair, 2] = mm
            sb_new[pair, 3] = mn
        return SO3Cell(self.oct.copy(), sb_new, self.r1, self.r2)

    def split_radial(self, is_left: bool) -> SO3Cell:
        """
        Single radial split (2-way).
          is_left=True  → [r1, r*]
          is_left=False → [r*, r2]
        """
        r_mid = self._rad_midpoint(self.r1, self.r2)
        return SO3Cell(
            self.oct.copy(),
            self.sb.copy(),
            self.r1  if is_left else r_mid,
            r_mid    if is_left else self.r2,
        )

    # ------------------------------------------------------------------
    # Utilities
    # ------------------------------------------------------------------

    def volume_fraction(self) -> float:
        """
        Fraction of SO(3) Haar measure contained in this cell.
        Exact formula: (F(r2)-F(r1)) / (π/2)  × angular_fraction,
        where angular_fraction = product of ratio-interval fractions
        mapped to arc lengths.  This computes a rough estimate via the
        radial part only (angular part is O(1/total cells at this depth)).
        """
        return (self._F(self.r2) - self._F(self.r1)) / (np.pi / 2.0)

    def sample_quaternion(self, rng=None) -> np.ndarray:
        """
        Draw a random unit quaternion uniformly from this cell
        (rejection sampling, for testing).  Returns q=(q0,q1,q2,q3), q0>=0.
        """
        if rng is None:
            rng = np.random.default_rng()
        xs = self.halfplanes()
        while True:
            q = rng.normal(size=4)
            q[0] = abs(q[0])
            q /= np.linalg.norm(q)
            rho = q[1] ** 2 + q[2] ** 2 + q[3] ** 2
            if not (self.r1 <= rho <= self.r2):
                continue
            if all(float(np.dot(x, q)) >= -1e-12 for x in xs):
                return q

    def __repr__(self) -> str:
        s1, s2, s3 = self.oct
        bounds = []
        for p in range(3):
            lo, hi = self.ratio_bounds(p)
            lo_s = f"{lo:.4g}" if np.isfinite(lo) else "0"
            hi_s = f"{hi:.4g}" if np.isfinite(hi) else "∞"
            bounds.append(f"[{lo_s},{hi_s}]")
        return (
            f"SO3Cell(oct=({s1},{s2},{s3}), "
            f"ratios={bounds}, "
            f"r=[{self.r1:.4g},{self.r2:.4g}])"
        )


# ------------------------------------------------------------------
# Convenience: integrate with constrained_rotation.py
# ------------------------------------------------------------------

def cell_constrained_upper(cell: SO3Cell, K: np.ndarray, tol: float = 1e-10) -> float:
    """
    Compute max_{q in CS} q^T K q for a cell's constraint set CS.
    Requires constrained_upper from constrained_rotation.py.
    """
    from constrained_rotation import constrained_upper
    x1, x1p, x2, x2p, x3, x3p = cell.halfplanes()
    return constrained_upper(K, x1, x1p, x2, x2p, x3, x3p, cell.r1, cell.r2, tol)


def cell_mobbrmsd_lb(
    cell: SO3Cell,
    K_arr: np.ndarray,
    sum_sq: float,
    tol: float = 1e-10,
) -> float:
    """
    Compute mobbrmsd lower bound for a cell.
      LB = sum_sq - 2 * LAP_max(F)
      F[i,j] = max_{R in CS} tr[R C_{ij}] = cell_constrained_upper(cell, K_arr[i,j])
    K_arr: (n, n, 4, 4) per-atom-pair K matrices.
    """
    from constrained_rotation import mobbrmsd_lb
    x1, x1p, x2, x2p, x3, x3p = cell.halfplanes()
    return mobbrmsd_lb(K_arr, x1, x1p, x2, x2p, x3, x3p, cell.r1, cell.r2, sum_sq, tol)
