# -*- coding: utf-8 -*-
"""mobbrmsd driver routine"""

import numpy
import numpy.typing as npt
import networkx
from typing import Union, Optional, List, Any
from tqdm import trange
from .dataclass import molecules, molecular_system


class mobbrmsd_result:
    """Manages calculation results and memory for recalculations.

    Args:
        driver (): fortran driver
        d (int): spatial dimension
        header (npt.NDArray): header array
        istate (Optional[npt.NDArray]): state array (integer part)
        rstate (Optional[npt.NDArray]): state array (real part)
        rot (Optional[npt.NDArray]): rotation matrix, given by flatten [d*d]
        w (Optional[npt.NDArray]): working memory
    """

    def __init__(
        self,
        driver,
        d: int,
        header: npt.NDArray,
        istate: Optional[npt.NDArray] = None,
        rstate: Optional[npt.NDArray] = None,
        rot: Optional[npt.NDArray] = None,
        w: Optional[npt.NDArray] = None,
    ) -> None:

        self.header = header.copy()
        self.d = d

        if (istate is None) or (rstate is None):
            self.istate = numpy.array(["""DEFAULT_ISTATE"""])
            self.rstate = numpy.array(["""DEFAULT_RSTATE"""])
        else:
            self.istate = istate.copy()
            self.rstate = rstate.copy()

        if rot is None:
            self.rot = numpy.zeros([self.d * self.d])
        else:
            self.rot = rot.copy()

        if w is not None:
            self.w = w.copy()

    def autocorr(self) -> float:
        r"""Autocorrelation term, given by
           $G = \text{tr} [XX^{\top}] + \text{tr}[YY^\top]$

        Returns:
            ret (float): Autocorrelation, $G$.
        """
        return float(self.rstate["""INDEX_TO_AUTOCORR"""])

    def lowerbound(self) -> float:
        r"""Lowerbound of objective function,
            $L(X,Y) = \max_{R,S} \text{tr}[RYSX^\top]$

        Returns:
            ret (float): Lowerbound of objective function, $L$.
        """
        return float(self.rstate["""INDEX_TO_LOWERBOUND"""])

    def upperbound(self) -> float:
        r"""Upperbound of objective function,
            $L(X,Y) = \max_{R,S} \text{tr}[RYSX^\top]$

        Returns:
            ret (float): upperbound of objective function, $L$.
        """
        return float(self.rstate["""INDEX_TO_UPPERBOUND"""])

    def lowerbound_as_rmsd(self) -> float:
        r"""Lowerbound of objective function on RMSD scale (multiplied by 1/n and rooted).

        Returns:
            ret (float): Scaled lowerbound of objective function, $\sqrt{\frac1n \underline L}$.
        """
        rn = self.rstate["""RECIPROCAL_OF_N"""]
        return numpy.sqrt(
            numpy.max([0.0, rn * (2 * self.lowerbound() + self.autocorr())])
        )

    def upperbound_as_rmsd(self) -> float:
        r"""Upperbound of objective function on RMSD scale (multiplied by 1/n and rooted).

        Returns:
            ret (float): Scaled lowerbound of objective function, $\sqrt{\frac1n \bar L}$.
        """
        rn = self.rstate["""RECIPROCAL_OF_N"""]
        return numpy.sqrt(
            numpy.max([0.0, rn * (2 * self.upperbound() + self.autocorr())])
        )

    def sd(self) -> float:
        r"""Squared displacement.
            If the calculation terminates early,
            this is a preliminary value and may be larger than the true solution.

        Returns:
            ret (float): Squared displacement.
        """
        ret = float(2 * self.upperbound() + self.autocorr())
        if ret < 0.0:
            return 0.0
        else:
            return ret

    def msd(self) -> float:
        r"""Mean squared displacement.
            If the calculation terminates early,
            this is a preliminary value and may be larger than the true solution.

        Returns:
            ret (float): Mean squared displacement.
        """

        rn = self.rstate["""RECIPROCAL_OF_N"""]
        return float(rn * self.sd())

    def rmsd(self) -> float:
        r"""Root mean squared displacement.
            If the calculation terminates early,
            this is a preliminary value and may be larger than the true solution.

        Returns:
            ret (float): Root mean squared displacement.
        """

        return float(numpy.sqrt(self.msd()))

    def bounds(self) -> npt.NDArray:
        r"""Interval containing an exaxt solution.

        Returns:
            ret (npt.NDArray): Lowerbound and upperbound, $\left[\underline L, \bar L\right]$.
        """
        return numpy.array([self.lowerbound(), self.upperbound()])

    def bounds_as_rmsd(self) -> npt.NDArray:
        r"""Interval containing an exaxt solution on RMSD scale (multiplied by 1/n and rooted).

        Returns:
            ret (npt.NDArray): Lowerbound and upperbound, $\left[\sqrt{\frac1n \underline L}, \sqrt{\frac1n \bar L}\right]$.
        """
        rn = self.rstate["""RECIPROCAL_OF_N"""]
        return rn * (2 * self.bounds() + self.autocorr())

    def n_eval(self) -> int:
        r"""Number of Nodes Evaluated.

        Returns:
            ret(int): Number of evaluations.
        """
        return int(self.rstate["""INDEX_TO_N_EVAL"""])

    def log_eval_ratio(self) -> float:
        r"""
        Returns:
            ret(float): Percentage of computations relative to exhaustive search (logarithm).
        """
        return self.rstate["""INDEX_TO_LOG_RATIO"""]

    def eval_ratio(self) -> float:
        r"""
        Returns:
            ret(float): Percentage of computations relative to exhaustive search.
        """
        return numpy.exp(self.log_eval_ratio())

    def is_finished(self) -> bool:
        r"""
        Returns:
            ret(bool): True if calculation is complete.
        """
        return self.istate[-1] == ("""IS_FINISHED_FLAG""")

    def restart(
        self,
        cutoff: float = float("inf"),
        ub_cutoff: float = float("inf"),
        difflim: float = 0.0,
        maxeval: int = -1,
        difflim_absolute: bool = False,
        get_rotation: bool = False,
    ) -> None:
        r"""Resume a calculation that was interrupted.
            Overwrite the instance with the calculation results.

        Args:
            cutoff (float): Terminate the calculation when RMSD_L >= `cutoff`, where RMSD_L is the lower bound of the RMSD.
            ub_cutoff (float): Terminate the calculation when RMSD_U >= `ub_cutoff` after a search cycle,
                               where RMSD_U is the upper bound of the RMSD, i.e. the RMSD of the best solution found so far.
            difflim (float): Terminate the calculation when RMSD_U**2 - RMSD_L**2 < `difflim * G / n`,
                             where G is the sum of the auto-correlations of the two structures and n is the number of atoms.
            maxeval (int): Terminate the calculation when the number of evaluated nodes reaches `maxeval` or greater.
                           When maxeval == 0, only one search cycle is executed.
                           When maxeval < 0, the number is not limited.
            difflim_absolute (bool): Terminate the calculation when RMSD_U**2 - RMSD_L**2 < `2 * difflim**2` instead.
                                     Scheduled for Discontinuation
            get_rotation (bool): Calculate the rotation matrix.
        """
        if not hasattr(self, "w"):
            return

        driver = _select_driver(self.d, dtype=self.w.dtype)
        ropts = numpy.array([cutoff, ub_cutoff, difflim], dtype=self.w.dtype)
        iopts = numpy.array([maxeval], dtype=self.header.dtype)
        driver.restart(
            self.header,
            self.istate,
            self.rstate,
            self.w,
            self.rot,
            ropts,
            iopts,
            difflim_absolute,
            get_rotation,
        )

        del driver

    def superpose(
        self,
        y: npt.NDArray,
    ) -> npt.NDArray:
        r"""Superpose $Y$.
            Returns swap and rotation target coordinate.

        Args(npt.NDArray):
           y: target coordinates. shape[n, d]

        Returns(npt.NDArray):
           Superposed $Y$, shape[n, d]
        """
        y_ = y.flatten().copy()
        driver = _select_driver(self.d, dtype=y_.dtype)
        driver.rotate_y(self.header, self.istate, self.rstate, self.rot, y_)
        del driver
        return y_.reshape(y.shape)

    def permutation_indices(
        self,
    ) -> npt.NDArray:
        """Permutation_indices.

        Returns:
           Superposed indices, shape[n, d]
        """
        driver = _select_driver(self.d)
        ret = numpy.empty(
            round(1 / self.rstate["""RECIPROCAL_OF_N"""]), dtype=self.header.dtype
        )
        driver.permutation_indices(self.header, self.istate, self.rstate, ret)
        del driver
        return ret

    def __repr__(self):
        kws = [f"{key}={value!r}" for key, value in self.__dict__.items()]
        return "{}({})".format(type(self).__name__, ", ".join(kws))

    def __str__(self):
        ev = self.n_eval()
        er = self.eval_ratio()
        sb = self.bounds()
        rb = self.bounds_as_rmsd()

        return (
            f"{ev:12d} {er:12.8f}{sb[0]:16.6f}{sb[1]:16.6f}{rb[0]:12.6f}{rb[1]:12.6f}"
        )


def _select_driver(d: int, dtype=None):
    dt = numpy.float64 if dtype is None else numpy.dtype(dtype)
    errmsg = lambda d, dt: f"Dimension {d} with {dt} is not supported."
    error = not ((dt == numpy.float64) or (dt == numpy.float32)) or (d < 1)
    if d == 2:
        if dt == numpy.float64:
            try:
                from .mobbrmsd_2ddp import driver
            except ImportError:
                error = True
        elif dt == numpy.float32:
            try:
                from .mobbrmsd_2dsp import driver
            except ImportError:
                error = True
    elif d == 3:
        if dt == numpy.float64:
            try:
                from .mobbrmsd_3ddp import driver
            except ImportError:
                error = True
        elif dt == numpy.float32:
            try:
                from .mobbrmsd_3dsp import driver
            except ImportError:
                error = True
    elif d == 1 or d > 3:
        if dt == numpy.float64:
            try:
                from .mobbrmsd_xddp import driver
            except ImportError:
                error = True
        elif dt == numpy.float32:
            try:
                from .mobbrmsd_xdsp import driver
            except ImportError:
                error = True
        driver.setup_dimension_(d)
    if error:
        raise ValueError(errmsg(d, dt))
    return driver


def _select_dtype(x: npt.NDArray, y: npt.NDArray):
    xdt = x.dtype
    ydt = y.dtype
    if x.dtype == numpy.float64:
        if y.dtype == numpy.float64:
            return numpy.float64
        elif y.dtype == numpy.float32:
            return numpy.float64
        else:
            ValueError
    elif x.dtype == numpy.float32:
        if y.dtype == numpy.float64:
            return numpy.float64
        elif y.dtype == numpy.float32:
            return numpy.float32
        else:
            ValueError
    else:
        ValueError


# Methods of the search, mobbrmsd_METHOD_* of mod_mobbrmsd.f90
_METHODS = {"auto": 0, "permutation": 1, "rotation": 2, "constrained_upper": 3}


class mobbrmsd:
    """mobbrmsd driver class.

    Args:
        mols: molecules/molecular_system specifier.
        d (int): Spatial dimension. default=3.
        method (str): Method of the search. All of them give the minimum RMSD. default="auto".
            "auto": Select "permutation" or "rotation" from the numbers of the molecules and the symmetry operations.
                    Without symmetry operations, "rotation" is used for 9 molecules or more (d=2) and 12 or more (d=3).
            "permutation": Search over the permutations of the molecules. It is fast for a small number of molecules,
                           and often for larger systems if the structures are similar to each other.
            "rotation": Search over the rotations. It is fast for many molecules. Available only for d=2 and d=3.
                        `n_eval` and `maxeval` are the numbers of the divided regions of the rotations,
                        `sort_by_g` is ignored, and more memory is used.
            "constrained_upper": "rotation" with the exact upper bounds, for comparison. It evaluates fewer nodes,
                                 but is much slower for d=3. It is equivalent to "rotation" for d=2.
        constrained_depth (int): Largest depth of the nodes for which the exact upper bounds are used, only for
            method="constrained_upper". The depth of the root is 0, and that of its children is 1. The deeper nodes
            are bounded as in "rotation", and all of them are if it is 0. It does not change the minimum RMSD.
            If it is negative, the depth is not limited. default=-1.

    Attributes:
        method (str): Method in use. It is not "auto".
        constrained_depth (int): `constrained_depth` in use. It is -1 if the depth is not limited or `method` is
            not "constrained_upper".

    Raises:
        ValueError: `method` is unknown, or is not available for `d`, or `constrained_depth` is given for
            a method other than "constrained_upper".
    """

    def __init__(
        self,
        mols: molecular_system,
        d: int = 3,
        method: str = "auto",
        constrained_depth: int = -1,
    ) -> None:

        if method not in _METHODS:
            raise ValueError(f"method must be one of {list(_METHODS)}, got {method!r}")
        if method in ("rotation", "constrained_upper") and d not in (2, 3):
            raise ValueError(f"method {method!r} is available only for d=2 and d=3, got d={d}")
        constrained_depth = max(int(constrained_depth), -1)
        if constrained_depth >= 0 and method != "constrained_upper":
            raise ValueError(f"constrained_depth is available only for method 'constrained_upper', got {method!r}")
        if type(mols) is molecules:
            mols = molecular_system([mols])
        self.mols = mols

        # Extract atom_order for transparent coordinate reordering
        if mols.atom_order is not None:
            self._atom_order = numpy.asarray(mols.atom_order, dtype=numpy.intp)
        else:
            self._atom_order = None

        def add_molecule(m: molecules):
            ret = [m.n_apm, m.n_mol]
            if m.sym is None:
                ret += [1]
            else:
                sym = numpy.array(m.sym, dtype=numpy.int32) + 1  # 0-based → 1-based for Fortran
                if sym.ndim == 1:
                    if sym.shape[0] != 0 and sym.shape[0] != m.n_apm:
                        raise ValueError
                elif sym.ndim == 2:
                    if sym.shape[1] != m.n_apm:
                        raise ValueError
                ret += [sym.shape[0] + 1] + sym.flatten().tolist()
            return ret

        if not isinstance(mols, molecular_system):
            raise ValueError(f"mols must be molecular_system, got {type(mols)}")
        ms = []
        for m in mols.mols:
            ms += add_molecule(m)

        driver = _select_driver(d, dtype=None)
        att = driver.decode_attributes(ms, _METHODS[method], constrained_depth)
        self.d = att[0]
        self.natom = att[1]
        self.n_header = att[2]
        self.n_int = att[3]
        self.n_float = att[4]
        self.n_rot = att[5]
        self.memsize = att[6]
        self.njob = att[7]
        self.header = driver.decode_header(ms, _METHODS[method], constrained_depth, self.n_header)
        # The header starts with the dimension, the method in use and constrained_depth
        self.method = {v: k for k, v in _METHODS.items()}[int(self.header[1])]
        self.constrained_depth = int(self.header[2])
        del driver

    def _coerce_coords(self, x: npt.NDArray, dtype=None):
        """Accept [natom, d] or [nframe, natom, d]. Returns (nframe, flat Fortran array)."""
        if x.ndim == 2:
            x = x[numpy.newaxis]
        if x.ndim != 3 or x.shape[1] != self.natom or x.shape[2] != self.d:
            raise ValueError(
                f"Expected shape [{self.natom}, {self.d}] or "
                f"[nframe, {self.natom}, {self.d}], got {x.shape}"
            )
        if self._atom_order is not None:
            x = x[:, self._atom_order, :]
        return x.shape[0], numpy.asfortranarray(x, dtype=dtype).flatten()

    def rmsd(
        self,
        x: npt.NDArray,
        y: npt.NDArray,
    ) -> float:
        r"""
        Calculate mobbRMSD of a structural pair. (Simplified interface)

        Args:
           x (npt.NDArray): Reference coordinates $X\in\mathbb R^{d\times n}$, shape [n,d] or [1,n,d].
           y (npt.NDArray): Target coordinates $Y\in\mathbb R^{d\times n}$, shape [n,d] or [1,n,d].

        Returns:
           ret (float): rmsd value.
        """
        dt = _select_dtype(x, y)
        nxf, x_ = self._coerce_coords(x, dtype=dt)
        nyf, y_ = self._coerce_coords(y, dtype=dt)
        if nxf != 1 or nyf != 1:
            raise ValueError(
                "rmsd() requires single-frame inputs; use batch_run() for multiple frames."
            )
        driver = _select_driver(self.d, dtype=dt)
        w = numpy.empty(self.memsize, dtype=dt)

        _, rret, _ = driver.run(
            self.n_int,
            self.n_float,
            self.n_rot,
            self.header,
            x_,
            y_,
            w,
            numpy.array([float("inf"), float("inf"), 0.0], dtype=dt),
            numpy.array([-1], dtype=numpy.int32),
            True,
            True,
            False,
            False,
            False,
        )

        ret = rret["""INDEX_TO_AUTOCORR"""] + 2 * rret["""INDEX_TO_UPPERBOUND"""]
        if ret < 0.0:
            ret = 0.0
        else:
            ret = numpy.sqrt(rret["""RECIPROCAL_OF_N"""] * ret)
        del driver, w
        return ret

    def run(
        self,
        x: npt.NDArray,
        y: npt.NDArray,
        cutoff: float = float("inf"),
        ub_cutoff: float = float("inf"),
        difflim: float = 0.0,
        maxeval: int = -1,
        remove_com: bool = True,
        sort_by_g: bool = True,
        difflim_absolute: bool = False,
        rotate_y: bool = False,
        get_rotation: bool = False,
        *args,
        **kwargs,
    ) -> mobbrmsd_result:
        r"""Detailed interface.
            In addition to the calculated RMSD of a structural pair,
            intermediate calculation results are returned.
            If the calculation is terminated prematurely,
            the results retain the data needed to restart the calculation.

        Args:
            x (npt.NDArray): Reference coordinates $X\in\mathbb R^{d\times n}$, shape [n,d].
            y (npt.NDArray): Target coordinates $Y\in\mathbb R^{d\times n}$, shape [n,d].
                             if rotate_y=True, the best structure discovered is assigned.
            cutoff (float): Terminate the calculation when RMSD_L >= `cutoff`, where RMSD_L is the lower bound of the RMSD.
            ub_cutoff (float): Terminate the calculation when RMSD_U >= `ub_cutoff` after a search cycle,
                               where RMSD_U is the upper bound of the RMSD, i.e. the RMSD of the best solution found so far.
            difflim (float): Terminate the calculation when RMSD_U**2 - RMSD_L**2 < `difflim * G / n`,
                             where G is the sum of the auto-correlations of the two structures and n is the number of atoms.
            maxeval (int): Terminate the calculation when the number of evaluated nodes reaches `maxeval` or greater.
                           When maxeval == 0, only one search cycle is executed.
                           When maxeval < 0, the number is not limited.
            remove_com (bool): Remove the center of mass from the coodinates.
            sort_by_g (bool): Sort the reference structures in descending order of self-dispersion and perform the calculation.
                              This affects the computation time required to find an exact solution.
            difflim_absolute (bool): Terminate the calculation when RMSD_U**2 - RMSD_L**2 < `2 * difflim**2` instead.
                                     Scheduled for Discontinuation
            rotate_y (bool): Perform permutations and rotations on the target structure $Y$.
            get_rotation (bool): Calculate the rotation matrix.

        Returns:
          ret (mobbrmsd_result): Calculation results.
                                 Data for restart the calculation is included only in the event of early termination.
        """

        dt = _select_dtype(x, y)
        nxf, x_ = self._coerce_coords(x, dtype=dt)
        nyf, y_ = self._coerce_coords(y, dtype=dt)
        if nxf != 1 or nyf != 1:
            raise ValueError(
                "run() requires single-frame inputs; use batch_run() for multiple frames."
            )
        driver = _select_driver(self.d, dtype=dt)
        w = numpy.empty(self.memsize, dtype=dt)
        ropts = numpy.array([cutoff, ub_cutoff, difflim], dtype=dt)
        iopts = numpy.array([maxeval], dtype=numpy.int32)

        iret, rret, rot = driver.run(
            self.n_int,
            self.n_float,
            self.n_rot,
            self.header,
            x_,
            y_,
            w,
            ropts,
            iopts,
            remove_com,
            sort_by_g,
            difflim_absolute,
            rotate_y,
            get_rotation,
        )

        ret = mobbrmsd_result(driver, self.d, self.header, iret, rret, rot, w=w)

        del driver, w, ropts, iopts
        if rotate_y:
            if not numpy.may_share_memory(y, y_):
                y[...] = y_.reshape(y.shape)

        return ret

    def batch_run(
        self,
        x: npt.NDArray,
        y: Optional[npt.NDArray] = None,
        verbose: bool = True,
        n_chunk: int = 0,
        **run_kwargs: Any,
    ) -> npt.NDArray:
        r"""
           Batch RMSD runnner for multiple structures.
           Calculates the mobbRMSD matrix for a coordinate system.
           When only structure $X$ is provided,
           it returns the RMSD symmetric matrix $D(X,X)$;
           when both $X$ and $Y$ are provided,
           it returns the RMSD matrix $D(X,Y).

        Args:
            x (npt.NDArray): Reference coordinates $X\in\mathbb R^{d\times n}$, shape [n,d] or [m_X, n, d].
            y (npt.NDArray): Target coordinates $Y\in\mathbb R^{d\times n}$, shape [n,d] or [m_Y, n, d].
            verbose(bool): If the calculation takes a long time, display a progress bar.
            n_chunk (int): The maximum batch size for calculations performed in a single batch.
                           If set to <1, calculations are performed all at once.
            **run_kwargs: Options forwarded to the underlying run. Accepted keys:
                cutoff (float): Terminate when RMSD_L >= `cutoff` (RMSD_L: lower bound of the RMSD). Default inf.
                ub_cutoff (float): Terminate when RMSD_U >= `ub_cutoff` after a search cycle
                                   (RMSD_U: upper bound of the RMSD, i.e. the RMSD of the best solution found so far). Default inf.
                difflim (float): Terminate when RMSD_U**2 - RMSD_L**2 < `difflim * G / n`
                                 (G: sum of the auto-correlations of the two structures, n: number of atoms). Default 0.0.
                maxeval (int): Terminate when the number of evaluated nodes reaches `maxeval` or greater
                               (0: only one search cycle, < 0: not limited). Default -1.
                remove_com (bool): Remove centre of mass before calculation. Default True.
                sort_by_g (bool): Sort references by self-dispersion for better pruning. Default True.
                difflim_absolute (bool): Terminate when RMSD_U**2 - RMSD_L**2 < `2 * difflim**2` instead.
                                         Scheduled for discontinuation. Default False.
                Any remaining keyword arguments are passed to tqdm.trange for progress-bar customisation.

        Returns:
            ret (npt.NDArray): A mobbRMSD matrix, shape[$n_X$, $n_X$] if $Y$ is None, else shape[$n_X$, $n_Y$].
        """

        cutoff = run_kwargs.pop("cutoff", float("inf"))
        ub_cutoff = run_kwargs.pop("ub_cutoff", float("inf"))
        difflim = run_kwargs.pop("difflim", 0.0)
        maxeval = run_kwargs.pop("maxeval", -1)
        remove_com = run_kwargs.pop("remove_com", True)
        sort_by_g = run_kwargs.pop("sort_by_g", True)
        difflim_absolute = run_kwargs.pop("difflim_absolute", False)

        n_eval = 0

        if y is None:
            dt = x.dtype
            n_target, x_ = self._coerce_coords(x, dtype=dt)
            driver = _select_driver(self.d, dtype=dt)
            n_tri = (n_target * (n_target - 1)) // 2
            n_chunk_ = n_tri if n_chunk < 1 else self.njob * n_chunk
            ww = numpy.empty((self.njob * self.memsize), dtype=dt)

            ropts = numpy.array([cutoff, ub_cutoff, difflim], dtype=dt)
            iopts = numpy.array([maxeval], dtype=numpy.int32)

            if n_tri == n_chunk_ or not verbose:
                r_tri, log_n_eval = driver.batch_run_tri(
                    n_target,
                    n_tri,
                    1,
                    self.header,
                    x_,
                    ww,
                    ropts,
                    iopts,
                    remove_com,
                    sort_by_g,
                    difflim_absolute,
                )
                n_eval += int(numpy.exp(log_n_eval))
            else:
                n_lower = 1
                nrep = (n_tri + n_chunk_ - 1) // n_chunk_
                r_tri = numpy.empty(n_tri, dtype=dt)
                for i in trange(nrep, **run_kwargs):
                    l = n_lower - 1
                    u = min([l + n_chunk_, n_tri])
                    r_tri[l:u], log_n_eval = driver.batch_run_tri(
                        n_target,
                        min(n_chunk_, n_tri - n_lower + 1),
                        n_lower,
                        self.header,
                        x_,
                        ww,
                        ropts,
                        iopts,
                        remove_com,
                        sort_by_g,
                        difflim_absolute,
                    )
                    n_lower += n_chunk_
                    n_eval += int(numpy.exp(log_n_eval))
            ret = numpy.zeros([n_target, n_target], dtype=dt)
            k = 0
            for j in range(n_target):
                for i in range(j):
                    ret[i, j] = r_tri[k]
                    k += 1
            ret += ret.T
        else:
            dt = _select_dtype(x, y)
            n_reference, x_ = self._coerce_coords(x, dtype=dt)
            n_target, y_ = self._coerce_coords(y, dtype=dt)
            driver = _select_driver(self.d, dtype=dt)
            n_tri = n_reference * n_target
            n_chunk_ = n_tri if n_chunk < 1 else self.njob * n_chunk
            ww = numpy.empty((self.njob * self.memsize), dtype=dt)

            ropts = numpy.array([cutoff, ub_cutoff, difflim], dtype=dt)
            iopts = numpy.array([maxeval], dtype=numpy.int32)

            if n_tri == n_chunk_ or not verbose:
                ret, log_n_eval = driver.batch_run(
                    n_reference,
                    n_target,
                    n_tri,
                    1,
                    self.header,
                    x_,
                    y_,
                    ww,
                    ropts,
                    iopts,
                    remove_com,
                    sort_by_g,
                    difflim_absolute,
                )
                n_eval += int(numpy.exp(log_n_eval))
            else:
                n_lower = 1
                nrep = (n_tri + n_chunk_ - 1) // n_chunk_
                ret = numpy.empty(n_tri, dtype=dt)
                for i in trange(nrep, **run_kwargs):
                    l = n_lower - 1
                    u = min([l + n_chunk_, n_tri])
                    ret[l:u], log_n_eval = driver.batch_run(
                        n_reference,
                        n_target,
                        min(n_chunk_, n_tri - n_lower + 1),
                        n_lower,
                        self.header,
                        x_,
                        y_,
                        ww,
                        ropts,
                        iopts,
                        remove_com,
                        sort_by_g,
                        difflim_absolute,
                    )
                    n_lower += n_chunk_
                    n_eval += int(numpy.exp(log_n_eval))
            ret = ret.reshape([n_target, n_reference])
        del driver

        self.n_eval = n_eval

        return ret

    def min_span_tree(
        self,
        x: numpy.ndarray,
        remove_com: bool = True,
        sort_by_g: bool = True,
        verbose: bool = False,
        n_work: int = 0,
        *args,
        **kwargs,
    ) -> networkx.Graph:
        r"""
           Min_span_tree batch calculator.
           Calculate the minimum spanning tree (MST)
           for a sequence of coordinates.

        Args:
            x (npt.NDArray): Reference coordinates $X\in\mathbb R^{d\times n}$, shape [m, n, d].
            remove_com (bool): Remove the center of mass from the coodinates.
            sort_by_g (bool): Sort the reference structures in descending order of self-dispersion and perform the calculation.
                              This affects the computation time required to find an exact solution.
            verbose(bool): If the calculation takes a long time, display a progress bar.
            n_work(int): Maximum working memory size. If <1, then w*n*(n-1)/2.

        Returns:
            ret (networkx.Graph): A minimum spanning tree.
        """

        dt = x.dtype
        n_target, x_ = self._coerce_coords(x, dtype=dt)

        driver = _select_driver(self.d, dtype=dt)
        ropts = numpy.array([0.0, 0.0, 0.0], dtype=dt)
        iopts = numpy.array([n_work], dtype=numpy.int32)

        edges, weights, log_n_eval = driver.min_span_tree(
            n_target,
            self.header,
            x_,
            ropts,
            iopts,
            remove_com,
            sort_by_g,
            verbose,
        )
        del driver

        g = networkx.Graph()
        for e, w in zip(edges.T, weights):
            g.add_edge(e[0] - 1, e[1] - 1, weight=w)

        self.n_eval = int(numpy.exp(log_n_eval))

        return g

    def __del__(self):
        if hasattr(self, "mols"):
            del self.mols
        if hasattr(self, "att"):
            del self.att

    def __str__(self):
        kws = [
            f"mols={self.mols}",
            f"d={self.d}",
            f"method={self.method!r}",
        ]
        if self.constrained_depth >= 0:
            kws.append(f"constrained_depth={self.constrained_depth}")
        return "{}({})".format(type(self).__name__, ", ".join(kws))

    def __repr__(self):
        kws = [f"{key}={value!r}" for key, value in self.__dict__.items()]
        return "{}({})".format(type(self).__name__, ", ".join(kws))
