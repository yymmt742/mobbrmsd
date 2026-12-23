# -*- coding: utf-8 -*-
"""mobbrmsd driver routine"""

import json
import numpy
import numpy.typing as npt
import networkx
from pathlib import Path
from typing import Union, Optional, List, Any
from tqdm import trange
from .dataclass import molecules, molecular_system, _sort_species_structurally

_DISPATCH_FILE = Path(__file__).parent / "_dispatch.json"


def _load_dispatch_thresholds():
    with open(_DISPATCH_FILE) as _f:
        _data = json.load(_f)
    return [(e["n_apm_min"], e["n_mol_threshold"]) for e in _data["thresholds"]]


_DISPATCH_THRESHOLDS = _load_dispatch_thresholds()


def _auto_use_so3(mols_list) -> bool:
    """Return True when SO3-BB is expected to be faster than vanilla B&B.

    Applies the empirical dispatch table from _dispatch.json.
    Rule: sort thresholds by decreasing n_apm_min; use SO3 when
    max(n_mol) across species reaches the threshold for the system's
    max n_apm.
    """
    n_mol_max = max(m.n_mol for m in mols_list)
    n_apm_max = max(m.n_apm for m in mols_list)
    for n_apm_min, thr in _DISPATCH_THRESHOLDS:
        if n_apm_max >= n_apm_min:
            return n_mol_max >= thr
    return False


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
        use_so3: bool = False,
    ) -> None:

        self.header = header.copy()
        self.d = d
        self.use_so3 = use_so3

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
            cutoff (float): Terminate the calculation as soon as the lowerbound reaches `cutoff` or greater (RMSD-based).
            ub_cutoff (float): Terminate the calculation as soon as the upperbound reaches `ub_cutoff` or greater (RMSD-based).
            difflim (float): Terminate the calculation as soon as the difference between the upper and lowerbounds becomes `difflim` or less.
            maxeval (int): Terminate the calculation when the number of evaluated nodes exceeds `maxeval`.
                           At least one pruning cycle will be excuted.
                           When maxeval < 0, the calculation continues until an exact solution is found.
            difflim_absolute (bool): Use `difflim` in terms of RMSD (multiply the evaluation function by 1/n and take the square root).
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


def _select_driver_so3(d: int, dtype=None):
    """Select SO3/SO2 B&B extension driver for d=2 or d=3."""
    dt = numpy.float64 if dtype is None else numpy.dtype(dtype)
    if d == 3:
        if dt == numpy.float64:
            try:
                from .mobbrmsd_3ddp_so3 import driver_so3 as driver
                return driver
            except ImportError:
                pass
        elif dt == numpy.float32:
            try:
                from .mobbrmsd_3dsp_so3 import driver_so3 as driver
                return driver
            except ImportError:
                pass
    elif d == 2:
        if dt == numpy.float64:
            try:
                from .mobbrmsd_2ddp_so3 import driver_so2 as driver
                return driver
            except ImportError:
                pass
        elif dt == numpy.float32:
            try:
                from .mobbrmsd_2dsp_so3 import driver_so2 as driver
                return driver
            except ImportError:
                pass
    raise ValueError(
        f"SO3/SO2 B&B mode requires d=2 or d=3 (float64 or float32); got d={d}, dtype={dt}."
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


class mobbrmsd:
    """mobbrmsd driver class.

    Args:
        mols: molecules/molecular_system specifier.
        d (int): Spatial dimension. default=3.
    """

    def __init__(
        self,
        mols: molecular_system,
        d: int = 3,
        use_so3: Union[bool, str] = "auto",
        greedy: bool = False,
    ) -> None:

        if type(mols) is molecules:
            mols = molecular_system([mols])
        self.mols = mols

        if not isinstance(mols, molecular_system):
            raise ValueError(f"mols must be molecular_system, got {type(mols)}")

        # Sort species ascending n_mol (improves pruning; ordering effect up to 35x on vanilla)
        mols_list = list(mols.mols)
        natom_total = sum(m.n_apm * m.n_mol for m in mols_list)
        ao_in = (
            numpy.asarray(mols.atom_order, dtype=numpy.intp)
            if mols.atom_order is not None
            else numpy.arange(natom_total, dtype=numpy.intp)
        )
        sorted_mols, sorted_ao = _sort_species_structurally(mols_list, ao_in)
        if mols.atom_order is None and numpy.array_equal(sorted_ao, ao_in):
            self._atom_order = None
        else:
            self._atom_order = sorted_ao

        # Auto dispatch
        if use_so3 == "auto":
            use_so3 = _auto_use_so3(sorted_mols)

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

        ms = []
        for m in sorted_mols:
            ms += add_molecule(m)

        self.use_so3 = bool(use_so3)
        self.greedy = bool(greedy)
        driver = _select_driver(d, dtype=None)
        att = driver.decode_attributes(ms)
        self.d = att[0]
        self.natom = att[1]
        self.n_header = att[2]
        self.n_int = att[3]
        self.n_float = att[4]
        self.n_rot = att[5]
        self.memsize = att[6]
        self.njob = att[7]
        self.header = driver.decode_header(ms, self.n_header)
        del driver
        if self.use_so3 and self.d in (2, 3):
            self.ms_seq = numpy.array(ms, dtype=self.header.dtype)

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
        if self.use_so3 and self.d in (2, 3):
            driver_so3 = _select_driver_so3(self.d, dtype=dt)
            rmsd_val = driver_so3.so3_run_rmsd(self.ms_seq, x_, y_, self.greedy)
            del driver_so3
            return float(rmsd_val)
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

            When ``use_so3=True`` (set at construction), runs the SO3 iso_bb
            branch-and-bound to global optimality over SO(3) and returns a
            :class:`mobbrmsd_result` whose ``rmsd()``, ``upperbound()``,
            ``lowerbound()``, ``n_eval()``, and ``rotmat()`` are all populated.
            ``ub_cutoff`` is supported in SO3 mode: when the best RMSD found
            reaches ``ub_cutoff``, the B&B terminates early and
            ``result.is_finished()`` returns ``False``.
            ``cutoff``/``difflim``/``maxeval`` have no effect in SO3 mode.

        Args:
            x (npt.NDArray): Reference coordinates $X\in\mathbb R^{d\times n}$, shape [n,d].
            y (npt.NDArray): Target coordinates $Y\in\mathbb R^{d\times n}$, shape [n,d].
                             if rotate_y=True, the best structure discovered is assigned.
            cutoff (float): Terminate the calculation as soon as the lowerbound reaches `cutoff` or greater (RMSD-based).
            ub_cutoff (float): Terminate the calculation as soon as the upperbound reaches `ub_cutoff` or greater (RMSD-based).
            difflim (float): Terminate the calculation as soon as the difference between the upper and lowerbounds becomes `difflim` or less.
            maxeval (int): Terminate the calculation when the number of evaluated nodes exceeds `maxeval`.
                           At least one pruning cycle will be excuted.
                           When maxeval < 0, the calculation continues until an exact solution is found.
            remove_com (bool): Remove the center of mass from the coodinates.
            sort_by_g (bool): Sort the reference structures in descending order of self-dispersion and perform the calculation.
                              This affects the computation time required to find an exact solution.
            difflim_absolute (bool): Use `difflim` in terms of RMSD (multiply the evaluation function by 1/n and take the square root).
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
        if self.use_so3 and self.d in (2, 3):
            driver_so3 = _select_driver_so3(self.d, dtype=dt)
            # Always pass ub_cutoff: f2py does not support Fortran OPTIONAL for
            # intent(in) scalars (it always passes &ub_cutoff, making present()
            # return .true.).  Sentinel: float("inf") = "no cutoff".
            iret, rret, rot = driver_so3.so3_run(
                self.ms_seq, x_, y_, self.greedy, get_rotation,
                self.n_int, self.n_float, self.n_rot,
                ub_cutoff=numpy.array(ub_cutoff, dtype=dt)
            )
            ret = mobbrmsd_result(driver_so3, self.d, self.header, iret, rret, rot, use_so3=True)
            del driver_so3
            return ret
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

        ret = mobbrmsd_result(driver, self.d, self.header, iret, rret, rot, w=w, use_so3=self.use_so3)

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
           it returns the RMSD matrix $D(X,Y)$.

           When ``use_so3=True`` (set at construction), each pair is solved
           exactly with SO3 iso_bb.  The cutoff/ub_cutoff/difflim/maxeval
           options have no effect in SO3 mode.

        Args:
            x (npt.NDArray): Reference coordinates $X\in\mathbb R^{d\times n}$, shape [n,d] or [m_X, n, d].
            y (npt.NDArray): Target coordinates $Y\in\mathbb R^{d\times n}$, shape [n,d] or [m_Y, n, d].
            verbose(bool): If the calculation takes a long time, display a progress bar.
            n_chunk (int): The maximum batch size for calculations performed in a single batch.
                           If set to <1, calculations are performed all at once.
            **run_kwargs: Options forwarded to the underlying run. Accepted keys:
                cutoff (float): Terminate as soon as the lowerbound reaches `cutoff` (RMSD-based). Default inf.
                ub_cutoff (float): Terminate as soon as the upperbound reaches `ub_cutoff` (RMSD-based). Default inf.
                difflim (float): Terminate when upper−lower bound gap ≤ `difflim`. Default 0.0.
                maxeval (int): Max nodes to evaluate (exact solution when < 0). Default -1.
                remove_com (bool): Remove centre of mass before calculation. Default True.
                sort_by_g (bool): Sort references by self-dispersion for better pruning. Default True.
                difflim_absolute (bool): Interpret `difflim` in RMSD units. Scheduled for discontinuation. Default False.
                Any remaining keyword arguments are passed to tqdm.trange for progress-bar customisation.

        Returns:
            ret (npt.NDArray): A mobbRMSD matrix, shape[$n_X$, $n_X$] if $Y$ is None, else shape[$n_Y$, $n_X$].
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
            if self.use_so3 and self.d in (2, 3):
                n_target, x_ = self._coerce_coords(x, dtype=dt)
                driver_so3 = _select_driver_so3(self.d, dtype=dt)
                n_tri = (n_target * (n_target - 1)) // 2
                n_chunk_ = n_tri if n_chunk < 1 else self.njob * n_chunk
                if n_tri == n_chunk_ or not verbose:
                    r_tri, log_n_eval = driver_so3.so3_batch_run_tri(
                        self.ms_seq, n_target, n_tri, 1, x_, self.greedy
                    )
                    n_eval += int(numpy.exp(log_n_eval))
                else:
                    n_lower = 1
                    nrep = (n_tri + n_chunk_ - 1) // n_chunk_
                    r_tri = numpy.empty(n_tri, dtype=dt)
                    for _i in trange(nrep, **run_kwargs):
                        _l = n_lower - 1
                        _u = min(_l + n_chunk_, n_tri)
                        r_tri[_l:_u], log_n_eval = driver_so3.so3_batch_run_tri(
                            self.ms_seq, n_target, min(n_chunk_, n_tri - n_lower + 1),
                            n_lower, x_, self.greedy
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
                del driver_so3
                self.n_eval = n_eval
                return ret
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
            if self.use_so3 and self.d in (2, 3):
                n_reference, x_ = self._coerce_coords(x, dtype=dt)
                n_target, y_ = self._coerce_coords(y, dtype=dt)
                driver_so3 = _select_driver_so3(self.d, dtype=dt)
                n_total = n_reference * n_target
                n_chunk_ = n_total if n_chunk < 1 else self.njob * n_chunk
                if n_total == n_chunk_ or not verbose:
                    r_flat, log_n_eval = driver_so3.so3_batch_run(
                        self.ms_seq, n_reference, n_target, n_total, 1, x_, y_, self.greedy
                    )
                    n_eval += int(numpy.exp(log_n_eval))
                else:
                    n_lower = 1
                    nrep = (n_total + n_chunk_ - 1) // n_chunk_
                    r_flat = numpy.empty(n_total, dtype=dt)
                    for _i in trange(nrep, **run_kwargs):
                        _l = n_lower - 1
                        _u = min(_l + n_chunk_, n_total)
                        r_flat[_l:_u], log_n_eval = driver_so3.so3_batch_run(
                            self.ms_seq, n_reference, n_target,
                            min(n_chunk_, n_total - n_lower + 1), n_lower, x_, y_, self.greedy
                        )
                        n_lower += n_chunk_
                        n_eval += int(numpy.exp(log_n_eval))
                ret = r_flat.reshape([n_target, n_reference])
                del driver_so3
                self.n_eval = n_eval
                return ret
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
        n_piv: int | None = None,
        use_dyn_piv: bool = False,
        use_vpt: bool = False,
        use_fps: bool = False,
        *args,
        **kwargs,
    ) -> networkx.Graph:
        r"""
           Min_span_tree batch calculator.
           Calculate the minimum spanning tree (MST)
           for a sequence of coordinates.

           In SO3 mode (``use_so3=True``, ``d==3``) uses pivot-based Prim B&B.

        Args:
            x (npt.NDArray): Reference coordinates $X\in\mathbb R^{d\times n}$, shape [m, n, d].
            remove_com (bool): Remove the center of mass from the coodinates.
            sort_by_g (bool): Sort the reference structures in descending order of self-dispersion and perform the calculation.
                              This affects the computation time required to find an exact solution.
            verbose(bool): If the calculation takes a long time, display a progress bar.
            n_work(int): Maximum working memory size. If <1, then w*n*(n-1)/2.
            n_piv (int | None): (SO3 mode) Number of pivot structures for triangle-inequality pruning.
                ``None`` uses all n structures (default). ``0`` disables pivots.
            use_dyn_piv (bool): (SO3 mode) Enable dynamic pivot selection.
            use_vpt (bool): (SO3 mode) Enable VP-tree acceleration.
            use_fps (bool): (SO3 mode) Use farthest-point sampling for pivot selection.

        Returns:
            ret (networkx.Graph): A minimum spanning tree.
        """

        dt = x.dtype
        n_target, x_ = self._coerce_coords(x, dtype=dt)

        if self.use_so3 and self.d in (2, 3):
            if n_piv is None:
                n_piv = n_target
            driver_so3 = _select_driver_so3(self.d, dtype=dt)
            n_tri = n_target * (n_target - 1) // 2
            edges, weights, log_n_eval, n_eval_per_pair = driver_so3.so3_prim_mst(
                self.ms_seq, n_target, n_tri, x_, n_piv=n_piv,
                use_dyn_piv=int(use_dyn_piv), use_vpt=int(use_vpt),
                use_fps=int(use_fps)
            )
            self.mst_n_eval_per_pair = n_eval_per_pair
            del driver_so3
        else:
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

    def so3_kruskal_mst(
        self,
        x: numpy.ndarray,
        n_piv: int = 0,
        *args,
        **kwargs,
    ) -> networkx.Graph:
        r"""
           Exact MST via incremental SO3 B&B (Kruskal variant).

           Processes pairs in greedy-ascending order. After a spanning tree is
           found (phase A), the cutoff is tightened; remaining pairs are then
           computed in OMP-parallel (phase B). A final Kruskal on all exact
           RMSDs gives the globally optimal MST.

           Only available when ``use_so3=True`` and ``d==3``; falls back to
           :py:meth:`min_span_tree` otherwise.

        Args:
            x (npt.NDArray): Reference coordinates, shape [m, n, d].
            n_piv (int): Number of pivot structures for triangle-inequality
                pruning. 0 disables (default). Values 3–5 are typical.

        Returns:
            ret (networkx.Graph): A minimum spanning tree.
        """
        dt = x.dtype
        n_target, x_ = self._coerce_coords(x, dtype=dt)

        if self.use_so3 and self.d in (2, 3):
            driver_so3 = _select_driver_so3(self.d, dtype=dt)
            n_tri = n_target * (n_target - 1) // 2
            edges, weights, log_n_eval, n_eval_per_pair = driver_so3.so3_kruskal_mst(
                self.ms_seq, n_target, n_tri, x_, n_piv=n_piv
            )
            self.mst_n_eval_per_pair = n_eval_per_pair
            del driver_so3
        else:
            return self.min_span_tree(x, *args, **kwargs)

        g = networkx.Graph()
        for e, w in zip(edges.T, weights):
            g.add_edge(e[0] - 1, e[1] - 1, weight=w)

        self.n_eval = int(numpy.exp(log_n_eval))

        return g

    def so3_prim_mst(
        self,
        x: numpy.ndarray,
        n_piv: int | None = None,
        use_dyn_piv: bool = False,
        use_vpt: bool = False,
        use_fps: bool = False,
        *args,
        **kwargs,
    ) -> networkx.Graph:
        r"""
           Exact MST via sequential Prim B&B.

           Grows the tree vertex by vertex.  When vertex u is added, B&B is
           called for each remaining vertex v with ``cutoff=key[v]`` (the current
           best RMSD from v to any tree vertex).  The cutoff tightens as the tree
           grows, exploiting per-vertex structure more than the global Kruskal
           cutoff.

           Only available when ``use_so3=True`` and ``d==3``; falls back to
           :py:meth:`min_span_tree` otherwise.

        Args:
            x (npt.NDArray): Reference coordinates, shape [m, n, d].
            n_piv (int | None): Number of pivot structures for
                triangle-inequality pruning. ``None`` (default) uses all n
                structures as pivots (maximum pruning). ``0`` disables pivots.

        Returns:
            ret (networkx.Graph): A minimum spanning tree.
        """
        dt = x.dtype
        n_target, x_ = self._coerce_coords(x, dtype=dt)
        if n_piv is None:
            n_piv = n_target

        if self.use_so3 and self.d in (2, 3):
            driver_so3 = _select_driver_so3(self.d, dtype=dt)
            n_tri = n_target * (n_target - 1) // 2
            edges, weights, log_n_eval, n_eval_per_pair = driver_so3.so3_prim_mst(
                self.ms_seq, n_target, n_tri, x_, n_piv=n_piv,
                use_dyn_piv=int(use_dyn_piv), use_vpt=int(use_vpt),
                use_fps=int(use_fps)
            )
            self.mst_n_eval_per_pair = n_eval_per_pair
            del driver_so3
        else:
            return self.min_span_tree(x, *args, **kwargs)

        g = networkx.Graph()
        for e, w in zip(edges.T, weights):
            g.add_edge(e[0] - 1, e[1] - 1, weight=w)

        self.n_eval = int(numpy.exp(log_n_eval))

        return g

    def so3_boruvka_mst(
        self,
        x: numpy.ndarray,
        n_piv: int = 0,
        *args,
        **kwargs,
    ) -> networkx.Graph:
        r"""
           Exact MST via Borůvka B&B.

           Runs O(log n) rounds.  In each round every component independently
           finds its cheapest outgoing edge using B&B with per-component cutoffs
           (``min(cheapest_w[comp(u)], cheapest_w[comp(v)])``) that tighten
           progressively within the round.  After round 1 the global cutoff is
           already the MST weight, so later rounds need very few B&B nodes.

           Only available when ``use_so3=True`` and ``d==3``; falls back to
           :py:meth:`min_span_tree` otherwise.

        Args:
            x (npt.NDArray): Reference coordinates, shape [m, n, d].
            n_piv (int): Number of pivot structures for triangle-inequality
                pruning. 0 disables (default). Values 3–5 are typical.
                Pivot distances (exact RMSD to the first n_piv structures)
                are precomputed once; pairs whose triangle-inequality lower
                bound exceeds the current cutoff are skipped without B&B.

        Returns:
            ret (networkx.Graph): A minimum spanning tree.
        """
        dt = x.dtype
        n_target, x_ = self._coerce_coords(x, dtype=dt)

        if self.use_so3 and self.d in (2, 3):
            driver_so3 = _select_driver_so3(self.d, dtype=dt)
            n_tri = n_target * (n_target - 1) // 2
            edges, weights, log_n_eval, n_eval_per_pair = driver_so3.so3_boruvka_mst(
                self.ms_seq, n_target, n_tri, x_, n_piv=n_piv
            )
            self.mst_n_eval_per_pair = n_eval_per_pair
            del driver_so3
        else:
            return self.min_span_tree(x, *args, **kwargs)

        g = networkx.Graph()
        for e, w in zip(edges.T, weights):
            g.add_edge(e[0] - 1, e[1] - 1, weight=w)

        self.n_eval = int(numpy.exp(log_n_eval))

        return g

    @property
    def mst_n_eval_stats(self) -> dict:
        r"""
        Statistics of per-pair B&B node evaluation counts from the last MST call.

        Available after :py:meth:`min_span_tree` (SO3 mode),
        :py:meth:`so3_kruskal_mst`, :py:meth:`so3_prim_mst`, or
        :py:meth:`so3_boruvka_mst`.

        Returns:
            dict with keys ``sum``, ``mean``, ``min``, ``max``, ``median``,
            ``std``, ``n_pairs``, and ``n_eval_per_pair`` (the raw array).
        """
        arr = getattr(self, "mst_n_eval_per_pair", None)
        if arr is None:
            raise AttributeError("No MST node-eval data: call min_span_tree or so3_kruskal_mst first.")
        return {
            "n_pairs": int(arr.size),
            "sum": int(arr.sum()),
            "mean": float(arr.mean()),
            "min": int(arr.min()),
            "max": int(arr.max()),
            "median": float(numpy.median(arr)),
            "std": float(arr.std()),
            "n_eval_per_pair": arr,
        }

    def __del__(self):
        if hasattr(self, "mols"):
            del self.mols
        if hasattr(self, "att"):
            del self.att

    def __str__(self):
        kws = [
            f"mols={self.mols}",
            f"d={self.d}",
        ]
        return "{}({})".format(type(self).__name__, ", ".join(kws))

    def __repr__(self):
        kws = [f"{key}={value!r}" for key, value in self.__dict__.items()]
        return "{}({})".format(type(self).__name__, ", ".join(kws))
