"""Optional CuPy backend for PyNEP descriptors and parameter gradients."""

import numpy as np
from ase.data import atomic_numbers

from .model import _model
from .source import cuda_source


def _pack_cells(cells, cutoff, counts):
    """Use the CPU expanded-cell convention, including skew and left-handed cells."""
    # ASE keeps the three cell vectors in rows. The NEP matrix has them in columns.
    cells = np.asarray(cells, dtype=np.float64)
    if not np.isfinite(cells).all():
        raise ValueError("Nonfinite cell")
    def cofactors(a):
        x, y, z = a.transpose(1, 0, 2)
        return np.stack((np.cross(y, z), np.cross(z, x), np.cross(x, y)), axis=1)

    def det(a, cof):
        v = a[:, :, 0] * cof[:, :, 0]
        return v[:, 0] + v[:, 1] + v[:, 2]

    cof = cofactors(cells)
    volume = np.abs(det(cells, cof))
    if np.any(volume <= 0):
        raise ValueError("Non-invertible periodic cell")
    thickness = volume[:, None] / np.sqrt((cof * cof).sum(axis=-1))
    replicas = np.ceil((2 * cutoff) / thickness)
    if (not np.isfinite(replicas).all() or np.any(replicas < 1)
            or np.any(replicas.prod(axis=1) * counts > 2**31 - 32)):
        raise ValueError("Too many periodic images")
    expanded = cells * replicas[:, :, None]
    cof = cofactors(expanded)
    inv = cof / det(expanded, cof)[:, None, None]
    matrices = np.concatenate((cells.transpose(0, 2, 1), expanded.transpose(0, 2, 1), inv), axis=1)
    offsets = np.cumsum(counts, dtype=np.int64) - counts
    meta = np.column_stack((offsets, counts, replicas)).astype(np.int32)
    return np.ascontiguousarray(matrices), meta


class CudaNEP:
    """Batch evaluator. Only coordinates, metadata and model parameters start on host."""

    def __init__(self, model_file):
        try:
            import cupy as cp
        except ImportError as exc:
            raise ImportError('CUDA requires CuPy. Install PyNEP with the [gpu] extra.') from exc
        self.cp = cp
        self.device = cp.cuda.Device().id
        species, spec, self.rr, self.ra, params, net = _model(model_file)
        self._cell_cache = None
        self.lookup = np.full(119, -1, dtype=np.int32)
        for i, symbol in enumerate(species):
            self.lookup[atomic_numbers[symbol]] = i
        self.nt = len(species)
        self.separate = spec["SEPARATE_ANN"]
        self.warps = spec["WARPS"]
        self.dim = spec["NR"] + spec["NA"] * spec["NL"]
        self.width = (self.dim + 2) * spec["NH"]
        weights = cp.asarray(params, blocking=True)
        self.ann = weights[:net]
        self.c = weights[net + 1:-self.dim]
        self.scales = weights[-self.dim:]
        self.module = cp.RawModule(code=cuda_source(spec), options=("--std=c++17", "--fmad=false"))

    def _check_device(self):
        if self.cp.cuda.Device().id != self.device:
            raise ValueError("Use the CUDA device on which this calculator was initialized")

    def _cell_data(self, cells, counts):
        # Keep just one small batch of host metadata (about 10 KiB at 32 frames).
        if len(counts) > 32:
            return _pack_cells(cells, self.rr, counts)
        cells = np.asarray(cells, dtype=np.float64)
        # ASE cells may change in place. Snapshot their values and the frame layout.
        key = (self.rr, counts.tobytes(), cells.tobytes())
        cached = self._cell_cache
        if cached is not None and cached[0] == key:
            return cached[1]
        packed = _pack_cells(cells, self.rr, counts)
        self._cell_cache = (key, packed)
        return packed

    def _descriptors(self, frames):
        self._check_device()
        cp = self.cp
        frames = tuple(frames)
        counts = np.fromiter(map(len, frames), dtype=np.int64, count=len(frames))
        n = int(counts.sum())
        if not n or np.any(counts == 0) or n > (2**31 - 1) // 3:
            raise ValueError("Expected a nonempty batch of nonempty structures")
        if not np.asarray([f.pbc for f in frames]).all():
            raise ValueError("CUDA requires three periodic directions")
        numbers = np.concatenate([f.numbers for f in frames])
        if numbers.min() < 1 or numbers.max() >= len(self.lookup):
            raise ValueError("Invalid atomic numbers")
        types = self.lookup[numbers]
        if types.min() < 0:
            raise ValueError("Unknown element for this NEP model")
        positions = np.ascontiguousarray(np.concatenate([f.positions for f in frames]), dtype=np.float64)
        if not np.isfinite(positions).all():
            raise ValueError("Nonfinite atomic coordinates")
        geometry, meta = self._cell_data([f.cell.array for f in frames], counts)
        ids = np.repeat(np.arange(len(frames), dtype=np.int32), counts)
        q = cp.empty((n, self.dim), dtype=cp.float64)
        flag = cp.zeros(1, dtype=cp.int32)
        gt = cp.asarray(types)
        args = (cp.asarray(positions), gt, cp.asarray(ids), cp.asarray(meta), cp.asarray(geometry),
                self.c, self.scales, np.float64(self.rr), np.float64(self.ra), np.int32(n), q, flag)
        self.module.get_function("descriptors")(
            ((n + self.warps - 1) // self.warps,), (32 * self.warps,), args)
        if flag.item():
            raise ValueError("Coincident atoms within a periodic cell")
        return q, gt

    def descriptor(self, atoms):
        """Return a single frame as a host array for the ASE API."""
        return self.descriptors([atoms]).get()

    def evaluate(self, atoms, properties, results):
        """Reuse device descriptors when both host properties are requested."""
        q, types = self._descriptors([atoms])
        if "descriptor" in properties:
            results["descriptor"] = q.get()
        if "B_projection" in properties:
            results["B_projection"] = self._project_validated(q, types).get()

    def descriptors(self, frames):
        return self._descriptors(frames)[0]

    def project(self, q, types=None):
        """Map scaled, device-resident descriptors to rows of B_projection."""
        self._check_device()
        cp = self.cp
        if (not isinstance(q, cp.ndarray) or q.device.id != self.device
                or q.dtype != cp.float64 or not q.flags.c_contiguous or q.data.ptr % 8
                or q.ndim != 2 or q.shape[1] != self.dim or q.shape[0] == 0):
            raise ValueError(f"Expected a contiguous FP64 CUDA array (N, {self.dim}) on this device")
        if not self.separate:
            types = cp.empty(0, dtype=cp.int32)
        else:
            if not isinstance(types, cp.ndarray) or types.device.id != self.device or (
                    types.dtype != cp.int32 or not types.flags.c_contiguous or types.data.ptr % 4
                    or types.shape != (len(q),) or int(types.min()) < 0 or int(types.max()) >= self.nt):
                raise ValueError("Expected contiguous, zero-based int32 model type indices")
        return self._project_validated(q, types)

    def _project_validated(self, q, types):
        """Project arrays from _descriptors or the checked public project method."""
        out = self.cp.empty((len(q), self.width), dtype=self.cp.float64)
        self.module.get_function("projection")((len(q),), (128,), (q, self.ann, types, out))
        return out

    def gradients(self, frames):
        q, types = self._descriptors(frames)
        return self._project_validated(q, types)
