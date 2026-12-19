"""CPU geometry preparation and array layouts for the native NEP extension."""

import contextlib
import os

import numpy as np
from ase.calculators.calculator import PropertyNotImplementedError

from ..nep import NepCalculator


def _stress(virials, atoms):
    virial = np.asarray(virials).reshape(3, 3, -1).sum(axis=2)
    stress = -0.5 * (virial + virial.T) / atoms.get_volume()
    return stress.flat[[0, 4, 8, 5, 2, 1]]


class CpuNEP:
    """One native calculator per instance. Batch rows follow frame and atom order."""

    def __init__(self, model_file):
        with open(os.devnull, "w") as devnull:
            with contextlib.redirect_stdout(devnull), contextlib.redirect_stderr(
                devnull
            ):
                self.calc = NepCalculator(model_file)
        self.type_dict = {e: i for i, e in enumerate(self.calc.info["element_list"])}

    def set_atoms(self, atoms):
        """Embed only nonperiodic directions in a box wider than any interaction."""
        if not len(atoms):
            raise ValueError("Empty structure")
        pbc = atoms.pbc
        cell = atoms.cell.array
        positions = atoms.positions
        if not np.isfinite(cell).all() or not np.isfinite(positions).all():
            raise ValueError("Nonfinite cell or coordinates")
        if pbc.all():
            if abs(np.linalg.det(cell)) <= 1e-12:
                raise ValueError("Singular periodic cell")
        else:
            # Orthogonal vacuum directions cannot be cancelled by adding any
            # periodic translation, even for a skew slab or a tilted wire.
            periodic = cell[pbc]
            if len(periodic) and np.linalg.matrix_rank(periodic) != len(periodic):
                raise ValueError("Dependent periodic vectors")
            axes = np.linalg.qr(periodic.T, mode="complete")[0][:, len(periodic):].T
            extent = np.ptp(positions @ axes.T, axis=0)
            padding = 2 * self.calc.info["radial_cutoff"]
            cell = cell.copy()
            cell[~pbc] = axes * (extent + padding)[:, None]
        types = [self.type_dict[s] for s in atoms.get_chemical_symbols()]
        self.calc.setAtoms_array(types, np.ascontiguousarray(cell.T),
                                 np.ascontiguousarray(positions.T))

    def _descriptor_rows(self, count):
        return self.calc.getDescriptors_array().reshape(-1, count).T

    def _projection_rows(self, count):
        return self.calc.getB_projection_array().reshape(count, -1)

    def descriptor(self, atoms):
        self.set_atoms(atoms)
        return self._descriptor_rows(len(atoms))

    def descriptors(self, frames):
        return self._rows(frames, projection=False)

    def gradients(self, frames):
        return self._rows(frames, projection=True)

    def _rows(self, frames, *, projection):
        frames = tuple(frames)
        if not frames:
            raise ValueError("Expected a nonempty batch")
        count = sum(map(len, frames))
        offset = 0
        for atoms in frames:
            self.set_atoms(atoms)
            if offset == 0:
                width = self.calc._geometry_width(projection)
                out = np.empty((count, width), dtype=np.float64)
            rows = out[offset:offset + len(atoms)]
            if projection:
                # The native kernel writes every column in atom-major order.
                self.calc._projection_into(rows)
            else:
                rows[:] = self._descriptor_rows(len(atoms))
            offset += len(atoms)
        return out

    def project(self, q, types=None):
        if types is not None:
            raise NotImplementedError("CPU descriptor-only projection is single-element")
        # get_descriptor transposes descriptor-major storage. Check alignment
        # before copying its output into the native projection's row order.
        if isinstance(q, np.ndarray) and q.ndim == 2 and q.dtype == np.float64:
            if not q.flags.aligned:
                raise ValueError("Scaled descriptors must be aligned for double precision")
            if q.flags.f_contiguous and not q.flags.c_contiguous:
                q = np.ascontiguousarray(q)
        return self.calc.getProjectionFromDescriptors_array(q)

    def descriptor_weights(self, atoms, df_dq):
        weights = np.asarray(df_dq, dtype=np.float64)
        shape = (len(atoms), self.calc.info["num_node"])
        if weights.shape == shape:
            weights = weights.T.ravel()
        elif weights.shape != (shape[0] * shape[1],):
            raise ValueError(f"Expected descriptor weights of shape {shape} or a flat vector")
        return weights

    def descriptor_grad(self, atoms, weights):
        self.set_atoms(atoms)
        weights = np.ascontiguousarray(weights, dtype=np.float64)
        forces, virials = self.calc._get_descriptor_grad_arrays(weights)
        return forces.reshape(3, -1).T, _stress(virials, atoms)

    def evaluate(self, atoms, properties, results):
        """Fill the requested single-frame properties using the same native geometry."""
        self.set_atoms(atoms)
        if any(p in properties for p in ("energy", "energies", "forces", "stress")):
            energies, forces, virials = self.calc._get_efs_arrays("stress" in properties)
            results["energy"] = np.sum(energies)
            results["energies"] = energies
            results["forces"] = forces.reshape(3, -1).T
            if "stress" in properties:
                if not atoms.pbc.any():
                    raise PropertyNotImplementedError
                results["stress"] = _stress(virials, atoms)

        if "descriptor" in properties:
            results["descriptor"] = self._descriptor_rows(len(atoms))
        if "latent" in properties:
            results["latent"] = self.calc._get_latent_array().reshape(-1, len(atoms)).T
        if "B_projection" in properties:
            results["B_projection"] = self._projection_rows(len(atoms))
