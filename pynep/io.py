"""Adapt GPUMD labels on Extended XYZ frames read by ASE."""

import warnings

import numpy as np
from ase.calculators.singlepoint import SinglePointCalculator
from ase.io.extxyz import key_val_str_to_dict


_HEADERS = {"lattice": "Lattice", "properties": "Properties", "pbc": "pbc"}


def gpumd_header(line):
    """ASE properties_parser for GPUMD files with mixed-case structure headers.

    Pass properties_parser=gpumd_header to ase.io.read with format="extxyz".
    ASE needs these keys before it parses the atom rows.
    """
    header = {}
    for key, value in key_val_str_to_dict(line).items():
        key = _HEADERS.get(key.lower(), key)
        if key == "Lattice":
            # ASE can leave a lower-case lattice as nine unshaped values.
            value = np.asarray(value).reshape(3, 3, order="F")
        header[key] = value
    return header


def _voigt(tensor):
    """Return symmetric stress components in ASE order, including on ASE 3.18."""
    tensor = np.asarray(tensor, dtype=float)
    if not np.isfinite(tensor).all():
        raise ValueError("Expected finite tensor components")
    if tensor.shape == (6,):
        return tensor
    matrix = tensor.reshape(3, 3)
    if not np.allclose(matrix, matrix.T):
        raise ValueError("An asymmetric tensor cannot be preserved as ASE Voigt stress")
    return matrix.flat[[0, 4, 8, 5, 2, 1]]


def normalize_gpumd(atoms):
    """Normalize one freshly read ASE frame in place and return it.

    Call immediately after ase.io.read, before editing the geometry or
    attaching a model. ASE already understands standard forces and stress.
    GPUMD's force column and symmetric virial are converted to single-point
    results. Virial takes precedence over stress. Other results, arrays and
    metadata are retained. No calculator is evaluated.

    For mixed-case structure headers, read with properties_parser=gpumd_header.
    """
    if any(k.lower() in _HEADERS for k in atoms.info):
        raise ValueError("Unparsed structure header. Read again with properties_parser=gpumd_header")
    info = {k: k.lower() for k in atoms.info if k.lower() in ("energy", "stress", "virial")}
    forces = [k for k in atoms.arrays if k.lower() in ("force", "forces")]
    if not info and not forces:
        return atoms

    calc = atoms.calc
    if calc is not None:
        if not isinstance(calc, SinglePointCalculator):
            raise ValueError("Normalize GPUMD labels before attaching a calculator")
        if calc.check_state(atoms):
            raise ValueError("Single-point labels belong to a different geometry")
    results = {} if calc is None else calc.results.copy()

    # Work on a copy until all labels have been checked.
    for key in forces:
        values = np.asarray(atoms.arrays[key], dtype=float)
        if values.shape != (len(atoms), 3) or not np.isfinite(values).all():
            raise ValueError("Expected three finite force components per atom")
        if "forces" in results and not np.array_equal(values, results["forces"]):
            raise ValueError("Conflicting force and forces columns")
        results["forces"] = values

    has_virial = "virial" in info.values()
    for key, name in info.items():
        if name == "stress" and has_virial:
            continue
        value = atoms.info[key]
        if name == "energy":
            if np.ndim(value) != 0 or not np.isfinite(value):
                raise ValueError("Expected a finite energy")
            value = float(value)
        elif name == "virial":
            volume = abs(np.linalg.det(atoms.cell))
            if not np.isfinite(volume) or volume == 0:
                raise ValueError("Virial conversion requires a nonzero cell volume")
            results["stress"] = -_voigt(value) / volume
            continue
        else:
            value = _voigt(value)
        if name in results and not np.array_equal(results[name], value):
            raise ValueError(f"Conflicting {name} labels")
        results[name] = value

    # Older ASE releases also leave copies of standard results in info/arrays.
    if calc is None or has_virial or results.keys() != calc.results.keys():
        atoms.calc = SinglePointCalculator(atoms, **results)
    for key in forces:
        del atoms.arrays[key]
    for key in info:
        del atoms.info[key]
    return atoms


def _deprecated(name, replacement):
    warnings.warn(
        f"pynep.io.{name} is deprecated and will be removed in the next release. "
        f"Use {replacement} for Extended XYZ. Migrate reading and writing together "
        "to avoid duplicate ASE labels. Convert legacy .in files with "
        "tools/convert_legacy_nep.py.",
        DeprecationWarning, stacklevel=3,
    )


def load_nep(filename, ftype="exyz"):
    """Deprecated for one release. Use ase.io.read and, if needed, normalize_gpumd."""
    from . import _legacy_io

    _deprecated("load_nep", "ase.io.read and, for GPUMD aliases, normalize_gpumd")
    return _legacy_io.load_nep(filename, ftype)


def dump_nep(filename, frames, ftype="exyz", dvi_virial=False):
    """Deprecated for one release. Use ase.io.write on ASE single-point frames."""
    from . import _legacy_io

    _deprecated("dump_nep", "ase.io.write")
    return _legacy_io.dump_nep(filename, frames, ftype, dvi_virial)


def Proc_block(lines):
    """Deprecated for one release. Read Extended XYZ frames with ase.io.read."""
    from . import _legacy_io

    _deprecated("Proc_block", "ase.io.read")
    return _legacy_io.Proc_block(lines)
