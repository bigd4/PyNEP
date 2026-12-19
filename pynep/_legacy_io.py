"""Frozen compatibility implementation for the one-release pynep.io transition."""

from contextlib import ExitStack
from hashlib import sha256
from io import StringIO
import os
from pathlib import Path
import re
import shutil
from tempfile import TemporaryDirectory
import warnings

import numpy as np
from ase import Atoms
from ase.calculators.calculator import PropertyNotImplementedError
from ase.calculators.singlepoint import SinglePointCalculator
from ase.io import read
from ase.io.extxyz import key_val_str_to_dict, output_column_format


_REFERENCE_GEOMETRY = "_pynep_reference_geometry"
_TRAINING_LABELS = ("energy", "forces", "stress")


def _geometry_key(atoms):
    # Atoms.copy() retains info but drops the SinglePointCalculator.
    digest = sha256()
    for array in (atoms.numbers, atoms.positions, atoms.cell, atoms.pbc):
        digest.update(np.ascontiguousarray(array).view(np.uint8))
    return digest.hexdigest()


def _numeric(name, value, shape):
    array = np.asarray(value, dtype=np.float64)
    if array.shape != shape or not np.isfinite(array).all():
        raise ValueError(f"{name} must be finite with shape {shape}, got {array.shape}")
    return array


def _tensor(name, value):
    array = np.asarray(value, dtype=np.float64)
    if array.shape == (9,):
        # ASE leaves mixed-case GPUMD keys as flat arrays.
        array = array.reshape(3, 3, order="C" if name == "virial" else "F")
    if array.shape == (6,):
        # ASE Voigt order xx yy zz yz xz xy (also works with ASE 3.18).
        array = array[[0, 5, 4, 5, 1, 3, 4, 3, 2]].reshape(3, 3)
    return _numeric(name, array, (3, 3))


def _volume(atoms):
    volume = abs(np.linalg.det(atoms.cell))
    if not np.isfinite(volume) or volume == 0:
        raise ValueError("Converting between virial and stress requires a nonzero cell volume")
    return volume


def _attach(atoms, labels):
    # Older PyNEP callers read reference labels from info after attaching a model.
    atoms.calc = SinglePointCalculator(atoms, **labels)
    reference = {k: v for k, v in labels.items() if k in _TRAINING_LABELS}
    if reference:
        atoms.info.update(reference)
        atoms.info[_REFERENCE_GEOMETRY] = _geometry_key(atoms)
    return atoms


def Proc_block(lines):
    """Parse one extended XYZ frame, accepting ASE and GPUMD property names."""
    n = int(lines[0])
    if n < 0 or len(lines) != n + 2 or any(not line.strip() for line in lines[2:]):
        raise ValueError(f"Incomplete extended XYZ frame with {n} atoms")
    fields = key_val_str_to_dict(lines[1].strip())
    # ASE treats Lattice, stress and virial as Fortran-order 3x3 arrays.
    # GPUMD accepts the same keys in lower or mixed case.
    standard = {"lattice": "Lattice", "properties": "Properties", "pbc": "pbc",
                "energy": "energy", "stress": "stress", "virial": "virial"}
    header = {}
    for key, value in fields.items():
        key = standard.get(key.lower(), key)
        if key in ("Lattice", "stress", "virial") and np.shape(value) == (9,):
            value = np.asarray(value).reshape(3, 3, order="F")
        header[key] = value
    virial = header.pop("virial", None)
    stress = header.pop("stress", None)
    header.pop(_REFERENCE_GEOMETRY, None)
    columns = header.get("Properties", "species:S:1:pos:R:3").split(":")
    widths = list(map(int, columns[2::3]))
    if len(columns) != 3 * len(widths) or not widths or min(widths) < 1:
        raise ValueError("Invalid extended XYZ Properties specification")
    if "pos" not in columns[::3] or not {"species", "Z"}.intersection(columns[::3]):
        raise ValueError("Extended XYZ requires species or Z and atomic positions")
    width = sum(widths)
    if any(len(line.split()) != width for line in lines[2:]):
        raise ValueError("Atom row does not match the declared extended XYZ columns")
    # ASE handles per-atom types, optional user columns, cell orientation and PBC.
    # The frame is already local. Each MPI rank may have a different input.
    atoms = read(StringIO("\n".join(line.rstrip("\r\n") for line in lines) + "\n"),
                 format="extxyz", index=0, parallel=False, properties_parser=lambda _: header.copy())
    _numeric("positions", atoms.positions, (n, 3))
    _numeric("cell", atoms.cell, (3, 3))
    labels = dict(atoms.calc.results) if atoms.calc is not None else {}
    energy = labels.get("energy", atoms.info.get("energy"))
    if energy is not None:
        labels["energy"] = float(_numeric("energy", energy, ()))
    force = atoms.arrays.pop("force", None)
    forces = labels.get("forces", atoms.arrays.get("forces"))
    if force is not None and forces is not None and not np.array_equal(force, forces):
        raise ValueError("Conflicting force and forces columns")
    if forces is not None or force is not None:
        labels["forces"] = _numeric("forces", forces if forces is not None else force, (n, 3))
    if virial is not None:
        # GPUMD's nine virial components are in row order.
        labels["stress"] = -_tensor("virial", np.asarray(virial).T) / _volume(atoms)
    elif stress is not None:
        labels["stress"] = _tensor("stress", stress)
    return _attach(atoms, labels)


def _read_legacy(f):
    count = int(f.readline())
    if count < 0:
        raise ValueError("Negative frame count")
    sizes = []
    for _ in range(count):
        n, virial = map(int, f.readline().split())
        if n < 0 or virial not in (0, 1):
            raise ValueError("Invalid legacy NEP frame header")
        sizes.append((n, virial))
    frames = []
    for n, has_virial in sizes:
        values = _numeric("energy/virial", f.readline().split(), (7 if has_virial else 1,))
        cell = _numeric("cell", f.readline().split(), (9,)).reshape(3, 3)
        symbols, positions, forces = [], np.empty((n, 3)), np.empty((n, 3))
        for i in range(n):
            row = f.readline().split()
            xyzf = _numeric("position/force", row[1:], (6,))
            symbols.append(row[0])
            positions[i], forces[i] = xyzf[:3], xyzf[3:]
        atoms = Atoms(symbols, positions=positions, cell=cell, pbc=True)
        labels = {"energy": float(values[0]), "forces": forces}
        if has_virial:
            # File order xx yy zz xy yz zx; ASE Voigt order xx yy zz yz xz xy.
            labels["stress"] = -_tensor("virial", values[[1, 2, 3, 5, 6, 4]]) / _volume(atoms)
        frames.append(_attach(atoms, labels))
    if any(line.strip() for line in f):
        raise ValueError("Unexpected rows after the last legacy NEP frame")
    return frames


def load_nep(filename, ftype="exyz"):
    """Return a list of ASE Atoms from an extended XYZ or legacy NEP file."""
    if ftype not in ("exyz", "nep"):
        raise ValueError("ftype must be 'exyz' or 'nep'")
    with open(filename, encoding="utf-8") as f:
        if ftype == "nep":
            return _read_legacy(f)
        frames = []
        for line in f:
            if not line.strip():
                continue
            n = int(line)
            frames.append(Proc_block([line] + [f.readline() for _ in range(n + 1)]))
        return frames


def _labels(atoms):
    calc = atoms.calc
    _numeric("positions", atoms.positions, (len(atoms), 3))
    _numeric("cell", atoms.cell, (3, 3))
    reference = atoms.info.get(_REFERENCE_GEOMETRY)
    stale = reference is not None and reference != _geometry_key(atoms)
    if isinstance(calc, SinglePointCalculator) and calc.check_state(atoms):
        raise ValueError("Single-point labels belong to a different geometry")
    if stale and calc is None:
        raise ValueError("Reference labels belong to a different geometry")
    # Choose once per frame. Never fill missing reference labels from a
    # prediction or let an old force array or virial override a calculation.
    use_stored = calc is None or (reference is not None and not stale)
    info = {k.lower(): v for k, v in atoms.info.items()}
    labels = {}
    for key in _TRAINING_LABELS:
        stored = info.get(key)
        if key == "forces" and stored is None:
            stored = atoms.arrays.get("forces", atoms.arrays.get("force"))
        if use_stored:
            value = stored
        else:
            try:
                value = calc.get_property(key, atoms)
            except PropertyNotImplementedError:
                # ASE can split a single frame between calculator and metadata.
                # Without a geometry key we cannot safely date the latter.
                has_virial = key == "stress" and "virial" in info
                if reference is None and (stored is not None or has_virial):
                    warnings.warn(f"Ignoring untracked {key} missing from the calculator. "
                                  "Normalize GPUMD labels immediately after ASE reads the frame.",
                                  stacklevel=4)
                continue
        if value is not None:
            if key == "stress":
                labels[key] = _tensor(key, value)
            else:
                labels[key] = _numeric(key, value, () if key == "energy" else (len(atoms), 3))
    if use_stored and "virial" in info:
        labels["stress"] = -_tensor("virial", info["virial"]) / _volume(atoms)
    return labels


def _write_xyz(f, atoms, labels):
    # Keep original frame metadata (e.g. GPUMD weights) and user atom arrays.
    info = {k: v for k, v in atoms.info.items()
            if k.lower() not in (*_TRAINING_LABELS, "virial", _REFERENCE_GEOMETRY)}
    info.setdefault("config_type", "FromPyNEP")
    if "energy" in labels:
        info["energy"] = float(labels["energy"])
    if "stress" in labels:
        if np.linalg.det(atoms.cell) == 0:
            info["stress"] = labels["stress"]
        else:
            info["virial"] = (-labels["stress"] * _volume(atoms)).T
    # ASE 3.18's header writer expands strings into space-separated characters.
    text_info = {k: info.pop(k) for k in list(info) if isinstance(info[k], str)}
    geometry = Atoms(cell=atoms.cell, pbc=atoms.pbc, info=info)
    arrays = {"symbols": np.asarray(atoms.get_chemical_symbols(), dtype=str), "positions": atoms.positions}
    if "forces" in labels:
        arrays["forces"] = labels["forces"]
    arrays.update({k: v for k, v in atoms.arrays.items()
                   if k not in ("numbers", "positions", "force", "forces")})
    header, _, _, fmt = output_column_format(geometry, list(arrays), arrays)
    for key, value in text_info.items():
        if any(c in key or c in value for c in "\r\n"):
            raise ValueError("Extended XYZ header strings must fit on one line")
        qkey = key.replace("\\", "\\\\").replace('"', '\\"')
        qvalue = value.replace("\\", "\\\\").replace('"', '\\"')
        if not re.fullmatch(r"[\w.-]+", qkey):
            qkey = f'"{qkey}"'
        header += f' {qkey}="{qvalue}"'
    # ASE's default XYZ format rounds real-valued atom columns to eight decimals.
    fmt = re.sub(r"%[-+ 0#\d.]*[fFeEgG]", "%.17g", fmt)
    f.write(f"{len(atoms)}\n{header}\n")
    cols = [c for a in arrays.values() for c in (a.T if a.ndim == 2 else (a,))]
    for row in zip(*cols):
        f.write(fmt % row)


def _write_legacy(f, atoms, labels):
    if not atoms.pbc.all():
        raise ValueError("Legacy NEP has no PBC flags; use exyz for nonperiodic directions")
    if "energy" not in labels or "forces" not in labels:
        raise ValueError("Legacy NEP requires energy and one force vector per atom")
    fields = [labels["energy"]]
    if "stress" in labels:
        v = -labels["stress"] * _volume(atoms)
        if not np.allclose(v, v.T, rtol=1e-12, atol=1e-14):
            raise ValueError("Legacy NEP stores only six components of a symmetric virial")
        fields.extend(v[[0, 1, 2, 0, 1, 2], [0, 1, 2, 1, 2, 0]])
    f.write(" ".join(format(x, ".17g") for x in fields) + "\n")
    f.write(" ".join(format(x, ".17g") for x in np.asarray(atoms.cell).flat) + "\n")
    for symbol, pos, force in zip(atoms.get_chemical_symbols(), atoms.positions, labels["forces"]):
        f.write(symbol + " " + " ".join(format(x, ".17g") for x in (*pos, *force)) + "\n")


def _publish(staged, targets, tmp):
    # A split export validates and stages both files before replacing either.
    # Keep the first destination recoverable if the second replacement fails.
    backup = tmp / "backup"
    if len(targets) == 2 and targets[0].exists():
        try:
            os.link(targets[0], backup)
        except OSError:
            shutil.copy2(targets[0], backup)
    for i, (source, target) in enumerate(zip(staged, targets)):
        try:
            os.replace(source, target)
        except OSError:
            if i:
                if backup.exists():
                    os.replace(backup, targets[0])
                else:
                    targets[0].unlink()
            raise


def dump_nep(filename, frames, ftype="exyz", dvi_virial=False):
    """Write frames in order. Split exyz outputs are siblings of filename.

    Extended XYZ retains per-axis PBC. The legacy NEP format represents only
    fully periodic frames and requires energy and forces. All outputs are
    staged before publication so invalid inputs leave existing files intact.

    For unchanged frames from load_nep, export the original reference labels
    without filling missing properties from a new calculator. Otherwise an
    attached calculator supplies the entire frame. Without a calculator,
    stored labels are used. After changing the geometry, attach a current
    calculator or replace the stored labels and remove the bookkeeping key
    atoms.info["_pynep_reference_geometry"]. This key is not written.
    """
    if ftype not in ("exyz", "nep"):
        raise ValueError("ftype must be 'exyz' or 'nep'")
    path = Path(filename)
    split = ftype == "exyz" and dvi_virial
    targets = ([path.with_name(tag + path.name) for tag in ("has_virial_", "no_virial_")]
               if split else [path])
    with TemporaryDirectory(dir=path.parent, prefix=".pynep-") as folder:
        tmp = Path(folder)
        staged = [tmp / str(i) for i in range(len(targets))]
        if ftype == "nep":
            headers = []
            with (tmp / "body").open("w+", encoding="utf-8") as body:
                for atoms in frames:
                    labels = _labels(atoms)
                    _write_legacy(body, atoms, labels)
                    headers.append(f"{len(atoms)} {int('stress' in labels)}\n")
                body.seek(0)
                with staged[0].open("w", encoding="utf-8") as out:
                    out.write(f"{len(headers)}\n")
                    out.writelines(headers)
                    shutil.copyfileobj(body, out)
        else:
            with ExitStack() as stack:
                streams = [stack.enter_context(p.open("w", encoding="utf-8")) for p in staged]
                for atoms in frames:
                    labels = _labels(atoms)
                    _write_xyz(streams[int(split and "stress" not in labels)], atoms, labels)
        _publish(staged, targets, tmp)
