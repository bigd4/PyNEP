"""Run against a built lmp_serial and a single-element Si NEP energy model."""
import argparse
import math
from pathlib import Path
import shutil
import subprocess
import tempfile


def run(directory, binary, style, coeffs, types=(1, 1, 1, 1), boundary="p p p", error=None, dx=0):
    coords = [(5+dx, 5, 5), (7.27, 5.22, 5.1), (5.57, 7.82, 5.36), (5.25, 5.67, 8.2)]
    atoms = [f"create_atoms {t} single {x} {y} {z}" for t, (x, y, z) in zip(types, coords)]
    commands = ["units metal", "atom_style atomic", f"boundary {boundary}",
                "region box block 0 20 0 20 0 20", f"create_box {max(types)} box", *atoms,
                "mass * 28.085", f"pair_style {style}", *["pair_coeff * * " + c for c in coeffs],
                "compute atomic_e all pe/atom", "compute atomic_s all stress/atom NULL pair",
                "dump d all custom 1 atoms.dump id fx fy fz c_atomic_e c_atomic_s[*]",
                "dump_modify d sort id format float %.17g",
                "thermo_style custom step pe pxx pyy pzz pxy pxz pyz",
                "thermo_modify norm no format float %.17g", "run 0"]
    result = subprocess.run([str(binary), "-log", "none"], cwd=directory,
                            input="\n".join(commands) + "\n", text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if error:
        assert result.returncode and error in result.stdout, result.stdout
        return
    if result.returncode:
        raise RuntimeError(result.stdout)
    lines = result.stdout.splitlines()
    index = next(i for i, line in enumerate(lines) if line.split()[:2] == ["Step", "PotEng"])
    thermo = [float(s) for s in lines[index+1].split()[1:]]
    lines = (directory / "atoms.dump").read_text().splitlines()
    index = next(i for i, line in enumerate(lines) if line.startswith("ITEM: ATOMS"))
    per_atom = [[float(s) for s in line.split()[1:]] for line in lines[index+1:]]
    assert len(thermo) == 7 and len(per_atom) == 4 and all(len(row) == 10 for row in per_atom)
    return thermo + [x for row in per_atom for x in row]


def compare(actual, expected):
    assert len(actual) == len(expected)
    for i, (x, y) in enumerate(zip(actual, expected)):
        assert math.isclose(x, y, rel_tol=2e-12, abs_tol=2e-11), (i, x, y)


def check_installer(directory):
    root = Path(__file__).resolve().parents[2]
    package = directory / "PyNEP source"
    package.symlink_to(root, target_is_directory=True)
    lammps = directory / "LAMMPS source"
    src = lammps / "src"
    src.mkdir(parents=True)
    (src / "Makefile").write_text("serial:\n\t@echo test > lmp_serial\n")
    cmd = ["sh", str(package / "interface/lammps/install.sh"), str(package), str(lammps)]
    conflict = src / "dftd3para.h"
    conflict.write_text("unrelated header")
    result = subprocess.run(cmd, cwd=directory, capture_output=True)
    assert result.returncode and conflict.read_text() == "unrelated header" and not (src / "nep.cpp").exists()
    conflict.unlink()
    # Keep any existing executable in the invocation directory.
    binary = directory / "lmp_serial"
    binary.write_text("local executable")
    subprocess.run(cmd, cwd=directory, check=True, stdout=subprocess.PIPE)
    subprocess.run(cmd, cwd=directory, check=True, stdout=subprocess.PIPE)
    assert binary.read_text() == "local executable"
    assert (src / "USER-NEP" / "dftd3para.h").read_bytes() == (src / "dftd3para.h").read_bytes()
    (src / "nep.h").write_text("local edit")
    assert subprocess.run(cmd, cwd=directory, capture_output=True).returncode
    assert (src / "nep.h").read_text() == "local edit"
    print("Installer accepts paths with spaces and protects existing or edited files.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("silicon_model", type=Path)
    args = parser.parse_args()
    binary = args.binary.resolve()
    with tempfile.TemporaryDirectory(prefix="nep-lammps-") as work:
        directory = Path(work)
        check_installer(directory)
        shutil.copyfile(args.silicon_model, directory / "Si.nep")
        nep = run(directory, binary, "nep Si.nep", [""])
        delta = 1e-5
        minus = run(directory, binary, "nep Si.nep", [""], dx=-delta)[0]
        plus = run(directory, binary, "nep Si.nep", [""], dx=delta)[0]
        assert math.isclose(nep[7], (minus - plus)/(2 * delta), rel_tol=1e-7, abs_tol=1e-7)
        lj = run(directory, binary, "lj/cut 5", ["0.1 2.1"])
        assert abs(nep[7]) > 1e-5 and abs(lj[7]) > 1e-5
        expected = [x + y for x, y in zip(nep, lj)]
        for styles in ("lj/cut 5 nep Si.nep", "nep Si.nep lj/cut 5"):
            hybrid = run(directory, binary, "hybrid/overlay " + styles, ["nep Si", "lj/cut 0.1 2.1"])
            compare(hybrid, expected)
        print("Standalone and both hybrid/overlay orders agree on energy, forces and global/atomic stress.")
        compare(run(directory, binary, "nep Si.nep", ["Si Si"], (1, 2, 1, 2)), nep)
        run(directory, binary, "nep Si.nep", ["Ge"], error="element is absent")
        run(directory, binary, "nep Si.nep", [""], (1, 2, 1, 2), error="explicit element mapping")
        run(directory, binary, "nep Si.nep", [""], boundary="p p f", error="fully periodic")
        # Untrained two-element model with different weights for the two species.
        header = ["nep4 2 Si Ge", "cutoff 5 5 80 80", "n_max 1 1", "basis_size 1 1",
                  "l_max 2 0 0", "ANN 3 0"]
        dim, hidden, types = 6, 3, 2
        count = types * hidden * (dim + 2) + 1 + types**2 * (2*2 + 2*2)
        params = [str(.2 * math.sin(i + 1)) for i in range(count)] + ["1.0"] * dim
        (directory / "mixed.nep").write_text("\n".join(header + params) + "\n")
        original = run(directory, binary, "nep mixed.nep", [""], (1, 2, 1, 2))
        remapped = run(directory, binary, "nep mixed.nep", ["Ge Si"], (2, 1, 2, 1))
        compare(remapped, original)
        assert not math.isclose(run(directory, binary, "nep mixed.nep", [""], (2, 1, 2, 1))[0],
                                original[0], rel_tol=1e-7)
        print("Default, repeated and reversed type mappings and input rejection checks passed.")


if __name__ == "__main__":
    main()
