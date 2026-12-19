"""Convert a legacy NEP training file to Extended XYZ using only NumPy."""
import argparse
from pathlib import Path

import numpy as np


def numbers(fields, count):
    values = np.asarray(fields, dtype=float)
    if len(values) != count or not np.isfinite(values).all():
        raise ValueError(f"Expected {count} finite numbers, got {fields}")
    return values


def write_frames(source, output):
    count = int(source.readline())
    if count < 1:
        raise ValueError("Expected at least one frame")
    headers = []
    for _ in range(count):
        n, has_virial = map(int, source.readline().split())
        if n < 1 or has_virial not in (0, 1):
            raise ValueError("Invalid atom count or virial flag")
        headers.append((n, has_virial))

    for n, has_virial in headers:
        labels = numbers(source.readline().split(), 7 if has_virial else 1)
        cell = numbers(source.readline().split(), 9)
        header = (f'Lattice="{" ".join(map(str, cell))}" '
                  f'Properties=species:S:1:pos:R:3:forces:R:3 energy={labels[0]} pbc="T T T"')
        if has_virial:
            volume = abs(np.linalg.det(cell.reshape(3, 3)))
            if not np.isfinite(volume) or volume == 0:
                raise ValueError("Converting virial to stress requires a nonzero volume")
            # Legacy virial order is xx yy zz xy yz zx.
            stress = -labels[[1, 4, 6, 4, 2, 5, 6, 5, 3]] / volume
            header += f' stress="{" ".join(map(str, stress))}"'
        output.write(f"{n}\n{header}\n")
        for _ in range(n):
            symbol, *fields = source.readline().split()
            # ASE's default XYZ writer rounds positions and forces to eight decimals.
            values = numbers(fields, 6)
            output.write(symbol + " " + " ".join(map(str, values)) + "\n")
    if any(line.strip() for line in source):
        raise ValueError("Unexpected data after the last frame")


def convert(source, destination):
    with Path(source).open(encoding="utf-8") as stream:
        output = Path(destination).open("x", encoding="utf-8", newline="\n")
        try:
            with output:
                write_frames(stream, output)
        except BaseException:
            Path(destination).unlink()
            raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="legacy NEP training file")
    parser.add_argument("output", help="new Extended XYZ file (must not exist)")
    args = parser.parse_args()
    convert(args.input, args.output)
