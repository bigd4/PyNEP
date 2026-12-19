"""Read supported NEP potential layouts for CUDA specialization."""

from pathlib import Path

import numpy as np


def _model(path):
    lines = iter(s.split() for s in Path(path).read_text(encoding="utf-8").splitlines()
                 if s.strip() and not s.lstrip().startswith("#"))

    def row(tag, n):
        fields = next(lines, [])
        if len(fields) != n + 1 or fields[0] != tag:
            raise ValueError(f"Expected a legacy NEP {tag} line with {n} arguments")
        return fields[1:]

    first = next(lines, [])
    if len(first) < 3 or first[0] not in ("nep3", "nep4", "nep3_zbl", "nep4_zbl"):
        raise NotImplementedError("CUDA supports standard NEP3 and NEP4 potential models")
    nt = int(first[1])
    species = first[2:]
    if nt != len(set(species)) or len(species) != nt or not 1 <= nt <= 94:
        raise ValueError("Invalid model elements")
    if first[0].endswith("_zbl"):
        zbl = row("zbl", 2)
        if float(zbl[0]) == float(zbl[1]) == 0:
            raise NotImplementedError("Flexible ZBL parameters are unsupported")
    rc = next(lines, [])
    if len(rc) not in (3, 5, 8) or rc[0] != "cutoff":
        raise ValueError("Expected cutoff radii with optional neighbor counts and typewise factors")
    rr, ra = map(float, rc[1:3])
    if not (0 < ra <= rr and np.isfinite(rr)):
        raise ValueError("Expected finite radial cutoff >= angular cutoff > 0")
    for count in rc[3:5]:
        int(count)  # Validate the optional neighbor-count hints as on CPU.
    factors = tuple(map(float, rc[5:]))
    if not np.isfinite(factors).all():
        raise ValueError("Expected finite typewise cutoff factors")
    # A positive radial factor enables both typewise cutoffs on CPU.
    if factors and factors[0] > 0 and factors[1] <= 0:
        raise ValueError("Expected a positive angular cutoff factor for typewise cutoffs")
    nr, na = (int(x)+1 for x in row("n_max", 2))
    kr, ka = (int(x)+1 for x in row("basis_size", 2))
    lmax, four, five = map(int, row("l_max", 3))
    nh, second = map(int, row("ANN", 2))
    nl = lmax + int(four == 2) + int(five == 1)
    nd = nr + na * nl
    if not (1 <= lmax <= 8 and four in (0, 2) and five in (0, 1)
            and (not five or four) and (not four or lmax >= 2)
            and 1 <= nh <= 120 and second == 0 and nd <= 103 and na * nl <= 90
            and min(nr, na, kr, ka) >= 1 and max(nr, na, kr, ka) <= 17):
        raise NotImplementedError("Unsupported NEP geometry, basis or network layout")
    separate = first[0].startswith("nep4") and nt > 1
    net = nh * (nd + 2) * (nt if separate else 1)
    ncoef = (nr * kr + na * ka) * nt**2
    params = np.fromiter((float(s[0]) for s in lines), dtype=np.float64)
    if len(params) != net + 1 + ncoef + nd or not np.isfinite(params).all():
        raise ValueError("Wrong parameter count or nonfinite NEP parameters")
    # Only signal a possible CPU fallback after validating the model.
    if factors:
        raise NotImplementedError("CUDA does not support typewise cutoff factors")
    spec = dict(NT=nt, NR=nr, NA=na, KR=kr, KA=ka, LMAX=lmax, NL=nl, NH=nh,
                SAME_BASIS=kr == ka and rr == ra, SEPARATE_ANN=separate, WARPS=2)
    return species, spec, rr, ra, params, net
