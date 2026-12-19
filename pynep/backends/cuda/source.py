"""Compile a specialization of the vendored GPUMD utilities without editing them."""
from pathlib import Path
import re

# Wheels contain a private copy. In a checkout use the native sources directly.
ROOT = Path(__file__).resolve().parent / "_native"
if not ROOT.is_dir():
    ROOT = Path(__file__).resolve().parents[3] / "native" / "cuda"


def cuda_source(constants):
    header = (ROOT / "upstream/gpumd/src/utilities/nep_utilities.cuh").read_text("utf-8")
    # Promote both the arithmetic and the literals. Converting the result of an
    # FP32 evaluation would lose the precision needed by B_projection.
    if "cos(3.1415927f * x)" not in header:
        raise RuntimeError("Review the cutoff function after updating GPUMD")
    header = header.replace("3.1415927f", "3.141592653589793")
    header = re.sub(r"\bfloat\b", "double", header)
    header = re.sub(r"(?<=\d)f\b", "", header)
    defines = "".join(f"#define {k} {int(v)}\n" for k, v in constants.items())
    return header + "\n" + defines + (ROOT / "batch.cu").read_text("utf-8")
