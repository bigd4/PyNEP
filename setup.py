from importlib.util import find_spec
from pathlib import Path
from runpy import run_path
import sys

from setuptools import find_packages, setup

ROOT = Path(__file__).resolve().parent
# A PEP 517 build already has pybind11 in its build environment.
spec = find_spec("pybind11")
if spec is None or spec.origin is None:
    sys.path.insert(0, str(ROOT / "third_party" / "pybind11"))
from pybind11.setup_helpers import Pybind11Extension

# CuPy reads these sources at runtime. Keep one copy in the source tree.
CUDA_RESOURCES = "pynep.backends.cuda._native"

setup(
    name="pynep",
    version=run_path(str(ROOT / "pynep" / "__init__.py"))["__version__"],
    author="Fan ZheYong, Wang Junjie",
    author_email="141120108@smail.nju.edu",
    url="https://github.com/bigd4/PyNEP",
    description="Python tools for neuroevolution potentials",
    long_description=(ROOT / "README.md").read_text(encoding="utf-8"),
    long_description_content_type="text/markdown",
    license="MIT AND GPL-3.0-or-later AND LGPL-3.0-or-later",
    license_files=["LICENSE", "native/cuda/upstream/gpumd/LICENSES/*.txt"],
    python_requires=">=3.8",
    install_requires=[
        "numpy>=1.24.4; python_version < '3.9'",
        "numpy>=2.0; python_version >= '3.9'",
        "ase>=3.18",
    ],
    extras_require={"gpu": ["cupy-cuda12x>=14.2,<15", "cuda-toolkit[cudart,nvrtc]==12.*"]},
    packages=find_packages(include=["pynep", "pynep.*"]) + [CUDA_RESOURCES],
    package_dir={CUDA_RESOURCES: "native/cuda"},
    package_data={
        CUDA_RESOURCES: [
            "*.cu", "upstream/gpumd.lock.json", "upstream/gpumd/src/**/*",
            "upstream/gpumd/LICENSES/*.txt",
        ],
    },
    ext_modules=[
        Pybind11Extension(
            "pynep.nep",
            sources=["native/bindings/pynep.cpp", "native/cpu/nep.cpp"],
            include_dirs=["native/cpu"],
            depends=["native/cpu/nep.h", "native/cpu/dftd3para.h"],
            cxx_std=11,
        ),
    ],
)
