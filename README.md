# PyNEP 
[![Documentation Status](https://readthedocs.org/projects/pynep/badge/?version=latest)](https://pynep.readthedocs.io/en/latest/)

**[PyNEP](https://pynep.readthedocs.io/en/latest/)** is a python interface of the machine learning potential **NEP** used in **[GPUMD](https://github.com/brucefan1983/GPUMD)**.
## Features

- ase calculator of NEP
- descriptor and latent descriptor calculation of atoms
- load and dump for GPUMD dataset
- phonopy calculation of NEP (need phonopy and spglib)
- structures select
    + Farthest Point Sampling
## Installation

### By pip

The default installation builds the CPU extension and has no CUDA dependency.
Use Python 3.8 or newer, Git and a C++11 compiler for a source install.

```sh
pip install git+https://github.com/bigd4/PyNEP.git
```

### By setup.py

A recursive clone includes the pinned pybind11 headers. The original direct
installation still works with setuptools in your Python environment.

```sh
git clone --recursive https://github.com/bigd4/PyNEP.git
cd PyNEP
python setup.py install
```

You can also run `python -m pip install .` from a checkout. Pip installs the
build dependencies in its build environment.

### From source with CMake

For the standalone CPU build, install the Python requirements and use CMake
3.15 or newer. On Linux, starting in a recursive checkout, run

```sh
python -m pip install -r requirements.txt
cd native
mkdir build && cd build
cmake ..
make
cmake --install . --prefix ../..
cd ../..
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
```

The install step copies the extension with its Python ABI suffix into
`pynep/`. A checkout without submodules can use an installed pybind11 package.

### Optional CUDA backend

To enable the CUDA 12 backend with Python 3.10 or newer and a compatible
NVIDIA driver, run this command from the repository root.

```sh
python -m pip install ".[gpu]"
```

This adds CuPy, the CUDA runtime and NVRTC. If your environment already provides
a working CuPy installation and NVRTC, the regular CPU installation also
contains the CUDA sources. Avoid installing multiple CuPy variants. Kernels
are compiled and cached on first use. No separate GPUMD installation or NVCC
is required.

## Batch descriptors and parameter gradients

```python
from ase.io import read
from pynep.calculate import NEP

frames = read("train.xyz", index=":64", format="extxyz")
calc = NEP("nep.txt", device="cuda")
q = calc.get_descriptors_batch(frames)       # scaled FP64 CuPy array
B = calc.get_B_projection_batch(frames)      # FP64 CuPy array, directly from geometry
# To reuse q for a shared ANN (NEP3 or single-element NEP4)
B_from_q = calc.project_descriptors(q)
```

Choose either gradient call in production. For a multi-element NEP4 model,
`project_descriptors(q, types)` expects a contiguous int32 device array containing
per-atom zero-based model element indices. The geometry call determines them
automatically. Rows follow frame order, then atom order. Each hidden unit contributes
`q.shape[1] + 2` entries to a row of B, matching CPU PyNEP. No output-layer
constant is included. B is the derivative of the atomic ANN energy with respect
to the network parameters. The separate force-related `get_descriptor_grad`
method remains on CPU.

CPU models also support NEP5. Its B rows use the same per-neuron order
as NEP3/4 and omit the per-element and common output offsets. For a
multi-element network, each row contains the derivatives for that atom's
own network. CPU `project_descriptors(q)` requires a shared network or a
single element. For coordinate derivatives, `get_descriptor_grad(atoms, df_dq)`
accepts weights shaped like q (atoms × descriptors) or the legacy flat
descriptor-major vector. The stress returned by this method needs a volume.

The CPU path preserves the periodic lattice vectors of slabs and wires,
adding vacuum beyond the cutoff only along nonperiodic directions. This
also permits isolated molecules without a cell for energy and force calls.
CUDA descriptor batches still require three periodic directions.

Default `NEP("nep.txt")` keeps the existing CPU API. Batch results on CPU and
single-frame ASE results on either backend are NumPy arrays. Energy, force, stress
and latent-space calculations use the CPU. CUDA accelerates descriptors and
B_projection for fully periodic, nonsingular cells with legacy single-hidden-layer
NEP3/NEP4 potentials, including fixed ZBL. The implementation expects standard
cutoffs (no typewise factors) and rejects unsupported models. It tiles periodic
images per structure, targeting many small structures. Cost grows quadratically
in atoms per structure. Split a large list of frames to control memory. Full B
requires 8 times the number of rows times the number of columns in bytes.
A single calculator should be used by one worker on its original device.

### Source layout

The CPU implementation in `native/cpu` is shared by the Python extension
and LAMMPS. The pybind11 wrapper lives in `native/bindings` and builds
as `pynep.nep`. Recursive checkouts put pybind11 in `third_party/pybind11`.

The CUDA kernels and pinned GPUMD files live in `native/cuda`. Setuptools
packages them under `pynep.backends.cuda._native` for runtime compilation.
For an in-place build, keep `native/cuda` alongside `pynep`. Use a wheel
to transfer a self-contained installation to another machine.

`pynep.calculate.NEP` manages ASE state and routes property requests.
`pynep/backends/cpu.py` adapts the native arrays and handles CPU geometry.
`pynep/backends/cuda/` contains the CUDA model reader, source generation
and CuPy calls. The original `pynep.gpu` imports remain available.
The example scripts read their inputs from `examples/data` and write
results to the working directory.

### Validation and upstream files

With PyNEP installed in a virtual environment, run these checks from the
repository root. The tests generate their own models and structures. Device
tests are skipped when CuPy or a CUDA device is unavailable.

```sh
python tools/sync_gpumd.py --check
python -I -m unittest discover -s tests
```

For the optional [Si GAP-18](https://gitlab.com/brucefan1983/nep-data/-/tree/face5eed17366eb366cd507714adc48142da5d21/2022_Fan_Si_GAP2018/3b)
benchmark, supply a directory containing `train.xyz` and the single-element
NEP3 model as `nep_pynep.txt` (55 descriptors, 50 hidden units). Use the
five-field cutoff line `cutoff 5 5 53 53`. The script compares native CPU and
GPU results in FP64. The full gradient alone occupies 3.92 GB. Use
`--limit 10` for a smaller check, or `--workers 12` for the Linux multiprocess
baseline.

```sh
python benchmarks/si_fp64.py --inputs /path/to/Si --repeat 5 --output si.json
```

The pinned GPUMD headers and license notices are in `native/cuda/upstream`.
The compiler promotes the constants and operations used by the descriptor
helpers to double and uses CPU PyNEP's value of pi. Batch geometry, periodic
images and B projection are implemented in `native/cuda/batch.cu`. Maintainers
can refresh the snapshot with `python tools/sync_gpumd.py --update REF` or add a
source entry with `--add src/path/file.cuh`. Review the promoted functions and
run the numerical tests before publishing an update.

## File format conversion

```python

#For an example of a randomly split training datasets: examples/shuf_xyz.py

# NEP to exyz
train_data = load_nep("train.in", ftype="nep")
dump_nep("train.xyz", train_data, ftype="exyz")

# exyz to NEP
train_data = load_nep("train.xyz", ftype="exyz")
dump_nep("train.in", train_data, ftype="nep")

```

## Usage

```python
from ase.build import bulk
atoms = bulk('C', 'diamond', cubic=True)

# calculate energy and forces
from pynep.calculate import NEP
calc = NEP('nep.txt')
atoms = bulk('C', 'diamond', cubic=True)
atoms.set_calculator(calc)
energy = atoms.get_potential_energy()
forces = atoms.get_forces()
stress = atoms.get_stress()  # stress in ase is different from virial in GPUMD

# calculate descriptors and latent descriptors
des = calc.get_property('descriptor', atoms)
lat = calc.get_property('latent', atoms)

# load and dump GPUMD data
from pynep.io import load_nep, dump_nep
dump_nep('C.in', [atoms])
atoms = load_nep('C.in')[0]

# calculate band strucuture, dos and thermal properties (need spglib and phonopy)
from pynep.phono import PhonoCalc
phono_calc = PhonoCalc(calc)
phono_calc.calculate(atoms)
```

