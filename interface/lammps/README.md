# Serial LAMMPS interface

This `pair_style nep` uses PyNEP's native CPU energy, force and virial evaluator.
It supports one MPI rank, `units metal` and fully periodic three-dimensional
orthogonal or restricted triclinic cells. It computes the many-body potential
over all local atoms with its own periodic neighbor search. Use it for models
and system sizes supported by the PyNEP CPU evaluator. All LAMMPS atom types
participate in the NEP interaction.

## Build

The following two-argument installer was tested with the traditional Make build
of LAMMPS `stable_29Aug2024_update1`. Run it from a directory where you want
a copy of the executable.

```sh
sh "/path/to/PyNEP/interface/lammps/install.sh" "/path/to/PyNEP" "/path/to/lammps"
```

The installer stages the two pair-style files and the three PyNEP core files in
`lammps/src/USER-NEP`, installs those files under `lammps/src` and builds
`lammps/src/lmp_serial`. It also copies the executable to the working directory
if that name is available. Set `MAKEFLAGS=-j8` to build with eight jobs. Locally
modified source files that collide with the package are reported before installation.

## Input

```text
units metal
boundary p p p
# Define the box and atoms before setting the pair coefficients.
pair_style nep model.nep
pair_coeff * *
```

By default LAMMPS type 1 maps to the first element in the model header, type 2
to the second, and so on. Supply one element name per LAMMPS atom type to change
the order or map several types to one element. For example, if the model header
lists `Si Ge` and type 1 is Ge, use `pair_coeff * * Ge Si`.

The same mapping is available under `hybrid/overlay`. The following example
adds a Lennard-Jones force to a single-element Si model.

```text
pair_style hybrid/overlay lj/cut 5.0 nep model.nep
pair_coeff * * lj/cut 0.1 2.1
pair_coeff * * nep Si
```

## Regression test

Run the Python standard-library test with the built executable and a **PyNEP-compatible
Si energy potential**. It evaluates a four-atom structure, checks energy, forces and
global and per-atom stress against the sum of the individual styles in both overlay
orders, and checks default, repeated and reversed element mappings. The test creates
all models and outputs in a temporary directory or copies the supplied Si model there.

```sh
python3 interface/lammps/test_serial.py /path/to/lmp_serial /path/to/Si/nep_pynep.txt
```
