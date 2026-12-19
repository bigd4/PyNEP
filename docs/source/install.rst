Installation
============

Requirements
------------

The default installation builds the CPU extension. Use Python 3.8 or newer
and a C++11 compiler. Installing from Git also requires Git. Run the commands
in a virtual environment.

The CPU package requires NumPy 1.24.4 or newer and ASE 3.18 or newer.
Pip selects versions compatible with your Python interpreter.

By pip
------

Install directly from the repository with pip. The isolated build installs
setuptools, wheel and pybind11 as specified in ``pyproject.toml``.

.. code-block:: shell

   python -m pip install git+https://github.com/bigd4/PyNEP.git

If you already have a checkout, run ``python -m pip install .`` from its
root directory. To check the installed extension without importing the
local source tree, run

.. code-block:: shell

   python -I -c "from pynep.calculate import NEP"

By setup.py
-----------

A recursive checkout includes the pinned pybind11 headers. For a direct
installation, make sure setuptools is available in your environment.

.. code-block:: shell

   git clone --recursive https://github.com/bigd4/PyNEP.git
   cd PyNEP
   python setup.py install

From source with CMake
----------------------

The standalone CPU build needs CMake 3.15 or newer and Python development
headers. On Linux with Make, run

.. code-block:: shell

   git clone --recursive https://github.com/bigd4/PyNEP.git
   cd PyNEP
   python -m pip install -r requirements.txt
   cd native
   mkdir build && cd build
   cmake ..
   make
   cmake --install . --prefix ../..
   cd ../..
   export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
   python -c "from pynep.calculate import NEP"

The CMake install step puts the extension in ``pynep/`` with the filename
suffix for your Python interpreter. A checkout without submodules can use
an installed pybind11 package. The ``PYTHONPATH`` setting above applies to
the current shell.

Optional CUDA backend
---------------------

For CUDA 12, use Python 3.10 or newer and a compatible NVIDIA driver. In a
fresh environment, run the following command from the repository root.

.. code-block:: shell

   python -m pip install ".[gpu]"

This installs CuPy, the CUDA runtime and NVRTC. CuPy may require a newer
version of NumPy than the CPU package. Kernels compile on first
use. If your environment already has working CuPy and NVRTC, install the
default package to avoid mixing CuPy variants. The CUDA sources are
included in the default package. GPUMD and NVCC are optional.

Tests
-----

After a pip or setup.py installation, run the checks from the repository
root. They use the installed package and the checked-out test files.
CUDA tests are skipped when CuPy or a CUDA device is unavailable.

.. code-block:: shell

   python tools/sync_gpumd.py --check
   python -I -m unittest discover -s tests
