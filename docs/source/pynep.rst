pynep package
=============

Submodules
----------

pynep.calculate module
----------------------

.. automodule:: pynep.calculate
   :members:
   :undoc-members:
   :show-inheritance:

pynep.io module
---------------

.. automodule:: pynep.io
   :members:
   :undoc-members:
   :show-inheritance:

pynep.mutate module
-------------------

.. automodule:: pynep.mutate
   :members:
   :undoc-members:
   :show-inheritance:

pynep.nep module
----------------

.. automodule:: pynep.nep
   :members:
   :undoc-members:
   :show-inheritance:

pynep.phono module
------------------

Phonon calculations are optional. Install the additional packages with
``python -m pip install phonopy spglib matplotlib``. The example below uses
ASE's EMT calculator so that it can run without a potential file. Replace
``EMT()`` with a PyNEP calculator for a fitted model of your material.

.. code-block:: python

   from ase.build import bulk
   from ase.calculators.emt import EMT
   from pynep.phono import PhonoCalc

   atoms = bulk("Al", "fcc", a=4.05)
   calc = PhonoCalc(EMT(), dim=(2, 2, 2), mesh=(4, 4, 4), t_max=300)
   calc.calculate(atoms, properties=["thermal", "ZPE"])
   print(atoms.info["ZPE"])  # eV per Phonopy primitive cell
   print(atoms.info["tp_dict"]["temperatures"])  # K

The default calculation also computes the total and projected densities of
states and writes the phonon bands to ``phono.png``. The ``phono_info`` field
contains Phonopy YAML text including the force constants. Each call clears
the previous phonon results from ``atoms.info`` and raises an exception if
the calculation fails. Other metadata is preserved.

Set isotope masses with ``atoms.set_masses(...)``. When atoms of the same
element have different masses, PyNEP keeps the input cell as the primitive
cell and disables symmetry reduction to preserve the isotope arrangement.
The example uses a small supercell and mesh for speed. Check convergence
for your material before interpreting the results.

.. automodule:: pynep.phono
   :members:
   :undoc-members:
   :show-inheritance:

pynep.select module
-------------------

.. automodule:: pynep.select
   :members:
   :undoc-members:
   :show-inheritance:

Module contents
---------------

.. automodule:: pynep
   :members:
   :undoc-members:
   :show-inheritance:
