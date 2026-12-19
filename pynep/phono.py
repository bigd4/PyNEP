import numpy as np
from ase import Atoms
from ase.units import kJ, mol
from ase.cell import Cell
from ase.dft.kpoints import parse_path_string
from phonopy import Phonopy
from phonopy.structure.atoms import PhonopyAtoms
from phonopy.phonon.band_structure import get_band_qpoints_and_path_connections
from phonopy.interface.phonopy_yaml import PhonopyYaml


def plot_band_structure(band_dict):
    import matplotlib.pyplot as plt
    from mpl_toolkits.axes_grid1 import ImageGrid    
    labels_path = band_dict['labels_path']
    frequencies = band_dict['frequencies']
    distances = band_dict['distances']
    fig = plt.figure()
    axs = ImageGrid(fig, 111, nrows_ncols=(1, len(labels_path)), axes_pad=0.2, label_mode="L")

    max_freq = max([np.max(fq) for fq in frequencies])
    max_dist = distances[-1][-1]
    xscale = max_freq / max_dist * 1.5
    distances_scaled = [d * xscale for d in distances]

    n = 0
    axs[0].set_ylabel("Frequency (THz)", fontsize=14)
    for i, path in enumerate(labels_path):
        axs[i].spines['bottom'].set_linewidth(1.5)
        axs[i].spines['left'].set_linewidth(1.5)
        axs[i].spines['right'].set_linewidth(1.5)
        axs[i].spines['top'].set_linewidth(1.5)
        axs[i].tick_params(labelsize=14)
        xticks = [distances_scaled[n][0]]
        for label in path[:-1]:
            xticks.append(distances_scaled[n][-1])
            axs[i].plot([distances_scaled[n][-1], distances_scaled[n][-1]], 
                        [0, max_freq],
                        linewidth=2,
                        linestyle=":",
                        c='grey')
            axs[i].plot(distances_scaled[n], 
                        frequencies[n], 
                        linewidth=2,
                        c='g')
            n += 1
        axs[i].set_xlim(xticks[0], xticks[-1])
        axs[i].set_xticks(xticks)
        axs[i].set_xticklabels(path)
        axs[i].plot([xticks[0], xticks[-1]], 
                    [0, 0], 
                    linewidth=1,
                    c='black')
    fig.savefig('phono.png')
    return axs


def ase2phono(atoms):
    """Preserve explicitly assigned isotope masses and the original cell basis."""
    return PhonopyAtoms(symbols=atoms.get_chemical_symbols(),
                        cell=atoms.cell.array,
                        masses=atoms.get_masses() if atoms.has("masses") else None,
                        scaled_positions=atoms.get_scaled_positions())


def _value(obj, name, old_getter):
    """Phonopy moved several get_* methods to properties."""
    try:
        return getattr(obj, name)
    except AttributeError:
        return getattr(obj, old_getter)()


def phono2ase(cell):
    return Atoms(symbols=_value(cell, "symbols", "get_chemical_symbols"),
                 scaled_positions=_value(cell, "scaled_positions", "get_scaled_positions"),
                 cell=_value(cell, "cell", "get_cell"),
                 masses=_value(cell, "masses", "get_masses"),
                 pbc=True)


def _phonon_yaml(phonon):
    settings = dict(force_sets=True, displacements=True, force_constants=True,
                    born_effective_charge=True, dielectric_constant=True)
    if hasattr(phonon, "to_phonopy_yaml"):
        document = phonon.to_phonopy_yaml(settings=settings)
    else:
        document = PhonopyYaml(settings=settings)
        document.set_phonon_info(phonon)
    return str(document)


class PhonoCalc:
    """Calculate harmonic phonons using an ASE force calculator."""

    _result_keys = ("force_constants", "phono_info", "band_dict", "dos_dict",
                    "pdos_dict", "tp_dict", "ZPE")

    def __init__(self, calc, dim='Auto', mesh=(10, 10, 10), t_step=10, t_max=0., t_min=0.):
        self.calc = calc
        self.dim = dim
        self.mesh = mesh
        self.t_step = t_step
        self.t_max = t_max
        self.t_min = t_min

    def calculate(self, atoms, properties=('band', 'dos', 'pdos', 'thermal', 'ZPE')):
        """Return the input atoms with fresh phonon results in atoms.info.

        Old phonon results are invalidated before a new calculation. Exceptions
        propagate to the caller and no partial results are published.
        """
        for key in self._result_keys:
            atoms.info.pop(key, None)
        print('Calculating force constants...')
        results = {'force_constants': self.get_force_constants(atoms)}
        results['phono_info'] = _phonon_yaml(self.phonon)
        if 'band' in properties:
            import matplotlib.pyplot as plt

            print('Calculating band structure...')
            results['band_dict'] = self.get_band_structure(atoms)
            axes = plot_band_structure(results['band_dict'])
            plt.close(axes[0].figure)
        if 'dos' in properties:
            print('Calculating total dos...')
            results['dos_dict'] = self.get_dos()
        if 'pdos' in properties:
            print('Calculating partial dos...')
            results['pdos_dict'] = self.get_pdos()
        if 'thermal' in properties:
            print('Calculating thermal properties...')
            results['tp_dict'] = self.get_thermal(self.t_min, self.t_step, self.t_max)
        if 'ZPE' in properties:
            print('Calculating ZPE...')
            thermal = results.get('tp_dict')
            if thermal is None or thermal['temperatures'][0] != 0:
                thermal = self.get_thermal(0., 1., 0.)
            results['ZPE'] = thermal['free_energy'][0] * kJ / mol
        atoms.info.update(results)
        return atoms

    def get_supercell_matrix(self, atoms):
        if isinstance(self.dim, str):
            if self.dim == 'Auto':
                lengths = atoms.cell.lengths()
                return np.round(10 / lengths).astype('int').clip(1)
        else:
            return self.dim

    def get_force_constants(self, atoms):
        self.phonon = None
        # A chemical primitive cell may identify sites with different masses.
        # Keep all isotope sites and avoid assuming their dynamical symmetry.
        isotopes = set(zip(atoms.numbers, atoms.get_masses()))
        mixed_masses = len(isotopes) > len(set(atoms.numbers))
        phonon = Phonopy(
            unitcell=ase2phono(atoms),
            supercell_matrix=self.get_supercell_matrix(atoms),
            primitive_matrix=np.eye(3) if mixed_masses else 'auto',
            is_symmetry=not mixed_masses,
        )
        phonon.generate_displacements(distance=0.01)
        supercells = _value(phonon, "supercells_with_displacements",
                            "get_supercells_with_displacements")
        set_of_forces = []
        for cell in supercells:
            displaced = phono2ase(cell)
            forces = np.asarray(self.calc.get_forces(displaced), dtype=float)
            if forces.shape != (len(displaced), 3) or not np.isfinite(forces).all():
                raise ValueError("Expected finite forces with shape (number of atoms, 3)")
            set_of_forces.append(forces - forces.mean(axis=0))
        forces = np.array(set_of_forces)
        if getattr(getattr(type(phonon), "forces", None), "fset", None) is not None:
            phonon.forces = forces
            phonon.produce_force_constants()
        else:
            phonon.produce_force_constants(forces=forces)
        self.phonon = phonon
        return phonon.force_constants

    def get_dos(self):
        self.phonon.run_mesh(self.mesh)
        dos = self.phonon.run_total_dos(use_tetrahedron_method=True)
        if dos is None:  # Older Phonopy versions store results on the calculator.
            return self.phonon.get_total_dos_dict()
        return dict(frequency_points=dos.frequency_points, total_dos=dos.dos)

    def get_pdos(self):
        self.phonon.run_mesh(self.mesh, with_eigenvectors=True, is_mesh_symmetry=False)
        pdos = self.phonon.run_projected_dos()
        if pdos is None:
            return self.phonon.get_projected_dos_dict()
        return dict(frequency_points=pdos.frequency_points, projected_dos=pdos.projected_dos)

    def get_thermal(self, t_min, t_step, t_max):
        self.phonon.run_mesh(self.mesh)
        tp = self.phonon.run_thermal_properties(t_min=t_min, t_step=t_step, t_max=t_max)
        if tp is None:
            return self.phonon.get_thermal_properties_dict()
        keys = ('temperatures', 'free_energy', 'entropy', 'heat_capacity')
        return dict(zip(keys, tp.thermal_properties))

    def get_band_structure(self, atoms):
        # Reduced q-points must use Phonopy's own primitive reciprocal basis.
        # ASE's BandPath maps the standard special points into this basis.
        primitive = _value(self.phonon, "primitive", "get_primitive")
        bandpath = Cell(_value(primitive, "cell", "get_cell")).bandpath()
        labels_path = parse_path_string(bandpath.path)
        labels = [label for section in labels_path for label in section]
        path = [[bandpath.special_points[label].tolist() for label in section]
                for section in labels_path]
        qpoints, connections = get_band_qpoints_and_path_connections(path, npoints=51)
        bands = self.phonon.run_band_structure(qpoints, path_connections=connections, labels=labels)
        if bands is None:
            bands_dict = self.phonon.get_band_structure_dict()
        else:
            keys = ('qpoints', 'distances', 'frequencies', 'eigenvectors', 'group_velocities')
            bands_dict = {key: getattr(bands, key) for key in keys}
        bands_dict['labels_path'] = labels_path
        return bands_dict
