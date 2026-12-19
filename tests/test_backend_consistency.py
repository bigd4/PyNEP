"""CPU and CUDA agreement for FP64 arrays and mixed ASE property requests."""

import numpy as np

from pynep.calculate import NEP
from _nep_fixtures import CudaSi, write_model


class BackendConsistencyTest(CudaSi):
    def test_batch_stream_and_periodic_images(self):
        cp = self.cp
        flipped = self.frames[0].copy()
        flipped.set_cell(flipped.cell.array[[1, 0, 2]])
        frames = [self.frames[2], flipped, self.frames[1], self.frames[0]]
        cpu = NEP(self.model)
        q0 = cpu.get_descriptors_batch(frames)
        b0 = cpu.get_B_projection_batch(frames)
        gpu = NEP(self.model, device="cuda")
        with cp.cuda.Stream(non_blocking=True):
            q = gpu.get_descriptors_batch(iter(frames))
            b = gpu.project_descriptors(q)
            b2 = gpu.get_B_projection_batch(frames)
            self.assertIsInstance(b, cp.ndarray)
            self.assertEqual(q.dtype, cp.float64)
            self.assertEqual(b.dtype, cp.float64)
            np.testing.assert_array_equal(b.get(), b2.get())
            np.testing.assert_allclose(q.get(), q0, atol=2e-12, rtol=2e-12)
            np.testing.assert_allclose(b.get(), b0, atol=2e-12, rtol=2e-12)

    def test_nep4_two_species(self):
        model = self.model.with_name("nep4.txt")
        write_model(model, 4, ["Si", "Ge"])
        frames = [frame.copy() for frame in self.frames]
        for frame in frames:
            frame.numbers[::2] = 32  # Ge
        cpu, gpu = NEP(model), NEP(model, device="cuda")
        type_ids = np.concatenate([f.numbers == 32 for f in frames])
        types = self.cp.asarray(type_ids, dtype=self.cp.int32)
        q = gpu.get_descriptors_batch(frames)
        from_q = gpu.project_descriptors(q, types).get()
        b = cpu.get_B_projection_batch(frames)
        np.testing.assert_allclose(q.get(), cpu.get_descriptors_batch(frames), atol=2e-12, rtol=2e-12)
        np.testing.assert_allclose(from_q, b, atol=2e-12, rtol=2e-12)
        np.testing.assert_array_equal(gpu.get_B_projection_batch(frames).get(), from_q)
        with self.assertRaises(ValueError):
            gpu.project_descriptors(q)

    def test_ase_property_cache(self):
        cpu, gpu = NEP(self.model), NEP(self.model, device="cuda")
        gpu.get_potential_energy(self.frames[0])
        gpu.calculate(self.frames[1], ["B_projection"])
        self.assertNotIn("energy", gpu.results)
        for key in ("energy", "forces", "stress", "descriptor", "B_projection"):
            np.testing.assert_allclose(gpu.get_property(key, self.frames[1]),
                                       cpu.get_property(key, self.frames[1]), atol=2e-12, rtol=2e-12)

    def test_mixed_property_request(self):
        atoms = self.frames[1]
        cpu, gpu = NEP(self.model), NEP(self.model, device="cuda")
        properties = ["descriptor", "B_projection", "energy", "energies", "forces", "stress", "latent"]
        gpu.calculate(atoms, properties)
        for key in properties:
            with self.subTest(property=key):
                np.testing.assert_allclose(gpu.results[key], cpu.get_property(key, atoms),
                                           atol=2e-12, rtol=2e-12)
        np.testing.assert_array_equal(gpu.results["descriptor"], gpu.get_descriptors_batch([atoms]).get())
        np.testing.assert_array_equal(gpu.results["B_projection"], gpu.get_B_projection_batch([atoms]).get())

    def test_cpu_fallback_on_partial_pbc(self):
        # A slab cannot use the CUDA descriptor kernel, but CPU properties still work.
        slab = self.frames[1].copy()
        slab.pbc = [True, True, False]
        cpu, gpu = NEP(self.model), NEP(self.model, device="cuda")
        for key in ("energy", "forces", "stress", "latent"):
            with self.subTest(property=key):
                np.testing.assert_array_equal(gpu.get_property(key, slab), cpu.get_property(key, slab))
        weights = np.ones_like(cpu.get_descriptor(slab))
        forces, stress = gpu.get_descriptor_grad(slab, weights)
        cpu_forces, cpu_stress = cpu.get_descriptor_grad(slab, weights)
        np.testing.assert_array_equal(forces, cpu_forces)
        np.testing.assert_array_equal(stress, cpu_stress)
