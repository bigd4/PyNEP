"""Compare native PyNEP CPU and CUDA on the Si NEP3 FP64 model."""
import argparse
import hashlib
import json
import os
import platform
from pathlib import Path
from statistics import median
from time import perf_counter

THREADS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")
for key in THREADS:
    os.environ[key] = "1"

import ase
import cupy as cp
import numpy as np
import pynep
from ase.io import iread
from pynep.calculate import NEP


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def environment():
    runtime = cp.cuda.runtime
    props = runtime.getDeviceProperties(cp.cuda.Device().id)
    cpu_name = platform.processor()
    if Path("/proc/cpuinfo").exists():
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                cpu_name = line.split(":", 1)[1].strip()
                break
    return dict(cpu=cpu_name, threads={k: os.environ[k] for k in THREADS},
                gpu=props["name"].decode(), gpu_memory_bytes=props["totalGlobalMem"],
                cuda_driver=runtime.driverGetVersion(), cuda_runtime=runtime.runtimeGetVersion(),
                python=platform.python_version(), numpy=np.__version__, cupy=cp.__version__,
                ase=ase.__version__, pynep=getattr(pynep, "__version__", None))


def set_atoms(cpu, frame):
    types = [cpu.type_dict[s] for s in frame.get_chemical_symbols()]
    cpu.calc.setAtoms(len(frame), types, frame.cell.array.T.ravel().tolist(),
                      frame.positions.T.ravel().tolist())


def cpu_batch(cpu, frames, out, descriptors):
    start = 0
    for f in frames:
        set_atoms(cpu, f)
        end = start + len(f)
        if descriptors:
            values = cpu.calc.getDescriptors_array().reshape(55, len(f)).T
        else:
            values = cpu.calc.getB_projection_array().reshape(len(f), 2850)
        if values.dtype != np.float64:
            raise TypeError("CPU returned a non-FP64 array")
        out[start:end] = values
        start = end
    return out


def parallel_runner(cpu, frames, n, workers):
    # Linux only. Fork before creating a CUDA context. Children use only CPU
    # methods, with private calculator state and disjoint shared output rows.
    import multiprocessing as mp
    import mmap
    global _shared

    def array(width):
        storage = mmap.mmap(-1, n * width * 8, flags=mmap.MAP_SHARED)
        return np.ndarray((n, width), dtype=np.float64, buffer=storage)

    offsets = np.cumsum([0] + list(map(len, frames)))
    arrays = (array(55), array(2850), array(2850))
    _shared = (cpu, frames, offsets, arrays)
    pool = mp.get_context("fork").Pool(workers)

    def run(k):
        pool.map(_fill, [(k, i, min(i+8, len(frames))) for i in range(0, len(frames), 8)],
                 chunksize=1)
        return arrays[k]
    return pool, run


def _fill(task):
    k, start, end = task
    calc, frames, offsets, arrays = _shared
    rows = slice(offsets[start], offsets[end])
    if k == 2:
        arrays[k][rows] = calc.calc.getProjectionFromDescriptors_array(arrays[0][rows])
    else:
        cpu_batch(calc, frames[start:end], arrays[k][rows], k == 0)


def compare(actual, reference):
    """Check in row blocks to bound temporary host storage for the 3.92 GB B."""
    if actual.shape != reference.shape or actual.dtype != np.float64:
        raise ValueError(f"Invalid result: {actual.shape}, {actual.dtype}")
    peak = error2 = reference2 = 0.0
    for start in range(0, len(actual), 1024):
        ref = reference[start:start + 1024]
        value = actual[start:start + 1024]
        if isinstance(value, cp.ndarray):
            value = value.get()
        if not (np.isfinite(ref).all() and np.isfinite(value).all()):
            raise FloatingPointError(f"Non-finite value in block starting at {start}")
        delta = value - ref
        peak = max(peak, float(np.abs(delta).max()))
        error2 += np.einsum("ij,ij->", delta, delta)
        reference2 += np.einsum("ij,ij->", ref, ref)
    return dict(finite=True, entries=actual.size, max_abs_error=peak,
                relative_fro_error=float(np.sqrt(error2 / reference2)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True, help="Directory with train.xyz and nep_pynep.txt")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--repeat", type=int, default=5)
    parser.add_argument("--workers", type=int, default=1, help="CPU processes, Linux for >1")
    parser.add_argument("--limit", type=int, help="Use only the first N structures")
    args = parser.parse_args()
    if args.repeat < 1 or args.workers < 1 or (args.limit is not None and args.limit < 1):
        parser.error("--repeat and --limit must be positive")
    model, xyz = args.inputs / "nep_pynep.txt", args.inputs / "train.xyz"
    frames = list(iread(xyz, index=slice(None, args.limit), format="extxyz"))
    n = sum(map(len, frames))
    if not n:
        parser.error("Expected at least one Si atom")
    cpu = NEP(os.path.relpath(model))
    if cpu.type_dict != {"Si": 0} or cpu.calc.info["num_node"] != 55:
        parser.error("Expected the supplied 55-descriptor Si potential")
    if args.workers > 1:
        pool, parallel = parallel_runner(cpu, frames, n, args.workers)
    tic = perf_counter()
    gpu = NEP(os.path.relpath(model), device="cuda")
    sync = cp.cuda.runtime.deviceSynchronize
    sync()
    setup = perf_counter() - tic
    timings, checks = {}, {}
    report = dict(
        environment=environment(), model_sha256=digest(model), train_xyz_sha256=digest(xyz),
        frames=len(frames), atoms=n, dtype="float64", q_columns=55, B_columns=2850,
        B_bytes=n * 2850 * 8, repeat=args.repeat, gpu_setup_seconds=setup, cpu_workers=args.workers,
        scope={"frames": "ASE frames in RAM, including input packing and GPU upload if applicable",
               "projection": "CPU q resident on the target device before timing",
               "download": "Synchronized GPU B copied to preallocated pageable NumPy memory",
               "first": "First call per path, used as warm-up and excluded from medians",
               "excluded": "File reads, model construction, validation and output release"},
        timings=timings, checks=checks)

    def record(name, samples):
        med = median(samples[1:])
        timings[name] = dict(first_seconds=samples[0], seconds=samples[1:], median_seconds=med)
        print(f"{name}: first {samples[0]:.6f} s, median {med:.6f} s", flush=True)

    def measure(name, operation, *, cuda=False, download=None):
        samples, copies, totals = [], [], []
        for rep in range(args.repeat + 1):
            if cuda:
                sync()
            start = perf_counter()
            result = operation()
            if cuda:
                sync()
            done = perf_counter()
            samples.append(done - start)
            if not isinstance(result, cp.ndarray if cuda else np.ndarray):
                raise TypeError(f"Unexpected output device for {name}")
            if download is not None:
                result.get(out=download)
                sync()
                end = perf_counter()
                copies.append(end - done)
                totals.append(end - start)
            if rep < args.repeat:
                del result  # Do not keep two whole projected matrices live between calls.
        record(name, samples)
        if download is not None:
            record("gpu_download_B", copies)
            record("gpu_frames_to_B_host", totals)
        return result

    if args.workers > 1:
        try:
            q = measure("cpu_frames_to_q", lambda: parallel(0))
            b = measure("cpu_frames_to_B", lambda: parallel(1))
            direct = measure("cpu_q_to_B", lambda: parallel(2))
        finally:
            pool.close()
            pool.join()
    else:
        q = np.empty((n, 55), dtype=np.float64)
        b = np.empty((n, 2850), dtype=np.float64)
        measure("cpu_frames_to_q", lambda: cpu_batch(cpu, frames, q, True))
        measure("cpu_frames_to_B", lambda: cpu_batch(cpu, frames, b, False))
        direct = measure("cpu_q_to_B", lambda: cpu.calc.getProjectionFromDescriptors_array(q))
    # Compare a few legacy list results exactly, outside the timed native array calls.
    offsets = np.cumsum([0] + list(map(len, frames)))
    sample = sorted({0, len(frames) // 2, len(frames) - 1})
    for i in sample:
        f = frames[i]
        set_atoms(cpu, f)
        rows = slice(offsets[i], offsets[i + 1])
        np.testing.assert_array_equal(np.asarray(cpu.calc.getDescriptors()).reshape(55, -1).T, q[rows])
        np.testing.assert_array_equal(np.asarray(cpu.calc.getB_projection()).reshape(-1, 2850), b[rows])
    checks["legacy_list_exact_frames"] = sample
    checks["cpu_q_to_B_vs_cpu_B"] = compare(direct, b)
    del direct

    desc = measure("gpu_frames_to_q", lambda: gpu.get_descriptors_batch(frames), cuda=True)
    checks["gpu_q_vs_cpu_q"] = compare(desc, q)
    del desc
    # Isolate projection error by feeding exactly the same descriptors to CPU and GPU.
    q_gpu = cp.asarray(q)
    projected = measure("gpu_q_to_B", lambda: gpu.project_descriptors(q_gpu), cuda=True)
    checks["gpu_cpu_q_to_B_vs_cpu_B"] = compare(projected, b)
    del projected, q_gpu

    host = np.empty_like(b)
    end_to_end = measure("gpu_frames_to_B", lambda: gpu.get_B_projection_batch(frames),
                         cuda=True, download=host)
    checks["gpu_frames_to_B_vs_cpu_B"] = compare(host, b)
    del end_to_end, host
    med = {k: v["median_seconds"] for k, v in timings.items()}
    report["cpu_over_gpu"] = {
        key: med["cpu_" + key.replace("_host", "")] / med["gpu_" + key]
        for key in ("frames_to_q", "q_to_B", "frames_to_B", "frames_to_B_host")
    }
    print(json.dumps({"checks": checks, "cpu_over_gpu": report["cpu_over_gpu"]}, indent=2))
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
