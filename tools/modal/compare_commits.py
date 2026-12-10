"""Benchmark pinned master and CUDA commits in one GPU allocation.

Run with build/modal-venv/bin/modal run tools/modal/compare_commits.py.
Source archives exclude git metadata, local runs, environments, and credentials.
"""

from pathlib import Path
import hashlib
import io
import json
import subprocess
import tarfile
import tempfile

import modal

ROOT = Path(__file__).resolve().parents[2] if modal.is_local() else Path("/opt/compare")
# master Parameters::zs has only 100 entries; use a safe common batch.
REVISIONS = {
    "master": "e5cbb9cddd20881ce893753b8d85cad85cfb3dbb",
    "cuda_first": "a80b7a7",
    "cuda_shared": "925812b",
}


def prepare():
    manifest = {
        name: subprocess.check_output(
            ["git", "rev-parse", ref], cwd=ROOT, text=True
        ).strip()
        for name, ref in REVISIONS.items()
    }
    tag = hashlib.sha256(
        (json.dumps(manifest, sort_keys=True) + Path(__file__).read_text()).encode()
    ).hexdigest()[:16]
    folder = Path(tempfile.gettempdir()) / ("mt-commit-comparison-" + tag)
    folder.mkdir(exist_ok=True)
    for name, sha in manifest.items():
        target = folder / name
        target.mkdir(exist_ok=True)
        paths = ["src", "CMakeLists.txt"] + ([] if name == "master" else ["cmake"])
        data = subprocess.check_output(["git", "archive", sha, *paths], cwd=ROOT)
        with tarfile.open(fileobj=io.BytesIO(data)) as archive:
            archive.extractall(target, filter="data")
    # Modern build wrapper only: the legacy CMake uses removed FindCUDA support.
    legacy = folder / "master"
    (legacy / "benchmark-build").mkdir(exist_ok=True)
    (
        legacy / "benchmark-build/CMakeLists.txt"
    ).write_text("""cmake_minimum_required(VERSION 3.24)
project(master_benchmark LANGUAGES CXX CUDA)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CUDA_STANDARD 17)
file(GLOB SOURCES "../src/*.cpp" "../src/*.cu")
add_executable(mt ${SOURCES})
target_include_directories(mt PRIVATE ../src ${CMAKE_CUDA_TOOLKIT_INCLUDE_DIRECTORIES})
target_compile_definitions(mt PRIVATE MORSE CUDA)
target_compile_options(mt PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:--use_fast_math>)
set_target_properties(mt PROPERTIES CUDA_SEPARABLE_COMPILATION ON)
""")
    # Wall-clock instrumentation around the original integration loop. No kernel edits.
    source = legacy / "src/compute_cuda.cu"
    original = source.read_text()
    patched = (
        original.replace(
            '#include "compute_cuda.cuh"',
            '#include "compute_cuda.cuh"\n#include <chrono>',
        )
        .replace(
            "\tfor(long long int step = 0; step < par.steps; step++){",
            "auto bench_start = std::chrono::steady_clock::now();\n"
            "\tfor(long long int step = 0; step < par.steps; step++){",
        )
        .replace(
            "\tdeleteIntegration(r, f, par, top, energies);",
            "cudaDeviceSynchronize();\n"
            "double bench_seconds = std::chrono::duration<double>("
            "std::chrono::steady_clock::now() - bench_start).count();\n"
            'printf("BENCH_SECONDS %.9f\\n", bench_seconds);\n'
            "\tdeleteIntegration(r, f, par, top, energies);",
        )
    )
    assert patched.count("auto bench_start") == 1
    assert patched.count("BENCH_SECONDS") == 1
    source.write_text(patched)
    import difflib

    (folder / "master-instrumentation.patch").write_text(
        "".join(
            difflib.unified_diff(
                original.splitlines(True),
                patched.splitlines(True),
                fromfile="a/src/compute_cuda.cu",
                tofile="b/src/compute_cuda.cu",
            )
        )
    )
    fixture_paths = [
        "examples/disassembly_paper",
        "tests/compare_dcd.py",
        "initial/xyz_78_flare4.pdb",
        "initial/ang_78_flare4.pdb",
    ]
    fixture = folder / "fixtures"
    fixture.mkdir(exist_ok=True)
    data = subprocess.check_output(
        ["git", "archive", manifest["cuda_shared"], *fixture_paths], cwd=ROOT
    )
    with tarfile.open(fileobj=io.BytesIO(data)) as archive:
        archive.extractall(fixture, filter="data")
    (folder / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return folder


SOURCE = prepare() if modal.is_local() else Path("/opt/compare")
app = modal.App("maddy-master-comparison")
image = (
    modal.Image.from_registry("nvidia/cuda:12.8.1-devel-ubuntu24.04", add_python="3.12")
    .apt_install("cmake", "g++")
    .add_local_dir(SOURCE, "/opt/compare", copy=True)
    .run_commands(
        "cmake -S /opt/compare/master/benchmark-build -B /opt/build-master "
        "-DCMAKE_BUILD_TYPE=Release -DCMAKE_CUDA_ARCHITECTURES=90-virtual "
        "&& cmake --build /opt/build-master -j 4",
        *[
            f"cmake -S /opt/compare/{name} -B /opt/build-{name} "
            "-DMADDY_WITH_CUDA=ON -DMADDY_WITH_METAL=OFF "
            "-DCMAKE_BUILD_TYPE=Release -DCMAKE_CUDA_ARCHITECTURES=90-virtual "
            f"&& cmake --build /opt/build-{name} -j 4"
            for name in ("cuda_first", "cuda_shared")
        ],
    )
)


@app.function(
    image=image,
    gpu="RTX-PRO-6000",
    cpu=2,
    memory=4096,
    timeout=900,
    startup_timeout=120,
    scaledown_window=2,
    max_containers=1,
    retries=0,
)
def benchmark():
    import importlib.util
    import math
    import re
    import time

    root = Path("/opt/compare")
    spec = importlib.util.spec_from_file_location(
        "dcd", root / "fixtures/tests/compare_dcd.py"
    )
    dcd = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(dcd)
    rows = []
    fixture = root / "fixtures"
    for repeat in range(3):
        # Rotate the order to reduce systematic warmup/clock bias.
        names = list(REVISIONS)
        for name in names[repeat:] + names[:repeat]:
            folder = Path(tempfile.mkdtemp(prefix="mt-compare-"))
            (folder / "dcd").mkdir()
            (folder / "restart").mkdir()
            exe = f"/opt/build-{name}/" + ("mt" if name == "master" else "maddy")
            cmd = [
                exe,
                str(fixture / "examples/disassembly_paper/config.conf"),
                f"forcefield={fixture}/examples/disassembly_paper/forcefield.conf",
                f"conditions={fixture}/examples/disassembly_paper/conditions.conf",
                f"coordinates_xyz={fixture}/initial/xyz_78_flare4.pdb",
                f"coordinates_ang={fixture}/initial/ang_78_flare4.pdb",
                "backend=cuda",
                "device=0",
                "runnum=64",
                "steps=10000",
                "stride=2000",
                "on_tube=geometry",
                "lattice_file=none",
                "state_file=none",
                "output_energy=no",
                "output_force=no",
                "tea_on=no",
                "dcd_xyz=dcd/traj_<run>.dcd",
                "dcd_ang=dcd/traj_<run>.dcd_ang",
            ]
            print(f"Running {name}, repetition {repeat + 1}", flush=True)
            if repeat == 0 and name == "master":
                probe_cmd = [
                    x.replace("steps=10000", "steps=1000").replace(
                        "stride=2000", "stride=250"
                    )
                    for x in cmd
                ]
                probe = subprocess.run(
                    probe_cmd, cwd=folder, text=True, capture_output=True, timeout=60
                )
                print(
                    "Master smoke test:",
                    probe.returncode,
                    probe.stdout[-1200:],
                    flush=True,
                )
                if probe.returncode:
                    raise RuntimeError(probe.stdout[-4000:] + probe.stderr[-4000:])
            started = time.monotonic()
            try:
                p = subprocess.run(
                    cmd, cwd=folder, text=True, capture_output=True, timeout=180
                )
            except subprocess.TimeoutExpired as error:
                print(
                    "Timed-out process log:", (error.stdout or b"")[-5000:], flush=True
                )
                raise
            elapsed = time.monotonic() - started
            if p.returncode:
                raise RuntimeError(
                    f"{name} failed ({p.returncode}): {(p.stdout + p.stderr)[-7000:]}"
                )
            if name == "master":
                seconds = float(re.search(r"BENCH_SECONDS ([\d.]+)", p.stdout)[1])
                speed = 10000 / seconds
            else:
                speed = float(
                    re.search(
                        r"Finished \d+ steps in [\d.]+ s \(([\d.]+) steps/s\)", p.stdout
                    )[1]
                )
                seconds = 10000 / speed
            for i in range(64):
                for suffix in ["dcd", "dcd_ang"]:
                    n, frames = dcd.read_dcd(folder / f"dcd/traj_{i}.{suffix}")
                    if (
                        n != 1014
                        or len(frames) != 5
                        or not all(
                            math.isfinite(v)
                            for frame in frames
                            for axis in frame
                            for v in axis
                        )
                    ):
                        raise RuntimeError(f"Invalid trajectory {name}/{i}/{suffix}")
            row = {
                "revision": name,
                "repeat": repeat,
                "simulation_seconds": seconds,
                "steps_per_second": speed,
                "replica_steps_per_second": speed * 64,
                "process_seconds": elapsed,
                "finite_frames": True,
                "log": p.stdout[-2500:],
            }
            print(json.dumps({k: v for k, v in row.items() if k != "log"}), flush=True)
            rows.append(row)
    return {
        "commits": json.loads((root / "manifest.json").read_text()),
        "device": subprocess.check_output(["nvidia-smi"], text=True),
        "settings": {
            "replicas": 64,
            "beads": 1014,
            "steps": 10000,
            "stride": 2000,
            "on_tube": "geometry",
            "lattice_file": "none",
            "state_file": "none",
            "cuda_architectures": "90-virtual",
        },
        "master_instrumentation_patch": (
            root / "master-instrumentation.patch"
        ).read_text(),
        "results": rows,
    }


@app.local_entrypoint()
def main():
    import sys

    cli = Path(sys.executable).with_name("modal")
    billing = json.loads(
        subprocess.check_output([str(cli), "billing", "summary", "--json"], text=True)
    )
    if float(billing["metered_cost"]) + 2 > 30:
        raise RuntimeError("Insufficient room in the authorized $30 budget")
    result = benchmark.remote()
    output = ROOT / "build/modal_results/master_comparison.json"
    output.parent.mkdir(exist_ok=True, parents=True)
    output.write_text(json.dumps(result, indent=2) + "\n")
    print("Saved", output)
