"""Bounded CUDA validation/benchmarks on Modal, without uploading runs or credentials.

build/modal-venv/bin/python tools/modal/run_bench.py --mode validate
build/modal-venv/bin/python tools/modal/run_bench.py --gpu H100 --mode tune
"""

from pathlib import Path
import datetime
import json
import os
import modal

ROOT = Path(__file__).resolve().parents[2] if modal.is_local() else Path("/opt/mt")
GPU = os.environ.get("MT_MODAL_GPU", "RTX-PRO-6000")
ARCH = {
    "L40S": "89",
    "L4": "89",
    "H100": "90",
    "B200": "100",
    "RTX-PRO-6000": "90-virtual",
}[GPU]
app = modal.App("maddy-cuda-opt")
image = (
    modal.Image.from_registry("nvidia/cuda:12.8.1-devel-ubuntu24.04", add_python="3.12")
    .apt_install("cmake", "g++")
    .add_local_dir(
        ROOT,
        "/opt/mt",
        copy=True,
        ignore=[
            ".git",
            ".git/**",
            "build",
            "build/**",
            "runs",
            "runs/**",
            ".codex",
            ".codex/**",
            ".agents",
            ".agents/**",
            "__pycache__",
            "**/__pycache__/**",
            "*.gif",
        ],
    )
    .run_commands(
        f"cmake -S /opt/mt -B /opt/mt-build -DMADDY_WITH_CUDA=ON -DMADDY_WITH_METAL=OFF -DCMAKE_BUILD_TYPE=Release -DCMAKE_CUDA_ARCHITECTURES='{ARCH}' > /opt/cuda-build.log 2>&1 && cmake --build /opt/mt-build -j 4 >> /opt/cuda-build.log 2>&1 || (tail -100 /opt/cuda-build.log; exit 1)"
    )
)


@app.function(
    image=image,
    gpu=GPU,
    cpu=2,
    memory=4096,
    timeout=900,
    startup_timeout=120,
    max_containers=1,
    scaledown_window=2,
    retries=0,
)
def experiment(mode: str, configs: list[dict], gpu_requested: str) -> dict:
    import importlib.util
    import math
    import re
    import subprocess
    import tempfile
    import time

    root = Path("/opt/mt")
    binary = "/opt/mt-build/maddy"
    spec = importlib.util.spec_from_file_location("dcd", root / "tests/compare_dcd.py")
    dcd = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(dcd)
    started = time.monotonic()
    results = []

    def run(config: dict, backend="cuda"):
        folder = Path(tempfile.mkdtemp(prefix="maddy-"))
        example = root / "examples" / config.get("example", "disassembly_paper")
        coord = {}
        for line in (example / "config.conf").read_text().splitlines():
            fields = line.split()
            if fields and fields[0] in ("coordinates_xyz", "coordinates_ang"):
                coord[fields[0]] = str((example / fields[1]).resolve())
        size = config.get("size")
        if size:
            coord = {
                "coordinates_xyz": str(root / f"initial/xyz_{size}.pdb"),
                "coordinates_ang": str(root / f"initial/ang_{size}.pdb"),
            }
        protected = {
            "steps",
            "stride",
            "runnum",
            "backend",
            "dcd_xyz",
            "dcd_ang",
            "forcefield",
            "conditions",
            "coordinates_xyz",
            "coordinates_ang",
        }
        if any(
            item.split("=", 1)[0] in protected for item in config.get("overrides", [])
        ):
            raise ValueError("Use benchmark config fields for run control and paths")
        steps = config.get("steps", 30000)
        stride = config.get("stride", 10000)
        cmd = [
            binary,
            str(example / "config.conf"),
            f"forcefield={example}/forcefield.conf",
            f"conditions={example}/conditions.conf",
            f"backend={backend}",
            f"runnum={config.get('replicas', 8)}",
            f"steps={steps}",
            f"stride={stride}",
            "dcd_xyz=traj_<run>.dcd",
            "dcd_ang=traj_<run>.dcd_ang",
            "state_file=state_<run>.txt",
            "output_energy=no",
            *["%s=%s" % x for x in coord.items()],
            *config.get("overrides", []),
        ]
        env = os.environ.copy()
        env.update(config.get("env", {}))
        sanitizer = config.get("sanitize")
        if sanitizer:
            if sanitizer not in ("memcheck", "racecheck", "synccheck"):
                raise ValueError("Unknown sanitizer")
            cmd = [
                "compute-sanitizer",
                "--tool",
                sanitizer,
                "--error-exitcode",
                "99",
                *cmd,
            ]
        wall = time.monotonic()
        p = subprocess.run(
            cmd, cwd=folder, env=env, capture_output=True, text=True, timeout=60
        )
        duration = time.monotonic() - wall
        (folder / "log.txt").write_text(p.stdout + p.stderr)
        if p.returncode:
            raise RuntimeError("Simulation failed: " + (p.stdout + p.stderr)[-5000:])
        # Benchmarks must not appear faster because a trajectory went nonfinite.
        for i in range(config.get("replicas", 8)):
            for suffix in ("dcd", "dcd_ang"):
                n, frames = dcd.read_dcd(folder / f"traj_{i}.{suffix}")
                if not frames or not all(
                    math.isfinite(v) for f in frames for axis in f for v in axis
                ):
                    raise RuntimeError("Benchmark contains empty/nonfinite trajectory")
        m = re.search(
            r"Finished (\d+) steps in ([\d.]+) s \(([\d.]+) steps/s\)", p.stdout
        )
        gpu = re.search(
            r"GPU busy ([\d.]+) s \(([\d.]+)% of wall time, ([\d.]+) us per step\)",
            p.stdout,
        )
        row = {
            "config": config,
            "backend": backend,
            "process_seconds": duration,
            "steps_per_second": float(m[3]),
            "replica_steps_per_second": float(m[3]) * config.get("replicas", 8),
            "kernel": [
                x for x in p.stdout.splitlines() if x.startswith("CUDA kernel:")
            ],
            "device": [
                x for x in p.stdout.splitlines() if x.startswith("CUDA device:")
            ],
            "gpu_us_per_step": float(gpu[3]) if gpu else None,
            "finite_trajectories": True,
            "sanitizer_summary": [
                l for l in (p.stdout + p.stderr).splitlines() if "SUMMARY:" in l
            ],
        }
        return row, folder

    if mode == "validate":
        if not configs:
            configs = [
                dict(example=ex, replicas=2, steps=300, stride=10)
                for ex in (
                    "disassembly",
                    "assembly",
                    "disassembly_paper",
                    "assembly_paper",
                )
            ]
        for config in configs:
            if "reference_cuda_env" in config:
                ref, refdir = run({**config, "env": config["reference_cuda_env"]})
            else:
                ref, refdir = run(config, "cpu")
            got, gotdir = run(config)
            if "expected_paper_kernel" in config:
                expected = int(config["expected_paper_kernel"])
                if not any(f"paper={expected}" in k for k in got["kernel"]):
                    raise AssertionError("Unexpected CUDA kernel in validation")
                if not any("paper=0" in k for k in ref["kernel"]):
                    raise AssertionError("Reference must use the generic CUDA kernel")
            checks = []
            for i in range(config.get("replicas", 8)):
                for suffix, tolerance in [("dcd", 0.002), ("dcd_ang", 0.0002)]:
                    na, fa = dcd.read_dcd(refdir / f"traj_{i}.{suffix}")
                    nb, fb = dcd.read_dcd(gotdir / f"traj_{i}.{suffix}")
                    if na != nb or len(fa) != len(fb) or not fa:
                        raise AssertionError("DCD counts differ")
                    worst = 0
                    for x, y in zip(fa, fb):
                        for ax, ay in zip(x, y):
                            for u, v in zip(ax, ay):
                                if not math.isfinite(u) or not math.isfinite(v):
                                    raise AssertionError("nonfinite DCD")
                                worst = max(worst, abs(u - v))
                    if worst > tolerance:
                        raise AssertionError(
                            f"{config} replica {i} {suffix} deviation {worst} > {tolerance}"
                        )
                    checks.append(
                        dict(
                            replica=i,
                            field=suffix,
                            max_error=worst,
                            tolerance=tolerance,
                        )
                    )
                cpu_state = (refdir / f"state_{i}.txt").read_text()
                gpu_state = (gotdir / f"state_{i}.txt").read_text()
                if cpu_state != gpu_state:
                    raise AssertionError("Nucleotide states differ")
            if "output_energy=yes" in config.get("overrides", []):

                def energy_rows(path):
                    text = path.read_text()
                    return [
                        [float(v) for v in line.split(":", 1)[1].split()]
                        for line in text.splitlines()
                        if line.startswith("Energies[")
                    ]

                a, b = energy_rows(refdir / "log.txt"), energy_rows(gotdir / "log.txt")
                if not a or len(a) != len(b):
                    raise AssertionError("Energy output counts differ")
                for x, y in zip(a, b):
                    for u, v in zip(x, y):
                        if not math.isfinite(v) or abs(u - v) > 0.001 + 0.0001 * abs(u):
                            raise AssertionError(f"Energy differs: {u} vs {v}")
            for name in ("result_xyz.pdb", "result_ang.pdb"):

                def atoms(path):
                    return [
                        tuple(float(l[a:b]) for a, b in ((30, 38), (38, 46), (46, 54)))
                        for l in path.read_text().splitlines()
                        if l.startswith("ATOM")
                    ]

                x, y = atoms(refdir / name), atoms(gotdir / name)
                if len(x) != len(y) or not x:
                    raise AssertionError("final PDB counts differ")
                worst = max(abs(u - v) for a, b in zip(x, y) for u, v in zip(a, b))
                if not math.isfinite(worst) or worst > 0.0021:
                    raise AssertionError("final PDB differs")
            got["reference_backend"] = ref["backend"]
            got["reference_kernel"] = ref["kernel"]
            got["validation"] = checks
            results.append(got)
            print(json.dumps(got), flush=True)
    elif mode == "tune":
        if not configs:
            configs = [
                dict(
                    example="disassembly_paper",
                    replicas=8,
                    steps=30000,
                    stride=10000,
                    env={"MADDY_CUDA_THREADS": str(t), "MADDY_CUDA_CACHE": str(c)},
                )
                for c in (2, 1, 0)
                for t in (1024, 512, 256, 128)
            ]
        if len(configs) > 48:
            raise ValueError("At most 48 benchmark cases per paid invocation")
        for config in configs:
            # Strict per-case bounds make accidental long simulations impossible.
            if config.get("steps", 30000) > 3000000 or config.get("replicas", 8) > 512:
                raise ValueError("Benchmark bounds exceeded")
            try:
                row, _ = run(config)
            except (RuntimeError, subprocess.TimeoutExpired) as error:
                row = {"config": config, "error": str(error)}
            results.append(row)
            print(json.dumps(row), flush=True)
    else:
        raise ValueError("mode must be validate or tune")
    return {
        "gpu_requested": gpu_requested,
        "cuda_architectures": re.search(
            r"CMAKE_CUDA_ARCHITECTURES:.*?=(.*)",
            Path("/opt/mt-build/CMakeCache.txt").read_text(),
        ).group(1),
        "nvidia_smi": subprocess.check_output(["nvidia-smi"], text=True),
        "mode": mode,
        "elapsed_seconds": time.monotonic() - started,
        "results": results,
    }


@app.local_entrypoint()
def main(mode: str = "validate", config_file: str = ""):
    configs = json.loads(Path(config_file).read_text()) if config_file else []
    folder = ROOT / "build/modal_results"
    folder.mkdir(parents=True, exist_ok=True)
    plan = [(mode, configs)]
    if mode == "cache":
        cases = ROOT / "tools/modal/cases"
        plan = [
            ("validate", json.loads((cases / "round2_validate.json").read_text())),
            ("tune", json.loads((cases / "round2_cache.json").read_text())),
        ]
    if mode == "release":
        cases = ROOT / "tools/modal/cases"
        plan = [
            (
                "validate",
                json.loads((cases / "validation_final.json").read_text())
                + json.loads((cases / "validation_energy.json").read_text()),
            ),
            ("tune", json.loads((cases / "recommended.json").read_text())),
        ]
    if mode == "all":
        cases = ROOT / "tools/modal/cases"
        plan = [
            ("validate", []),
            ("validate", json.loads((cases / "validation.json").read_text())),
            ("tune", json.loads((cases / "tune_paper8.json").read_text())),
        ]
    for task, items in plan:
        result = experiment.remote(task, items, GPU)
        result["source_snapshot"] = ROOT.name
        path = folder / (
            datetime.datetime.now().strftime("%Y%m%d_%H%M%S_%f")
            + "_"
            + GPU
            + "_"
            + task
            + ".json"
        )
        path.write_text(json.dumps(result, indent=2) + "\n")
        print("Saved", path)
        if mode == "release" and any("error" in row for row in result["results"]):
            raise RuntimeError(
                "Release benchmark contains a failed case; see saved report"
            )
