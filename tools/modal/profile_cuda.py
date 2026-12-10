"""Collect hardware counters when allowed, and instruction diagnostics otherwise."""

from pathlib import Path
import sys
import json
import modal

sys.path.insert(0, "/opt/mt/tools/modal")
from cuda_bench import image, GPU

app = modal.App("maddy-cuda-profile")


@app.function(
    image=image,
    gpu=GPU,
    cpu=2,
    memory=4096,
    timeout=180,
    startup_timeout=120,
    max_containers=1,
    scaledown_window=2,
    retries=0,
)
def profile(cache: int):
    import subprocess, shutil, tempfile, os

    root = Path("/opt/mt")
    cwd = Path(tempfile.mkdtemp())
    cmd = [
        "/opt/mt-build/maddy",
        str(root / "examples/disassembly_paper/config.conf"),
        "backend=cuda",
        "runnum=188",
        "steps=4000",
        "stride=4000",
        "output_energy=no",
        "forcefield=/opt/mt/examples/disassembly_paper/forcefield.conf",
        "conditions=/opt/mt/examples/disassembly_paper/conditions.conf",
        "coordinates_xyz=/opt/mt/initial/xyz_78_flare4.pdb",
        "coordinates_ang=/opt/mt/initial/ang_78_flare4.pdb",
        "dcd_xyz=traj_<run>.dcd",
        "dcd_ang=traj_<run>.dcd_ang",
    ]
    ncu = shutil.which("ncu")
    result = {
        "cache": cache,
        "ncu": ncu,
        "gpu": subprocess.check_output(["nvidia-smi"], text=True),
    }
    if ncu:
        p = subprocess.run(
            [
                ncu,
                "--clock-control",
                "none",
                "--section",
                "SpeedOfLight",
                "--section",
                "MemoryWorkloadAnalysis",
                "--section",
                "SchedulerStats",
                "--section",
                "WarpStateStats",
                "--section",
                "Occupancy",
                "--section",
                "LaunchStats",
                "--launch-skip",
                "2",
                "--launch-count",
                "1",
                "--csv",
                "--log-file",
                str(cwd / "ncu.csv"),
                *cmd,
            ],
            cwd=cwd,
            capture_output=True,
            text=True,
            timeout=150,
            env={**os.environ, "MADDY_CUDA_CACHE": str(cache)},
        )
        result.update(
            exit_code=p.returncode,
            profile=(cwd / "ncu.csv").read_text() if (cwd / "ncu.csv").exists() else "",
            log=(p.stdout + p.stderr)[-6000:],
        )
    else:
        p = subprocess.run(
            cmd,
            cwd=cwd,
            capture_output=True,
            text=True,
            timeout=60,
            env={**os.environ, "MADDY_CUDA_CACHE": str(cache)},
        )
        result.update(exit_code=p.returncode, log=(p.stdout + p.stderr)[-2000:])
    ptx = subprocess.check_output(
        ["cuobjdump", "--dump-ptx", "/opt/mt-build/maddy"], text=True
    )
    result["ptx_shared_instructions"] = [
        line.strip()
        for line in ptx.splitlines()
        if any(s in line for s in ("ld.shared", "st.shared"))
    ][:160]
    return result


@app.local_entrypoint()
def main(cache: int = 6):
    r = profile.remote(cache)
    out = Path(__file__).resolve().parents[2] / "build/modal_results"
    out.mkdir(parents=True, exist_ok=True)
    (out / f"round2_profile_cache{cache}.json").write_text(
        json.dumps(r, indent=2) + "\n"
    )
    print(json.dumps(r, indent=2))
