"""Inspect CUDA compilation and run CPU checks without allocating a GPU."""

from pathlib import Path
import json
import modal
import sys

sys.path.insert(0, "/opt/mt/tools/modal")
from cuda_bench import image

app = modal.App("maddy-cuda-build-audit")


@app.function(
    image=image, cpu=2, memory=4096, timeout=180, max_containers=1, scaledown_window=2
)
def audit():
    import subprocess

    build = Path("/opt/cuda-build.log").read_text()
    resources = subprocess.check_output(
        ["cuobjdump", "--dump-resource-usage", "/opt/mt-build/maddy"], text=True
    )
    check = subprocess.run(
        ["python", "/opt/mt/tests/test_compare_dcd.py"], capture_output=True, text=True
    )
    if check.returncode:
        raise RuntimeError(check.stdout + check.stderr)
    return {
        "build_log": build,
        "cuda_resources": resources,
        "comparison_tests": check.stdout + check.stderr,
    }


@app.local_entrypoint()
def main():
    result = audit.remote()
    folder = Path(__file__).resolve().parents[2] / "build/modal_results"
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "build_audit.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result["comparison_tests"])
    print(result["cuda_resources"])
    print("Saved", folder / "build_audit.json")
