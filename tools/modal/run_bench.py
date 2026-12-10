"""Run an immutable Modal source snapshot, keep results locally, and enforce a cost ceiling.

Use the project environment: build/modal-venv/bin/python tools/modal/run_bench.py --mode all
"""

from pathlib import Path
import argparse
import datetime
import json
import os
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
# Conservative GPU rates checked 2026-12-10; include CPU/memory plus startup and build margin.
RATES = {
    "L40S": 0.000553,
    "L4": 0.000206,
    "H100": 0.001386,
    "B200": 0.002081,
    "RTX-PRO-6000": 0.000942,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mode",
        choices=["validate", "tune", "all", "release", "cache"],
        default="validate",
    )
    parser.add_argument("--config-file", default="")
    parser.add_argument("--gpu", choices=list(RATES), default="RTX-PRO-6000")
    parser.add_argument("--budget-usd", type=float, default=30.0)
    args = parser.parse_args()
    if args.budget_usd <= 0:
        parser.error("budget must be positive")
    cli = Path(sys.executable).with_name("modal")
    if not cli.exists():
        parser.error("Use the Python environment with Modal installed")
    build = ROOT / "build"
    build.mkdir(exist_ok=True)
    billing = json.loads(
        subprocess.check_output([str(cli), "billing", "summary", "--json"], text=True)
    )
    current = float(billing["metered_cost"])
    ledger = build / "modal_budget.json"
    if ledger.exists():
        initial = json.loads(ledger.read_text())["initial_metered_cost"]
    else:
        before = build / "modal_billing_before.json"
        initial = (
            float(json.loads(before.read_text())["metered_cost"])
            if before.exists()
            else current
        )
        ledger.write_text(
            json.dumps({"initial_metered_cost": initial}, indent=2) + "\n"
        )
    calls = 3 if args.mode == "all" else 2 if args.mode in ("release", "cache") else 1
    ceiling = calls * (900 + 120 + 2) * (RATES[args.gpu] + 0.00004) + 1.0
    used = max(0, current - initial)
    if used + ceiling > args.budget_usd:
        parser.error(
            f"Cost guard: ${used:.2f} used plus ${ceiling:.2f} conservative reservation "
            f"exceeds ${args.budget_usd:.2f}. No GPU job launched."
        )
    print(
        f"Budget: ${used:.2f} used; reserving at most approximately ${ceiling:.2f} for this command.",
        flush=True,
    )
    source = Path(
        subprocess.check_output(
            [sys.executable, str(ROOT / "tools/modal/snapshot.py")], text=True
        ).strip()
    )
    command = [
        str(cli),
        "run",
        str(source / "tools/modal/cuda_bench.py"),
        "--mode",
        args.mode,
    ]
    if args.config_file:
        command.extend(["--config-file", str(Path(args.config_file).resolve())])
    env = os.environ.copy()
    env["MT_MODAL_GPU"] = args.gpu
    logdir = build / "modal_runs"
    logdir.mkdir(exist_ok=True)
    logpath = logdir / (
        datetime.datetime.now().strftime("%Y%m%d_%H%M%S") + "_" + args.gpu + ".log"
    )
    status = 1
    try:
        with logpath.open("w") as log:
            process = subprocess.Popen(
                command,
                cwd=ROOT,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
            )
            try:
                for line in process.stdout:
                    print(line, end="", flush=True)
                    log.write(line)
                    log.flush()
                status = process.wait()
            except KeyboardInterrupt:
                process.send_signal(2)
                process.wait(timeout=30)
                raise
    finally:
        results = source / "build/modal_results"
        if results.exists():
            shutil.copytree(results, build / "modal_results", dirs_exist_ok=True)
        print("Local log:", logpath, flush=True)
    raise SystemExit(status)


if __name__ == "__main__":
    main()
