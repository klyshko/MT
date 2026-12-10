"""Make an immutable, allowlisted source snapshot for Modal image builds.

Keeps local editing independent of a running image build. Never copies git metadata,
credentials, existing runs, local environments, or benchmark output.
"""

from pathlib import Path
import hashlib
import shutil
import tempfile

ROOT = Path(__file__).resolve().parents[2]
files = [ROOT / "CMakeLists.txt"]
for directory in (
    "src",
    "cmake",
    "tests",
    "examples",
    "initial",
    "scripts/structs",
    "tools/modal",
):
    files.extend(
        p
        for p in (ROOT / directory).rglob("*")
        if p.is_file()
        and "__pycache__" not in p.parts
        and p.suffix not in (".pyc", ".log")
    )
hash = hashlib.sha256()
for p in sorted(files):
    hash.update(str(p.relative_to(ROOT)).encode())
    hash.update(p.read_bytes())
folder = Path(tempfile.gettempdir()) / ("maddy-cuda-" + hash.hexdigest()[:16])
if not folder.exists():
    for p in files:
        target = folder / p.relative_to(ROOT)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(p, target)
print(folder)
