"""Pack MADDY run output (DCD + state files + mt_len.dat) into data.json for the web viewer.

usage: python3 tools/viewer/make_data.py <run_dir> <template_xyz.pdb> <out.json> [max_frames]

<run_dir> must contain config.conf, run.log, mt_len.dat and dcd/traj_<k>.dcd + dcd/state_<k>.txt
(written with state_file=dcd/state_<run>.txt). Requires numpy.
"""
import base64, json, os, re, struct, sys

import numpy as np

run, pdbfile, out = sys.argv[1], sys.argv[2], sys.argv[3]
max_frames = int(sys.argv[4]) if len(sys.argv) > 4 else 120


def read_dcd(path):
    data = open(path, "rb").read()
    pos = 0
    def block():
        nonlocal pos
        (n,) = struct.unpack_from("i", data, pos)
        b = data[pos + 4: pos + 4 + n]
        pos += n + 8
        return b
    block(); block()
    (n,) = struct.unpack("i", block())
    frames = []
    while pos + 12 * n <= len(data):
        xyz = [np.frombuffer(block(), dtype=np.float32) for _ in range(3)]
        frames.append(np.stack(xyz, 1))
    return np.array(frames)


# monomer type from the template PDB atom name (CA = alpha, CB = beta)
mon = []
for line in open(pdbfile):
    if line.startswith("ATOM"):
        mon.append(0 if line[12:16].strip()[1] == "A" else 1)
mon = np.array(mon, dtype=np.uint8)

reps = sorted(int(m.group(1)) for f in __import__("os").listdir(run + "/dcd")
              for m in [re.match(r"traj_(\d+)\.dcd$", f)] if m)
trajs = [read_dcd(f"{run}/dcd/traj_{k}.dcd") for k in reps]
states = []
for k in reps:
    rows = [l.split() for l in open(f"{run}/dcd/state_{k}.txt") if l.strip()]
    states.append((np.array([int(r[0]) for r in rows]),
                   np.array([[c == "1" for c in r[1]] for r in rows], dtype=bool)))
nf = min(min(len(t) for t in trajs), min(len(s[0]) for s in states))
steps = states[0][0][:nf]
idx = np.unique(np.linspace(0, nf - 1, min(nf, max_frames)).round().astype(int))

cfg = open(f"{run}/config.conf").read()
dt = float(re.search(r"^dt\s+([\d.eE+-]+)", cfg, re.M).group(1))
_argv_dt = re.search(r"^Enforced via argv: dt\s*=\s*([\d.eE+-]+)", open(f"{run}/run.log").read(), re.M)
if _argv_dt:  # dt=... on the command line overrides config.conf
    dt = float(_argv_dt.group(1))
log = open(f"{run}/run.log").read() if __import__("os").path.exists(f"{run}/run.log") else ""
dev = re.search(r"Metal device: (.*)", log)
fin = re.search(r"Finished (\d+) steps in ([\d.]+) s \(([\d.]+) steps/s\)", log)

allpos = np.stack([t[idx] for t in trajs])  # rep, frame, atom, 3
center = allpos[..., :2].mean(axis=(0, 1, 2)).tolist() + [float(allpos[..., 2].min())]
q = 0.02  # nm per unit
ints = np.round((allpos - np.array(center, dtype=np.float32)) / q).clip(-32767, 32767).astype("<i2")

tube = {}
mt = f"{run}/mt_len.dat"
rows = [list(map(float, l.split())) for l in open(mt) if l.strip()]
tube_steps = np.array([r[0] for r in rows])
tube_len = np.array([r[1:1 + len(reps)] for r in rows])  # nm

def b64(a):
    return base64.b64encode(np.ascontiguousarray(a).tobytes()).decode()

doc = {
    "reps": len(reps), "atoms": int(mon.size), "frames": int(len(idx)),
    "steps": steps[idx].tolist(), "dtPs": dt, "scale": q, "center": center,
    "monType": b64(mon),
    "pos": [b64(ints[r]) for r in range(len(reps))],
    "gtp": [b64(np.packbits(states[r][1][idx], axis=1)) for r in range(len(reps))],
    "gdpFrac": [[float(1 - s.mean()) for s in states[r][1][:nf]] for r in range(len(reps))],
    "stateSteps": steps.tolist(),
    "tubeSteps": tube_steps.tolist(), "tubeLen": tube_len.T.round(2).tolist(),
    "device": dev.group(1).strip() if dev else "", 
    "totalSteps": int(fin.group(1)) if fin else int(steps[-1]),
    "wallSeconds": float(fin.group(2)) if fin else 0.0,
    "stepsPerSec": float(fin.group(3)) if fin else 0.0,
}
json.dump(doc, open(out, "w"), separators=(",", ":"))
print(f"{len(reps)} replicas, {nf} frames -> {len(idx)} kept, {__import__('os').path.getsize(out)/1e6:.1f} MB")
