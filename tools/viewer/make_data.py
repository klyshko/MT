"""Pack MADDY run output (DCD + state files + lengths) into the JSON the web viewer loads.

usage: python3 tools/viewer/make_data.py <run_dir> [<template_xyz.pdb> | auto] <out.json> [max_frames]
(the template may be left out; the output name must end in .json)

<run_dir> must contain dcd/traj_<k>.dcd. Optional: dcd/state_<k>.txt (state_file=...; without it
all beads are drawn GTP), lattice_<k>.dat (contact-graph lengths, preferred for the length chart),
mt_len.dat (geometric lengths), config.conf and run.log (time step, speed). With `auto` (or no
template argument) the template PDB is the run's coordinates_xyz, read from run.log (command-line
override) or config.conf, relative to the run folder. Requires numpy.

tools/viewer/serve.py calls pack() to load any run folder from the page.
"""
import base64
import json
import os
import re
import struct
import sys

import numpy as np


def read_dcd(path):
    """Frames as (frames, atoms, 3) float32; a partly written last frame is dropped."""
    data = open(path, "rb").read()
    pos = 0

    def block():
        nonlocal pos
        (n,) = struct.unpack_from("i", data, pos)
        b = data[pos + 4: pos + 4 + n]
        pos += n + 8
        return b

    block()
    block()
    (n,) = struct.unpack("i", block())
    frame_bytes = 3 * (4 * n + 8)
    nf = (len(data) - pos) // frame_bytes
    arr = np.frombuffer(data, dtype=np.float32, count=nf * frame_bytes // 4, offset=pos)
    return arr.reshape(nf, 3, n + 2)[:, :, 1:-1].transpose(0, 2, 1)


def _read(path):
    return open(path).read() if os.path.exists(path) else ""


def _setting(run, key):
    """Value of a config key: the command-line override in run.log, else config.conf."""
    m = re.search(rf"^Enforced via argv: {key}\s*=\s*(\S+)", _read(f"{run}/run.log"), re.M)
    if m:
        return m.group(1)
    m = re.search(rf"^{key}\s+(\S+)", _read(f"{run}/config.conf"), re.M)
    return m.group(1) if m else None


def template_pdb(run):
    path = _setting(run, "coordinates_xyz")
    if not path:
        raise ValueError(f"{run}: no coordinates_xyz in run.log or config.conf")
    return path if os.path.isabs(path) else os.path.normpath(os.path.join(run, path))


def replicas(run):
    d = f"{run}/dcd"
    if not os.path.isdir(d):
        return []
    return sorted(int(m.group(1)) for f in os.listdir(d)
                  for m in [re.match(r"traj_(\d+)\.dcd$", f)] if m)


def _lattice(path):
    """(steps, attached_mean_nm) from a lattice_<k>.dat file."""
    steps, att = [], []
    for line in open(path):
        if line.startswith("#") or "|" not in line:
            continue
        head = line.split("|")[0].split()
        if len(head) >= 5:
            steps.append(int(head[0]))
            att.append(float(head[4]))
    return np.array(steps), np.array(att)


def pack(run, pdbfile=None, max_frames=300):
    """Viewer document (dict) for a run folder."""
    pdbfile = pdbfile or template_pdb(run)
    mon = []
    for line in open(pdbfile):
        if line.startswith("ATOM"):
            mon.append(0 if line[12:16].strip()[1] == "A" else 1)
    mon = np.array(mon, dtype=np.uint8)

    reps = replicas(run)
    if not reps:
        raise ValueError(f"{run}: no dcd/traj_<k>.dcd files")
    trajs = [read_dcd(f"{run}/dcd/traj_{k}.dcd") for k in reps]
    if trajs[0].shape[1] != mon.size:
        raise ValueError(f"{pdbfile} has {mon.size} atoms, trajectory {trajs[0].shape[1]}")
    stride = int(float(_setting(run, "stride") or 1))
    states = []
    for k in reps:
        path = f"{run}/dcd/state_{k}.txt"
        if os.path.exists(path):
            rows = [l.split() for l in open(path) if l.strip()]
            rows = [r for r in rows if len(r) > 1 and len(r[1]) == mon.size]
            states.append((np.array([int(r[0]) for r in rows]),
                           np.array([[c == "1" for c in r[1]] for r in rows], dtype=bool)))
        else:  # no nucleotide output: assume frames every stride, all GTP
            nfk = len(trajs[len(states)])
            states.append((np.arange(nfk) * stride, np.ones((nfk, mon.size), dtype=bool)))
    nf = min(min(len(t) for t in trajs), min(len(s[0]) for s in states))
    if nf == 0:
        raise ValueError(f"{run}: no complete frames yet")
    steps = states[0][0][:nf]
    idx = np.unique(np.linspace(0, nf - 1, min(nf, max_frames)).round().astype(int))

    dt = float(_setting(run, "dt") or 200)
    log = _read(f"{run}/run.log")
    dev = re.search(r"Metal device: (.*)", log)
    fin = re.search(r"Finished (\d+) steps in ([\d.]+) s \(([\d.]+) steps/s\)", log)
    live = re.findall(r"Computation time: (\d+)d (\d+)h (\d+)m (\d+)s \(~([\d.]+) steps/sec\)", log)

    allpos = np.stack([t[idx] for t in trajs])  # rep, frame, atom, 3
    center = allpos[..., :2].mean(axis=(0, 1, 2)).tolist() + [float(allpos[..., 2].min())]
    q = 0.02  # nm per unit
    ints = np.round((allpos - np.array(center, dtype=np.float32)) / q).clip(-32767, 32767)
    ints = ints.astype("<i2")

    # Length chart: contact-graph attached length if available, else the geometric count.
    lat = [f"{run}/lattice_{k}.dat" for k in reps]
    if all(os.path.exists(p) for p in lat):
        series = [_lattice(p) for p in lat]
        n = min(len(s[0]) for s in series)
        tube_steps = series[0][0][:n]
        tube_len = [s[1][:n] for s in series]
        tube_source = "lattice"
    elif os.path.exists(f"{run}/mt_len.dat"):
        rows = [list(map(float, l.split())) for l in open(f"{run}/mt_len.dat") if l.strip()]
        tube_steps = np.array([r[0] for r in rows])
        tube_len = list(np.array([r[1:1 + len(reps)] for r in rows]).T)
        tube_source = "geometry"
    else:
        tube_steps, tube_len, tube_source = steps, [np.zeros(nf) for _ in reps], "none"

    def b64(a):
        return base64.b64encode(np.ascontiguousarray(a).tobytes()).decode()

    if fin:
        total, wall, sps = int(fin.group(1)), float(fin.group(2)), float(fin.group(3))
    elif live:
        d, h, m, s, rate = live[-1]
        total, wall, sps = int(steps[-1]), int(d) * 86400 + int(h) * 3600 + int(m) * 60 + int(s), float(rate)
    else:
        total, wall, sps = int(steps[-1]), 0.0, 0.0
    return {
        "run": os.path.basename(os.path.normpath(run)), "running": not fin,
        "reps": len(reps), "atoms": int(mon.size), "frames": int(len(idx)),
        "steps": steps[idx].tolist(), "dtPs": dt, "scale": q, "center": center,
        "monType": b64(mon),
        "pos": [b64(ints[r]) for r in range(len(reps))],
        "gtp": [b64(np.packbits(states[r][1][idx], axis=1)) for r in range(len(reps))],
        "gdpFrac": [[float(1 - s.mean()) for s in states[r][1][:nf]] for r in range(len(reps))],
        "stateSteps": steps.tolist(),
        "tubeSteps": np.asarray(tube_steps).tolist(),
        "tubeLen": [np.round(np.asarray(t, dtype=float), 2).tolist() for t in tube_len],
        "tubeSource": tube_source,
        "device": dev.group(1).strip() if dev else "",
        "totalSteps": total, "wallSeconds": float(wall), "stepsPerSec": sps,
        "framesTotal": int(nf),
    }


def main():
    args = sys.argv[1:]
    if len(args) < 2:
        sys.exit(__doc__)
    run, rest = args[0], args[1:]
    pdb = None
    if not rest[0].endswith(".json"):  # explicit template PDB, or "auto"
        pdb = None if rest[0] == "auto" else rest[0]
        rest = rest[1:]
    out = rest[0]
    max_frames = int(rest[1]) if len(rest) > 1 else 120
    doc = pack(run, pdb, max_frames)
    json.dump(doc, open(out, "w"), separators=(",", ":"))
    print(f"{doc['reps']} replicas, {doc['framesTotal']} frames -> {doc['frames']} kept, "
          f"{os.path.getsize(out) / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
