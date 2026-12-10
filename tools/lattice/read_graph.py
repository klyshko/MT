#!/usr/bin/env python3
"""Read MADDY lattice-graph output.

  graph_<run>.bin   (config key graph_file): per frame, the bound partner of each of the four
                    binding sites of every monomer.
      header: 8 bytes b"MDGRAPH1", int32 N (monomers), int32 S (sites, = 4)
      frame:  int64 step, int32[N * S] partner index (-1 = free site)
      sites:  0 bottom axial, 1 top axial, 2 lateral site 1, 3 lateral site 2
  lattice_<run>.dat (config key lattice_file): one line per frame with the lengths derived from
                    the graph (see the header lines of the file).

usage:
    python3 tools/lattice/read_graph.py graph_0.bin            # per-frame bond counts
    python3 tools/lattice/read_graph.py graph_0.bin --frame -1 # edge list of the last frame

In Python:
    from read_graph import read_graph, read_lattice
    steps, nbr = read_graph("graph_0.bin")   # nbr: (frames, N, 4) int32
    data = read_lattice("lattice_0.dat")     # dict of numpy arrays per column
"""
import sys

import numpy as np

SITES = ("bottom", "top", "lat1", "lat2")


def read_graph(path):
    """Returns (steps[frames], partners[frames, N, 4])."""
    raw = open(path, "rb").read()
    if raw[:8] != b"MDGRAPH1":
        raise ValueError(f"{path}: not a MADDY graph file")
    n, s = np.frombuffer(raw, dtype="<i4", count=2, offset=8)
    frame_bytes = 8 + 4 * n * s
    frames = (len(raw) - 16) // frame_bytes  # a partly written last frame is ignored
    steps = np.empty(frames, dtype=np.int64)
    nbr = np.empty((frames, n, s), dtype=np.int32)
    for f in range(frames):
        off = 16 + f * frame_bytes
        steps[f] = np.frombuffer(raw, dtype="<i8", count=1, offset=off)[0]
        nbr[f] = np.frombuffer(raw, dtype="<i4", count=n * s, offset=off + 8).reshape(n, s)
    return steps, nbr


def edges(partners):
    """Unique bonds of one frame as (i, site_i, j, site_j) rows."""
    out = []
    for i, row in enumerate(partners):
        for site, j in enumerate(row):
            if j > i:
                out.append((i, site, int(j), int(np.where(partners[j] == i)[0][0])))
    return np.array(out, dtype=np.int64).reshape(-1, 4)


def read_lattice(path):
    """Columns of a lattice_<run>.dat file; per-PF arrays as (frames, PFs)."""
    names = ["step", "time_us", "pf_mean_nm", "pf_max_nm", "attached_mean_nm", "wall_mean_nm",
             "closed_nm", "lattice_monomers", "fragments", "largest_fragment", "long_bonds",
             "lat_bonds"]
    rows, pf, att, wall = [], [], [], []
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        head, p, a, w = line.split("|")
        rows.append([float(x) for x in head.split()])
        pf.append([int(x) for x in p.split()])
        att.append([int(x) for x in a.split()])
        wall.append([int(x) for x in w.split()])
    table = np.array(rows).reshape(-1, len(names))
    data = {name: table[:, k] for k, name in enumerate(names)}
    data["pf_length"] = np.array(pf)
    data["attached_length"] = np.array(att)
    data["wall_length"] = np.array(wall)
    return data


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    steps, nbr = read_graph(sys.argv[1])
    if "--frame" in sys.argv:
        f = int(sys.argv[sys.argv.index("--frame") + 1])
        print(f"# step {steps[f]}: i site_i j site_j")
        for i, si, j, sj in edges(nbr[f]):
            print(i, SITES[si], j, SITES[sj])
        return
    print("step  axial_bonds  lateral_bonds  free_sites")
    for step, frame in zip(steps, nbr):
        bound = frame >= 0
        print(step, bound[:, :2].sum() // 2, bound[:, 2:].sum() // 2, (~bound).sum())


if __name__ == "__main__":
    main()
