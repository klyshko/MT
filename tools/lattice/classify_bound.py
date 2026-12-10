#!/usr/bin/env python3
"""Where is the tubulin bound to a growing seed? Rebuilds the contact graph of one frame from the
DCD files (same site geometry and bound criterion as src/sim/lattice_graph.cpp) and sorts every
monomer connected to the seed into:

  pf        on a protofilament: reached from a seed by consecutive top-site bonds
  lateral   not on a protofilament, but laterally bound to a protofilament monomer
            (a dimer sitting in a lattice slot whose longitudinal bond below is missing)
  stacked   longitudinally bound (only) to a protofilament end or another off-PF monomer
  other     connected to the seed only through other off-protofilament monomers
and splits the off-protofilament monomers by distance from the axis (the wall is at 8.1 nm).

usage: classify_bound.py <run folder> [frame (default -1)] [--replicas 0,1,...]
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "viewer"))
from make_data import read_dcd, template_pdb  # noqa: E402

R_MON, R_MT = 2.0, 8.12
CUT_LONG, CUT_LAT = 0.409, 0.307
PAIR_SEARCH = 12.0
BOTTOM, TOP, LAT1, LAT2 = 0, 1, 2, 3
OPP = {BOTTOM: TOP, TOP: BOTTOM, LAT1: LAT2, LAT2: LAT1}
c, s = np.cos(2 * np.pi / 13), np.sin(2 * np.pi / 13)
S1 = np.array([0.5 * R_MT * (c - 1), 0.5 * R_MT * s, -3 * R_MON / 13])
S2 = np.array([0.5 * R_MT * (c - 1), -0.5 * R_MT * s, 3 * R_MON / 13])


def rotations(ang):
    fi, psi, th = ang[:, 0], ang[:, 1], ang[:, 2]
    cf, sf, ct, st, cp, sp = np.cos(fi), np.sin(fi), np.cos(th), np.sin(th), np.cos(psi), np.sin(psi)
    M = np.empty((len(ang), 3, 3))
    M[:, 0] = np.stack([cp * ct, cp * st * sf - sp * cf, cp * st * cf + sp * sf], 1)
    M[:, 1] = np.stack([sp * ct, sp * st * sf + cp * cf, sp * st * cf - cp * sf], 1)
    M[:, 2] = np.stack([-st, ct * sf, ct * cf], 1)
    return M


def read_template(path):
    atoms = [l for l in open(path) if l.startswith("ATOM")]
    chain = np.array([l[21] for l in atoms])
    res = np.array([int(l[22:26]) for l in atoms])
    alpha = np.array([l[12:16].strip() == "CA" for l in atoms])
    return chain, res, alpha


def classify(xyz, ang, extra, chain, res, alpha):
    N = len(xyz)
    M = rotations(ang)
    top = xyz + M @ np.array([0, 0, R_MON])
    bot = xyz + M @ np.array([0, 0, -R_MON])
    l1, l2 = xyz + M @ S1, xyz + M @ S2
    active = np.where(~extra)[0]
    nbr = -np.ones((N, 4), int)
    dist = np.full((N, 4), np.inf)

    def offer(i, site, j, d):
        if d < dist[i, site]:
            nbr[i, site], dist[i, site] = j, d

    for i in range(0, N, 2):  # intra-dimer spring (alpha below beta)
        if not extra[i]:
            offer(i, TOP, i + 1, 0.0)
            offer(i + 1, BOTTOM, i, 0.0)
    P = xyz[active]
    for a, i in enumerate(active):
        d2 = np.sum((P - xyz[i]) ** 2, 1)
        for j in active[(d2 < PAIR_SEARCH ** 2)]:
            if j == i or j // 2 == i // 2:
                continue
            if alpha[i] != alpha[j]:
                d = np.linalg.norm(top[i] - bot[j])
                if d < CUT_LONG:
                    offer(i, TOP, j, d)
                d = np.linalg.norm(bot[i] - top[j])
                if d < CUT_LONG:
                    offer(i, BOTTOM, j, d)
            d = np.linalg.norm(l1[i] - l2[j])
            if d < CUT_LAT:
                offer(i, LAT1, j, d)
            d = np.linalg.norm(l2[i] - l1[j])
            if d < CUT_LAT:
                offer(i, LAT2, j, d)
    for i in range(N):  # mutual bonds only
        for st_ in range(4):
            j = nbr[i, st_]
            if j >= 0 and nbr[j, OPP[st_]] != i:
                nbr[i, st_] = -1

    # seeds: lowest-residue alpha of each non-reservoir chain of the template
    seeds = []
    for ch in sorted(set(chain) - {"X"}):
        idx = np.where((chain == ch) & alpha)[0]
        seeds.append(idx[np.argmin(res[idx])])
    onpf = np.zeros(N, bool)
    pf_len = []
    for sd in seeds:
        cur, n = sd, 0
        while cur >= 0 and not onpf[cur] and not extra[cur]:
            onpf[cur] = True
            n += 1
            cur = nbr[cur, TOP]
        pf_len.append(n)

    # component connected to the seeds
    comp = np.zeros(N, bool)
    stack = [sd for sd in seeds if not extra[sd]]
    for sd in stack:
        comp[sd] = True
    while stack:
        i = stack.pop()
        for j in nbr[i]:
            if j >= 0 and not comp[j]:
                comp[j] = True
                stack.append(j)

    cls = {}
    for i in np.where(comp & ~onpf)[0]:
        b = nbr[i]
        if (b[LAT1] >= 0 and onpf[b[LAT1]]) or (b[LAT2] >= 0 and onpf[b[LAT2]]):
            cls[i] = "lateral"
        elif (b[TOP] >= 0 and b[TOP] != i ^ 1) or (b[BOTTOM] >= 0 and b[BOTTOM] != i ^ 1):
            cls[i] = "stacked"
        else:
            cls[i] = "other"
    radius = np.hypot(xyz[:, 0], xyz[:, 1])
    return dict(onpf=onpf, comp=comp, cls=cls, pf_len=pf_len, nbr=nbr, radius=radius)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("frame", nargs="?", type=int, default=-1)
    ap.add_argument("--replicas", default="0,1,2,3,4,5,6,7,8,9")
    a = ap.parse_args()
    chain, res, alpha = read_template(template_pdb(a.run))
    for t in map(int, a.replicas.split(",")):
        X = read_dcd(f"{a.run}/dcd/traj_{t}.dcd")
        A = read_dcd(f"{a.run}/dcd/traj_{t}.dcd_ang")
        f = a.frame if a.frame >= 0 else min(len(X), len(A)) + a.frame
        states = [l.split() for l in open(f"{a.run}/dcd/state_{t}.txt")]
        extra = np.array([ch == "2" for ch in states[f][1]])
        xyz, ang = X[f].astype(float), A[f].astype(float)
        r = classify(xyz, ang, extra, chain, res, alpha)
        counts = {k: 0 for k in ("lateral", "stacked", "other")}
        for v in r["cls"].values():
            counts[v] += 1
        off = np.array(list(r["cls"].keys()), int)
        rad = r["radius"]
        print(f"rep {t} frame {f} (step {states[f][0]}): connected {r['comp'].sum()}, "
              f"on PFs {r['onpf'].sum()} (PF lengths {r['pf_len']}), off-PF {len(off)}: {counts}")
        if len(off):
            ro = rad[off]
            print(f"    off-PF by radius: inside (<5 nm) {np.sum(ro < 5)}, in the wall (5-11 nm) "
                  f"{np.sum((ro >= 5) & (ro < 11))}, outside (>=11 nm) {np.sum(ro >= 11)}; "
                  f"z {np.percentile(xyz[off, 2], 10):.0f}-{np.percentile(xyz[off, 2], 90):.0f} nm,"
                  f" PF tips up to z {xyz[r['onpf'], 2].max():.0f}")

if __name__ == "__main__":
    main()
