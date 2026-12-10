#include "core/topology.h"

#include <cstdio>
#include <cstdlib>

#include "core/parameters.h"

namespace {

// Intra-dimer bonds: atoms with the same residue and chain, adjacent in the file.
// Entry j if this atom has the larger id (it is the upper monomer), -j otherwise.
void buildHarmonic(const PDB& pdb, Topology& top) {
    const int N = top.Ntot;
    top.harmonicCount.assign(N, 0);
    auto bonded = [&](int i, int j) {
        return pdb.atoms[i].resid == pdb.atoms[j].resid &&
               pdb.atoms[i].chain == pdb.atoms[j].chain && i != j && std::abs(i - j) < 2;
    };
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++)
            if (bonded(i, j)) top.harmonicCount[i]++;
    top.maxHarmonic = 0;
    for (int i = 0; i < N; i++)
        if (top.harmonicCount[i] > top.maxHarmonic) top.maxHarmonic = top.harmonicCount[i];

    top.harmonic.assign(static_cast<size_t>(top.maxHarmonic) * N, -1);
    top.harmonicCount.assign(N, 0);
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            if (!bonded(i, j)) continue;
            const int entry = (pdb.atoms[i].id > pdb.atoms[j].id) ? j : -j;
            top.harmonic[top.maxHarmonic * i + top.harmonicCount[i]++] = entry;
        }
    }
}

// Disassembly mode: bonds are fixed by the input structure.
void buildStaticBonds(const PDB& pdb, const std::vector<Coord>& r, Topology& top) {
    const int N = top.Ntot, T = top.Ntr;

    // Longitudinal: neighbouring residues of the same chain with neighbouring atom ids.
    // FIXED: the original sized this list counting only the lower neighbour but then stored both,
    // writing past each particle's slots. Here sizing and filling use the same condition.
    auto longBonded = [&](int i, int j) {
        return std::abs(pdb.atoms[i].resid - pdb.atoms[j].resid) == 1 &&
               pdb.atoms[i].chain == pdb.atoms[j].chain &&
               std::abs(pdb.atoms[i].id - pdb.atoms[j].id) == 1;
    };
    top.longCount.assign(static_cast<size_t>(N) * T, 0);
    top.maxLongitudinal = 0;
    for (int traj = 0; traj < T; traj++)
        for (int i = 0; i < N; i++) {
            if (top.extra[i + traj * N]) continue;
            int n = 0;
            for (int j = 0; j < N; j++)
                if (longBonded(i, j)) n++;
            if (n > top.maxLongitudinal) top.maxLongitudinal = n;
        }
    top.longList.assign(static_cast<size_t>(top.maxLongitudinal) * N * T, 0);
    for (int traj = 0; traj < T; traj++)
        for (int i = 0; i < N; i++) {
            const int p = i + traj * N;
            if (top.extra[p]) continue;
            for (int j = 0; j < N; j++) {
                if (longBonded(i, j)) {
                    const int entry = (pdb.atoms[i].id > pdb.atoms[j].id) ? j : -j;
                    top.longList[top.maxLongitudinal * p + top.longCount[p]++] = entry;
                }
            }
        }

    // Lateral: site-site distance below r_mon in the input geometry (trajectory 0 coordinates).
    const V3 s1 = md_lateral_site1(), s2 = md_lateral_site2();
    auto lateralDistance = [&](int i, int j, int ind) {
        // ind == 0: swapped sites (stored as -j), ind == 1: direct sites (stored as +j).
        return ind == 0 ? md_site_distance(r[i], s1, r[j], s2)
                        : md_site_distance(r[i], s2, r[j], s1);
    };
    top.latCount.assign(static_cast<size_t>(N) * T, 0);
    top.maxLateral = 0;
    for (int traj = 0; traj < T; traj++)
        for (int i = 0; i < N; i++) {
            if (top.extra[i + traj * N]) continue;
            int n = 0;
            for (int j = 0; j < N; j++)
                for (int ind = 0; ind < 2; ind++)
                    if (lateralDistance(i, j, ind) < MD_R_MON) n++;
            if (n > top.maxLateral) top.maxLateral = n;
        }
    top.latList.assign(static_cast<size_t>(top.maxLateral) * N * T, 0);
    for (int traj = 0; traj < T; traj++)
        for (int i = 0; i < N; i++) {
            const int p = i + traj * N;
            if (top.extra[p]) continue;
            for (int j = 0; j < N; j++)
                for (int ind = 0; ind < 2; ind++)
                    if (lateralDistance(i, j, ind) < MD_R_MON) {
                        // ORIGINAL BEHAVIOUR: j == 0 is stored as 0 (read back as "swapped").
                        top.latList[top.maxLateral * p + top.latCount[p]++] = (ind == 1) ? j : -j;
                    }
        }
}

}  // namespace

Topology buildTopology(const Parameters& par, const PDB& xyz, const PDB& ang,
                       std::vector<Coord>& r) {
    printf("Building topology....\n");
    Topology top;
    const int N = xyz.atomCount, T = par.Ntr;
    top.Ntot = N;
    top.Ntr = T;
    const size_t NT = static_cast<size_t>(N) * T;

    top.monType.assign(N, 0);
    for (int i = 0; i < N; i++) {
        if (xyz.atoms[i].name[1] == 'A') top.monType[i] = 0;
        if (xyz.atoms[i].name[1] == 'B') top.monType[i] = 1;
    }
    top.gtp.assign(NT, 1);  // everything starts GTP-bound
    top.onTubuleCur.assign(NT, 0);
    top.onTubulePrev.assign(NT, 0);

    top.fixed.assign(N, 0);
    for (int i = 0; i < N; i++) top.fixed[i] = xyz.atoms[i].resid <= par.fix;

    top.extra.assign(NT, 0);  // chain X = reservoir of free tubulin
    for (int traj = 0; traj < T; traj++)
        for (int i = 0; i < N; i++) top.extra[i + traj * N] = (xyz.atoms[i].chain == 'X');

    r.assign(NT, Coord{});
    for (int traj = 0; traj < T; traj++)
        for (int i = 0; i < N; i++) {
            Coord& c = r[i + traj * N];
            c.x = xyz.atoms[i].x;
            c.y = xyz.atoms[i].y;
            c.z = xyz.atoms[i].z;
            c.fi = ang.atoms[i].x;
            c.psi = ang.atoms[i].y;
            c.theta = ang.atoms[i].z;
            c.w = 0.0f;
        }

    buildHarmonic(xyz, top);

    // Protofilament seeds: the alpha monomer with the lowest residue number of each chain
    // (chain X is the reservoir), in order of chain id.
    for (char chain = 33; chain < 127; chain++) {
        if (chain == 'X') continue;
        int seed = -1;
        for (int i = 0; i < N; i++)
            if (xyz.atoms[i].chain == chain && top.monType[i] == 0 &&
                (seed < 0 || xyz.atoms[i].resid < xyz.atoms[seed].resid))
                seed = i;
        if (seed >= 0) top.pfSeeds.push_back(seed);
    }

    // Lateral sites occupied in the input lattice (same criterion as the static bond lists).
    {
        const V3 s1 = md_lateral_site1(), s2 = md_lateral_site2();
        top.latExpected.assign(2 * static_cast<size_t>(N), 1);
        for (int i = 0; i < N; i++) {
            if (top.extra[i]) continue;
            bool has1 = false, has2 = false;
            for (int j = 0; j < N && !(has1 && has2); j++) {
                if (j == i || top.extra[j]) continue;
                has1 = has1 || md_site_distance(r[i], s1, r[j], s2) < MD_R_MON;
                has2 = has2 || md_site_distance(r[i], s2, r[j], s1) < MD_R_MON;
            }
            top.latExpected[2 * i] = has1;
            top.latExpected[2 * i + 1] = has2;
        }
    }

    if (par.isAssembly) {
        // Bond lists are rebuilt on the fly by the pair search.
        top.maxLateral = 16;
        top.maxLongitudinal = 8;
        top.longCount.assign(NT, 0);
        top.latCount.assign(NT, 0);
        top.longList.assign(top.maxLongitudinal * NT, 0);
        top.latList.assign(top.maxLateral * NT, 0);
    } else {
        buildStaticBonds(xyz, r, top);
    }

    top.ljCount.assign(NT, 0);
    top.ljList.assign(top.maxLJ * NT, 0);

    int nExtra = 0;
    for (int i = 0; i < N; i++) nExtra += top.extra[i];
    if (nExtra == 0 && par.constConc) {
        fprintf(stderr,
                "Error! Constant concentration requires reservoir particles (chain X) in the "
                "input structure.\n");
        exit(-1);
    }
    printf("Topology: %d particles x %d trajectories, %d reservoir particles.\n", N, T, nExtra);
    return top;
}
