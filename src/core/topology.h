// topology.h - particles, bond lists and per-particle state of all trajectories.
//
// Layout conventions (same as the original code):
//   * per-particle arrays that differ between trajectories have Ntot * Ntr entries, indexed
//     p = i + traj * Ntot;
//   * arrays shared by all trajectories (harmonic, fixed, monType) have Ntot entries;
//   * neighbour lists are dense: list[maxN * p + k], k < count[p];
//   * signed entries encode which interaction site is used (see md_decode_axial /
//     md_decode_lateral in physics/maddy_physics.h).
#pragma once

#include <cstdint>
#include <vector>

#include "io/pdbio.h"
#include "physics/maddy_physics.h"

struct Parameters;

struct Topology {
    int Ntot = 0, Ntr = 0;
    int maxHarmonic = 0, maxLongitudinal = 0, maxLateral = 0;
    int maxLJ = 256;

    std::vector<int> harmonicCount, harmonic;    // intra-dimer partner (static, Ntot)
    std::vector<int> longCount, longList;        // longitudinal bonds (Ntot * Ntr)
    std::vector<int> latCount, latList;          // lateral bonds (Ntot * Ntr)
    std::vector<int> ljCount, ljList;            // excluded-volume neighbours (Ntot * Ntr)
    std::vector<md_u8> fixed;                    // frozen particles (Ntot)
    std::vector<md_u8> extra;                    // inactive reservoir particles (Ntot * Ntr)
    std::vector<int> monType;                    // 0 = alpha, 1 = beta (Ntot)
    std::vector<int> gtp;                        // 1 = GTP, 0 = GDP (Ntot * Ntr)
    std::vector<int> onTubuleCur, onTubulePrev;  // part of the tube at this / previous stride
    std::vector<int> pfSeeds;  // per input chain (protofilament): its lowest alpha monomer
    // Ntot * 2: lateral site 1 / 2 of each monomer has a partner in the input lattice (1), or is
    // a lattice edge (0), e.g. the seam's 3-monomer stagger at both ends. Reservoir: 1.
    std::vector<md_u8> latExpected;
};

// Builds the topology and the initial coordinates of all trajectories from the two input PDBs
// (positions in xyz, Euler angles fi/psi/theta in the x/y/z columns of ang).
Topology buildTopology(const Parameters& par, const PDB& xyz, const PDB& ang,
                       std::vector<Coord>& r);
