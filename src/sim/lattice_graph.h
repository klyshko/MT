// lattice_graph.h - contact graph of the microtubule lattice and the lengths derived from it.
//
// Every monomer has four binding sites (see physics/maddy_physics.h):
//     0 bottom axial, 1 top axial, 2 lateral site 1, 3 lateral site 2.
// At each output frame a site is "bound" to the partner whose bond energy is below
// -contact_energy_fraction * D (Morse well depth), i.e. whose site-site distance is below
//     d_c = -ln(1 - sqrt(1 - f)) / A          (A = A_long or A_lat, f = contact_energy_fraction);
// the intra-dimer spring always counts as bound. Candidates are the longitudinal and lateral bond
// lists the simulation already maintains, so the analysis costs O(N) per frame. The result is a
// graph with at most one partner per site.
//
// From the graph, per trajectory:
//   * protofilaments: start at the lowest alpha monomer of each input chain (its "seed") and
//     follow top-site bonds; PF length = number of monomers reached;
//   * wall: a PF monomer whose lateral sites are bound to monomers of (any) PF -- both sites,
//     except sites that have no partner in the input lattice (the seam's 3-monomer stagger at
//     the two ends); wall length of a PF = consecutive wall monomers from its seed;
//   * closed tube: the smallest wall length = number of complete lateral rings from the seed
//     (strict: one broken lateral bond anywhere below ends it);
//   * attached length of a PF: up to its highest monomer that still has at least one lateral
//     bond to another PF. Robust to transient single-bond breaks; PF length minus attached
//     length is the curled / peeled part at the tip;
//   * lattice / fragments: connected components (over all bound sites) of the active particles;
//     the lattice is the component(s) holding the seeds, everything else is a fragment
//     (oligomers that peeled off, free tubulin).
// Lengths are reported in monomers and in nm (one monomer = 2 * MD_R_MON = 4 nm along a PF).
#pragma once

#include <cstdio>
#include <string>
#include <vector>

#include "backend/backend.h"
#include "core/parameters.h"
#include "core/topology.h"

struct LatticeMetrics {
    std::vector<int> pfLength;    // monomers per protofilament (one entry per seed)
    std::vector<int> wallLength;  // consecutive laterally closed monomers from the seed
    std::vector<int> attachedLength;  // up to the highest monomer with a lateral bond to a PF
    int closed = 0;               // complete rings = min(wallLength)
    int latticeMonomers = 0;      // monomers connected to a seed
    int fragments = 0;            // other connected components of active monomers
    int largestFragment = 0;      // monomers in the largest fragment
    int lateralBonds = 0, longitudinalBonds = 0;  // bound site pairs (each counted once)
};

class LatticeGraph {
public:
    LatticeGraph(const Parameters& par, const Topology& top);
    ~LatticeGraph();

    bool enabled() const { return enabled_; }

    // Builds the graph of every trajectory from the current state (call after synchronize()),
    // appends one line per trajectory to its lattice file and, if requested, the graph to its
    // graph file. Returns the metrics of all trajectories.
    std::vector<LatticeMetrics> analyse(const SharedView& view, long long step);

    // on_tube = graph: marks monomers connected to a protofilament seed (last analyse()) as on
    // the tube, so hydrolysis and GDP -> GTP exchange follow the contact graph.
    void markOnTube(const SharedView& view) const;

    static constexpr int kSites = 4;

private:
    void buildGraph(const SharedView& view, int traj);
    LatticeMetrics measure(const SharedView& view, int traj);
    void writeSummary(int traj, long long step, const LatticeMetrics& m);
    void writeGraph(int traj, long long step);

    const Parameters& par_;
    const Topology& top_;
    bool enabled_ = false;
    float cutLong_ = 0, cutLat_ = 0;  // bound-site distance thresholds, nm
    std::vector<int> seeds_;          // lowest alpha of each protofilament
    std::vector<int> nbr_;            // Ntot * kSites partners (-1 = free site), current traj
    std::vector<float> nbrDist_;      // distance of the stored partner
    std::vector<char> inLattice_;     // Ntot * Ntr: monomer connected to a seed (last analyse)
    std::vector<FILE*> summary_, graph_;
};
