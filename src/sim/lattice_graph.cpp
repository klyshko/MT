#include "sim/lattice_graph.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>

#include "util/error.h"

namespace {

enum Site { kBottom = 0, kTop = 1, kLat1 = 2, kLat2 = 3 };

// The site of the partner that binds to `site`.
int oppositeSite(int site) {
    switch (site) {
        case kBottom: return kTop;
        case kTop: return kBottom;
        case kLat1: return kLat2;
        default: return kLat1;
    }
}

// Distance below which a Morse bond with well depth D and width A has U < -f * D.
float contactDistance(float f, float A) {
    return -std::log(1.0f - std::sqrt(1.0f - f)) / A;
}

// Union-find over particle indices.
struct DisjointSets {
    std::vector<int> parent;
    explicit DisjointSets(int n) : parent(n) { std::iota(parent.begin(), parent.end(), 0); }
    int find(int i) {
        while (parent[i] != i) i = parent[i] = parent[parent[i]];
        return i;
    }
    void unite(int a, int b) { parent[find(a)] = find(b); }
};

FILE* openOrDie(const std::string& path, const char* mode) {
    FILE* f = fopen(path.c_str(), mode);
    if (!f) DIE("Cannot open %s", path.c_str());
    return f;
}

}  // namespace

LatticeGraph::LatticeGraph(const Parameters& par, const Topology& top) : par_(par), top_(top) {
    for (int t = 0; t < par.Ntr; t++)
        if (!par.latticeFile[t].empty() || !par.graphFile[t].empty()) enabled_ = true;
    if (par.onTubeGraph) enabled_ = true;
    if (!enabled_) return;

    const float f = par.contactEnergyFraction;
    if (!(f > 0.0f && f < 1.0f)) DIE("contact_energy_fraction must be in (0, 1), got %g", f);
    cutLong_ = contactDistance(f, par.A_long);
    cutLat_ = contactDistance(f, par.A_lat);
    seeds_ = top.pfSeeds;
    nbr_.assign(static_cast<size_t>(par.Ntot) * kSites, -1);
    nbrDist_.assign(nbr_.size(), 0.0f);
    inLattice_.assign(static_cast<size_t>(par.Ntot) * par.Ntr, 1);
    printf("Lattice graph: %zu protofilaments; bound if U < -%.2f D (longitudinal < %.3f nm, "
           "lateral < %.3f nm)\n",
           seeds_.size(), f, cutLong_, cutLat_);

    summary_.assign(par.Ntr, nullptr);
    graph_.assign(par.Ntr, nullptr);
    for (int t = 0; t < par.Ntr; t++) {
        if (!par.latticeFile[t].empty()) {
            FILE* s = summary_[t] = openOrDie(par.latticeFile[t], "w");
            fprintf(s,
                    "# MADDY lattice graph, trajectory %d. Lengths along protofilaments; "
                    "1 monomer = %.1f nm.\n"
                    "# bound site: U < -%.2f D (longitudinal d < %.3f nm, lateral d < %.3f nm)\n"
                    "# step time_us pf_mean_nm pf_max_nm attached_mean_nm wall_mean_nm closed_nm "
                    "lattice_monomers fragments largest_fragment long_bonds lat_bonds | "
                    "pf_length[%zu] | attached_length[%zu] | wall_length[%zu]  (monomers)\n",
                    t, 2.0f * MD_R_MON, f, cutLong_, cutLat_, seeds_.size(), seeds_.size(),
                    seeds_.size());
            fflush(s);
        }
        if (!par.graphFile[t].empty()) {
            FILE* g = graph_[t] = openOrDie(par.graphFile[t], "wb");
            const char magic[8] = {'M', 'D', 'G', 'R', 'A', 'P', 'H', '1'};
            const int32_t header[2] = {par.Ntot, kSites};
            fwrite(magic, 1, sizeof(magic), g);
            fwrite(header, sizeof(int32_t), 2, g);
            fflush(g);
        }
    }
}

LatticeGraph::~LatticeGraph() {
    for (FILE* f : summary_)
        if (f) fclose(f);
    for (FILE* f : graph_)
        if (f) fclose(f);
}

// Fills nbr_ for trajectory `traj`: for every site the closest bound partner, kept only if the
// partner's opposite site points back.
void LatticeGraph::buildGraph(const SharedView& view, int traj) {
    const int N = par_.Ntot, base = traj * N;
    std::fill(nbr_.begin(), nbr_.end(), -1);
    auto offer = [&](int i, int site, int j, float d) {
        const size_t k = static_cast<size_t>(i) * kSites + site;
        if (nbr_[k] < 0 || d < nbrDist_[k]) {
            nbr_[k] = j;
            nbrDist_[k] = d;
        }
    };

    for (int i = 0; i < N; i++) {
        const int p = base + i;
        if (view.extra[p]) continue;
        const Coord ri = view.r[p];

        // Intra-dimer spring: always bound.
        for (int k = 0; k < top_.harmonicCount[i]; k++) {
            float R;
            const int j = md_decode_axial(top_.harmonic[top_.maxHarmonic * i + k], R);
            offer(i, R > 0.0f ? kTop : kBottom, j, 0.0f);
        }
        // Longitudinal bonds between dimers (same site geometry as the force).
        for (int k = 0; k < view.longCount[p]; k++) {
            float R;
            const int j = md_decode_axial(view.longList[top_.maxLongitudinal * p + k], R);
            if (view.extra[base + j]) continue;
            const float d = md_site_distance(ri, md_axial_site(R), view.r[base + j],
                                             md_axial_site(-R));
            if (d < cutLong_) offer(i, R > 0.0f ? kTop : kBottom, j, d);
        }
        // Lateral bonds; md_decode_lateral returns site 1 of i for entries <= 0.
        for (int k = 0; k < view.latCount[p]; k++) {
            const int entry = view.latList[top_.maxLateral * p + k];
            V3 a, b;
            const int j = md_decode_lateral(entry, a, b);
            if (view.extra[base + j]) continue;
            const float d = md_site_distance(ri, a, view.r[base + j], b);
            if (d < cutLat_) offer(i, entry <= 0 ? kLat1 : kLat2, j, d);
        }
    }

    // Keep mutual bonds only (each site holds at most one partner).
    for (int i = 0; i < N; i++)
        for (int s = 0; s < kSites; s++) {
            const int j = nbr_[static_cast<size_t>(i) * kSites + s];
            if (j >= 0 && nbr_[static_cast<size_t>(j) * kSites + oppositeSite(s)] != i)
                nbr_[static_cast<size_t>(i) * kSites + s] = -1;
        }
}

LatticeMetrics LatticeGraph::measure(const SharedView& view, int traj) {
    const int N = par_.Ntot, base = traj * N;
    auto at = [&](int i, int s) { return nbr_[static_cast<size_t>(i) * kSites + s]; };
    LatticeMetrics m;

    // Protofilaments: follow top-site bonds from each seed.
    std::vector<int> pfOf(N, -1);  // protofilament of a monomer, -1 if on none
    std::vector<std::vector<int>> chains(seeds_.size());
    for (size_t k = 0; k < seeds_.size(); k++) {
        for (int cur = seeds_[k]; cur >= 0 && pfOf[cur] < 0 && !view.extra[base + cur];
             cur = at(cur, kTop)) {
            pfOf[cur] = static_cast<int>(k);
            chains[k].push_back(cur);
        }
        m.pfLength.push_back(static_cast<int>(chains[k].size()));
    }

    // Wall: every lateral site that is occupied in the ideal lattice is bound to a protofilament
    // monomer, consecutively from the seed. (Sites at lattice edges, like the seam stagger, have
    // no partner even in a perfect tube and are not required.)
    auto closedSite = [&](int i, int s) {
        const int j = at(i, s);
        return (j >= 0 && pfOf[j] >= 0) || !top_.latExpected[2 * i + (s - kLat1)];
    };
    m.closed = seeds_.empty() ? 0 : N;
    for (const std::vector<int>& chain : chains) {
        int wall = 0;
        for (int i : chain) {
            if (!closedSite(i, kLat1) || !closedSite(i, kLat2)) break;
            wall++;
        }
        m.wallLength.push_back(wall);
        m.closed = std::min(m.closed, wall);

        int attached = 0;
        for (size_t idx = 0; idx < chain.size(); idx++) {
            const int a = at(chain[idx], kLat1), b = at(chain[idx], kLat2);
            if ((a >= 0 && pfOf[a] >= 0) || (b >= 0 && pfOf[b] >= 0))
                attached = static_cast<int>(idx) + 1;
        }
        m.attachedLength.push_back(attached);
    }

    // Connected components of active monomers.
    DisjointSets sets(N);
    for (int i = 0; i < N; i++) {
        if (view.extra[base + i]) continue;
        for (int s = 0; s < kSites; s++) {
            const int j = at(i, s);
            if (j < 0 || j < i) continue;  // each bond once
            sets.unite(i, j);
            if (s >= kLat1) m.lateralBonds++;
            // Axial bonds to another dimer (not the intra-dimer partner).
            else if (std::abs(top_.harmonic[top_.maxHarmonic * i]) != j)
                m.longitudinalBonds++;
        }
    }
    std::vector<int> size(N, 0);
    for (int i = 0; i < N; i++)
        if (!view.extra[base + i]) size[sets.find(i)]++;
    std::vector<char> isLattice(N, 0);
    for (int s : seeds_)
        if (!view.extra[base + s]) isLattice[sets.find(s)] = 1;
    for (int i = 0; i < N; i++) inLattice_[base + i] = isLattice[sets.find(i)];
    for (int root = 0; root < N; root++) {
        if (size[root] == 0) continue;
        if (isLattice[root]) {
            m.latticeMonomers += size[root];
        } else {
            m.fragments++;
            m.largestFragment = std::max(m.largestFragment, size[root]);
        }
    }
    return m;
}

void LatticeGraph::writeSummary(int traj, long long step, const LatticeMetrics& m) {
    FILE* f = summary_[traj];
    if (!f) return;
    const float mon = 2.0f * MD_R_MON;
    const size_t n = m.pfLength.size();
    double pfMean = 0, attMean = 0, wallMean = 0;
    int pfMax = 0;
    for (size_t k = 0; k < n; k++) {
        pfMean += m.pfLength[k];
        attMean += m.attachedLength[k];
        wallMean += m.wallLength[k];
        pfMax = std::max(pfMax, m.pfLength[k]);
    }
    if (n > 0) {
        pfMean /= n;
        attMean /= n;
        wallMean /= n;
    }
    fprintf(f, "%lld %.4f %.2f %.2f %.2f %.2f %.2f %d %d %d %d %d |", step,
            step * par_.dt * 1e-6, mon * pfMean, mon * pfMax, mon * attMean, mon * wallMean,
            mon * m.closed, m.latticeMonomers, m.fragments, m.largestFragment, m.longitudinalBonds,
            m.lateralBonds);
    for (int v : m.pfLength) fprintf(f, " %d", v);
    fprintf(f, " |");
    for (int v : m.attachedLength) fprintf(f, " %d", v);
    fprintf(f, " |");
    for (int v : m.wallLength) fprintf(f, " %d", v);
    fprintf(f, "\n");
    fflush(f);
}

void LatticeGraph::writeGraph(int traj, long long step) {
    FILE* g = graph_[traj];
    if (!g) return;
    const int64_t s = step;
    fwrite(&s, sizeof(s), 1, g);
    std::vector<int32_t> out(nbr_.begin(), nbr_.end());
    fwrite(out.data(), sizeof(int32_t), out.size(), g);
    fflush(g);
}

void LatticeGraph::markOnTube(const SharedView& view) const {
    if (!enabled_) return;
    const size_t NT = static_cast<size_t>(par_.Ntot) * par_.Ntr;
    for (size_t p = 0; p < NT; p++) view.onTubule[p] = (!view.extra[p] && inLattice_[p]) ? 1 : 0;
}

std::vector<LatticeMetrics> LatticeGraph::analyse(const SharedView& view, long long step) {
    std::vector<LatticeMetrics> all;
    if (!enabled_) return all;
    printf("Lattice (closed / attached / PF length, nm):");
    for (int t = 0; t < par_.Ntr; t++) {
        buildGraph(view, t);
        const LatticeMetrics m = measure(view, t);
        writeSummary(t, step, m);
        writeGraph(t, step);
        double pfMean = 0, attMean = 0;
        for (int v : m.pfLength) pfMean += v;
        for (int v : m.attachedLength) attMean += v;
        if (!m.pfLength.empty()) {
            pfMean /= m.pfLength.size();
            attMean /= m.pfLength.size();
        }
        printf(" %.0f/%.0f/%.0f", 2.0f * MD_R_MON * m.closed, 2.0f * MD_R_MON * attMean,
               2.0f * MD_R_MON * pfMean);
        all.push_back(m);
    }
    printf("\n");
    return all;
}
