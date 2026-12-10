// cpu_backend.cpp - single-threaded reference implementation of the Backend interface.
// It runs exactly the same kernel bodies as the Metal backend (physics/maddy_physics.h).
#include <vector>

#include "backend/backend.h"

namespace {

class CpuBackend final : public Backend {
public:
    std::string name() const override { return "cpu"; }

    SharedView upload(const DeviceParams& params, const Topology& top, const std::vector<Coord>& r,
                      const std::vector<RngState>& rng) override {
        P_ = params;
        top_ = top;
        r_ = r;
        f_.assign(r.size(), Coord{});
        const size_t nIntegrator = 2 * static_cast<size_t>(params.Ntot) * params.Ntr;
        rng_.assign(rng.begin(), rng.begin() + nIntegrator);
        hydroRng_.assign(rng.begin() + nIntegrator, rng.end());
        ljRef_.assign(r.size(), Float4{});
        ljFlag_.assign(params.Ntr, 1);  // build at the first step
        energies_.assign(r.size(), EnergyTerms{});
        total_ = P_.Ntot * P_.Ntr;

        SharedView v;
        v.r = r_.data();
        v.f = f_.data();
        v.gtp = top_.gtp.data();
        v.extra = top_.extra.data();
        v.onTubule = top_.onTubuleCur.data();
        v.onTubulePrev = top_.onTubulePrev.data();
        v.energies = energies_.data();
        v.longCount = top_.longCount.data();
        v.longList = top_.longList.data();
        v.latCount = top_.latCount.data();
        v.latList = top_.latList.data();
        return v;
    }

    // Same step order as the Metal kernel maddy_run, one phase at a time over all particles.
    void run(const RunArgs& a) override {
        int ljPhase = a.ljPhase, hydroPhase = a.hydroPhase;
        bool stepIsZero = a.stepIsZero != 0;
        for (int k = 0; k < a.nsteps; k++) {
            if (k > 0 || a.prepFirst) {
                const bool lists = ljPhase == 0;
                const bool hydro = P_.hydrolysis && !stepIsZero && hydroPhase == 0;
                for (int p = 0; p < total_; p++) {
                    const int traj = p / P_.Ntot;
                    if (P_.ljOn && (ljFlag_[traj] || (lists && P_.ljRebuildDisp2 < 0.0f)))
                        md_build_lj(p, P_, r_.data(), top_.ljCount.data(), top_.ljList.data(),
                                    top_.extra.data(), trajPos(p), ljRef_.data());
                    if (lists) {
                        if (P_.isAssembly)
                            md_build_pairs(p, P_, r_.data(), top_.harmonic.data(),
                                           top_.longCount.data(), top_.longList.data(),
                                           top_.latCount.data(), top_.latList.data(),
                                           top_.extra.data(), top_.monType.data(),
                                           top_.ljCount.data(), top_.ljList.data());
                    }
                    if (hydro)
                        md_hydrolyse(p, P_, top_.gtp.data(), top_.extra.data(),
                                     top_.onTubuleCur.data(), top_.onTubulePrev.data(),
                                     hydroRng_.data());
                }
                std::fill(ljFlag_.begin(), ljFlag_.end(), 0);
            }
            if (a.prepOnly) break;
            for (int p = 0; p < total_; p++)
                f_[p] = md_force_on(p, P_, r_.data(), top_.harmonicCount.data(),
                                    top_.harmonic.data(), top_.longCount.data(),
                                    top_.longList.data(), top_.latCount.data(),
                                    top_.latList.data(), top_.ljCount.data(), top_.ljList.data(),
                                    top_.extra.data(), top_.monType.data(), top_.gtp.data(),
                                    top_.onTubuleCur.data(), trajPos(p), md_euler_rot{trajPos(p)});
            for (int p = 0; p < total_; p++) {
                md_integrate_with(p, P_, r_.data(), f_[p], top_.fixed.data(), top_.extra.data(),
                                  rng_[p], rng_[p + total_]);
                f_[p] = Coord{};  // forces are cleared after each step, as in the original
                if (md_lj_moved(p, P_, r_.data(), ljRef_.data())) ljFlag_[p / P_.Ntot] = 1;
            }
            if (++ljPhase == P_.ljPairsUpdateFreq) ljPhase = 0;
            if (P_.hydrolysis && ++hydroPhase == P_.hydroStep) hydroPhase = 0;
            stepIsZero = false;
        }
    }

    void computeEnergies() override {
        for (int p = 0; p < total_; p++)
            md_compute_energy(p, P_, r_.data(), energies_.data(), top_.harmonicCount.data(),
                              top_.harmonic.data(), top_.longCount.data(), top_.longList.data(),
                              top_.latCount.data(), top_.latList.data(), top_.ljCount.data(),
                              top_.ljList.data(), top_.extra.data(), top_.monType.data(),
                              top_.gtp.data(), top_.onTubuleCur.data());
    }

    void synchronize() override {}

private:
    // Positions of p's trajectory (what the GPU kernel mirrors in threadgroup memory).
    const Coord* trajPos(int p) const { return r_.data() + (p / P_.Ntot) * P_.Ntot; }

    DeviceParams P_{};
    Topology top_;
    std::vector<Coord> r_, f_;
    std::vector<RngState> rng_, hydroRng_;
    std::vector<Float4> ljRef_;  // positions at the last LJ list build
    std::vector<int> ljFlag_;    // per trajectory: LJ list must be rebuilt
    std::vector<EnergyTerms> energies_;
    int total_ = 0;
};

}  // namespace

std::unique_ptr<Backend> createCpuBackend() {
    return std::make_unique<CpuBackend>();
}
