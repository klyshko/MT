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
        rng_ = rng;
        energies_.assign(r.size(), EnergyTerms{});
        total_ = P_.Ntot * P_.Ntr;

        SharedView v;
        v.r = r_.data();
        v.f = f_.data();
        v.gtp = top_.gtp.data();
        v.extra = top_.extra.data();
        v.onTubule = top_.onTubuleCur.data();
        v.energies = energies_.data();
        return v;
    }

    void buildLJList() override {
        for (int p = 0; p < total_; p++)
            md_build_lj(p, P_, r_.data(), top_.ljCount.data(), top_.ljList.data(),
                        top_.extra.data());
    }

    void buildPairList() override {
        for (int p = 0; p < total_; p++)
            md_build_pairs(p, P_, r_.data(), top_.harmonic.data(), top_.longCount.data(),
                           top_.longList.data(), top_.latCount.data(), top_.latList.data(),
                           top_.extra.data(), top_.monType.data());
    }

    void computeForces() override {
        for (int p = 0; p < total_; p++)
            md_compute_force(p, P_, r_.data(), f_.data(), top_.harmonicCount.data(),
                             top_.harmonic.data(), top_.longCount.data(), top_.longList.data(),
                             top_.latCount.data(), top_.latList.data(), top_.ljCount.data(),
                             top_.ljList.data(), top_.extra.data(), top_.monType.data(),
                             top_.gtp.data(), top_.onTubuleCur.data());
    }

    void integrate() override {
        for (int p = 0; p < total_; p++)
            md_integrate(p, P_, r_.data(), f_.data(), top_.fixed.data(), top_.extra.data(),
                         rng_.data());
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
    DeviceParams P_{};
    Topology top_;
    std::vector<Coord> r_, f_;
    std::vector<RngState> rng_;
    std::vector<EnergyTerms> energies_;
    int total_ = 0;
};

}  // namespace

std::unique_ptr<Backend> createCpuBackend() {
    return std::make_unique<CpuBackend>();
}
