// backend.h - compute backend interface (CPU reference, native CUDA, or Metal GPU).
//
// A backend owns all per-particle buffers. On Apple silicon (and trivially on CPU) they live in
// memory shared by host and device, so the host reads and edits them in place through the
// SharedView pointers. CUDA keeps separate device buffers and pinned host mirrors;
// synchronize() downloads observables and the next run() uploads host edits. The only rule:
//
//     call synchronize() before the host touches any SharedView pointer.
//
// Kernel calls are asynchronous on the GPU; synchronize() submits and waits for queued work.
// Time stepping is batched: run() advances many steps (neighbour lists, hydrolysis, forces,
// integration) without returning to the host, so the host only intervenes for output.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "core/topology.h"
#include "physics/maddy_physics.h"

// Host-visible pointers into backend memory (valid after upload()).
struct SharedView {
    Coord* r = nullptr;               // Ntot * Ntr coordinates
    Coord* f = nullptr;               // Ntot * Ntr forces (zeroed by integrate())
    int* gtp = nullptr;               // nucleotide state, Ntot * Ntr
    md_u8* extra = nullptr;           // reservoir flags, Ntot * Ntr
    int* onTubule = nullptr;          // tube membership used by the barrier term, Ntot * Ntr
    int* onTubulePrev = nullptr;      // tube membership at the previous stride, Ntot * Ntr
    EnergyTerms* energies = nullptr;  // filled by computeEnergies(), Ntot * Ntr
    // Bond lists (layout as Topology::longList / latList), rebuilt every LJPairsUpdateFreq steps.
    const int* longCount = nullptr;
    const int* longList = nullptr;
    const int* latCount = nullptr;
    const int* latList = nullptr;
};

class Backend {
public:
    virtual ~Backend() = default;
    virtual std::string name() const = 0;

    // Allocates device buffers and copies parameters, topology, coordinates and RNG state.
    // rng holds 2 * Ntot * Ntr integrator streams followed by Ntot * Ntr hydrolysis streams.
    virtual SharedView upload(const DeviceParams& params, const Topology& top,
                              const std::vector<Coord>& r, const std::vector<RngState>& rng) = 0;

    // Advances a batch of time steps (see RunArgs in physics/maddy_physics.h). Asynchronous.
    virtual void run(const RunArgs& args) = 0;
    virtual void computeEnergies() = 0;

    // Time the device spent executing completed work (0 if unknown, e.g. CPU backend).
    virtual double gpuBusySeconds() const { return 0.0; }

    // Waits until all queued work has finished; afterwards SharedView data is current.
    virtual void synchronize() = 0;
};

std::unique_ptr<Backend> createCpuBackend();
std::unique_ptr<Backend> createMetalBackend();  // dies if Metal is unavailable
std::unique_ptr<Backend> createCudaBackend();   // dies if CUDA is unavailable

// Creates the backend named "cpu", "cuda", or "metal".
std::unique_ptr<Backend> createBackend(const std::string& name);

// Seeds 2 * Ntot * Ntr independent Hybrid Taus streams from one integer seed (as the original).
std::vector<RngState> makeRngStates(int seed, int count);
