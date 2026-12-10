#include "backend/backend.h"

#include <climits>

#include "util/error.h"
#include "util/ran2.h"

std::unique_ptr<Backend> createBackend(const std::string& name) {
    if (name == "cpu") return createCpuBackend();
    if (name == "metal") return createMetalBackend();
    if (name == "cuda") return createCudaBackend();
    DIE("Unknown backend '%s' (use 'cuda', 'metal' or 'cpu').", name.c_str());
}

std::vector<RngState> makeRngStates(int seed, int count) {
    std::vector<RngState> states(count);
    auto draw = [&seed]() {
        md_uint v;
        do {
            v = static_cast<md_uint>(ran2(&seed) * UINT_MAX);
        } while (v < 128);  // Taus components need seeds >= 128
        return v;
    };
    for (RngState& s : states) {
        s.x = draw();
        s.y = draw();
        s.z = draw();
        s.w = draw();
    }
    return states;
}

#if !defined(MADDY_WITH_METAL)
std::unique_ptr<Backend> createMetalBackend() {
    DIE("This build has no Metal support; use backend=cpu.");
}
#endif

#if !defined(MADDY_WITH_CUDA)
std::unique_ptr<Backend> createCudaBackend() {
    DIE("This build has no CUDA support; configure with -DMADDY_WITH_CUDA=ON.");
}
#endif
