// Native CUDA implementation. Device state stays resident between output frames;
// only host-visible observables and host-edited coordinates/flags cross PCIe.
#include <cuda_runtime.h>
#include <math_constants.h>

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "backend/backend.h"
#include "util/error.h"

#define CUDA_CHECK(expr)                                                        \
    do {                                                                        \
        const cudaError_t e = (expr);                                           \
        if (e != cudaSuccess) DIE("CUDA %s: %s", #expr, cudaGetErrorString(e)); \
    } while (0)

namespace {
__constant__ DeviceParams cP;
struct DeviceData {
    Coord *r, *f;
    int *harmonicCount, *harmonic, *longCount, *longList, *latCount, *latList, *ljCount, *ljList;
    md_u8 *fixed, *extra;
    int *monType, *gtp, *onTubule, *onTubulePrev;
    RngState *rng, *hydroRng;
    Float4 *ljRef, *pos, *quat;
    int* ljFlag;
    EnergyTerms* energies;
};
#include "run_steps.cuh"

template <int CACHE, int OWN>
__global__ void runKernel(DeviceData b, RunArgs args) {
    extern __shared__ Float4 cache[];
    run_steps<CACHE, OWN>(cP, args, b.r, b.f, b.harmonicCount, b.harmonic, b.longCount, b.longList,
                          b.latCount, b.latList, b.ljCount, b.ljList, b.fixed, b.extra, b.monType,
                          b.gtp, b.onTubule, b.onTubulePrev, b.rng, b.hydroRng, b.ljRef, b.ljFlag,
                          cache, threadIdx.x, blockIdx.x, blockDim.x);
}
// A separate launch-bounded variant tests whether 1024 single-particle owners outperform
// 512 two-particle owners. The compiler is limited to 64 registers/thread on 64K-register SMs.
template <int CACHE>
__global__ __launch_bounds__(1024, 1) void wideKernel(DeviceData b, RunArgs args) {
    extern __shared__ Float4 cache[];
    run_steps<CACHE, 1>(cP, args, b.r, b.f, b.harmonicCount, b.harmonic, b.longCount, b.longList,
                        b.latCount, b.latList, b.ljCount, b.ljList, b.fixed, b.extra, b.monType,
                        b.gtp, b.onTubule, b.onTubulePrev, b.rng, b.hydroRng, b.ljRef, b.ljFlag,
                        cache, threadIdx.x, blockIdx.x, blockDim.x);
}
// The paper trajectory fits one block. Fix its shape and common force switches at
// compile time so indexing and inactive interactions disappear from the inner loop.
__global__ __launch_bounds__(1024, 1) void paperKernel(DeviceData b, RunArgs args) {
    extern __shared__ Float4 cache[];
    DeviceParams params = cP;
    params.Ntot = 1014;
    params.maxHarmonic = 1;
    params.maxLongitudinal = 8;
    params.maxLateral = 16;
    params.wallOn = params.barrier = params.noFreeBonds = params.ljRegularization = 0;
    params.ljOn = params.isAssembly = 1;
    run_steps<6, 1, true>(params, args, b.r, b.f, b.harmonicCount, b.harmonic, b.longCount,
                          b.longList, b.latCount, b.latList, b.ljCount, b.ljList, b.fixed, b.extra,
                          b.monType, b.gtp, b.onTubule, b.onTubulePrev, b.rng, b.hydroRng, b.ljRef,
                          b.ljFlag, cache, threadIdx.x, blockIdx.x, 1024);
}
__global__ void energyKernel(DeviceData b) {
    const int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p < cP.Ntot * cP.Ntr)
        md_compute_energy(p, cP, b.r, b.energies, b.harmonicCount, b.harmonic, b.longCount,
                          b.longList, b.latCount, b.latList, b.ljCount, b.ljList, b.extra,
                          b.monType, b.gtp, b.onTubule);
}

// Multi-block path: many CTAs per trajectory, with graph replay amortizing host launches.
// Each kernel boundary is a device-wide visibility point. RNG consumption and force order
// are the same as the fused path; no cooperative-launch residency restriction is required.
__global__ void cacheKernel(DeviceData b) {
    const int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p < cP.Ntot * cP.Ntr) {
        const Coord r = b.r[p];
        b.pos[p] = Float4{r.x, r.y, r.z, 0};
        b.quat[p] = md_quat_from_euler(r.fi, r.theta, r.psi);
    }
}
__global__ void prepareKernel(DeviceData b, int lists, int hydro) {
    __shared__ int rebuild;
    const int traj = blockIdx.x, base = traj * cP.Ntot;
    if (threadIdx.x == 0) {
        rebuild = cP.ljOn && (b.ljFlag[traj] != 0 || (lists && cP.ljRebuildDisp2 < 0));
        b.ljFlag[traj] = 0;
    }
    __syncthreads();
    for (int p = base + threadIdx.x; p < base + cP.Ntot; p += blockDim.x) {
        if (rebuild) md_build_lj(p, cP, b.r, b.ljCount, b.ljList, b.extra, b.pos + base, b.ljRef);
        if (lists && cP.isAssembly)
            md_build_pairs(p, cP, b.r, b.harmonic, b.longCount, b.longList, b.latCount, b.latList,
                           b.extra, b.monType, b.ljCount, b.ljList);
        if (hydro) md_hydrolyse(p, cP, b.gtp, b.extra, b.onTubule, b.onTubulePrev, b.hydroRng);
    }
}
__global__ void forceKernel(DeviceData b) {
    const int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= cP.Ntot * cP.Ntr) return;
    const int base = (p / cP.Ntot) * cP.Ntot;
    b.f[p] = md_force_on(p, cP, b.r, b.harmonicCount, b.harmonic, b.longCount, b.longList,
                         b.latCount, b.latList, b.ljCount, b.ljList, b.extra, b.monType, b.gtp,
                         b.onTubule, b.pos + base, md_tg_quat_rot{b.quat + base});
}
__global__ void integrateKernel(DeviceData b) {
    const int p = blockIdx.x * blockDim.x + threadIdx.x, total = cP.Ntot * cP.Ntr;
    if (p >= total) return;
    RngState sx = b.rng[p], sa = b.rng[p + total];
    md_integrate_with(p, cP, b.r, b.f[p], b.fixed, b.extra, sx, sa);
    b.rng[p] = sx;
    b.rng[p + total] = sa;
    const Coord r = b.r[p];
    b.pos[p] = Float4{r.x, r.y, r.z, 0};
    b.quat[p] = md_quat_from_euler(r.fi, r.theta, r.psi);
    if (md_lj_moved(p, cP, b.r, b.ljRef)) atomicExch(b.ljFlag + p / cP.Ntot, 1);
}

template <class T>
struct Buffer {
    T *dev = nullptr, *host = nullptr;
    size_t n = 0;
    ~Buffer() {
        if (dev) cudaFree(dev);
        if (host) cudaFreeHost(host);
    }
    void init(const T* data, size_t count, bool mirror = false) {
        n = count;
        CUDA_CHECK(cudaMalloc(reinterpret_cast<void**>(&dev), std::max<size_t>(1, n) * sizeof(T)));
        if (mirror) {
            CUDA_CHECK(cudaMallocHost(reinterpret_cast<void**>(&host),
                                      std::max<size_t>(1, n) * sizeof(T)));
            if (n) std::memcpy(host, data, n * sizeof(T));
        }
        if (n) CUDA_CHECK(cudaMemcpy(dev, data, n * sizeof(T), cudaMemcpyHostToDevice));
    }
    void init(const std::vector<T>& data, bool mirror = false) {
        init(data.data(), data.size(), mirror);
    }
    void upload(cudaStream_t stream) {
        if (n)
            CUDA_CHECK(cudaMemcpyAsync(dev, host, n * sizeof(T), cudaMemcpyHostToDevice, stream));
    }
    void download(cudaStream_t stream) {
        if (n)
            CUDA_CHECK(cudaMemcpyAsync(host, dev, n * sizeof(T), cudaMemcpyDeviceToHost, stream));
    }
};
int setting(const char* name, int fallback) {
    const char* s = std::getenv(name);
    if (!s) return fallback;
    char* end = nullptr;
    const long x = std::strtol(s, &end, 10);
    if (!*s || *end || x < 0 || x > 1000000) DIE("Invalid %s=%s", name, s);
    return static_cast<int>(x);
}

class CudaBackend final : public Backend {
public:
    CudaBackend() {
        const int index = setting("MADDY_CUDA_DEVICE", 0);
        CUDA_CHECK(cudaSetDevice(index));
        CUDA_CHECK(cudaGetDeviceProperties(&props_, index));
        CUDA_CHECK(cudaStreamCreateWithFlags(&stream_, cudaStreamNonBlocking));
        printf("CUDA device: %s (%d SMs, compute %d.%d)\n", props_.name, props_.multiProcessorCount,
               props_.major, props_.minor);
    }
    ~CudaBackend() override {
        if (stream_) cudaStreamSynchronize(stream_);
        for (auto& g : graphs_) cudaGraphExecDestroy(g.second);
        for (auto& t : timings_) {
            cudaEventDestroy(t.first);
            cudaEventDestroy(t.second);
        }
        if (stream_) cudaStreamDestroy(stream_);
    }
    std::string name() const override { return "cuda"; }
    double gpuBusySeconds() const override { return gpuSeconds_; }
    SharedView upload(const DeviceParams& P, const Topology& top, const std::vector<Coord>& r,
                      const std::vector<RngState>& rng) override {
        if (P.Ntot < 1 || P.Ntr < 1) DIE("CUDA requires nonempty trajectories");
        P_ = P;
        if (setting("MADDY_CUDA_ZERO_BARRIER", 1) && P_.aBarrLong == 0 && P_.aBarrLat == 0)
            P_.barrier = 0;
        CUDA_CHECK(cudaMemcpyToSymbol(cP, &P_, sizeof(P_)));
        const size_t total = static_cast<size_t>(P.Ntot) * P.Ntr;
        if (rng.size() < 3 * total) DIE("CUDA: insufficient random states");
        r_.init(r, true);
        f_.init(std::vector<Coord>(total), true);
        hc_.init(top.harmonicCount);
        h_.init(top.harmonic);
        lc_.init(top.longCount, true);
        l_.init(top.longList, true);
        ac_.init(top.latCount, true);
        a_.init(top.latList, true);
        jc_.init(top.ljCount);
        j_.init(top.ljList);
        fixed_.init(top.fixed);
        extra_.init(top.extra, true);
        mt_.init(top.monType);
        gtp_.init(top.gtp, true);
        on_.init(top.onTubuleCur, true);
        prev_.init(top.onTubulePrev, true);
        rng_.init(rng.data(), 2 * total);
        hydro_.init(rng.data() + 2 * total, total);
        ref_.init(std::vector<Float4>(total));
        pos_.init(std::vector<Float4>(total));
        quat_.init(std::vector<Float4>(total));
        flag_.init(std::vector<int>(P.Ntr, 1));
        energy_.init(std::vector<EnergyTerms>(total), true);
        b_ = {r_.dev,   f_.dev,   hc_.dev,   h_.dev,    lc_.dev,    l_.dev,
              ac_.dev,  a_.dev,   jc_.dev,   j_.dev,    fixed_.dev, extra_.dev,
              mt_.dev,  gtp_.dev, on_.dev,   prev_.dev, rng_.dev,   hydro_.dev,
              ref_.dev, pos_.dev, quat_.dev, flag_.dev, energy_.dev};
        const char* mode = std::getenv("MADDY_CUDA_MODE");
        graphMode_ = mode && std::string(mode) == "graph";
        graphThreads_ = setting("MADDY_CUDA_GRAPH_THREADS", 128);
        if (graphThreads_ < 32 || graphThreads_ > 1024 || graphThreads_ % 32)
            DIE("MADDY_CUDA_GRAPH_THREADS must be a multiple of 32 in [32,1024]");
        if (mode && std::string(mode) != "graph" && std::string(mode) != "fused")
            DIE("MADDY_CUDA_MODE must be fused or graph");
        if (graphMode_)
            printf("CUDA kernel: multi-block CUDA graph (%d threads)\n", graphThreads_);
        else
            chooseKernel();
        cacheKernel<<<(total + 127) / 128, 128, 0, stream_>>>(b_);
        CUDA_CHECK(cudaGetLastError());
        SharedView v;
        v.r = r_.host;
        v.f = f_.host;
        v.gtp = gtp_.host;
        v.extra = extra_.host;
        v.onTubule = on_.host;
        v.onTubulePrev = prev_.host;
        v.energies = energy_.host;
        v.longCount = lc_.host;
        v.longList = l_.host;
        v.latCount = ac_.host;
        v.latList = a_.host;
        return v;
    }
    void run(const RunArgs& args) override {
        beginWork();
        if (graphMode_)
            runGraph(args);
        else {
            void* values[] = {&b_, const_cast<RunArgs*>(&args)};
            CUDA_CHECK(cudaLaunchKernel(kernel_, dim3(P_.Ntr), dim3(threads_), values, sharedBytes_,
                                        stream_));
        }
        pending_ = true;
    }
    void computeEnergies() override {
        beginWork();
        energyKernel<<<(P_.Ntot * P_.Ntr + 127) / 128, 128, 0, stream_>>>(b_);
        CUDA_CHECK(cudaGetLastError());
        energiesDirty_ = true;
        pending_ = true;
    }
    void synchronize() override {
        if (!pending_) return;
        CUDA_CHECK(cudaEventRecord(timings_.back().second, stream_));
        r_.download(stream_);
        gtp_.download(stream_);
        lc_.download(stream_);
        l_.download(stream_);
        ac_.download(stream_);
        a_.download(stream_);
        if (energiesDirty_) energy_.download(stream_);
        CUDA_CHECK(cudaStreamSynchronize(stream_));
        float ms = 0;
        for (auto& t : timings_) {
            CUDA_CHECK(cudaEventElapsedTime(&ms, t.first, t.second));
            gpuSeconds_ += ms * .001;
            CUDA_CHECK(cudaEventDestroy(t.first));
            CUDA_CHECK(cudaEventDestroy(t.second));
        }
        timings_.clear();
        pending_ = false;
        energiesDirty_ = false;
        hostMayEdit_ = true;
    }

private:
    template <int CACHE, int OWN>
    void candidate(int requestedThreads, int cache) {
        if (cache != CACHE || kernel_) return;
        const int raw = (P_.Ntot + requestedThreads - 1) / requestedThreads;
        const int needed = raw <= 1 ? 1 : raw <= 2 ? 2 : raw <= 4 ? 4 : raw <= 8 ? 8 : 0;
        if ((OWN > 0 && needed != OWN) || (OWN == 0 && needed != 0)) return;
        cudaFuncAttributes attr{};
        const int wideSetting = setting("MADDY_CUDA_WIDE", -1);
        bool wide = OWN == 1 && wideSetting == 1;
        const void* target = wide ? reinterpret_cast<const void*>(wideKernel<CACHE>)
                                  : reinterpret_cast<const void*>(runKernel<CACHE, OWN>);
        const bool paper = CACHE == 6 && OWN == 1 && requestedThreads == 1024 && P_.Ntot == 1014 &&
                           P_.maxHarmonic == 1 && P_.maxLongitudinal == 8 && P_.maxLateral == 16 &&
                           !P_.wallOn && !P_.barrier && !P_.noFreeBonds && !P_.ljRegularization &&
                           P_.ljOn == 1 && P_.isAssembly == 1 && setting("MADDY_CUDA_PAPER", 1);
        if (paper) target = reinterpret_cast<const void*>(paperKernel);
        CUDA_CHECK(cudaFuncGetAttributes(&attr, target));
        // Registers are allocated in warp-sized granules. If native compilation exceeds
        // the block budget, try the launch-bounded kernel before reducing parallelism.
        if (!paper && OWN == 1 && wideSetting < 0 &&
            requestedThreads * ((attr.numRegs + 7) / 8 * 8) > props_.regsPerBlock) {
            wide = true;
            target = reinterpret_cast<const void*>(wideKernel<CACHE>);
            CUDA_CHECK(cudaFuncGetAttributes(&attr, target));
        }
        const size_t words = CACHE == 7   ? 15
                             : CACHE == 6 ? 6
                             : CACHE >= 4 ? 10
                             : CACHE == 3 ? 7
                                          : 4 * CACHE;
        const size_t bytes = static_cast<size_t>(P_.Ntot) * words * sizeof(float);
        if (requestedThreads > attr.maxThreadsPerBlock ||
            requestedThreads * ((attr.numRegs + 7) / 8 * 8) > props_.regsPerBlock ||
            bytes + attr.sharedSizeBytes > static_cast<size_t>(props_.sharedMemPerBlockOptin))
            return;
        if (bytes > static_cast<size_t>(props_.sharedMemPerBlock))
            CUDA_CHECK(
                cudaFuncSetAttribute(target, cudaFuncAttributeMaxDynamicSharedMemorySize, bytes));
        kernel_ = target;
        threads_ = requestedThreads;
        sharedBytes_ = bytes;
        printf(
            "CUDA kernel: cache=%d own=%d threads=%d registers=%d shared=%zu bytes wide=%d "
            "paper=%d\n",
            CACHE, OWN, threads_, attr.numRegs, sharedBytes_, wide, paper);
    }
    void chooseKernel() {
        const int forcedCache = setting("MADDY_CUDA_CACHE", -1);
        if (forcedCache > 7) DIE("MADDY_CUDA_CACHE must be between 0 and 7");
        const int forced = setting("MADDY_CUDA_THREADS", 0);
        if (forced && (forced > 1024 || forced % 32))
            DIE("MADDY_CUDA_THREADS must be a multiple of 32 in [32,1024]");
        const int options[] = {std::min(1024, (P_.Ntot + 31) / 32 * 32), 512, 256, 128};
        for (int cache : {6, 5, 3, 2, 1, 0, 4, 7}) {
            if (forcedCache >= 0 && cache != forcedCache) continue;
            for (int choice : options) {
                const int threads = forced ? forced : choice;
#define TRY(C)                       \
    candidate<C, 1>(threads, cache); \
    candidate<C, 2>(threads, cache); \
    candidate<C, 4>(threads, cache); \
    candidate<C, 8>(threads, cache); \
    candidate<C, 0>(threads, cache)
                TRY(7);
                TRY(6);
                TRY(5);
                TRY(4);
                TRY(3);
                TRY(2);
                TRY(1);
                TRY(0);
#undef TRY
                if (kernel_) return;
                if (forced) break;
            }
        }
        DIE("CUDA: no kernel fits %d particles (check MADDY_CUDA_THREADS/CACHE)", P_.Ntot);
    }
    void graphSteps(const RunArgs& args) {
        int lj = args.ljPhase, hydro = args.hydroPhase;
        const int blocks = (P_.Ntot * P_.Ntr + graphThreads_ - 1) / graphThreads_;
        for (int k = 0; k < args.nsteps; k++) {
            if (k > 0 || args.prepFirst) {
                prepareKernel<<<P_.Ntr, 128, 0, stream_>>>(
                    b_, lj == 0, P_.hydrolysis && !(args.stepIsZero && k == 0) && hydro == 0);
            }
            if (args.prepOnly) break;
            forceKernel<<<blocks, graphThreads_, 0, stream_>>>(b_);
            integrateKernel<<<blocks, graphThreads_, 0, stream_>>>(b_);
            if (++lj == P_.ljPairsUpdateFreq) lj = 0;
            if (P_.hydrolysis && ++hydro == P_.hydroStep) hydro = 0;
        }
        CUDA_CHECK(cudaGetLastError());
    }
    void runGraph(const RunArgs& args) {
        if (args.prepOnly) {
            graphSteps(args);
            return;
        }
        const std::string key = std::to_string(args.nsteps) + ":" + std::to_string(args.prepFirst) +
                                ":" + std::to_string(args.ljPhase) + ":" +
                                std::to_string(args.hydroPhase) + ":" +
                                std::to_string(args.stepIsZero);
        auto found = graphs_.find(key);
        if (found == graphs_.end()) {
            cudaGraph_t graph;
            cudaGraphExec_t exec;
            CUDA_CHECK(cudaStreamBeginCapture(stream_, cudaStreamCaptureModeThreadLocal));
            graphSteps(args);
            CUDA_CHECK(cudaStreamEndCapture(stream_, &graph));
            CUDA_CHECK(cudaGraphInstantiate(&exec, graph, nullptr, nullptr, 0));
            CUDA_CHECK(cudaGraphDestroy(graph));
            found = graphs_.emplace(key, exec).first;
        }
        CUDA_CHECK(cudaGraphLaunch(found->second, stream_));
    }
    void beginWork() {
        if (hostMayEdit_) {
            r_.upload(stream_);
            extra_.upload(stream_);
            gtp_.upload(stream_);
            on_.upload(stream_);
            prev_.upload(stream_);
            // Host insertion can make inactive particles active even if no particle moved.
            // Mark lists for rebuild after each output; cached lists stay resident within frames.
            CUDA_CHECK(cudaMemsetAsync(flag_.dev, 1, flag_.n * sizeof(int), stream_));
            if (graphMode_) {
                cacheKernel<<<(P_.Ntot * P_.Ntr + 127) / 128, 128, 0, stream_>>>(b_);
                CUDA_CHECK(cudaGetLastError());
            }
            hostMayEdit_ = false;
        }
        if (!pending_) {
            cudaEvent_t a, b;
            CUDA_CHECK(cudaEventCreate(&a));
            CUDA_CHECK(cudaEventCreate(&b));
            timings_.push_back({a, b});
            CUDA_CHECK(cudaEventRecord(a, stream_));
        }
    }
    cudaDeviceProp props_{};
    cudaStream_t stream_ = nullptr;
    DeviceParams P_{};
    DeviceData b_{};
    const void* kernel_ = nullptr;
    int threads_ = 0;
    size_t sharedBytes_ = 0;
    bool pending_ = false, hostMayEdit_ = false, energiesDirty_ = false;
    double gpuSeconds_ = 0;
    bool graphMode_ = false;
    int graphThreads_ = 128;
    std::map<std::string, cudaGraphExec_t> graphs_;
    std::vector<std::pair<cudaEvent_t, cudaEvent_t>> timings_;
    Buffer<Coord> r_, f_;
    Buffer<int> hc_, h_, lc_, l_, ac_, a_, jc_, j_, mt_, gtp_, on_, prev_, flag_;
    Buffer<md_u8> fixed_, extra_;
    Buffer<RngState> rng_, hydro_;
    Buffer<Float4> ref_, pos_, quat_;
    Buffer<EnergyTerms> energy_;
};
}  // namespace
std::unique_ptr<Backend> createCudaBackend() {
    return std::make_unique<CudaBackend>();
}
