#include "sim/simulation.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

#include "sim/lattice_graph.h"
#include "sim/observables.h"
#include "util/error.h"
#include "util/timer.h"

namespace {

// Wrap all angles into (-2pi, 2pi), as the original did before the first step.
void wrapAngles(std::vector<Coord>& r) {
    const float twoPi = 2.0f * MD_PI;
    for (Coord& c : r) {
        c.fi -= twoPi * static_cast<int>(c.fi / twoPi);
        c.psi -= twoPi * static_cast<int>(c.psi / twoPi);
        c.theta -= twoPi * static_cast<int>(c.theta / twoPi);
    }
}

}  // namespace

// Step phases of `step` for a RunArgs batch starting there.
RunArgs batchArgs(const Parameters& par, long long step, int nsteps, bool prepFirst,
                  bool prepOnly) {
    RunArgs a;
    a.nsteps = nsteps;
    a.prepFirst = prepFirst;
    a.prepOnly = prepOnly;
    a.ljPhase = static_cast<int>(step % par.ljPairsUpdateFreq);
    a.hydroPhase = par.hydrolysis ? static_cast<int>(step % par.hydroStep) : 0;
    a.stepIsZero = step == 0;
    return a;
}

// Largest number of steps per GPU dispatch: keeps each dispatch short (a few ms), so the GPU
// watchdog never fires and the host never waits long.
constexpr int kMaxStepsPerBatch = 1000;

void runSimulation(Parameters& par, Topology& top, std::vector<Coord>& r, Backend& backend,
                   TrajectoryWriter& out) {
    if (par.ljPairsUpdateFreq < 1) DIE("LJPairsUpdateFreq must be >= 1");
    wrapAngles(r);
    const DeviceParams dp = makeDeviceParams(par, top);
    // 2 integrator streams per particle followed by 1 hydrolysis stream per particle. The first
    // part is the same sequence the original code used.
    const SharedView view =
        backend.upload(dp, top, r, makeRngStates(par.rseed, 3 * par.Ntot * par.Ntr));
    printf("Using backend: %s\n", backend.name().c_str());

    Timer timer;
    std::vector<int> tubeCount(par.Ntr, 0);
    LatticeGraph lattice(par, top);
    const int NT = par.Ntot * par.Ntr;

    // Every iteration handles one output frame at `step` (a multiple of stride), then advances to
    // the next frame on the device without host involvement.
    for (long long step = 0; step < par.steps;) {
        // Lists and hydrolysis of this step, so that energies and output see them.
        backend.run(batchArgs(par, step, 1, true, true));
        if (par.outEnergy) backend.computeEnergies();
        backend.synchronize();

        if (par.tubeLength || par.onTubeGraph)
            std::copy(view.onTubule, view.onTubule + NT, view.onTubulePrev);
        if (par.tubeLength && step != 0) tubeCount = measureTubeLength(par, view, step);
        // Contact graph of this frame; with on_tube = graph the free-tubulin count of the
        // chemostat is everything not connected to a protofilament seed.
        const std::vector<LatticeMetrics> lat = lattice.analyse(view, step);
        if (par.onTubeGraph)
            for (int t = 0; t < par.Ntr && t < static_cast<int>(lat.size()); t++)
                tubeCount[t] = lat[t].latticeMonomers;
        if (par.tubeLength && step != 0 && par.constConc)
            maintainConcentration(par, top, view, tubeCount);

        printf("Saving coordinates at step %lld\n", step);
        timer.report(step, par.steps);
        if (par.hydrolysis) printGdpCount(par, view);
        out.writeFrame(view.r);
        out.writeState(view.gtp, view.extra, step);
        if (par.hydrolysis && step % (par.stride * 10) == 0)
            out.appendHydrolysisSnapshot(view.r, view.gtp, step == 0);
        if (par.outForce) printForces(par, view);
        if (par.outEnergy) printEnergies(par, view);
        if (par.tubeLength && step == 0) tubeCount = measureTubeLength(par, view, step);
        if (par.onTubeGraph) lattice.markOnTube(view);  // after the geometric measurement
        fflush(stdout);

        if (par.maxWalltime > 0 && timer.elapsedSeconds() > par.maxWalltime) {
            printf("Reached max_walltime (%.0f s) at step %lld; stopping.\n", par.maxWalltime,
                   step);
            par.steps = step;
            break;
        }

        // Steps up to the next frame. The first step's preparation was done above.
        const long long next = std::min(step + par.stride, par.steps);
        for (bool first = true; step < next; first = false) {
            const int n = static_cast<int>(std::min<long long>(kMaxStepsPerBatch, next - step));
            backend.run(batchArgs(par, step, n, !first, false));
            step += n;
        }
    }

    backend.synchronize();
    r.assign(view.r, view.r + NT);
    printf("Finished %lld steps in %.1f s (%.1f steps/s).\n", par.steps, timer.elapsedSeconds(),
           par.steps / timer.elapsedSeconds());
    if (backend.gpuBusySeconds() > 0)
        printf("GPU busy %.1f s (%.0f%% of wall time, %.2f us per step).\n",
               backend.gpuBusySeconds(), 100.0 * backend.gpuBusySeconds() / timer.elapsedSeconds(),
               1e6 * backend.gpuBusySeconds() / par.steps);
}
