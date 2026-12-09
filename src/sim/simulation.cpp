#include "sim/simulation.h"

#include <cmath>
#include <cstdio>

#include "sim/observables.h"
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

void runSimulation(Parameters& par, Topology& top, std::vector<Coord>& r, Backend& backend,
                   TrajectoryWriter& out) {
    wrapAngles(r);
    const DeviceParams dp = makeDeviceParams(par, top);
    const SharedView view =
        backend.upload(dp, top, r, makeRngStates(par.rseed, 2 * par.Ntot * par.Ntr));
    printf("Using backend: %s\n", backend.name().c_str());

    Timer timer;
    std::vector<int> tubeCount(par.Ntr, 0);

    for (long long step = 0; step < par.steps; step++) {
        // Neighbour lists.
        if (step % par.ljPairsUpdateFreq == 0) {
            if (par.ljOn) backend.buildLJList();
            if (par.isAssembly) backend.buildPairList();
        }

        // Nucleotide Monte Carlo (host).
        if (par.hydrolysis && step != 0 && step % par.hydroStep == 0) {
            backend.synchronize();
            hydrolyse(par, top, view);
        }

        // Output and analysis every stride (host).
        if (step % par.stride == 0) {
            if (par.outEnergy) backend.computeEnergies();
            backend.synchronize();

            if (par.tubeLength) {
                top.onTubulePrev.assign(view.onTubule, view.onTubule + par.Ntot * par.Ntr);
            }
            const bool measureBeforeOutput = par.tubeLength && step != 0;
            if (measureBeforeOutput) {
                tubeCount = measureTubeLength(par, view, step);
                if (par.constConc) maintainConcentration(par, top, view, tubeCount);
            }

            printf("Saving coordinates at step %lld\n", step);
            timer.report(step, par.steps);
            out.writeFrame(view.r);
            out.writeState(view.gtp, view.extra, step);
            if (par.hydrolysis && step % (par.stride * 10) == 0)
                out.appendHydrolysisSnapshot(view.r, view.gtp, step == 0);
            if (par.outForce) printForces(par, view);
            if (par.outEnergy) printEnergies(par, view);

            if (par.tubeLength && step == 0) tubeCount = measureTubeLength(par, view, step);
            fflush(stdout);

            if (par.maxWalltime > 0 && timer.elapsedSeconds() > par.maxWalltime) {
                printf("Reached max_walltime (%.0f s) at step %lld; stopping.\n", par.maxWalltime,
                       step);
                par.steps = step;
                break;
            }
        }

        backend.computeForces();
        backend.integrate();
    }

    backend.synchronize();
    r.assign(view.r, view.r + par.Ntot * par.Ntr);
    printf("Finished %lld steps in %.1f s (%.1f steps/s).\n", par.steps, timer.elapsedSeconds(),
           par.steps / timer.elapsedSeconds());
}
