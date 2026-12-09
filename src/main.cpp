// MADDY - Microtubule Assembly and Disassembly DYnamics.
//
// usage: maddy <config.conf> [key=value ...]
//        maddy --from-dcd <config.conf> <xyz.dcd> <ang.dcd>   (last frame -> result_*.pdb)
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "backend/backend.h"
#include "core/parameters.h"
#include "core/topology.h"
#include "io/pdbio.h"
#include "io/trajectory.h"
#include "sim/simulation.h"
#include "util/error.h"

static void usage() {
    fprintf(stderr,
            "usage: maddy <config.conf> [key=value ...]\n"
            "       maddy --from-dcd <config.conf> <xyz.dcd> <ang.dcd>\n");
    exit(1);
}

int main(int argc, char* argv[]) {
    if (argc < 2) usage();
    const bool fromDcd = strcmp(argv[1], "--from-dcd") == 0;
    if (fromDcd && argc < 5) usage();
    char** args = fromDcd ? argv + 1 : argv;  // so that args[1] is the config file
    const int nargs = fromDcd ? 2 : argc;     // overrides only in simulation mode

    Parameters par = loadParameters(args[1], nargs, args);

    PDB xyz, ang;
    readPDB(par.coordFileXyz.c_str(), &xyz);
    readPDB(par.coordFileAng.c_str(), &ang);
    par.Ntot = xyz.atomCount;
    if (ang.atomCount != xyz.atomCount) DIE("coordinates_xyz and coordinates_ang differ in size");

    std::vector<Coord> r;
    Topology top = buildTopology(par, xyz, ang, r);
    TrajectoryWriter out(par, xyz);

    if (fromDcd) {
        readLastDcdFrame(argv[3], argv[4], par.Ntot, r);
        out.savePdb(r.data(), "result_xyz.pdb", "result_ang.pdb");
        return 0;
    }
    if (par.isRestart) readRestart(par, r);

    srand(par.rseed);  // host-side Monte Carlo (hydrolysis, reservoir insertion)

    std::unique_ptr<Backend> backend = createBackend(par.backend);
    runSimulation(par, top, r, *backend, out);
    out.savePdb(r.data(), "result_xyz.pdb", "result_ang.pdb");
    return 0;
}
