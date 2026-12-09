// trajectory.h - all simulation output files: DCD trajectories, PDB snapshots, restarts.
#pragma once

#include <vector>

#include "io/dcdio.h"
#include "io/pdbio.h"
#include "physics/maddy_physics.h"

struct Parameters;

class TrajectoryWriter {
public:
    // Creates (truncates) one xyz and one angle DCD file per trajectory and writes the headers.
    TrajectoryWriter(const Parameters& par, const PDB& templatePdb);
    ~TrajectoryWriter();

    // Appends the current frame of every trajectory to its DCD pair.
    void writeFrame(const Coord* r);

    // Appends all trajectories to dcd/hydrolysis.pdb (occupancy = GTP flag, beta = trajectory).
    void appendHydrolysisSnapshot(const Coord* r, const int* gtp, bool truncateFirst);

    // Writes trajectory 0 as two PDB files (positions; Euler angles in x/y/z).
    void savePdb(const Coord* r, const char* xyzFile, const char* angFile);

    void writeRestart(const Coord* r, long long step);

private:
    const Parameters& par_;
    PDB pdb_;       // copy of the input structure, used as output template
    PDB hydroPdb_;  // Ntot * Ntr atoms
    DCD dcd_;
};

// Reads per-trajectory restart files into r.
void readRestart(const Parameters& par, std::vector<Coord>& r);

// Loads the last frame of a DCD pair into r (trajectory 0 only).
void readLastDcdFrame(const char* xyzFile, const char* angFile, int atomCount,
                      std::vector<Coord>& r);
