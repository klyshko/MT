// parameters.h - run configuration, read from the three MADDY config files.
//
//   config.conf     run control, input/output files     (passed on the command line)
//   forcefield      potentials                          (key `forcefield` in config.conf)
//   conditions      temperature, viscosity, hydrolysis  (key `conditions` in config.conf)
//
// Any key can be overridden on the command line as key=value.
#pragma once

#include <string>
#include <vector>

#include "physics/maddy_physics.h"

struct Parameters {
    // --- run control (config.conf) ---
    std::string backend;  // "metal" or "cpu"
    int rseed = 0;
    float dt = 0.0f;  // ps
    long long steps = 0, stride = 0, firstStep = 0;
    int Ntr = 1;   // trajectories simulated in parallel
    int Ntot = 0;  // particles per trajectory (from the input PDB)
    int fix = 1;   // residues with resid <= fix are frozen
    float ljPairsCutoff = 0.0f;
    int ljPairsUpdateFreq = 1;

    bool isAssembly = true;  // rebuild long./lat. bond lists on the fly
    bool tubeLength = true;  // measure microtubule length every stride
    bool outEnergy = true;
    bool outForce = false;
    bool isRestart = false;
    double maxWalltime = 0;  // seconds; stop at the next stride after this (0 = no limit)

    std::string coordFileXyz, coordFileAng, forcefieldFile, conditionsFile, restartKey;
    std::vector<std::string> dcdXyz, dcdAng, restartXyz, restartAng;  // one per trajectory
    std::vector<std::string> stateFile;  // per-frame nucleotide/reservoir state (optional)
    std::vector<std::string> latticeFile;  // per-frame lattice-graph lengths ("" = off)
    std::vector<std::string> graphFile;    // per-frame binary contact graph ("" = off)
    float contactEnergyFraction = 0.5f;    // site bound if U < -fraction * D
    // on_tube: which monomers count as part of the tube for hydrolysis (GTP -> GDP) and exchange
    // (GDP -> GTP): "geometry" = radius/tilt window (original), "graph" = connected to a
    // protofilament seed in the contact graph.
    bool onTubeGraph = false;
    // free_association = no: two monomers that are both off the tube do not bond (no Morse
    // attraction or bending between them), so free tubulin cannot form oligomers.
    bool freeAssociation = true;
    // insert_region = box: the chemostat puts new dimers at random free places inside the box
    // (well mixed); top (original): just above the box top, from where they must diffuse in.
    bool insertInBox = false;

    // --- force field (forcefield file) ---
    float A_long = 0, A_lat = 0, D_long = 0, D_lat = 0, seamCoeff = 1;
    bool barrier = false;
    float aBarrLong = 0, rBarrLong = 0, wBarrLong = 1, aBarrLat = 0, rBarrLat = 0, wBarrLat = 1;
    float C = 0;
    float B_fi = 0, B_psi = 0, B_theta = 0, fi0 = 0, psi0 = 0, theta0_gdp = 0, theta0_gtp = 0;
    bool ljOn = false;
    bool ljRegularization = false;
    float ljScale = 0, ljSigma6 = 0;
    bool wallOn = false;
    float repLeftBorder = 0, repH = 0, repR = 0, repEps = 0;
    std::vector<float> zs;  // per-trajectory cylinder height

    // --- conditions (conditions file) ---
    bool constConc = false;
    float conc = 0;  // uM
    bool hydrolysis = false;
    float khydro = 0;         // 1/s
    long long hydroStep = 0;  // steps between hydrolysis Monte Carlo attempts
    float temperature = 0;    // K
    float viscosity = 0;      // kcal/(mol ps nm^3)
    float alpha = 1, freezeTemp = 1;

    // --- derived ---
    float gammaR = 0, gammaTheta = 0, varR = 0, varTheta = 0;
};

// Reads all three config files (and argv overrides) into a Parameters struct.
Parameters loadParameters(const char* configFile, int argc, char** argv);

// Kernel-side parameter block.
struct Topology;
DeviceParams makeDeviceParams(const Parameters& par, const Topology& top);
