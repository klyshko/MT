#include "core/parameters.h"

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstring>

#include "core/topology.h"
#include "util/configreader.h"
#include "util/error.h"

namespace {

std::string maskedParameter(const char* name) {
    char buf[4096];
    getMaskedParameter(buf, name);
    return buf;
}

std::string maskedParameterForRun(const char* name, int run) {
    char buf[4096];
    getMaskedParameterWithReplacement(buf, name, std::to_string(run).c_str(), "<run>");
    return buf;
}

bool yesNo(const char* name, int defaultValue, int allowDefault = 1) {
    return getYesNoParameter(name, defaultValue, allowDefault) != 0;
}

// Per-trajectory output file: the value of `key` (or `def`) with <run> replaced by the
// trajectory number; "none" or "no" switch the output off ("").
std::string optionalRunFile(const char* key, const char* def, int run) {
    char buf[4096];
    getMaskedParameter(buf, key, def, 1);
    std::string v = buf;
    if (v == "none" || v == "no" || v == "NONE") return "";
    for (size_t at; (at = v.find("<run>")) != std::string::npos;)
        v.replace(at, 5, std::to_string(run));
    return v;
}

}  // namespace

Parameters loadParameters(const char* configFile, int argc, char** argv) {
    Parameters par;

    // NOTE: the config reader keeps only the most recently parsed file, so each block below
    // must read its keys before the next file is parsed (same order as the original code).

    // --- config.conf ---
    parseParametersFile(configFile, argc, argv);
    {
        char buf[256];
#if defined(MADDY_WITH_CUDA)
        getParameter(buf, "backend", "cuda", 1);
#elif defined(__APPLE__)
        getParameter(buf, "backend", "metal", 1);
#else
        getParameter(buf, "backend", "cpu", 1);
#endif
        par.backend = strtok(buf, " \t");
    }
    par.dt = getFloatParameter("dt");
    par.rseed = getIntegerParameter("rseed");
    par.steps = getLongIntegerParameter("steps", -1);
    par.stride = getLongIntegerParameter("stride", -1);
    par.ljPairsCutoff = getFloatParameter("LJPairsCutoff");
    par.ljPairsUpdateFreq = getIntegerParameter("LJPairsUpdateFreq");
    par.coordFileAng = maskedParameter("coordinates_ang");
    par.coordFileXyz = maskedParameter("coordinates_xyz");
    par.forcefieldFile = maskedParameter("forcefield");
    par.conditionsFile = maskedParameter("conditions");
    par.fix = getIntegerParameter("fix", 1);
    par.Ntr = getIntegerParameter("runnum", 1);
    par.isAssembly = yesNo("is_assembly", 1);
    par.freeAssociation = yesNo("free_association", 1);
    par.tubeLength = yesNo("tubule_length", 1);
    par.outEnergy = yesNo("output_energy", 1);
    par.outForce = yesNo("output_force", 0);
    par.maxWalltime = getFloatParameter("max_walltime", 0.0f);

    if (yesNo("tea_on", 0)) {
        DIE("Hydrodynamic interactions (tea_on yes) are not ported to this backend yet.");
    }
    if (par.Ntr > MD_MAX_TRAJ) DIE("runnum %d exceeds the maximum of %d", par.Ntr, MD_MAX_TRAJ);

    par.restartKey = maskedParameter("restartkey");
    par.isRestart = yesNo("is_restart", 0);
    if (!par.isRestart) {
        par.firstStep = getLongIntegerParameter("firststep", 0);
    } else {
        FILE* keyf = safe_fopen(par.restartKey.c_str(), "r");
        if (fscanf(keyf, "%lld", &par.firstStep) != 1)
            DIE("Reading restartkey %s: unable to get firststep", par.restartKey.c_str());
        fclose(keyf);
    }
    for (int traj = 0; traj < par.Ntr; traj++) {
        par.dcdXyz.push_back(maskedParameterForRun("dcd_xyz", traj));
        par.dcdAng.push_back(maskedParameterForRun("dcd_ang", traj));
        par.restartXyz.push_back(maskedParameterForRun("restart_xyz", traj));
        par.restartAng.push_back(maskedParameterForRun("restart_ang", traj));
        char buf[4096];
        getMaskedParameterWithReplacement(buf, "state_file", "NONE", std::to_string(traj).c_str(),
                                          "<run>");
        par.stateFile.push_back(strcmp(buf, "NONE") == 0 ? "" : buf);
        par.latticeFile.push_back(optionalRunFile("lattice_file", "lattice_<run>.dat", traj));
        par.graphFile.push_back(optionalRunFile("graph_file", "none", traj));
    }
    par.contactEnergyFraction = getFloatParameter("contact_energy_fraction", 0.5f);
    {
        char buf[64];
        getParameter(buf, "on_tube", "geometry", 1);
        const char* mode = strtok(buf, " \t");
        if (mode && strcmp(mode, "graph") == 0)
            par.onTubeGraph = true;
        else if (!mode || strcmp(mode, "geometry") != 0)
            DIE("on_tube must be geometry or graph, got %s", buf);
    }
    {
        char buf[256];
        getParameter(buf, "insert_region", "top", 1);
        const char* mode = strtok(buf, " \t");
        if (mode && strcmp(mode, "box") == 0)
            par.insertInBox = true;
        else if (!mode || strcmp(mode, "top") != 0)
            DIE("insert_region must be top or box, got %s", buf);
    }

    // --- force field ---
    parseParametersFile(par.forcefieldFile.c_str(), argc, argv);
    par.A_long = getFloatParameter("A_long");
    par.A_lat = getFloatParameter("A_lat");
    par.D_long = getFloatParameter("D_long");
    par.D_lat = getFloatParameter("D_lat");
    par.seamCoeff = getFloatParameter("seam_coeff");

    par.barrier = yesNo("barrier", 1, 0);
    if (par.barrier) {
        // Widths are given as FWHM in the file; convert to the Gaussian sigma.
        const float fwhmToSigma = 1.0f / (2.0f * std::sqrt(-2.0f * std::log(0.5f)));
        par.aBarrLong = getFloatParameter("a_barr_long");
        par.rBarrLong = getFloatParameter("r_barr_long");
        par.wBarrLong = getFloatParameter("w_barr_long") * fwhmToSigma;
        par.aBarrLat = getFloatParameter("a_barr_lat");
        par.rBarrLat = getFloatParameter("r_barr_lat");
        par.wBarrLat = getFloatParameter("w_barr_lat") * fwhmToSigma;
    }

    par.C = getFloatParameter("C");
    par.B_fi = getFloatParameter("B_fi");
    par.B_psi = getFloatParameter("B_psi");
    par.B_theta = getFloatParameter("B_theta");
    par.fi0 = getFloatParameter("fi0");
    par.psi0 = getFloatParameter("psi0");
    par.theta0_gdp = getFloatParameter("theta0_gdp");
    par.theta0_gtp = getFloatParameter("theta0_gtp");

    par.ljOn = yesNo("LJ_on", 1, 0);
    if (par.ljOn) {
        par.ljScale = getFloatParameter("LJScale");
        par.ljSigma6 = std::pow(getFloatParameter("LJSigma"), 6.0f);
        // Was the compile-time REGULARIZATION option of the CUDA build.
        par.ljRegularization = yesNo("LJ_regularization", 0);
    }

    par.wallOn = yesNo("repulsive_walls", 1, 0);
    par.repLeftBorder = getFloatParameter("rep_leftborder");
    par.repH = getFloatParameter("rep_h");
    par.repR = getFloatParameter("rep_r");
    par.repEps = getFloatParameter("rep_eps");
    par.zs.assign(par.Ntr, par.repH);

    // --- conditions ---
    parseParametersFile(par.conditionsFile.c_str(), argc, argv);
    par.constConc = yesNo("is_const_conc", 1, 0);
    if (par.constConc) par.conc = getFloatParameter("conc");

    par.hydrolysis = yesNo("hydrolysis", 1, 0);
    if (par.hydrolysis) {
        par.khydro = getFloatParameter("khydro");
        // Monte Carlo step chosen so that the per-attempt probability is 2% (dt in ps).
        par.hydroStep = static_cast<long long>(MD_HYDRO_PROB * 1e12 / (par.dt * par.khydro));
        if (par.hydroStep < 1) par.hydroStep = 1;
    }

    par.temperature = getFloatParameter("Temp");
    par.viscosity = getFloatParameter("viscosity");
    par.gammaR = 6.0f * MD_PI * par.viscosity * MD_R_MON;
    par.gammaTheta = 8.0f * MD_PI * par.viscosity * std::pow(MD_R_MON, 3.0f);
    par.varR = std::sqrt(2.0f * MD_KB * par.temperature * par.dt / par.gammaR);
    par.varTheta = std::sqrt(2.0f * MD_KB * par.temperature * par.dt / par.gammaTheta);
    par.alpha = getFloatParameter("alpha");
    par.freezeTemp = getFloatParameter("freeze_temp");
    return par;
}

DeviceParams makeDeviceParams(const Parameters& par, const Topology& top) {
    DeviceParams d;
    std::memset(&d, 0, sizeof(d));
    d.Ntot = par.Ntot;
    d.Ntr = par.Ntr;
    d.maxHarmonic = top.maxHarmonic;
    d.maxLongitudinal = top.maxLongitudinal;
    d.maxLateral = top.maxLateral;
    d.maxLJ = top.maxLJ;
    d.dt = par.dt;
    d.gammaR = par.gammaR;
    d.gammaTheta = par.gammaTheta;
    d.varR = par.varR;
    d.varTheta = par.varTheta;
    d.alpha = par.alpha;
    d.freezeTemp = par.freezeTemp;
    d.C = par.C;
    d.B_psi = par.B_psi;
    d.B_fi = par.B_fi;
    d.B_theta = par.B_theta;
    d.psi0 = par.psi0;
    d.fi0 = par.fi0;
    d.theta0_gtp = par.theta0_gtp;
    d.theta0_gdp = par.theta0_gdp;
    d.A_long = par.A_long;
    d.D_long = par.D_long;
    d.A_lat = par.A_lat;
    d.D_lat = par.D_lat;
    d.seamCoeff = par.seamCoeff;
    d.barrier = par.barrier;
    d.aBarrLong = par.aBarrLong;
    d.rBarrLong = par.rBarrLong;
    d.wBarrLong = par.wBarrLong;
    d.aBarrLat = par.aBarrLat;
    d.rBarrLat = par.rBarrLat;
    d.wBarrLat = par.wBarrLat;
    d.ljOn = par.ljOn;
    d.ljRegularization = par.ljRegularization;
    d.ljScale = par.ljScale;
    d.ljSigma6 = par.ljSigma6;
    d.ljPairsCutoff = par.ljPairsCutoff;
    // Verlet list: never larger than the configured list, and with a displacement-triggered
    // rebuild whenever it has a skin beyond the bond search radius.
    d.ljListCutoff = std::min(par.ljPairsCutoff, MD_PAIR_SEARCH_RADIUS + MD_VERLET_SKIN);
    const float halfSkin = 0.5f * (d.ljListCutoff - MD_PAIR_SEARCH_RADIUS);
    d.ljRebuildDisp2 = halfSkin > 0.0f ? halfSkin * halfSkin : -1.0f;
    d.wallOn = par.wallOn;
    d.repEps = par.repEps;
    d.repR = par.repR;
    d.repLeftBorder = par.repLeftBorder;
    for (int t = 0; t < par.Ntr; t++) d.zs[t] = par.zs[t];
    d.isAssembly = par.isAssembly;
    d.noFreeBonds = par.freeAssociation ? 0 : 1;
    d.ljPairsUpdateFreq = par.ljPairsUpdateFreq;
    d.hydrolysis = par.hydrolysis;
    d.hydroStep = par.hydroStep > INT_MAX ? INT_MAX : static_cast<int>(par.hydroStep);
    return d;
}
