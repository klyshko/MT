#include "io/trajectory.h"

#include <cstdlib>
#include <cstring>
#include <filesystem>

#include "core/parameters.h"
#include "io/xyzio.h"
#include "util/error.h"

namespace {

PDB copyPdb(const PDB& src, int replicas) {
    PDB dst;
    std::memset(&dst, 0, sizeof(dst));
    dst.atomCount = src.atomCount * replicas;
    dst.atoms = static_cast<PDBAtom*>(malloc(sizeof(PDBAtom) * dst.atomCount));
    for (int t = 0; t < replicas; t++)
        std::memcpy(dst.atoms + t * src.atomCount, src.atoms, sizeof(PDBAtom) * src.atomCount);
    return dst;
}

void ensureParentDirectory(const std::string& path) {
    const std::filesystem::path parent = std::filesystem::path(path).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent);
}

}  // namespace

TrajectoryWriter::TrajectoryWriter(const Parameters& par, const PDB& templatePdb) : par_(par) {
    pdb_ = copyPdb(templatePdb, 1);
    hydroPdb_ = copyPdb(templatePdb, par.Ntr);
    std::memset(&dcd_, 0, sizeof(dcd_));
    createDCD(&dcd_, par.Ntot, static_cast<int>(par.steps / par.stride), 1, par.dt,
              static_cast<int>(par.stride), 0, 0, 0, 0);
    for (int traj = 0; traj < par.Ntr; traj++) {
        for (const std::string* name : {&par.dcdXyz[traj], &par.dcdAng[traj]}) {
            ensureParentDirectory(*name);
            dcdOpenWrite(&dcd_, name->c_str());
            dcdWriteHeader(dcd_);
            dcdClose(dcd_);
        }
    }
}

TrajectoryWriter::~TrajectoryWriter() {
    free(pdb_.atoms);
    free(hydroPdb_.atoms);
}

void TrajectoryWriter::writeFrame(const Coord* r) {
    const int N = par_.Ntot;
    for (int traj = 0; traj < par_.Ntr; traj++) {
        const Coord* rt = r + traj * N;
        for (int i = 0; i < N; i++) {
            dcd_.frame.X[i] = rt[i].x;
            dcd_.frame.Y[i] = rt[i].y;
            dcd_.frame.Z[i] = rt[i].z;
        }
        dcdOpenAppend(&dcd_, par_.dcdXyz[traj].c_str());
        dcdWriteFrame(dcd_);
        dcdClose(dcd_);
        for (int i = 0; i < N; i++) {
            dcd_.frame.X[i] = rt[i].fi;
            dcd_.frame.Y[i] = rt[i].psi;
            dcd_.frame.Z[i] = rt[i].theta;
        }
        dcdOpenAppend(&dcd_, par_.dcdAng[traj].c_str());
        dcdWriteFrame(dcd_);
        dcdClose(dcd_);
    }
}

void TrajectoryWriter::writeState(const int* gtp, const md_u8* extra, long long step) {
    std::string line;
    for (int traj = 0; traj < par_.Ntr; traj++) {
        const std::string& path = par_.stateFile[traj];
        if (path.empty()) continue;
        if (!stateStarted_) {
            ensureParentDirectory(path);
            fclose(safe_fopen(path.c_str(), "w"));
        }
        line.assign(par_.Ntot, '0');
        for (int i = 0; i < par_.Ntot; i++) {
            const int p = i + traj * par_.Ntot;
            line[i] = extra[p] ? '2' : (gtp[p] ? '1' : '0');
        }
        FILE* f = safe_fopen(path.c_str(), "a");
        fprintf(f, "%lld %s\n", step, line.c_str());
        fclose(f);
    }
    stateStarted_ = true;
}

void TrajectoryWriter::appendHydrolysisSnapshot(const Coord* r, const int* gtp,
                                                bool truncateFirst) {
    const char* path = "dcd/hydrolysis.pdb";
    if (truncateFirst) {
        ensureParentDirectory(path);
        fclose(safe_fopen(path, "w"));
    }
    const int total = par_.Ntot * par_.Ntr;
    for (int p = 0; p < total; p++) {
        PDBAtom& a = hydroPdb_.atoms[p];
        a.x = r[p].x;
        a.y = r[p].y;
        a.z = r[p].z;
        a.id = p;
        a.beta = static_cast<double>(p / par_.Ntot);
        a.occupancy = static_cast<double>(gtp[p]);
    }
    appendPDB(path, &hydroPdb_);
}

void TrajectoryWriter::savePdb(const Coord* r, const char* xyzFile, const char* angFile) {
    for (int i = 0; i < par_.Ntot; i++) {
        pdb_.atoms[i].x = r[i].x;
        pdb_.atoms[i].y = r[i].y;
        pdb_.atoms[i].z = r[i].z;
    }
    writePDB(xyzFile, &pdb_);
    for (int i = 0; i < par_.Ntot; i++) {
        pdb_.atoms[i].x = r[i].fi;
        pdb_.atoms[i].y = r[i].psi;
        pdb_.atoms[i].z = r[i].theta;
    }
    writePDB(angFile, &pdb_);
}

void TrajectoryWriter::writeRestart(const Coord* r, long long step) {
    ensureParentDirectory(par_.restartKey);
    for (const std::string& f : par_.restartXyz) ensureParentDirectory(f);
    XYZ xyz;
    xyz.atomCount = par_.Ntot;
    xyz.atoms = static_cast<XYZAtom*>(calloc(xyz.atomCount, sizeof(XYZAtom)));
    for (int traj = 0; traj < par_.Ntr; traj++) {
        const Coord* rt = r + traj * par_.Ntot;
        for (int i = 0; i < par_.Ntot; i++)
            xyz.atoms[i] = XYZAtom{pdb_.atoms[i].name[0], rt[i].x, rt[i].y, rt[i].z};
        writeXYZ(par_.restartXyz[traj].c_str(), &xyz);
        for (int i = 0; i < par_.Ntot; i++)
            xyz.atoms[i] = XYZAtom{pdb_.atoms[i].name[0], rt[i].fi, rt[i].psi, rt[i].theta};
        writeXYZ(par_.restartAng[traj].c_str(), &xyz);
    }
    free(xyz.atoms);
    FILE* keyf = safe_fopen(par_.restartKey.c_str(), "w");
    fprintf(keyf, "%lld", step);
    fclose(keyf);
}

void readRestart(const Parameters& par, std::vector<Coord>& r) {
    XYZ xyz;
    for (int traj = 0; traj < par.Ntr; traj++) {
        Coord* rt = r.data() + traj * par.Ntot;
        readXYZ(par.restartXyz[traj].c_str(), &xyz);
        for (int i = 0; i < par.Ntot; i++) {
            rt[i].x = xyz.atoms[i].x;
            rt[i].y = xyz.atoms[i].y;
            rt[i].z = xyz.atoms[i].z;
        }
        free(xyz.atoms);
        readXYZ(par.restartAng[traj].c_str(), &xyz);
        for (int i = 0; i < par.Ntot; i++) {
            rt[i].fi = xyz.atoms[i].x;
            rt[i].psi = xyz.atoms[i].y;
            rt[i].theta = xyz.atoms[i].z;
        }
        free(xyz.atoms);
    }
}

void readLastDcdFrame(const char* xyzFile, const char* angFile, int atomCount,
                      std::vector<Coord>& r) {
    DCD dx, da;
    std::memset(&dx, 0, sizeof(dx));
    std::memset(&da, 0, sizeof(da));
    for (DCD* d : {&dx, &da}) {
        d->frame.X = static_cast<float*>(calloc(atomCount, sizeof(float)));
        d->frame.Y = static_cast<float*>(calloc(atomCount, sizeof(float)));
        d->frame.Z = static_cast<float*>(calloc(atomCount, sizeof(float)));
    }
    dcdOpenRead(&dx, xyzFile);
    dcdOpenRead(&da, angFile);
    dcdReadHeader(&dx);
    dcdReadHeader(&da);
    while (dcdReadFrame(&dx) == 0 && dcdReadFrame(&da) == 0) {
        for (int i = 0; i < atomCount; i++) {
            r[i].x = dx.frame.X[i];
            r[i].y = dx.frame.Y[i];
            r[i].z = dx.frame.Z[i];
            r[i].fi = da.frame.X[i];
            r[i].psi = da.frame.Y[i];
            r[i].theta = da.frame.Z[i];
        }
    }
}
