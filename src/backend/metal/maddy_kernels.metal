// maddy_kernels.metal - Metal entry points. Each kernel handles one particle index and calls
// the shared kernel body from physics/maddy_physics.h (concatenated in front of this file when
// the shader source is embedded at build time; see cmake/embed_metal.sh).
#include "physics/maddy_physics.h"

#define P_ARG constant DeviceParams& P [[buffer(MD_BUF_PARAMS)]]
#define GID uint gid [[thread_position_in_grid]]

kernel void maddy_build_lj(P_ARG, device const Coord* r [[buffer(MD_BUF_R)]],
                           device int* ljCount [[buffer(MD_BUF_LJ_COUNT)]],
                           device int* ljList [[buffer(MD_BUF_LJ)]],
                           device const uchar* extra [[buffer(MD_BUF_EXTRA)]], GID) {
    if (gid >= uint(P.Ntot * P.Ntr)) return;
    md_build_lj(int(gid), P, r, ljCount, ljList, extra);
}

kernel void maddy_build_pairs(P_ARG, device const Coord* r [[buffer(MD_BUF_R)]],
                              device const int* harmonic [[buffer(MD_BUF_HARMONIC)]],
                              device int* longCount [[buffer(MD_BUF_LONG_COUNT)]],
                              device int* longList [[buffer(MD_BUF_LONG)]],
                              device int* latCount [[buffer(MD_BUF_LAT_COUNT)]],
                              device int* latList [[buffer(MD_BUF_LAT)]],
                              device const uchar* extra [[buffer(MD_BUF_EXTRA)]],
                              device const int* monType [[buffer(MD_BUF_MON_TYPE)]], GID) {
    if (gid >= uint(P.Ntot * P.Ntr)) return;
    md_build_pairs(int(gid), P, r, harmonic, longCount, longList, latCount, latList, extra,
                   monType);
}

kernel void maddy_compute_force(P_ARG, device const Coord* r [[buffer(MD_BUF_R)]],
                                device Coord* f [[buffer(MD_BUF_F)]],
                                device const int* harmonicCount [[buffer(MD_BUF_HARMONIC_COUNT)]],
                                device const int* harmonic [[buffer(MD_BUF_HARMONIC)]],
                                device const int* longCount [[buffer(MD_BUF_LONG_COUNT)]],
                                device const int* longList [[buffer(MD_BUF_LONG)]],
                                device const int* latCount [[buffer(MD_BUF_LAT_COUNT)]],
                                device const int* latList [[buffer(MD_BUF_LAT)]],
                                device const int* ljCount [[buffer(MD_BUF_LJ_COUNT)]],
                                device const int* ljList [[buffer(MD_BUF_LJ)]],
                                device const uchar* extra [[buffer(MD_BUF_EXTRA)]],
                                device const int* monType [[buffer(MD_BUF_MON_TYPE)]],
                                device const int* gtp [[buffer(MD_BUF_GTP)]],
                                device const int* onTubule [[buffer(MD_BUF_ON_TUBULE)]], GID) {
    if (gid >= uint(P.Ntot * P.Ntr)) return;
    md_compute_force(int(gid), P, r, f, harmonicCount, harmonic, longCount, longList, latCount,
                     latList, ljCount, ljList, extra, monType, gtp, onTubule);
}

kernel void maddy_compute_energy(P_ARG, device const Coord* r [[buffer(MD_BUF_R)]],
                                 device EnergyTerms* energies [[buffer(MD_BUF_ENERGIES)]],
                                 device const int* harmonicCount [[buffer(MD_BUF_HARMONIC_COUNT)]],
                                 device const int* harmonic [[buffer(MD_BUF_HARMONIC)]],
                                 device const int* longCount [[buffer(MD_BUF_LONG_COUNT)]],
                                 device const int* longList [[buffer(MD_BUF_LONG)]],
                                 device const int* latCount [[buffer(MD_BUF_LAT_COUNT)]],
                                 device const int* latList [[buffer(MD_BUF_LAT)]],
                                 device const int* ljCount [[buffer(MD_BUF_LJ_COUNT)]],
                                 device const int* ljList [[buffer(MD_BUF_LJ)]],
                                 device const uchar* extra [[buffer(MD_BUF_EXTRA)]],
                                 device const int* monType [[buffer(MD_BUF_MON_TYPE)]],
                                 device const int* gtp [[buffer(MD_BUF_GTP)]],
                                 device const int* onTubule [[buffer(MD_BUF_ON_TUBULE)]], GID) {
    if (gid >= uint(P.Ntot * P.Ntr)) return;
    md_compute_energy(int(gid), P, r, energies, harmonicCount, harmonic, longCount, longList,
                      latCount, latList, ljCount, ljList, extra, monType, gtp, onTubule);
}

kernel void maddy_integrate(P_ARG, device Coord* r [[buffer(MD_BUF_R)]],
                            device Coord* f [[buffer(MD_BUF_F)]],
                            device const uchar* fixed [[buffer(MD_BUF_FIXED)]],
                            device const uchar* extra [[buffer(MD_BUF_EXTRA)]],
                            device RngState* rng [[buffer(MD_BUF_RNG)]], GID) {
    if (gid >= uint(P.Ntot * P.Ntr)) return;
    md_integrate(int(gid), P, r, f, fixed, extra, rng);
}
