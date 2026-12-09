// maddy_kernels.metal - Metal entry points around the shared kernel bodies of
// physics/maddy_physics.h (concatenated in front of this file when the shader source is
// embedded at build time; see cmake/embed_metal.sh).
#include "physics/maddy_physics.h"

#define P_ARG constant DeviceParams& P [[buffer(MD_BUF_PARAMS)]]

// Advances a batch of time steps. One threadgroup per trajectory: trajectories never interact,
// so a threadgroup barrier is the only synchronisation a time step needs, and up to a thousand
// steps run inside one dispatch.
//
// Template parameters (the host picks the first variant that fits, see metal_backend.mm):
//   CACHE  what is mirrored in threadgroup memory and refreshed by each particle's owner after
//          integration: 0 nothing, 1 positions (16 B per particle), 2 positions and orientation
//          quaternions (32 B). The excluded-volume search and the bonded terms read neighbours'
//          positions and orientations from there instead of device memory / sin-cos.
//   OWN    particles per thread, kept in registers with their force and RNG state for the whole
//          batch (thread tid owns base + tid + o * tpg, o < OWN). 0 = any number, with force and
//          RNG state in device memory (fallback for very large trajectories).

// Rotation matrices from cached quaternions.
struct md_tg_quat_rot {
    threadgroup const float4* q;
    inline M33 operator[](int j) const { return md_quat_to_m33(q[j].x, q[j].y, q[j].z, q[j].w); }
};

template <int CACHE>
inline void cache_particle(threadgroup float4* tgPos, threadgroup float4* tgQuat, int i, Coord c) {
    if (CACHE >= 1) tgPos[i] = float4(c.x, c.y, c.z, 0.0f);
    if (CACHE >= 2) {
        const Float4 q = md_quat_from_euler(c.fi, c.theta, c.psi);
        tgQuat[i] = float4(q.x, q.y, q.z, q.w);
    }
}

template <int CACHE>
inline Coord force_on(int p, int base, constant DeviceParams& P, device const Coord* r,
                      device const int* harmonicCount, device const int* harmonic,
                      device const int* longCount, device const int* longList,
                      device const int* latCount, device const int* latList,
                      device const int* ljCount, device const int* ljList,
                      device const uchar* extra, device const int* monType,
                      device const int* gtp, device const int* onTubule,
                      threadgroup float4* tgPos, threadgroup float4* tgQuat) {
    const md_euler_rot eulerRot = {r + base};
    const md_tg_quat_rot quatRot = {tgQuat};
    if (CACHE == 2)
        return md_force_on(p, P, r, harmonicCount, harmonic, longCount, longList, latCount,
                           latList, ljCount, ljList, extra, monType, gtp, onTubule, tgPos,
                           quatRot);
    if (CACHE == 1)
        return md_force_on(p, P, r, harmonicCount, harmonic, longCount, longList, latCount,
                           latList, ljCount, ljList, extra, monType, gtp, onTubule, tgPos,
                           eulerRot);
    return md_force_on(p, P, r, harmonicCount, harmonic, longCount, longList, latCount, latList,
                       ljCount, ljList, extra, monType, gtp, onTubule, r + base, eulerRot);
}

template <int CACHE, int OWN>
inline void run_steps(constant DeviceParams& P, constant RunArgs& A, device Coord* r,
                      device Coord* f, device const int* harmonicCount, device const int* harmonic,
                      device int* longCount, device int* longList, device int* latCount,
                      device int* latList, device int* ljCount, device int* ljList,
                      device const uchar* fixed, device const uchar* extra,
                      device const int* monType, device int* gtp, device const int* onTubule,
                      device const int* onTubulePrev, device RngState* rng,
                      device RngState* hydroRng, device Float4* ljRef, device int* ljFlag,
                      threadgroup float4* tgPos, int tid, int traj, int tpg) {
    const int base = traj * P.Ntot;
    const int end = base + P.Ntot;
    const int total = P.Ntot * P.Ntr;
    threadgroup float4* tgQuat = tgPos + P.Ntot;

    if (CACHE > 0) {
        for (int p = base + tid; p < end; p += tpg) cache_particle<CACHE>(tgPos, tgQuat, p - base, r[p]);
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }

    // Register-resident state of the owned particles (OWN > 0).
    const int NO = OWN > 0 ? OWN : 1;
    RngState sx[NO], sa[NO];
    Coord fo[NO];
    if (OWN > 0) {
        for (int o = 0; o < OWN; o++) {
            const int p = base + tid + o * tpg;
            if (p < end) {
                sx[o] = rng[p];
                sa[o] = rng[p + total];
            }
        }
    }

    int ljPhase = A.ljPhase, hydroPhase = A.hydroPhase;
    bool stepIsZero = A.stepIsZero != 0;

    for (int k = 0; k < A.nsteps; k++) {
        if (k > 0 || A.prepFirst) {
            const bool lists = ljPhase == 0;
            // With a Verlet skin the LJ list is rebuilt only when a particle moved too far (it
            // then always holds every pair the bond search and the forces need); without one,
            // on the original schedule.
            const bool rebuildLJ =
                P.ljOn && (ljFlag[traj] != 0 || (lists && P.ljRebuildDisp2 < 0.0f));
            const bool hydro = P.hydrolysis && !stepIsZero && hydroPhase == 0;
            if (lists || rebuildLJ || hydro) {
                threadgroup_barrier(mem_flags::mem_device);  // everyone has read ljFlag
                if (tid == 0) ljFlag[traj] = 0;
                for (int p = base + tid; p < end; p += tpg) {
                    // The bond search of p reads only p's own LJ list: no barrier needed.
                    if (rebuildLJ) {
                        if (CACHE > 0) md_build_lj(p, P, r, ljCount, ljList, extra, tgPos, ljRef);
                        else md_build_lj(p, P, r, ljCount, ljList, extra, r + base, ljRef);
                    }
                    if (lists && P.isAssembly)
                        md_build_pairs(p, P, r, harmonic, longCount, longList, latCount, latList,
                                       extra, monType, ljCount, ljList);
                    if (hydro) md_hydrolyse(p, P, gtp, extra, onTubule, onTubulePrev, hydroRng);
                }
                threadgroup_barrier(mem_flags::mem_device);
            }
        }
        if (A.prepOnly) break;

        // Forces (all particles read the current r) ...
        if (OWN > 0) {
            for (int o = 0; o < OWN; o++) {
                const int p = base + tid + o * tpg;
                if (p < end)
                    fo[o] = force_on<CACHE>(p, base, P, r, harmonicCount, harmonic, longCount,
                                            longList, latCount, latList, ljCount, ljList, extra,
                                            monType, gtp, onTubule, tgPos, tgQuat);
            }
        } else {
            for (int p = base + tid; p < end; p += tpg)
                f[p] = force_on<CACHE>(p, base, P, r, harmonicCount, harmonic, longCount, longList,
                                       latCount, latList, ljCount, ljList, extra, monType, gtp,
                                       onTubule, tgPos, tgQuat);
        }
        threadgroup_barrier(mem_flags::mem_device | mem_flags::mem_threadgroup);

        // ... then every owner moves its particles.
        if (OWN > 0) {
            for (int o = 0; o < OWN; o++) {
                const int p = base + tid + o * tpg;
                if (p < end) {
                    md_integrate_with(p, P, r, fo[o], fixed, extra, sx[o], sa[o]);
                    if (CACHE > 0) cache_particle<CACHE>(tgPos, tgQuat, p - base, r[p]);
                    if (md_lj_moved(p, P, r, ljRef)) ljFlag[traj] = 1;
                }
            }
        } else {
            for (int p = base + tid; p < end; p += tpg) {
                RngState s1 = rng[p], s2 = rng[p + total];
                md_integrate_with(p, P, r, f[p], fixed, extra, s1, s2);
                rng[p] = s1;
                rng[p + total] = s2;
                if (CACHE > 0) cache_particle<CACHE>(tgPos, tgQuat, p - base, r[p]);
                if (md_lj_moved(p, P, r, ljRef)) ljFlag[traj] = 1;
            }
        }
        threadgroup_barrier(mem_flags::mem_device | mem_flags::mem_threadgroup);

        if (++ljPhase == P.ljPairsUpdateFreq) ljPhase = 0;
        if (P.hydrolysis && ++hydroPhase == P.hydroStep) hydroPhase = 0;
        stepIsZero = false;
    }

    if (OWN > 0) {
        for (int o = 0; o < OWN; o++) {
            const int p = base + tid + o * tpg;
            if (p < end) {
                rng[p] = sx[o];
                rng[p + total] = sa[o];
            }
        }
    }
}

#define RUN_KERNEL_ARGS                                                                         \
    constant DeviceParams &P [[buffer(MD_BUF_PARAMS)]],                                         \
        constant RunArgs &A [[buffer(MD_BUF_ARGS)]], device Coord *r [[buffer(MD_BUF_R)]],      \
        device Coord *f [[buffer(MD_BUF_F)]],                                                   \
        device const int *harmonicCount [[buffer(MD_BUF_HARMONIC_COUNT)]],                      \
        device const int *harmonic [[buffer(MD_BUF_HARMONIC)]],                                 \
        device int *longCount [[buffer(MD_BUF_LONG_COUNT)]],                                    \
        device int *longList [[buffer(MD_BUF_LONG)]],                                           \
        device int *latCount [[buffer(MD_BUF_LAT_COUNT)]],                                      \
        device int *latList [[buffer(MD_BUF_LAT)]],                                             \
        device int *ljCount [[buffer(MD_BUF_LJ_COUNT)]], device int *ljList [[buffer(MD_BUF_LJ)]], \
        device const uchar *fixed [[buffer(MD_BUF_FIXED)]],                                     \
        device const uchar *extra [[buffer(MD_BUF_EXTRA)]],                                     \
        device const int *monType [[buffer(MD_BUF_MON_TYPE)]],                                  \
        device int *gtp [[buffer(MD_BUF_GTP)]],                                                 \
        device const int *onTubule [[buffer(MD_BUF_ON_TUBULE)]],                                \
        device const int *onTubulePrev [[buffer(MD_BUF_ON_TUBULE_PREV)]],                       \
        device RngState *rng [[buffer(MD_BUF_RNG)]],                                            \
        device RngState *hydroRng [[buffer(MD_BUF_HYDRO_RNG)]],                                 \
        device Float4 *ljRef [[buffer(MD_BUF_LJ_REF)]],                                         \
        device int *ljFlag [[buffer(MD_BUF_LJ_FLAG)]],                                          \
        threadgroup float4 *tgPos [[threadgroup(0)]],                                           \
        uint tid [[thread_position_in_threadgroup]],                                            \
        uint traj [[threadgroup_position_in_grid]], uint tpg [[threads_per_threadgroup]]
#define RUN_CALL_ARGS                                                                         \
    P, A, r, f, harmonicCount, harmonic, longCount, longList, latCount, latList, ljCount,       \
        ljList, fixed, extra, monType, gtp, onTubule, onTubulePrev, rng, hydroRng, ljRef,       \
        ljFlag, tgPos, int(tid), int(traj), int(tpg)

// Variants, named maddy_run_c<CACHE>_o<OWN>; the host tries them in the order listed in
// metal_backend.mm.
#define RUN_VARIANT(C, O)                                                                     \
    kernel void maddy_run_c##C##_o##O(RUN_KERNEL_ARGS) { run_steps<C, O>(RUN_CALL_ARGS); }
RUN_VARIANT(2, 1)
RUN_VARIANT(2, 2)
RUN_VARIANT(1, 2)
RUN_VARIANT(0, 0)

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
                                 device const int* onTubule [[buffer(MD_BUF_ON_TUBULE)]],
                                 uint gid [[thread_position_in_grid]]) {
    if (gid >= uint(P.Ntot * P.Ntr)) return;
    md_compute_energy(int(gid), P, r, energies, harmonicCount, harmonic, longCount, longList,
                      latCount, latList, ljCount, ljList, extra, monType, gtp, onTubule);
}
