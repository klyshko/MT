// Native CUDA block-per-trajectory time stepping. Shared physics matches CPU and Metal.
#pragma once

// Rotation matrices from cached quaternions.
struct md_tg_quat_rot {
    const Float4* q;
    __device__ __forceinline__ M33 operator[](int j) const {
        return md_quat_to_m33(q[j].x, q[j].y, q[j].z, q[j].w);
    }
};

template <int CACHE>
__device__ __forceinline__ void cache_particle(Float4* tgPos, Float4* tgQuat, int i, Coord c) {
    if (CACHE >= 1) tgPos[i] = Float4{c.x, c.y, c.z, 0.0f};
    if (CACHE >= 2) {
        const Float4 q = md_quat_from_euler(c.fi, c.theta, c.psi);
        tgQuat[i] = Float4{q.x, q.y, q.z, q.w};
    }
}

template <int CACHE>
__device__ __forceinline__ Coord force_on(int p, int base, const DeviceParams& P, const Coord* r,
                                          const int* harmonicCount, const int* harmonic,
                                          const int* longCount, const int* longList,
                                          const int* latCount, const int* latList,
                                          const int* ljCount, const int* ljList, const md_u8* extra,
                                          const int* monType, const int* gtp, const int* onTubule,
                                          Float4* tgPos, Float4* tgQuat) {
    const md_euler_rot eulerRot = {r + base};
    const md_tg_quat_rot quatRot = {tgQuat};
    if (CACHE == 2)
        return md_force_on(p, P, r, harmonicCount, harmonic, longCount, longList, latCount, latList,
                           ljCount, ljList, extra, monType, gtp, onTubule, tgPos, quatRot);
    if (CACHE == 1)
        return md_force_on(p, P, r, harmonicCount, harmonic, longCount, longList, latCount, latList,
                           ljCount, ljList, extra, monType, gtp, onTubule, tgPos, eulerRot);
    return md_force_on(p, P, r, harmonicCount, harmonic, longCount, longList, latCount, latList,
                       ljCount, ljList, extra, monType, gtp, onTubule, r + base, eulerRot);
}

template <int CACHE, int OWN>
__device__ __forceinline__ void run_steps(
    const DeviceParams& P, const RunArgs& A, Coord* r, Coord* f, const int* harmonicCount,
    const int* harmonic, int* longCount, int* longList, int* latCount, int* latList, int* ljCount,
    int* ljList, const md_u8* fixed, const md_u8* extra, const int* monType, int* gtp,
    const int* onTubule, const int* onTubulePrev, RngState* rng, RngState* hydroRng, Float4* ljRef,
    int* ljFlag, Float4* tgPos, int tid, int traj, int tpg) {
    const int base = traj * P.Ntot;
    const int end = base + P.Ntot;
    const int total = P.Ntot * P.Ntr;
    Float4* tgQuat = tgPos + P.Ntot;

    if (CACHE > 0) {
        for (int p = base + tid; p < end; p += tpg)
            cache_particle<CACHE>(tgPos, tgQuat, p - base, r[p]);
        __syncthreads();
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
                __syncthreads();  // everyone has read ljFlag
                if (tid == 0) ljFlag[traj] = 0;
                for (int p = base + tid; p < end; p += tpg) {
                    // The bond search of p reads only p's own LJ list: no barrier needed.
                    if (rebuildLJ) {
                        if (CACHE > 0)
                            md_build_lj(p, P, r, ljCount, ljList, extra, tgPos, ljRef);
                        else
                            md_build_lj(p, P, r, ljCount, ljList, extra, r + base, ljRef);
                    }
                    if (lists && P.isAssembly)
                        md_build_pairs(p, P, r, harmonic, longCount, longList, latCount, latList,
                                       extra, monType, ljCount, ljList);
                    if (hydro) md_hydrolyse(p, P, gtp, extra, onTubule, onTubulePrev, hydroRng);
                }
                __syncthreads();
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
        __syncthreads();

        // ... then every owner moves its particles.
        if (OWN > 0) {
            for (int o = 0; o < OWN; o++) {
                const int p = base + tid + o * tpg;
                if (p < end) {
                    md_integrate_with(p, P, r, fo[o], fixed, extra, sx[o], sa[o]);
                    if (CACHE > 0) cache_particle<CACHE>(tgPos, tgQuat, p - base, r[p]);
                    if (md_lj_moved(p, P, r, ljRef)) atomicExch(ljFlag + traj, 1);
                }
            }
        } else {
            for (int p = base + tid; p < end; p += tpg) {
                RngState s1 = rng[p], s2 = rng[p + total];
                md_integrate_with(p, P, r, f[p], fixed, extra, s1, s2);
                rng[p] = s1;
                rng[p + total] = s2;
                if (CACHE > 0) cache_particle<CACHE>(tgPos, tgQuat, p - base, r[p]);
                if (md_lj_moved(p, P, r, ljRef)) atomicExch(ljFlag + traj, 1);
            }
        }
        __syncthreads();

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
