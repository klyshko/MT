// Native CUDA block-per-trajectory time stepping. Shared physics matches CPU and Metal.
#pragma once

// Rotation matrices from cached quaternions.
struct md_tg_quat_rot {
    const Float4* q;
    __device__ __forceinline__ M33 operator[](int j) const {
        return md_quat_to_m33(q[j].x, q[j].y, q[j].z, q[j].w);
    }
};

// Packed shared cache: no unused fourth position component, and unit-stride banks
// for neighboring particle indices instead of a four-word AoS stride.
struct md_soa_pos {
    const float* data;
    int n;
    __device__ __forceinline__ V3 operator[](int j) const {
        return v3(data[j], data[n + j], data[2 * n + j]);
    }
};
struct md_soa_quat_rot {
    const float* data;
    int n;
    __device__ __forceinline__ M33 operator[](int j) const {
        return md_quat_to_m33(data[j], data[n + j], data[2 * n + j], data[3 * n + j]);
    }
};

struct md_soa_euler_rot {
    const float* data;
    int n;
    __device__ __forceinline__ M33 operator[](int j) const {
        return md_rotation(data[j], data[n + j], data[2 * n + j]);
    }
};
struct md_soa_matrix_rot {
    const float* data;
    int n;
    __device__ __forceinline__ M33 operator[](int j) const {
        return m33(v3(data[j], data[n + j], data[2 * n + j]),
                   v3(data[3 * n + j], data[4 * n + j], data[5 * n + j]),
                   v3(data[6 * n + j], data[7 * n + j], data[8 * n + j]));
    }
};
__device__ __forceinline__ Frame md_force_frame(Coord ri, md_soa_matrix_rot rot, int ind) {
#if defined(MADDY_CUDA_OPTIMIZED_MATH)
    Frame F;
    F.m = rot[ind];
    F.axisFi = v3(F.m.r0.x, F.m.r1.x, F.m.r2.x);
    F.axisTheta = v3(-MD_SIN(ri.psi), MD_COS(ri.psi), 0);
    return F;
#else
    return md_frame(ri.fi, ri.theta, ri.psi);
#endif
}

// Read/write proxy for a trajectory kept entirely on chip. Shared physics sees the
// same Coord values as a device pointer, while stores update six packed shared arrays.
struct md_shared_coord_ref {
    float* data;
    int n, j;
    __device__ __forceinline__ operator Coord() const {
        return Coord{data[j],
                     data[n + j],
                     data[2 * n + j],
                     data[3 * n + j],
                     data[4 * n + j],
                     data[5 * n + j],
                     0};
    }
    __device__ __forceinline__ void operator=(Coord c) const {
        data[j] = c.x;
        data[n + j] = c.y;
        data[2 * n + j] = c.z;
        data[3 * n + j] = c.fi;
        data[4 * n + j] = c.theta;
        data[5 * n + j] = c.psi;
    }
};
struct md_shared_coords {
    float* data;
    int n, base;
    __device__ __forceinline__ md_shared_coord_ref operator[](int p) const {
        return md_shared_coord_ref{data, n, p - base};
    }
};

template <int CACHE>
__device__ __forceinline__ void cache_particle(Float4* tgPos, Float4* tgQuat, int i, Coord c,
                                               int n) {
    if constexpr (CACHE >= 3) {
        float* data = reinterpret_cast<float*>(tgPos);
        data[i] = c.x;
        data[n + i] = c.y;
        data[2 * n + i] = c.z;
        const int offset = CACHE >= 4 ? 6 : 3;
        if constexpr (CACHE >= 4) {
            data[3 * n + i] = c.fi;
            data[4 * n + i] = c.theta;
            data[5 * n + i] = c.psi;
        }
        if constexpr (CACHE == 7) {
            const M33 m = md_rotation(c.fi, c.theta, c.psi);
            data[6 * n + i] = m.r0.x;
            data[7 * n + i] = m.r0.y;
            data[8 * n + i] = m.r0.z;
            data[9 * n + i] = m.r1.x;
            data[10 * n + i] = m.r1.y;
            data[11 * n + i] = m.r1.z;
            data[12 * n + i] = m.r2.x;
            data[13 * n + i] = m.r2.y;
            data[14 * n + i] = m.r2.z;
        } else if constexpr (CACHE != 6) {
            const Float4 q = md_quat_from_euler(c.fi, c.theta, c.psi);
            data[offset * n + i] = q.x;
            data[(offset + 1) * n + i] = q.y;
            data[(offset + 2) * n + i] = q.z;
            data[(offset + 3) * n + i] = q.w;
        }
    } else {
        if (CACHE >= 1) tgPos[i] = Float4{c.x, c.y, c.z, 0.0f};
        if (CACHE >= 2) {
            const Float4 q = md_quat_from_euler(c.fi, c.theta, c.psi);
            tgQuat[i] = Float4{q.x, q.y, q.z, q.w};
        }
    }
}

template <int CACHE, typename CoordPtr>
__device__ __forceinline__ Coord force_on(int p, int base, const DeviceParams& P, CoordPtr r,
                                          const int* harmonicCount, const int* harmonic,
                                          const int* longCount, const int* longList,
                                          const int* latCount, const int* latList,
                                          const int* ljCount, const int* ljList, const md_u8* extra,
                                          const int* monType, const int* gtp, const int* onTubule,
                                          Float4* tgPos, Float4* tgQuat) {
    if constexpr (CACHE >= 4) {
        float* data = reinterpret_cast<float*>(tgPos);
        if constexpr (CACHE == 7)
            return md_force_on(p, P, md_shared_coords{data, P.Ntot, base}, harmonicCount, harmonic,
                               longCount, longList, latCount, latList, ljCount, ljList, extra,
                               monType, gtp, onTubule, md_soa_pos{data, P.Ntot},
                               md_soa_matrix_rot{data + 6 * P.Ntot, P.Ntot});
        else if constexpr (CACHE == 6)
            return md_force_on(p, P, md_shared_coords{data, P.Ntot, base}, harmonicCount, harmonic,
                               longCount, longList, latCount, latList, ljCount, ljList, extra,
                               monType, gtp, onTubule, md_soa_pos{data, P.Ntot},
                               md_soa_euler_rot{data + 3 * P.Ntot, P.Ntot});
        else
            return md_force_on(p, P, md_shared_coords{data, P.Ntot, base}, harmonicCount, harmonic,
                               longCount, longList, latCount, latList, ljCount, ljList, extra,
                               monType, gtp, onTubule, md_soa_pos{data, P.Ntot},
                               md_soa_quat_rot{data + 6 * P.Ntot, P.Ntot});
    } else {
        const md_euler_rot eulerRot = {r + base};
        const md_tg_quat_rot quatRot = {tgQuat};
        if constexpr (CACHE == 3) {
            const float* data = reinterpret_cast<float*>(tgPos);
            return md_force_on(p, P, r, harmonicCount, harmonic, longCount, longList, latCount,
                               latList, ljCount, ljList, extra, monType, gtp, onTubule,
                               md_soa_pos{data, P.Ntot},
                               md_soa_quat_rot{data + 3 * P.Ntot, P.Ntot});
        }
        if constexpr (CACHE == 2)
            return md_force_on(p, P, r, harmonicCount, harmonic, longCount, longList, latCount,
                               latList, ljCount, ljList, extra, monType, gtp, onTubule, tgPos,
                               quatRot);
        if constexpr (CACHE == 1)
            return md_force_on(p, P, r, harmonicCount, harmonic, longCount, longList, latCount,
                               latList, ljCount, ljList, extra, monType, gtp, onTubule, tgPos,
                               eulerRot);
        return md_force_on(p, P, r, harmonicCount, harmonic, longCount, longList, latCount, latList,
                           ljCount, ljList, extra, monType, gtp, onTubule, r + base, eulerRot);
    }
}

// Build the exact list in ascending particle order. Adjacent bead IDs are often
// neighbors along a protofilament. Skip a group only when its entire z interval
// lies outside the search sphere. The test is valid after peeling or fragmentation.
__device__ __forceinline__ void build_paper_lj(const DeviceParams& P, int base, int tid,
                                               md_soa_pos pos, const md_u8* extra, int* counts,
                                               int* neighbors, Float4* refs) {
    constexpr int group = 8, n = 1014, groups = (n + group - 1) / group;
    __shared__ float2 bounds[groups];
    const bool active = tid < n;
    const V3 r = active ? pos[tid] : v3(0, 0, 0);
    float lo = active ? r.z : CUDART_INF_F, hi = active ? r.z : -CUDART_INF_F;
    for (int offset = group / 2; offset; offset /= 2) {
        lo = fminf(lo, __shfl_xor_sync(0xffffffff, lo, offset));
        hi = fmaxf(hi, __shfl_xor_sync(0xffffffff, hi, offset));
    }
    if (active && tid % group == 0) bounds[tid / group] = make_float2(lo, hi);
    __syncthreads();
    if (!active) return;
    const int p = base + tid;
    refs[p] = Float4{r.x, r.y, r.z, 0};
    int count = 0;
    const float cut2 = P.ljListCutoff * P.ljListCutoff;
    if (!extra[p]) {
        for (int g = 0; g < groups; ++g) {
            const float2 interval = bounds[g];
            const float dz = fmaxf(0.f, fmaxf(interval.x - r.z, r.z - interval.y));
            if (dz * dz >= cut2) continue;
#pragma unroll
            for (int lane = 0; lane < group; ++lane) {
                const int j = g * group + lane;
                if (j >= n) break;
                const V3 q = pos[j];
                const float d2 = md_sq(r.x - q.x) + md_sq(r.y - q.y) + md_sq(r.z - q.z);
                if (d2 < cut2 && tid != j && count < P.maxLJ)
                    neighbors[md_lj_slot(P, p, count++)] = j;
            }
        }
    }
    counts[p] = count;
}

template <int CACHE, int OWN, bool PAPER, typename CoordPtr>
__device__ __forceinline__ void run_steps_body(
    const DeviceParams& P, const RunArgs& A, CoordPtr r, Coord* f, const int* harmonicCount,
    const int* harmonic, int* longCount, int* longList, int* latCount, int* latList, int* ljCount,
    int* ljList, const md_u8* fixed, const md_u8* extra, const int* monType, int* gtp,
    const int* onTubule, const int* onTubulePrev, RngState* rng, RngState* hydroRng, Float4* ljRef,
    int* ljFlag, Float4* tgPos, int tid, int traj, int tpg) {
    const int base = traj * P.Ntot;
    const int end = base + P.Ntot;
    const int total = P.Ntot * P.Ntr;
    Float4* tgQuat = tgPos + P.Ntot;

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

    // Each block owns one trajectory. Fold its displacement test into the existing
    // integration barrier, then publish the result once at the batch boundary.
    int moved = PAPER ? ljFlag[traj] : 0;
    for (int k = 0; k < A.nsteps; k++) {
        if (k > 0 || A.prepFirst) {
            const bool lists = ljPhase == 0;
            // With a Verlet skin the LJ list is rebuilt only when a particle moved too far (it
            // then always holds every pair the bond search and the forces need); without one,
            // on the original schedule.
            const bool rebuildLJ = P.ljOn && ((PAPER ? moved : ljFlag[traj]) != 0 ||
                                              (lists && P.ljRebuildDisp2 < 0.0f));
            const bool hydro = P.hydrolysis && !stepIsZero && hydroPhase == 0;
            if (lists || rebuildLJ || hydro) {
                if constexpr (PAPER) {
                    moved = 0;
                } else {
                    __syncthreads();  // everyone has read ljFlag
                    if (tid == 0) ljFlag[traj] = 0;
                }
                if constexpr (PAPER) {
                    if (rebuildLJ)
                        build_paper_lj(P, base, tid,
                                       md_soa_pos{reinterpret_cast<float*>(tgPos), P.Ntot}, extra,
                                       ljCount, ljList, ljRef);
                }
                for (int p = base + tid; p < end; p += tpg) {
                    // The bond search of p reads only p's own LJ list: no barrier needed.
                    if (!PAPER && rebuildLJ) {
                        if constexpr (CACHE >= 3)
                            md_build_lj(p, P, r, ljCount, ljList, extra,
                                        md_soa_pos{reinterpret_cast<float*>(tgPos), P.Ntot}, ljRef);
                        else if constexpr (CACHE > 0)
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
                    if constexpr (CACHE > 0 && !PAPER)
                        cache_particle<CACHE>(tgPos, tgQuat, p - base, r[p], P.Ntot);
                    if (md_lj_moved(p, P, r, ljRef)) {
                        if constexpr (PAPER)
                            moved = 1;
                        else
                            atomicExch(ljFlag + traj, 1);
                    }
                }
            }
        } else {
            for (int p = base + tid; p < end; p += tpg) {
                RngState s1 = rng[p], s2 = rng[p + total];
                md_integrate_with(p, P, r, f[p], fixed, extra, s1, s2);
                rng[p] = s1;
                rng[p + total] = s2;
                if constexpr (CACHE > 0 && !PAPER)
                    cache_particle<CACHE>(tgPos, tgQuat, p - base, r[p], P.Ntot);
                if (md_lj_moved(p, P, r, ljRef)) {
                    if constexpr (PAPER)
                        moved = 1;
                    else
                        atomicExch(ljFlag + traj, 1);
                }
            }
        }
        if constexpr (PAPER)
            moved = __syncthreads_or(moved);
        else
            __syncthreads();

        if (++ljPhase == P.ljPairsUpdateFreq) ljPhase = 0;
        if (P.hydrolysis && ++hydroPhase == P.hydroStep) hydroPhase = 0;
        stepIsZero = false;
    }

    if constexpr (PAPER) {
        __syncthreads();  // prep-only batches can skip the integration barrier
        if (tid == 0) ljFlag[traj] = moved;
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

template <int CACHE, int OWN, bool PAPER = false>
__device__ __forceinline__ void run_steps(
    const DeviceParams& P, const RunArgs& A, Coord* r, Coord* f, const int* harmonicCount,
    const int* harmonic, int* longCount, int* longList, int* latCount, int* latList, int* ljCount,
    int* ljList, const md_u8* fixed, const md_u8* extra, const int* monType, int* gtp,
    const int* onTubule, const int* onTubulePrev, RngState* rng, RngState* hydroRng, Float4* ljRef,
    int* ljFlag, Float4* tgPos, int tid, int traj, int tpg) {
    const int base = traj * P.Ntot, end = base + P.Ntot;
    Float4* tgQuat = tgPos + P.Ntot;
    if (CACHE > 0) {
        for (int p = base + tid; p < end; p += tpg)
            cache_particle<CACHE>(tgPos, tgQuat, p - base, r[p], P.Ntot);
        __syncthreads();
    }

#define STEP_BODY(R)                                                                             \
    run_steps_body<CACHE, OWN, PAPER>(P, A, R, f, harmonicCount, harmonic, longCount, longList,  \
                                      latCount, latList, ljCount, ljList, fixed, extra, monType, \
                                      gtp, onTubule, onTubulePrev, rng, hydroRng, ljRef, ljFlag, \
                                      tgPos, tid, traj, tpg)
    if constexpr (CACHE >= 5) {
        const md_shared_coords cached{reinterpret_cast<float*>(tgPos), P.Ntot, base};
        STEP_BODY(cached);
        // The final integration barrier makes every cached coordinate visible here.
        for (int p = base + tid; p < end; p += tpg) r[p] = cached[p];
    } else {
        STEP_BODY(r);
    }
#undef STEP_BODY
}
