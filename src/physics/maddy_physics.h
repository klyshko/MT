// maddy_physics.h
//
// The MADDY force field, integrator and random-number generator, compiled as plain C++,
// CUDA C++, and Metal Shading Language. Metal embeds this file into its shader source.
//
// Rules for this file, so that it stays valid across the three backends:
//   * no unguarded platform includes/std:: calls, no bool fields in shared structs;
//     doubles are confined to guarded CUDA energy diagnostics;
//   * pointers to buffers carry MD_DEVICE, the parameter block carries MD_CONSTANT, and
//     references to locals carry MD_THREAD;
//   * every per-particle "kernel body" is a function md_*(p, ...) that handles one particle
//     index p in [0, Ntot * Ntr). Backends only loop (CPU) or dispatch (Metal) over p.
//
// Physics is a faithful port of the original CUDA kernels in compute_cuda.cu (Klyshko,
// Zhmurov). The large hand-expanded expressions of the original were rewritten in matrix form;
// they are algebraically identical (see tests/compare_reference.md for the numerical check).
// Known quirks of the original are preserved on purpose and marked "ORIGINAL BEHAVIOUR".

#pragma once

#if defined(__METAL_VERSION__)
#include <metal_stdlib>
using namespace metal;
#define MD_DEVICE device
#define MD_CONSTANT constant
#define MD_THREAD thread
#define MD_INLINE inline
typedef uint md_uint;
typedef uchar md_u8;
#define MD_SIN(x) sin(x)
#define MD_COS(x) cos(x)
#define MD_EXP(x) exp(x)
#define MD_LOG(x) log(x)
#define MD_SQRT(x) sqrt(x)
#define MD_FABS(x) abs(x)
#define MD_IABS(x) abs(x)
MD_INLINE float md_uint_as_float(md_uint u) {
    return as_type<float>(u);
}
#elif defined(__CUDACC__)
#include <cuda_runtime.h>

#include <cstdint>
#include <cstring>
#define MD_DEVICE
#define MD_CONSTANT
#define MD_THREAD
#define MD_INLINE __host__ __device__ __forceinline__
typedef uint32_t md_uint;
typedef uint8_t md_u8;
#define MD_SIN(x) sinf(x)
#define MD_COS(x) cosf(x)
#define MD_EXP(x) expf(x)
#define MD_LOG(x) logf(x)
#define MD_SQRT(x) sqrtf(x)
#define MD_FABS(x) fabsf(x)
#define MD_IABS(x) abs(x)
MD_INLINE float md_uint_as_float(md_uint u) {
#if defined(__CUDA_ARCH__)
    return __uint_as_float(u);
#else
    float f;
    std::memcpy(&f, &u, sizeof(f));
    return f;
#endif
}
#else
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#define MD_DEVICE
#define MD_CONSTANT
#define MD_THREAD
#define MD_INLINE inline
typedef uint32_t md_uint;
typedef uint8_t md_u8;
#define MD_SIN(x) std::sin(x)
#define MD_COS(x) std::cos(x)
#define MD_EXP(x) std::exp(x)
#define MD_LOG(x) std::log(x)
#define MD_SQRT(x) std::sqrt(x)
#define MD_FABS(x) std::fabs(x)
#define MD_IABS(x) std::abs(x)
MD_INLINE float md_uint_as_float(md_uint u) {
    float f;
    std::memcpy(&f, &u, sizeof(f));
    return f;
}
#endif

// ---------------------------------------------------------------------------------------------
// Model constants (units: nm, ps, kcal/mol)
// ---------------------------------------------------------------------------------------------
#define MD_PI 3.14159265358979323846f
#define MD_R_MT 8.12f         // microtubule radius
#define MD_R_MON 2.0f         // monomer radius
#define MD_LJ_CUTOFF 6.0f     // cutoff of the repulsive LJ term
#define MD_ANGLE_CUTOFF 1.0f  // bending terms act only while the bond length is below this
#define MD_PAIR_CUTOFF 2.5f   // distance at which long./lat. bonds are (re)assigned
#define MD_ZERO_INDEX 999999  // sentinel standing for particle 0 in signed lateral lists
#define MD_MAX_TRAJ 512       // permits full SM-sized batches and two-wave batches on NVIDIA GPUs
#define MD_KB 0.0019872041f   // kcal/(mol K)
#define MD_PF_NUMBER 13
#define MD_ANG_THRES 1.0f
#define MD_R_THRES (MD_R_MON * 8.0f)
// Upper bound of the centre-centre distance of any bonded pair: MD_PAIR_CUTOFF plus the two
// site offsets (axial |R| = 2 nm, lateral sites ~2.0 nm). If the LJ neighbour list reaches at
// least this far, the bond search can scan it instead of all particles with identical results.
#define MD_PAIR_SEARCH_RADIUS 6.6f
// Verlet skin of the excluded-volume list beyond MD_PAIR_SEARCH_RADIUS (see md_lj_moved).
#define MD_VERLET_SKIN 1.0f
#define MD_HYDRO_PROB 0.02f  // per-attempt GTP -> GDP probability (see parameters.cpp)

// ---------------------------------------------------------------------------------------------
// Shared data layouts (identical in C++ and MSL: only 4-byte scalars)
// ---------------------------------------------------------------------------------------------

// Position and Euler orientation of one monomer. The rotation is M = Rz(psi) Ry(theta) Rx(fi).
struct Coord {
    float x, y, z;
    float fi, theta, psi;
    float w;  // unused padding, kept for layout compatibility with the original code
};

// Per-particle energy terms (summed and halved on the host; pairs are counted twice).
struct EnergyTerms {
    float harm, lng, lat, psi, fi, theta, lj;
};

struct RngState {
    md_uint x, y, z, w;
};

struct Float4 {
    float x, y, z, w;
};

// Everything the kernels need to know. Filled on the host from Parameters.
struct DeviceParams {
    int Ntot;  // particles per trajectory
    int Ntr;   // trajectories
    int maxHarmonic, maxLongitudinal, maxLateral, maxLJ;

    float dt, gammaR, gammaTheta, varR, varTheta, alpha, freezeTemp;

    float C;  // intra-dimer harmonic constant
    float B_psi, B_fi, B_theta, psi0, fi0, theta0_gtp, theta0_gdp;
    float A_long, D_long, A_lat, D_lat, seamCoeff;

    int barrier;
    float aBarrLong, rBarrLong, wBarrLong, aBarrLat, rBarrLat, wBarrLat;

    int ljOn, ljRegularization;
    float ljScale, ljSigma6, ljPairsCutoff;
    // Cutoff actually used to build the LJ list, and the squared displacement since the last
    // build that forces an early rebuild (< 0: rebuild only on schedule, as the original).
    float ljListCutoff, ljRebuildDisp2;

    int wallOn;
    float repEps, repR, repLeftBorder;

    int isAssembly;         // rebuild long./lat. bond lists every ljPairsUpdateFreq steps
    int ljPairsUpdateFreq;  // steps between neighbour/bond list rebuilds
    int hydrolysis;         // GTP hydrolysis Monte Carlo on/off
    int hydroStep;          // steps between hydrolysis attempts
    int noFreeBonds;        // free_association = no: no Morse bond (or bending) between two
                            // monomers that are both off the tube
    float zs[MD_MAX_TRAJ];  // per-trajectory height of the confining cylinder
};

// One batch of time steps for Backend::run. Step phases are passed instead of the absolute step
// number so the kernels only need 32-bit counters. For each step s = step0 .. step0+nsteps-1:
//   1. "prepare": if s % ljPairsUpdateFreq == 0 rebuild lists; if hydrolysis is on, s != 0 and
//      s % hydroStep == 0, run the nucleotide Monte Carlo (skipped for s = step0 unless
//      prepFirst; done alone if prepOnly);
//   2. forces; 3. Langevin integration.
// This is the order of the original main loop.
struct RunArgs {
    int nsteps;
    int prepFirst;   // run step 1 for the first step of the batch
    int prepOnly;    // only step 1 of the first step (nsteps ignored)
    int ljPhase;     // step0 % ljPairsUpdateFreq
    int hydroPhase;  // step0 % hydroStep (0 if hydrolysis is off)
    int stepIsZero;  // step0 == 0
};

// Buffer binding slots, shared by the Metal kernels and the Metal host code.
#define MD_BUF_PARAMS 0
#define MD_BUF_R 1
#define MD_BUF_F 2
#define MD_BUF_HARMONIC_COUNT 3
#define MD_BUF_HARMONIC 4
#define MD_BUF_LONG_COUNT 5
#define MD_BUF_LONG 6
#define MD_BUF_LAT_COUNT 7
#define MD_BUF_LAT 8
#define MD_BUF_LJ_COUNT 9
#define MD_BUF_LJ 10
#define MD_BUF_FIXED 11
#define MD_BUF_EXTRA 12
#define MD_BUF_MON_TYPE 13
#define MD_BUF_GTP 14
#define MD_BUF_ON_TUBULE 15
#define MD_BUF_RNG 16
#define MD_BUF_ENERGIES 17
#define MD_BUF_ON_TUBULE_PREV 18
#define MD_BUF_HYDRO_RNG 19
#define MD_BUF_ARGS 20
#define MD_BUF_LJ_REF 21   // positions at the last LJ list build (Float4 per particle)
#define MD_BUF_LJ_FLAG 22  // per trajectory: 1 = some particle moved too far, rebuild
#define MD_BUF_COUNT 23

// ---------------------------------------------------------------------------------------------
// Small vector / matrix helpers
// ---------------------------------------------------------------------------------------------
struct V3 {
    float x, y, z;
};
MD_INLINE V3 v3(float x, float y, float z) {
    V3 v;
    v.x = x;
    v.y = y;
    v.z = z;
    return v;
}
MD_INLINE V3 v3_add(V3 a, V3 b) {
    return v3(a.x + b.x, a.y + b.y, a.z + b.z);
}
MD_INLINE V3 v3_sub(V3 a, V3 b) {
    return v3(a.x - b.x, a.y - b.y, a.z - b.z);
}
MD_INLINE float v3_dot(V3 a, V3 b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
MD_INLINE float md_sq(float x) {
    return x * x;
}

// 3x3 matrix stored as rows.
struct M33 {
    V3 r0, r1, r2;
};
MD_INLINE M33 m33(V3 r0, V3 r1, V3 r2) {
    M33 m;
    m.r0 = r0;
    m.r1 = r1;
    m.r2 = r2;
    return m;
}
MD_INLINE V3 md_rotate(M33 m, V3 a) {
    return v3(v3_dot(m.r0, a), v3_dot(m.r1, a), v3_dot(m.r2, a));
}

// Rotation matrix M = Rz(psi) Ry(theta) Rx(fi) of a monomer and its derivatives w.r.t. the
// three Euler angles.
struct Frame {
    M33 m;
#if defined(__CUDACC__) && defined(MADDY_CUDA_OPTIMIZED_MATH)
    V3 axisFi, axisTheta;
#else
    M33 dfi, dtheta, dpsi;
#endif
};

MD_INLINE Frame md_frame(float fi, float theta, float psi) {
    const float cf = MD_COS(fi), sf = MD_SIN(fi);
    const float ct = MD_COS(theta), st = MD_SIN(theta);
    const float cp = MD_COS(psi), sp = MD_SIN(psi);
    Frame F;
    F.m =
        m33(v3(cp * ct, cp * st * sf - sp * cf, cp * st * cf + sp * sf),
            v3(sp * ct, sp * st * sf + cp * cf, sp * st * cf - cp * sf), v3(-st, ct * sf, ct * cf));
#if defined(__CUDACC__) && defined(MADDY_CUDA_OPTIMIZED_MATH)
    F.axisFi = v3(cp * ct, sp * ct, -st);
    F.axisTheta = v3(-sp, cp, 0.0f);
#else
    F.dfi =
        m33(v3(0.0f, cp * st * cf + sp * sf, -cp * st * sf + sp * cf),
            v3(0.0f, sp * st * cf - cp * sf, -sp * st * sf - cp * cf), v3(0.0f, ct * cf, -ct * sf));
    F.dtheta = m33(v3(-cp * st, cp * ct * sf, cp * ct * cf),
                   v3(-sp * st, sp * ct * sf, sp * ct * cf), v3(-ct, -st * sf, -st * cf));
    F.dpsi = m33(v3(-sp * ct, -sp * st * sf - cp * cf, -sp * st * cf + cp * sf),
                 v3(cp * ct, cp * st * sf - sp * cf, cp * st * cf + sp * sf), v3(0.0f, 0.0f, 0.0f));
#endif
    return F;
}

// Rotation only (no derivatives), for neighbours.
MD_INLINE V3 md_rotate_euler(float fi, float theta, float psi, V3 a) {
    const float cf = MD_COS(fi), sf = MD_SIN(fi);
    const float ct = MD_COS(theta), st = MD_SIN(theta);
    const float cp = MD_COS(psi), sp = MD_SIN(psi);
    return v3(cp * ct * a.x + (cp * st * sf - sp * cf) * a.y + (cp * st * cf + sp * sf) * a.z,
              sp * ct * a.x + (sp * st * sf + cp * cf) * a.y + (sp * st * cf - cp * sf) * a.z,
              -st * a.x + ct * sf * a.y + ct * cf * a.z);
}

// Rotation matrix only (same entries as md_frame(...).m).
MD_INLINE M33 md_rotation(float fi, float theta, float psi) {
    const float cf = MD_COS(fi), sf = MD_SIN(fi);
    const float ct = MD_COS(theta), st = MD_SIN(theta);
    const float cp = MD_COS(psi), sp = MD_SIN(psi);
    return m33(v3(cp * ct, cp * st * sf - sp * cf, cp * st * cf + sp * sf),
               v3(sp * ct, sp * st * sf + cp * cf, sp * st * cf - cp * sf),
               v3(-st, ct * sf, ct * cf));
}

MD_INLINE float md_norm(V3 d) {
    return MD_SQRT(v3_dot(d, d));
}

MD_INLINE V3 md_pos(Coord c) {
    return v3(c.x, c.y, c.z);
}

// Geometry of one site-site bond: site a on particle i, site b on particle j (body frames).
//   d    = (r_i + M_i a) - (r_j + M_j b)
//   dist = |d|
//   grad = d(dist^2 / 2) / d(x_i, y_i, z_i, fi_i, theta_i, psi_i)
// Every bonded term of the model is U(dist), so its force on i is -(dU/ddist / dist) * grad.
struct SiteBond {
    float dist;
    float gx, gy, gz, gfi, gtheta, gpsi;
};

MD_INLINE SiteBond md_site_bond_m(Coord ri, Frame Fi, V3 a, Coord rj, M33 Mj, V3 b) {
    const V3 si = md_rotate(Fi.m, a);
    const V3 sj = md_rotate(Mj, b);
    const V3 d = v3_sub(v3_add(md_pos(ri), si), v3_add(md_pos(rj), sj));
    SiteBond s;
    s.dist = MD_SQRT(v3_dot(d, d));
    s.gx = d.x;
    s.gy = d.y;
    s.gz = d.z;
#if defined(__CUDACC__) && defined(MADDY_CUDA_OPTIMIZED_MATH)
    // d dot (axis cross si) = axis dot (si cross d). For Rz(psi) Ry(theta) Rx(fi),
    // the three world-space Euler axes are M[:,0], Rz(psi)*ey, and ez. This is
    // algebraically the same gradient, without keeping three derivative matrices live.
    const V3 torque = v3(si.y * d.z - si.z * d.y, si.z * d.x - si.x * d.z, si.x * d.y - si.y * d.x);
    s.gfi = v3_dot(Fi.axisFi, torque);
    s.gtheta = v3_dot(Fi.axisTheta, torque);
    s.gpsi = torque.z;
#else
    s.gfi = v3_dot(d, md_rotate(Fi.dfi, a));
    s.gtheta = v3_dot(d, md_rotate(Fi.dtheta, a));
    s.gpsi = v3_dot(d, md_rotate(Fi.dpsi, a));
#endif
    return s;
}

MD_INLINE SiteBond md_site_bond(Coord ri, Frame Fi, V3 a, Coord rj, V3 b) {
    return md_site_bond_m(ri, Fi, a, rj, md_rotation(rj.fi, rj.theta, rj.psi), b);
}

// Rotation matrices of a trajectory's particles computed on demand from the Euler angles
// (rot[j] for particle j of the trajectory). The Metal kernel passes a per-step cache instead.
struct md_euler_rot {
    MD_DEVICE const Coord* r;
    MD_INLINE M33 operator[](int j) const { return md_rotation(r[j].fi, r[j].theta, r[j].psi); }
};

// Distance only, both frames from Euler angles (used by the neighbour search).
MD_INLINE float md_site_distance(Coord ri, V3 a, Coord rj, V3 b) {
    const V3 si = md_rotate_euler(ri.fi, ri.theta, ri.psi, a);
    const V3 sj = md_rotate_euler(rj.fi, rj.theta, rj.psi, b);
    const V3 d = v3_sub(v3_add(md_pos(ri), si), v3_add(md_pos(rj), sj));
    return MD_SQRT(v3_dot(d, d));
}

// Longitudinal (and intra-dimer) sites sit on the monomer axis: +R on i and -R on j, where the
// sign of R comes from the bond list (see md_decode_axial).
MD_INLINE V3 md_axial_site(float R) {
    return v3(0.0f, 0.0f, R);
}

// The two lateral sites of a monomer.
MD_INLINE V3 md_lateral_site1() {
    return v3(0.5f * MD_R_MT * (MD_COS(2.0f * MD_PI / 13.0f) - 1.0f),
              0.5f * MD_R_MT * MD_SIN(2.0f * MD_PI / 13.0f), -3.0f * MD_R_MON / 13.0f);
}
MD_INLINE V3 md_lateral_site2() {
    return v3(0.5f * MD_R_MT * (MD_COS(2.0f * MD_PI / 13.0f) - 1.0f),
              -0.5f * MD_R_MT * MD_SIN(2.0f * MD_PI / 13.0f), 3.0f * MD_R_MON / 13.0f);
}

// ---------------------------------------------------------------------------------------------
// Potentials
// ---------------------------------------------------------------------------------------------
MD_INLINE float md_dmorse(float D, float a, float x) {
    const float e = MD_EXP(-a * x);
    return 2.0f * a * D * (1.0f - e) * e;
}
MD_INLINE float md_morse(float D, float a, float x) {
    const float e = MD_EXP(-a * x);
    return D * (1.0f - e) * (1.0f - e) - D;
}
MD_INLINE float md_dbarrier(float a, float r, float w, float x) {
    return -a * MD_EXP(-(x - r) * (x - r) / (2.0f * w * w)) * (x - r) / (w * w);
}
MD_INLINE float md_barrier(float a, float r, float w, float x) {
    return a * MD_EXP(-(x - r) * (x - r) / (2.0f * w * w));
}

// Accumulator for generalized forces on one particle.
struct GenForce {
    float x, y, z, fi, theta, psi;
};

MD_INLINE void md_add_bond_force(MD_THREAD GenForce& f, float k, SiteBond s) {
    // k = dU/ddist / dist (or C for the harmonic spring)
    f.x -= k * s.gx;
    f.y -= k * s.gy;
    f.z -= k * s.gz;
    f.fi -= k * s.gfi;
    f.theta -= k * s.gtheta;
    f.psi -= k * s.gpsi;
}

// Signed neighbour lists encode which site is used. These helpers decode them exactly like the
// original kernels did.
//   harmonic & longitudinal: entry < 0 -> R = +r_mon, |entry| is the index; otherwise R = -r_mon.
//   lateral: entry <= 0 -> swapped sites; +-MD_ZERO_INDEX stands for particle 0.
MD_INLINE int md_decode_axial(int entry, MD_THREAD float& R) {
    if (entry < 0) {
        R = MD_R_MON;
        return -entry;
    }
    R = -MD_R_MON;
    return entry;
}

MD_INLINE int md_decode_lateral(int entry, MD_THREAD V3& a, MD_THREAD V3& b) {
    int j;
    if (entry <= 0) {
        j = MD_IABS(entry);
        a = md_lateral_site1();
        b = md_lateral_site2();
    } else {
        j = entry;
        a = md_lateral_site2();
        b = md_lateral_site1();
    }
    if (j == MD_ZERO_INDEX) j = 0;
    return j;
}

// The LJ neighbour list is stored interleaved (entry k of particle p at k * Ntot * Ntr + p), so
// neighbouring GPU threads read neighbouring words. It is built and read only on the device.
MD_INLINE int md_lj_slot(MD_CONSTANT const DeviceParams& P, int p, int k) {
    return k * P.Ntot * P.Ntr + p;
}

// ---------------------------------------------------------------------------------------------
// Kernel bodies
// ---------------------------------------------------------------------------------------------

// Backends may supply an equivalent cached frame through argument-dependent lookup.
// The default keeps the CPU/Metal Euler calculation unchanged.
template <typename RotPtr>
MD_INLINE Frame md_force_frame(Coord ri, RotPtr, int) {
    return md_frame(ri.fi, ri.theta, ri.psi);
}

// Forces and torques on particle p. `pos` holds the positions (.x .y .z) and `rot` the rotation
// matrices of p's trajectory, indexed by particle number within the trajectory, so the Metal
// kernel can pass copies in fast threadgroup memory (CPU: the trajectory's Coord array and
// md_euler_rot). Returns the generalized force (zero for reservoir particles).
template <typename PosPtr, typename RotPtr, typename CoordPtr>
MD_INLINE Coord md_force_on(int p, MD_CONSTANT const DeviceParams& P, CoordPtr r,
                            MD_DEVICE const int* harmonicCount, MD_DEVICE const int* harmonic,
                            MD_DEVICE const int* longCount, MD_DEVICE const int* longList,
                            MD_DEVICE const int* latCount, MD_DEVICE const int* latList,
                            MD_DEVICE const int* ljCount, MD_DEVICE const int* ljList,
                            MD_DEVICE const md_u8* extra, MD_DEVICE const int* monType,
                            MD_DEVICE const int* gtp, MD_DEVICE const int* onTubule, PosPtr pos,
                            RotPtr rot) {
    const int ind = p % P.Ntot;
    const int traj = p / P.Ntot;
    Coord out;
    out.x = out.y = out.z = out.fi = out.theta = out.psi = out.w = 0.0f;
    if (ind >= P.Ntot || traj >= P.Ntr) return out;
    if (extra[p]) return out;

    const int base = traj * P.Ntot;
    const Coord ri = r[p];
    const Frame Fi = md_force_frame(ri, rot, ind);
    GenForce acc;
    acc.x = acc.y = acc.z = acc.fi = acc.theta = acc.psi = 0.0f;

    // Intra-dimer harmonic spring + bending.
    for (int k = 0; k < harmonicCount[ind]; k++) {
        float R;
        const int j = md_decode_axial(harmonic[P.maxHarmonic * ind + k], R);
        const Coord rj = r[j + base];
        const SiteBond s = md_site_bond_m(ri, Fi, md_axial_site(R), rj, rot[j], md_axial_site(-R));
        md_add_bond_force(acc, P.C, s);

        if (s.dist < MD_ANGLE_CUTOFF) {
            const float psiji = rj.psi - ri.psi, fiji = rj.fi - ri.fi,
                        thetaji = rj.theta - ri.theta;
            // ORIGINAL BEHAVIOUR: intra-dimer theta0 follows this monomer's own nucleotide.
            const float theta0 = (gtp[p] == 1) ? P.theta0_gtp : P.theta0_gdp;
            if (R > 0.0f) {
                acc.psi += P.B_psi * MD_SIN(psiji - P.psi0);
                acc.fi += P.B_fi * MD_SIN(fiji - P.fi0);
                acc.theta += P.B_theta * MD_SIN(thetaji - theta0);
            } else {
                acc.psi -= P.B_psi * MD_SIN(-psiji - P.psi0);
                acc.fi -= P.B_fi * MD_SIN(-fiji - P.fi0);
                acc.theta -= P.B_theta * MD_SIN(-thetaji - theta0);
            }
        }
    }

    // Longitudinal Morse bonds between dimers + bending.
    for (int k = 0; k < longCount[p]; k++) {
        float R;
        const int j = md_decode_axial(longList[P.maxLongitudinal * p + k], R);
        if (P.noFreeBonds && onTubule[p] == 0 && onTubule[j + base] == 0) continue;
        const Coord rj = r[j + base];
        const SiteBond s = md_site_bond_m(ri, Fi, md_axial_site(R), rj, rot[j], md_axial_site(-R));

        float dUdr = (s.dist == 0.0f) ? 0.0f : md_dmorse(P.D_long, P.A_long, s.dist) / s.dist;
        if (P.barrier && onTubule[p] == 0 && onTubule[j + base] == 0 && s.dist != 0.0f) {
            dUdr += md_dbarrier(P.aBarrLong, P.rBarrLong, P.wBarrLong, s.dist) / s.dist;
        }
        md_add_bond_force(acc, dUdr, s);

        if (s.dist < MD_ANGLE_CUTOFF) {
            const float psiji = rj.psi - ri.psi, fiji = rj.fi - ri.fi,
                        thetaji = rj.theta - ri.theta;
            // ORIGINAL BEHAVIOUR: the inter-dimer angle follows the monomer with the larger z.
            const int last = (ri.z > rj.z) ? p : (j + base);
            const float theta0 = (gtp[last] == 1) ? P.theta0_gtp : P.theta0_gdp;
            if (R > 0.0f) {
                acc.psi += P.B_psi * MD_SIN(psiji - P.psi0);
                acc.fi += P.B_fi * MD_SIN(fiji - P.fi0);
                acc.theta += P.B_theta * MD_SIN(thetaji - theta0);
            } else {
                acc.psi -= P.B_psi * MD_SIN(-psiji - P.psi0);
                acc.fi -= P.B_fi * MD_SIN(-fiji - P.fi0);
                acc.theta -= P.B_theta * MD_SIN(-thetaji - theta0);
            }
        }
    }

    // Lateral Morse bonds (weaker across the seam).
    for (int k = 0; k < latCount[p]; k++) {
        V3 a, b;
        const int j = md_decode_lateral(latList[P.maxLateral * p + k], a, b);
        if (P.noFreeBonds && onTubule[p] == 0 && onTubule[j + base] == 0) continue;
        const Coord rj = r[j + base];
        const SiteBond s = md_site_bond_m(ri, Fi, a, rj, rot[j], b);

        float dUdr = 0.0f;
        if (s.dist != 0.0f) {
            const float D = (monType[ind] != monType[j]) ? P.D_lat / P.seamCoeff : P.D_lat;
            dUdr = md_dmorse(D, P.A_lat, s.dist) / s.dist;
        }
        if (P.barrier && onTubule[p] == 0 && onTubule[j + base] == 0 && s.dist != 0.0f) {
            dUdr += md_dbarrier(P.aBarrLat, P.rBarrLat, P.wBarrLat, s.dist) / s.dist;
        }
        md_add_bond_force(acc, dUdr, s);
    }

    // Repulsive 1/r^6 excluded volume between centres.
    if (P.ljOn) {
        for (int k = 0; k < ljCount[p]; k++) {
            const int j = ljList[md_lj_slot(P, p, k)];
            const float dx = ri.x - pos[j].x, dy = ri.y - pos[j].y, dz = ri.z - pos[j].z;
#if defined(__CUDACC__) && defined(MADDY_CUDA_OPTIMIZED_MATH)
            const float dr2 = dx * dx + dy * dy + dz * dz;
            const float dr = P.ljRegularization ? MD_SQRT(dr2) : 0.0f;
            if (dr2 < MD_LJ_CUTOFF * MD_LJ_CUTOFF) {
                const float dr4 = dr2 * dr2;
#else
            const float dr = MD_SQRT(dx * dx + dy * dy + dz * dz);
            if (dr < MD_LJ_CUTOFF) {
                const float dr2 = dr * dr, dr4 = dr2 * dr2;
#endif
                float df = 6.0f / (dr4 * dr4);
                if (P.ljRegularization &&
                    P.ljScale * P.ljSigma6 * df * dr > P.gammaR * MD_R_MON / P.dt) {
                    df = P.gammaR * MD_R_MON / (P.dt * dr * P.ljScale * P.ljSigma6);
                }
                acc.x += P.ljScale * P.ljSigma6 * df * dx;
                acc.y += P.ljScale * P.ljSigma6 * df * dy;
                acc.z += P.ljScale * P.ljSigma6 * df * dz;
            }
        }
    }

    // Confining cylinder.
    if (P.wallOn) {
        if (ri.z < P.repLeftBorder) {
            acc.z += P.repEps * MD_FABS(ri.z - P.repLeftBorder);
        } else if (ri.z > P.zs[traj] + P.repLeftBorder) {
            acc.z += -P.repEps * MD_FABS(ri.z - (P.zs[traj] + P.repLeftBorder));
        }
        const float rad2 = ri.x * ri.x + ri.y * ri.y;
        if (rad2 > P.repR * P.repR) {
            const float rad = MD_SQRT(rad2);
            const float coeff = -P.repEps * (rad - P.repR);
            acc.x += ri.x / rad * coeff;
            acc.y += ri.y / rad * coeff;
        }
    }

    out.x = acc.x;
    out.y = acc.y;
    out.z = acc.z;
    out.fi = acc.fi;
    out.theta = acc.theta;
    out.psi = acc.psi;
    return out;
}

// Rebuild longitudinal and lateral bond lists of particle p from the current geometry
// (assembly mode). Capacity is enforced (the original wrote past the end on overflow).
template <typename CoordPtr>
MD_INLINE void md_build_pairs(int p, MD_CONSTANT const DeviceParams& P, CoordPtr r,
                              MD_DEVICE const int* harmonic, MD_DEVICE int* longCount,
                              MD_DEVICE int* longList, MD_DEVICE int* latCount,
                              MD_DEVICE int* latList, MD_DEVICE const md_u8* extra,
                              MD_DEVICE const int* monType, MD_DEVICE const int* ljCount,
                              MD_DEVICE const int* ljList) {
    const int i = p % P.Ntot;
    const int traj = p / P.Ntot;
    if (i >= P.Ntot || traj >= P.Ntr) return;

    longCount[p] = 0;
    latCount[p] = 0;
    if (extra[p]) return;

    const int base = traj * P.Ntot;
    const int partnerEntry = harmonic[P.maxHarmonic * i];
    const int partner = MD_IABS(partnerEntry);
    // ORIGINAL BEHAVIOUR: here R takes the opposite sign convention to md_decode_axial, and the
    // stored sign below compensates for it.
    const float R = (partnerEntry < 0) ? -MD_R_MON : MD_R_MON;
    const Coord ri = r[p];

    // Candidates: the LJ neighbour list (ascending j, built just before) if it covers every
    // possible bond partner and did not overflow; otherwise all particles, as the original did.
    const bool useLJ = P.ljOn && P.ljPairsCutoff >= MD_PAIR_SEARCH_RADIUS && ljCount[p] < P.maxLJ;
    const int nCand = useLJ ? ljCount[p] : P.Ntot;

    // Site positions of i are computed once; each candidate's rotation once (the original
    // recomputed both rotations for each of the three site-site distances).
    const V3 s1 = md_lateral_site1(), s2 = md_lateral_site2();
    const M33 Mi = md_rotation(ri.fi, ri.theta, ri.psi);
    const V3 pi = md_pos(ri);
    const V3 iAx = v3_add(pi, md_rotate(Mi, md_axial_site(R)));
    const V3 iS1 = v3_add(pi, md_rotate(Mi, s1)), iS2 = v3_add(pi, md_rotate(Mi, s2));

    int nLong = 0, nLat = 0;
    for (int c = 0; c < nCand; c++) {
        const int j = useLJ ? ljList[md_lj_slot(P, p, c)] : c;
        const bool longCand = monType[i] != monType[j] && partner != j;
        const bool latCand = i != j && partner != j;
        if (!longCand && !latCand) continue;
        const Coord rj = r[j + base];
        const M33 Mj = md_rotation(rj.fi, rj.theta, rj.psi);
        const V3 pj = md_pos(rj);
        if (longCand) {
            // Original geometry: d = r_j - r_i - R e_i - R e_j.
            const float dist = md_norm(v3_sub(iAx, v3_add(pj, md_rotate(Mj, md_axial_site(-R)))));
            if (dist < MD_PAIR_CUTOFF && nLong < P.maxLongitudinal) {
                longList[P.maxLongitudinal * p + nLong] = (partnerEntry < 0) ? j : -j;
                nLong++;
            }
        }
        if (latCand) {
            for (int swapped = 1; swapped >= 0; swapped--) {
                const float dist = swapped ? md_norm(v3_sub(iS1, v3_add(pj, md_rotate(Mj, s2))))
                                           : md_norm(v3_sub(iS2, v3_add(pj, md_rotate(Mj, s1))));
                if (dist < MD_PAIR_CUTOFF && nLat < P.maxLateral) {
                    const int idx = (j != 0) ? j : MD_ZERO_INDEX;
                    latList[P.maxLateral * p + nLat] = swapped ? -idx : idx;
                    nLat++;
                }
            }
        }
    }
    longCount[p] = nLong;
    latCount[p] = nLat;
}

// Rebuild the excluded-volume (LJ) neighbour list of particle p (`pos` as in md_compute_force).
template <typename PosPtr, typename CoordPtr>
MD_INLINE void md_build_lj(int p, MD_CONSTANT const DeviceParams& P, CoordPtr r,
                           MD_DEVICE int* ljCount, MD_DEVICE int* ljList,
                           MD_DEVICE const md_u8* extra, PosPtr pos, MD_DEVICE Float4* ljRef) {
    const int i = p % P.Ntot;
    const int traj = p / P.Ntot;
    if (i >= P.Ntot || traj >= P.Ntr) return;
    const Coord ri = r[p];
    Float4 ref;
    ref.x = ri.x;
    ref.y = ri.y;
    ref.z = ri.z;
    ref.w = 0.0f;
    ljRef[p] = ref;
    ljCount[p] = 0;
    if (extra[p]) return;

    const float cut2 = P.ljListCutoff * P.ljListCutoff;
    int n = 0;
    for (int j = 0; j < P.Ntot; j++) {
        const float d2 = md_sq(ri.x - pos[j].x) + md_sq(ri.y - pos[j].y) + md_sq(ri.z - pos[j].z);
        if (d2 < cut2 && i != j && n < P.maxLJ) {
            ljList[md_lj_slot(P, p, n)] = j;
            n++;
        }
    }
    ljCount[p] = n;
}

// True if particle p moved so far since the last LJ list build that the list may miss a pair
// within MD_PAIR_SEARCH_RADIUS (half the skin: both particles of a pair can move). The original
// code rebuilt only every ljPairsUpdateFreq steps with a 15 nm list; a list of
// MD_PAIR_SEARCH_RADIUS + MD_VERLET_SKIN with this check finds exactly the same interacting
// pairs (in the same order) while scanning ~5x fewer neighbours.
template <typename CoordPtr>
MD_INLINE bool md_lj_moved(int p, MD_CONSTANT const DeviceParams& P, CoordPtr r,
                           MD_DEVICE const Float4* ljRef) {
    if (P.ljRebuildDisp2 < 0.0f) return false;
    const Coord c = r[p];
    const Float4 o = ljRef[p];
    return md_sq(c.x - o.x) + md_sq(c.y - o.y) + md_sq(c.z - o.z) > P.ljRebuildDisp2;
}

// Energy diagnostics contain B*(1-cos(angle)) with large B and tiny angles. CUDA fast
// cosine loses enough low bits here to bias the summed bending energy. Use correctly
// rounded float cosine via the double-precision function only for these infrequent outputs;
// force/integration kernels retain fast single-precision math.
MD_INLINE float md_energy_cos(float x) {
#if defined(__CUDACC__)
    return static_cast<float>(cos(static_cast<double>(x)));
#else
    return MD_COS(x);
#endif
}

// Energy terms of particle p (pair terms are counted from both sides and halved here).
MD_INLINE void md_compute_energy(int p, MD_CONSTANT const DeviceParams& P, MD_DEVICE const Coord* r,
                                 MD_DEVICE EnergyTerms* energies,
                                 MD_DEVICE const int* harmonicCount, MD_DEVICE const int* harmonic,
                                 MD_DEVICE const int* longCount, MD_DEVICE const int* longList,
                                 MD_DEVICE const int* latCount, MD_DEVICE const int* latList,
                                 MD_DEVICE const int* ljCount, MD_DEVICE const int* ljList,
                                 MD_DEVICE const md_u8* extra, MD_DEVICE const int* monType,
                                 MD_DEVICE const int* gtp, MD_DEVICE const int* onTubule) {
    const int ind = p % P.Ntot;
    const int traj = p / P.Ntot;
    if (ind >= P.Ntot || traj >= P.Ntr) return;

    float U_harm = 0.0f, U_long = 0.0f, U_lat = 0.0f, U_psi = 0.0f, U_fi = 0.0f, U_theta = 0.0f,
          U_lj = 0.0f;

    if (!extra[p]) {
        const int base = traj * P.Ntot;
        const Coord ri = r[p];
        const Frame Fi = md_frame(ri.fi, ri.theta, ri.psi);

        for (int k = 0; k < harmonicCount[ind]; k++) {
            float R;
            const int j = md_decode_axial(harmonic[P.maxHarmonic * ind + k], R);
            const Coord rj = r[j + base];
            const SiteBond s = md_site_bond(ri, Fi, md_axial_site(R), rj, md_axial_site(-R));
            U_harm += 0.5f * P.C * s.dist * s.dist;
            if (s.dist < MD_ANGLE_CUTOFF) {
                const float psiij = ri.psi - rj.psi, fiij = ri.fi - rj.fi;
                const float thetaji = rj.theta - ri.theta;
                U_psi += P.B_psi * (1.0f - md_energy_cos(psiij - P.psi0));
                U_fi += P.B_fi * (1.0f - md_energy_cos(fiij - P.fi0));
                const float theta0 = (gtp[p] == 1) ? P.theta0_gtp : P.theta0_gdp;
                // ORIGINAL BEHAVIOUR: theta_ji here vs theta_ij in the longitudinal term below.
                U_theta += P.B_theta * (1.0f - md_energy_cos(thetaji - theta0));
            }
        }

        for (int k = 0; k < longCount[p]; k++) {
            float R;
            const int j = md_decode_axial(longList[P.maxLongitudinal * p + k], R);
            if (P.noFreeBonds && onTubule[p] == 0 && onTubule[j + base] == 0) continue;
            const Coord rj = r[j + base];
            const SiteBond s = md_site_bond(ri, Fi, md_axial_site(R), rj, md_axial_site(-R));
            U_long += md_morse(P.D_long, P.A_long, s.dist);
            if (P.barrier && onTubule[p] == 0 && onTubule[j + base] == 0) {
                U_long += md_barrier(P.aBarrLong, P.rBarrLong, P.wBarrLong, s.dist);
            }
            if (s.dist < MD_ANGLE_CUTOFF) {
                const float psiij = ri.psi - rj.psi, fiij = ri.fi - rj.fi;
                const float thetaij = ri.theta - rj.theta;
                const int last = (ri.z > rj.z) ? p : (j + base);
                const float theta0 = (gtp[last] == 1) ? P.theta0_gtp : P.theta0_gdp;
                U_psi += P.B_psi * (1.0f - md_energy_cos(psiij - P.psi0));
                U_fi += P.B_fi * (1.0f - md_energy_cos(fiij - P.fi0));
                U_theta += P.B_theta * (1.0f - md_energy_cos(thetaij - theta0));
            }
        }

        for (int k = 0; k < latCount[p]; k++) {
            V3 a, b;
            const int j = md_decode_lateral(latList[P.maxLateral * p + k], a, b);
            if (P.noFreeBonds && onTubule[p] == 0 && onTubule[j + base] == 0) continue;
            const Coord rj = r[j + base];
            const SiteBond s = md_site_bond(ri, Fi, a, rj, b);
            const float D = (monType[ind] != monType[j]) ? P.D_lat / P.seamCoeff : P.D_lat;
            U_lat += md_morse(D, P.A_lat, s.dist);
            if (P.barrier && onTubule[p] == 0 && onTubule[j + base] == 0) {
                U_lat += md_barrier(P.aBarrLat, P.rBarrLat, P.wBarrLat, s.dist);
            }
        }

        if (P.ljOn) {
            for (int k = 0; k < ljCount[p]; k++) {
                const int j = ljList[md_lj_slot(P, p, k)];
                const Coord rj = r[j + base];
                const float d2 = md_sq(ri.x - rj.x) + md_sq(ri.y - rj.y) + md_sq(ri.z - rj.z);
                if (MD_SQRT(d2) < MD_LJ_CUTOFF) U_lj += P.ljScale * P.ljSigma6 / (d2 * d2 * d2);
            }
        }
    }

    EnergyTerms e;
    e.harm = 0.5f * U_harm;
    e.lng = 0.5f * U_long;
    e.lat = 0.5f * U_lat;
    e.psi = 0.5f * U_psi;
    e.fi = 0.5f * U_fi;
    e.theta = 0.5f * U_theta;
    e.lj = 0.5f * U_lj;
    energies[p] = e;
}

// ---------------------------------------------------------------------------------------------
// Hybrid Taus random numbers (GPU Gems 3, ch. 37), one independent stream per slot.
// ---------------------------------------------------------------------------------------------
MD_INLINE md_uint md_taus_step(MD_THREAD md_uint& z, int S1, int S2, int S3, md_uint M) {
    const md_uint b = (((z << S1) ^ z) >> S2);
    z = (((z & M) << S3) ^ b);
    return z;
}
MD_INLINE md_uint md_lcg_step(MD_THREAD md_uint& z, md_uint A, md_uint C) {
    z = A * z + C;
    return z;
}
MD_INLINE md_uint md_hybrid_taus(MD_THREAD RngState& s) {
    return md_taus_step(s.x, 13, 19, 12, 4294967294u) ^ md_taus_step(s.y, 2, 25, 4, 4294967288u) ^
           md_taus_step(s.z, 3, 11, 17, 4294967280u) ^ md_lcg_step(s.w, 1664525u, 1013904223u);
}
MD_INLINE float md_uint_to_unit(md_uint u) {
    const md_uint bits = 0x3f800000u | (0x007fffffu & u);
    const float result = md_uint_as_float(bits) - 1.0f;
    return (result == 0.0f) ? 1.0e-8f : result;
}
// Four independent standard normal deviates (Box-Muller), advancing stream s.
MD_INLINE Float4 md_gaussian4(MD_THREAD RngState& s) {
    Float4 g;
    float rr = MD_SQRT(-2.0f * MD_LOG(md_uint_to_unit(md_hybrid_taus(s))));
    float th = 2.0f * MD_PI * md_uint_to_unit(md_hybrid_taus(s));
    g.x = rr * MD_SIN(th);
    g.y = rr * MD_COS(th);
    rr = MD_SQRT(-2.0f * MD_LOG(md_uint_to_unit(md_hybrid_taus(s))));
    th = 2.0f * MD_PI * md_uint_to_unit(md_hybrid_taus(s));
    g.z = rr * MD_SIN(th);
    g.w = rr * MD_COS(th);
    return g;
}

// Nucleotide Monte Carlo for the dimer whose alpha monomer is p (odd p return). Same rules as
// the original host code: a GTP dimer that was in the tube at the last two strides hydrolyses
// with probability MD_HYDRO_PROB; a GDP dimer that was out of the tube at both strides becomes
// GTP again. The random number comes from the dimer's own stream (the original used rand()).
MD_INLINE void md_hydrolyse(int p, MD_CONSTANT const DeviceParams& P, MD_DEVICE int* gtp,
                            MD_DEVICE const md_u8* extra, MD_DEVICE const int* onTubule,
                            MD_DEVICE const int* onTubulePrev, MD_DEVICE RngState* hydroRng) {
    if ((p % P.Ntot) & 1) return;
    if (extra[p]) return;
    if (gtp[p] == 1 && onTubule[p] * onTubulePrev[p] == 1) {
        RngState s = hydroRng[p];
        const float u = md_uint_to_unit(md_hybrid_taus(s));
        hydroRng[p] = s;
        if (u < MD_HYDRO_PROB) {
            gtp[p] = 0;
            gtp[p + 1] = 0;
        }
    } else if (gtp[p] == 0 && onTubule[p] == 0 && onTubulePrev[p] == 0) {
        gtp[p] = 1;
        gtp[p + 1] = 1;
    }
}

// Overdamped Langevin step of particle p with force fp, drawing noise from its two streams
// sx (translation) and sa (rotation), which the caller keeps (in registers on the GPU).
// Fixed and reservoir particles neither move nor draw random numbers.
template <typename CoordPtr>
MD_INLINE void md_integrate_with(int p, MD_CONSTANT const DeviceParams& P, CoordPtr r, Coord fp,
                                 MD_DEVICE const md_u8* fixed, MD_DEVICE const md_u8* extra,
                                 MD_THREAD RngState& sx, MD_THREAD RngState& sa) {
    if (fixed[p % P.Ntot] || extra[p]) return;
    Coord ri = r[p];
    const Float4 gx = md_gaussian4(sx);
    const Float4 ga = md_gaussian4(sa);
    const float mobR = P.dt / P.gammaR;
    const float mobT = P.dt / P.gammaTheta;
    const float noiseFrozen = P.varTheta * MD_SQRT(P.freezeTemp / P.alpha);

    ri.x += mobR * fp.x + P.varR * gx.x;
    ri.y += mobR * fp.y + P.varR * gx.y;
    ri.z += mobR * fp.z + P.varR * gx.z;
    // fi and psi are slowed down by the geometry factor alpha (see paper, Methods).
    ri.fi += mobT / P.alpha * fp.fi + noiseFrozen * ga.x;
    ri.psi += mobT / P.alpha * fp.psi + noiseFrozen * ga.y;
    ri.theta += mobT * fp.theta + P.varTheta * ga.z;
    r[p] = ri;
}

// Euler angles -> unit quaternion of M = Rz(psi) Ry(theta) Rx(fi), and back to the matrix.
// The GPU caches orientations as quaternions (16 bytes instead of 36 for a matrix).
MD_INLINE Float4 md_quat_from_euler(float fi, float theta, float psi) {
    const float cf = MD_COS(0.5f * fi), sf = MD_SIN(0.5f * fi);
    const float ct = MD_COS(0.5f * theta), st = MD_SIN(0.5f * theta);
    const float cp = MD_COS(0.5f * psi), sp = MD_SIN(0.5f * psi);
    Float4 q;  // (x, y, z, w)
    q.w = cp * ct * cf + sp * st * sf;
    q.x = cp * ct * sf - sp * st * cf;
    q.y = cp * st * cf + sp * ct * sf;
    q.z = sp * ct * cf - cp * st * sf;
    return q;
}
MD_INLINE M33 md_quat_to_m33(float x, float y, float z, float w) {
    return m33(v3(1.0f - 2.0f * (y * y + z * z), 2.0f * (x * y - w * z), 2.0f * (x * z + w * y)),
               v3(2.0f * (x * y + w * z), 1.0f - 2.0f * (x * x + z * z), 2.0f * (y * z - w * x)),
               v3(2.0f * (x * z - w * y), 2.0f * (y * z + w * x), 1.0f - 2.0f * (x * x + y * y)));
}
