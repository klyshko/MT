#include "sim/observables.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>

// Minimum distance between a newly inserted monomer and any particle already in the box (nm).
#define MD_INSERT_CLEARANCE 8.0f

std::vector<int> measureTubeLength(const Parameters& par, const SharedView& view, long long step) {
    if (step == 0) fclose(fopen("mt_len.dat", "w"));
    std::vector<int> count(par.Ntr, 0);
    for (int traj = 0; traj < par.Ntr; traj++) {
        int sum = 0;
        for (int p = traj * par.Ntot; p < (traj + 1) * par.Ntot; p++) {
            const Coord& c = view.r[p];
            const float rad = std::sqrt(c.x * c.x + c.y * c.y);
            const bool inTube = rad < MD_R_MT + MD_R_THRES && rad > 1.0f &&
                                std::cos(c.theta) > std::cos(MD_ANG_THRES);
            view.onTubule[p] = inTube ? 1 : 0;
            sum += inTube;
        }
        count[traj] = sum;
        printf("tubule[%d]: %d\n", traj, sum);
    }
    FILE* f = fopen("mt_len.dat", "a");
    fprintf(f, "%lld\t", step);
    for (int traj = 0; traj < par.Ntr; traj++)
        fprintf(f, "%f\t", 2.0f * MD_R_MON * static_cast<float>(count[traj]) / MD_PF_NUMBER);
    fprintf(f, "\n");
    fclose(f);
    return count;
}

void printGdpCount(const Parameters& par, const SharedView& view) {
    printf("GDP dimers:");
    for (int tr = 0; tr < par.Ntr; tr++) {
        int n = 0;
        for (int i = 0; i < par.Ntot; i += 2) {
            const int p = i + tr * par.Ntot;
            n += (view.gtp[p] == 0 && !view.extra[p]) ? 1 : 0;
        }
        printf(" %d", n);
    }
    printf("\n");
}

bool maintainConcentration(const Parameters& par, const Topology& top, const SharedView& view,
                           const std::vector<int>& tubeCount) {
    bool inserted = false;
    const int N = par.Ntot;
    for (int tr = 0; tr < par.Ntr; tr++) {
        int numExtra = 0;
        for (int i = 0; i < N; i++) numExtra += view.extra[i + tr * N] ? 1 : 0;
        const float volume = 3.14f * par.repR * par.repR * par.zs[tr];
        int freeDimers = (N - tubeCount[tr] - numExtra) / 2;

        // 1 uM = 6e-7 dimers / nm^3
        while (1.0e7 * freeDimers / 6.0 < par.conc * volume) {
            for (int i = 0; i < N; i += 2) {
                const int p = i + tr * N;
                if (!(view.extra[p] && top.monType[i] == 0)) continue;
                view.extra[p] = 0;
                view.extra[p + 1] = 0;
                float x, y, z;
                if (par.insertInBox) {
                    // Uniform random place inside the box with both monomers at least
                    // MD_INSERT_CLEARANCE from every particle already there.
                    const float rmax = par.repR - MD_INSERT_CLEARANCE;
                    const float zlo = par.repLeftBorder + MD_INSERT_CLEARANCE;
                    const float zhi = par.repLeftBorder + par.zs[tr] - 2 * MD_R_MON -
                                      MD_INSERT_CLEARANCE;
                    for (int attempt = 0;; attempt++) {
                        do {
                            x = rmax * (2.0f * rand() / RAND_MAX - 1.0f);
                            y = rmax * (2.0f * rand() / RAND_MAX - 1.0f);
                        } while (x * x + y * y > rmax * rmax);
                        z = zlo + (zhi - zlo) * rand() / RAND_MAX;
                        bool clear = true;
                        for (int j = 0; j < N && clear; j++) {
                            const int q = j + tr * N;
                            if (view.extra[q] || q == p || q == p + 1) continue;
                            const float dx = view.r[q].x - x, dy = view.r[q].y - y;
                            const float dz1 = view.r[q].z - z, dz2 = dz1 - 2 * MD_R_MON;
                            const float c2 = MD_INSERT_CLEARANCE * MD_INSERT_CLEARANCE;
                            clear = dx * dx + dy * dy + std::fmin(dz1 * dz1, dz2 * dz2) >= c2;
                        }
                        if (clear) break;
                        if (attempt > 10000) {
                            printf("No free place to insert a dimer in trajectory[%d]\n", tr);
                            break;
                        }
                    }
                } else {
                    do {  // uniform point in the cylinder cross-section
                        x = par.repR - 2 * (rand() % static_cast<int>(par.repR));
                        y = par.repR - 2 * (rand() % static_cast<int>(par.repR));
                    } while (x * x + y * y > par.repR * par.repR);
                    z = par.zs[tr] + par.repLeftBorder + 3 * 2 * MD_R_MON;
                }
                printf("New x,y coordinates for extra particle: %f  %f index: %d\n", x, y, p);
                numExtra -= 2;
                view.r[p].x = x;
                view.r[p].y = y;
                view.r[p].z = z;
                view.r[p + 1].x = x;
                view.r[p + 1].y = y;
                view.r[p + 1].z = z + 2 * MD_R_MON;
                inserted = true;
                break;
            }
            freeDimers += 1;
            if (numExtra == 0) {
                printf("No more extra particles for trajectory[%d]!\n", tr);
                break;
            }
        }
        printf(
            "Concentration for tajectory[%d]: %f [muMole / L],\t %f [Dimers / nm^3],\t %d "
            "[Dimers / Volume],\t  Volume: %f [nm^3]\n",
            tr, 1.0e7 * freeDimers / (6.0 * volume), freeDimers / volume, freeDimers, volume);
    }
    return inserted;
}

void printEnergies(const Parameters& par, const SharedView& view) {
    for (int tr = 0; tr < par.Ntr; tr++) {
        double e[7] = {0, 0, 0, 0, 0, 0, 0};
        for (int i = 0; i < par.Ntot; i++) {
            const EnergyTerms& t = view.energies[i + par.Ntot * tr];
            e[0] += t.harm;
            e[1] += t.lng;
            e[2] += t.lat;
            e[3] += t.psi;
            e[4] += t.fi;
            e[5] += t.theta;
            e[6] += t.lj;
        }
        if (!std::isfinite(e[0]) || !std::isfinite(e[1]) || !std::isfinite(e[2]) ||
            !std::isfinite(e[6]))
            printf("Some energy in %d trajectory is NaN. NOT Exit program\n", tr);
        printf("Energies[%d]:\t%f\t%f\t%f\t%f\t%f\t%f\t%f\n", tr, e[0], e[1], e[2], e[3], e[4],
               e[5], e[6]);
    }
}

void printForces(const Parameters& par, const SharedView& view) {
    for (int tr = 0; tr < par.Ntr; tr++) {
        double sx = 0, sy = 0, sz = 0;
        for (int p = tr * par.Ntot; p < (tr + 1) * par.Ntot; p++) {
            sx += view.f[p].x;
            sy += view.f[p].y;
            sz += view.f[p].z;
        }
        printf("SF for %d traj %.16f\n", tr, std::sqrt(sx * sx + sy * sy + sz * sz));
    }
    for (int p = 0; p < par.Ntot * par.Ntr; p++) {
        printf("Force[%d].theta = %f, fi = %f, psi = %f\n", p, view.f[p].theta, view.f[p].fi,
               view.f[p].psi);
        printf("Angle[%d].theta = %f, fi = %f, psi = %f\n", p, view.r[p].theta, view.r[p].fi,
               view.r[p].psi);
    }
}
