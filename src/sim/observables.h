// observables.h - host-side analysis and Monte Carlo steps run between GPU batches.
// All functions read/write backend memory through SharedView; call Backend::synchronize() first.
#pragma once

#include <vector>

#include "backend/backend.h"
#include "core/parameters.h"
#include "core/topology.h"

// Marks particles that belong to the tube (radius and tilt criteria), stores the result in
// view.onTubule and returns the count per trajectory. Appends lengths (nm) to mt_len.dat.
std::vector<int> measureTubeLength(const Parameters& par, const SharedView& view, long long step);

// GTP -> GDP Monte Carlo (2% per attempt for dimers in the tube at two consecutive strides) and
// instant GDP -> GTP exchange for dimers that left the tube.
void hydrolyse(const Parameters& par, const Topology& top, const SharedView& view);

// Re-activates reservoir dimers at the top of the box until the free-tubulin concentration is
// back at par.conc. Returns true if any particle was inserted.
bool maintainConcentration(const Parameters& par, const Topology& top, const SharedView& view,
                           const std::vector<int>& tubeCount);

void printEnergies(const Parameters& par, const SharedView& view);
void printForces(const Parameters& par, const SharedView& view);
