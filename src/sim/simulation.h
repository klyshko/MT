// simulation.h - the time-stepping loop.
#pragma once

#include <vector>

#include "backend/backend.h"
#include "core/parameters.h"
#include "core/topology.h"
#include "io/trajectory.h"

// Runs par.steps Langevin steps. On return, r holds the final coordinates.
void runSimulation(Parameters& par, Topology& top, std::vector<Coord>& r, Backend& backend,
                   TrajectoryWriter& out);
