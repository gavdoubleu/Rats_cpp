#pragma once
#include "plague_rats/ode_params.h"
#include <vector>

namespace plague_rats {

struct IcConfig {
    float rats_per_node      = 25.0f;  // total rats (adults + juveniles) at t=0
    float fleas_per_rat_init = 4.0f;   // initial susceptible flea burden on every rat class
    int   seed_node          = 0;      // node where infection is seeded
    float seed_infected_frac = 0.01f;  // fraction of adults infected at seed node
};

/// Generate a disease-free equilibrium (DFE) initial state for n_nodes nodes.
/// Uses the same analytic formulas as the Python notebook (Cell 10).
/// Returns flat float[n_nodes * N_COMPS], row-major.
std::vector<float> generate_dfe_initial_state(int              n_nodes,
                                               const OdeParams& params,
                                               const IcConfig&  ic_cfg);

}  // namespace plague_rats
