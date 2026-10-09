#pragma once
#include "plague_rats/ode_params.h"
#include <string>
#include <unordered_map>
#include <vector>

namespace plague_rats {

struct IcConfig {
    float rats_per_node      = 25.0f;  // total rats (adults + juveniles) at t=0
    float fleas_per_rat_init = 4.0f;   // susceptible fleas per adult rat; HSY = this x RY
    int   seed_node          = 0;      // node where infection is seeded
    float seed_infected_frac = 0.01f;  // fraction of adults infected at seed node

    // Compartment values to set at the seed node after DFE (by compartment index).
    // If RI or RR are overridden without RS, RS is adjusted to conserve total adults.
    std::unordered_map<int, float> seed_overrides;
};

/// Load IcConfig from a YAML file (rats_per_node, fleas_per_rat,
/// seed_infected_frac, seed_compartments map).
IcConfig load_ic_config(const std::string& yaml_path);

/// Generate a disease-free equilibrium (DFE) initial state for n_nodes nodes.
/// Returns flat float[n_nodes * N_COMPS], row-major.
std::vector<float> generate_dfe_initial_state(int              n_nodes,
                                               const OdeParams& params,
                                               const IcConfig&  ic_cfg);

}  // namespace plague_rats
