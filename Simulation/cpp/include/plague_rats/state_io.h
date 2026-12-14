#pragma once
#include "plague_rats/ode_params.h"
#include "plague_rats/compartments.h"
#include "plague_rats/round_down_config.h"
#include "plague_rats/rat_seed.h"
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace plague_rats {

// ── Simulation configuration loaded from YAML ─────────────────────────────────
struct SimConfig {
    // simulation
    float       t_end      = 365.0f;
    float       dt         = 0.5f;
    std::string integrator = "euler";  // "euler" or "rk4"

    // input paths
    std::string graph_h5;
    std::string initial_state_h5;

    // output
    std::string output_directory  = "results/";
    std::string output_file       = "state.bin";
    float snapshot_interval_days  = 1.0f;
    float flush_interval_days     = 7.0f;
    std::vector<int>         output_compartment_indices;  // indices into [0, N_COMPS)
    std::vector<std::string> output_compartment_names;
    // >0 enables spatial aggregation: nodes are binned into a square grid of
    // this cell size (metres) before compartments are summed and written.
    // 0 (default) writes one row per node, unaggregated.
    float aggregation_cell_size_m = 0.0f;

    // ODE params
    OdeParams params;

    // Round-down extinction (built from round_down_compartments + rounding_down_threshold)
    RoundDownConfig round_down_cfg;

    // Stochastic FS→FE contact process (tau-leaping; disabled by default)
    bool     stochastic_flea_infection = false;
    uint64_t rng_seed                  = 42;

    // Rat seed (optional `rat_seed:` block, all fields required when present)
    std::optional<RatSeed> rat_seed;
};

/// Map a compartment name string to its flat index.
/// Supports: "RS","RI","RR", "HSS".."HIR", "FS","FE","FI",
///           "J0".."J<N_JUV-1>",
///           "L0".."L<N_LARV-1>"
/// Throws std::invalid_argument on unknown name.
int compartment_index_from_name(const std::string& name);

/// Load full SimConfig (params + simulation settings) from a YAML file.
SimConfig load_sim_config(const std::string& yaml_path);

/// Load initial state from HDF5 file.
/// Dataset path: /initial_state, shape [n_nodes, N_COMPS], dtype float32.
/// Returns flat vector of size n_nodes * N_COMPS (row-major).
std::vector<float> load_initial_state_hdf5(const std::string& h5_path, int n_nodes);

/// Write initial state to HDF5 file (used by notebook via a helper script, documented here).
/// Dataset path: /initial_state, shape [n_nodes, N_COMPS], dtype float32.
void write_initial_state_hdf5(const std::string& h5_path,
                               const float* state,
                               int n_nodes);

}  // namespace plague_rats
