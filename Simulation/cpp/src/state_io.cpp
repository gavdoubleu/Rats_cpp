#include "plague_rats/state_io.h"
#include <H5Cpp.h>
#include <yaml-cpp/yaml.h>
#include <stdexcept>
#include <string>
#include <algorithm>
#include <iterator>
#include <unordered_map>

namespace plague_rats {

// ── Compartment name → index ──────────────────────────────────────────────────

int compartment_index_from_name(const std::string& name) {
    // Fixed compartments
    static const std::unordered_map<std::string, int> fixed = {
        {"RS",  RS},  {"RI",  RI},  {"RR",  RR},
        {"HSS", HSS}, {"HES", HES}, {"HIS", HIS},
        {"HSI", HSI}, {"HEI", HEI}, {"HII", HII},
        {"HSR", HSR}, {"HER", HER}, {"HIR", HIR},
        {"FS",  FS},  {"FE",  FE},  {"FI",  FI},
    };

    auto it = fixed.find(name);
    if (it != fixed.end()) return it->second;

    // Old per-rat burden names: reject loudly so per-rat values are not
    // silently read as class totals.
    if (name.size() == 3 && name[0] == 'h') {
        const std::string renamed = "H" + name.substr(1);
        if (fixed.count(renamed))
            throw std::invalid_argument(
                "Compartment '" + name + "' renamed to '" + renamed
                + "'; hosted flea compartments now hold class totals, not per-rat burdens");
    }

    // Juvenile sub-stages: "J0".."J<N_JUV-1>"
    // Note: stoi parses the full suffix, so "J10" would parse correctly,
    // but is rejected by the bounds check when N_JUV < 10.
    if (name.size() >= 2 && name[0] == 'J' && std::isdigit(name[1])) {
        const int idx = std::stoi(name.substr(1));
        if (idx >= 0 && idx < N_JUV) return J_STAGE_0 + idx;
    }
    // Larval sub-stages: "L0".."L<N_LARV-1>"
    if (name.size() >= 2 && name[0] == 'L' && std::isdigit(name[1])) {
        const int idx = std::stoi(name.substr(1));
        if (idx >= 0 && idx < N_LARV) return L_STAGE_0 + idx;
    }

    throw std::invalid_argument("Unknown compartment name: " + name);
}

// Round-down entries name Erlang chains as a whole ("J", "L"); per-stage
// names are rejected because the chain total, not a stage, is the count.
static int round_down_index_from_name(const std::string& name) {
    if (name == "J") return J_STAGE_0;
    if (name == "L") return L_STAGE_0;
    if (name.size() >= 2 && (name[0] == 'J' || name[0] == 'L') && std::isdigit(name[1]))
        throw std::invalid_argument(
            "round_down_compartments: per-stage name '" + name + "' not allowed; use '"
            + name.substr(0, 1) + "' to round down the whole Erlang chain");
    return compartment_index_from_name(name);
}

// ── YAML loading ──────────────────────────────────────────────────────────────

static float get_float(const YAML::Node& node, const char* key, float default_val) {
    return node[key] ? node[key].as<float>() : default_val;
}

SimConfig load_sim_config(const std::string& yaml_path) {
    YAML::Node root = YAML::LoadFile(yaml_path);
    SimConfig cfg;

    // simulation
    if (root["simulation"]) {
        const auto& s = root["simulation"];
        cfg.t_end = get_float(s, "t_end", cfg.t_end);
        cfg.dt    = get_float(s, "dt",    cfg.dt);
        if (s["integrator"]) cfg.integrator = s["integrator"].as<std::string>();
    }

    // input paths
    if (root["input"]) {
        const auto& inp = root["input"];
        if (inp["graph_h5"])          cfg.graph_h5          = inp["graph_h5"].as<std::string>();
        if (inp["initial_state_h5"])  cfg.initial_state_h5  = inp["initial_state_h5"].as<std::string>();
    }

    // output
    if (root["output"]) {
        const auto& out = root["output"];
        if (out["directory"])               cfg.output_directory         = out["directory"].as<std::string>();
        if (out["output_file"])             cfg.output_file              = out["output_file"].as<std::string>();
        cfg.snapshot_interval_days = get_float(out, "snapshot_interval_days", cfg.snapshot_interval_days);
        cfg.flush_interval_days    = get_float(out, "flush_interval_days",    cfg.flush_interval_days);
        cfg.aggregation_cell_size_m = get_float(out, "aggregation_cell_size_m", cfg.aggregation_cell_size_m);
        if (out["compartments"]) {
            for (const auto& node : out["compartments"]) {
                const std::string cname = node.as<std::string>();
                cfg.output_compartment_names.push_back(cname);
                cfg.output_compartment_indices.push_back(compartment_index_from_name(cname));
            }
        }
    }

    // ode_params
    if (root["ode_params"]) {
        const auto& p = root["ode_params"];
        OdeParams& o = cfg.params;
        auto gf = [&](const char* k, float d) { return get_float(p, k, d); };

        o.flea_bite_transmission_rate     = gf("flea_bite_transmission_rate",     o.flea_bite_transmission_rate);
        o.flea_exposure_rate              = gf("flea_exposure_rate",              o.flea_exposure_rate);
        o.rat_recovery_rate               = gf("rat_recovery_rate",               o.rat_recovery_rate);
        o.rat_waning_immunity_rate        = gf("rat_waning_immunity_rate",        o.rat_waning_immunity_rate);
        o.rat_death_rate                  = gf("rat_death_rate",                  o.rat_death_rate);
        o.rat_birth_rate                  = gf("rat_birth_rate",                  o.rat_birth_rate);
        o.rat_natural_death_rate          = gf("rat_natural_death_rate",          o.rat_natural_death_rate);
        o.rat_carrying_capacity           = gf("rat_carrying_capacity",           o.rat_carrying_capacity);
        o.rat_maturation_rate             = gf("rat_maturation_rate",             o.rat_maturation_rate);
        o.flea_detachment_rate            = gf("flea_detachment_rate",            o.flea_detachment_rate);
        o.flea_attachment_rate            = gf("flea_attachment_rate",            o.flea_attachment_rate);
        o.infectious_flea_attachment_rate = gf("infectious_flea_attachment_rate", o.infectious_flea_attachment_rate);
        o.flea_attachment_half_saturation = gf("flea_attachment_half_saturation", o.flea_attachment_half_saturation);
        o.flea_progression_rate           = gf("flea_progression_rate",           o.flea_progression_rate);
        o.infectious_flea_death_rate      = gf("infectious_flea_death_rate",      o.infectious_flea_death_rate);
        o.flea_immune_response_rate       = gf("flea_immune_response_rate",       o.flea_immune_response_rate);
        o.flea_birth_rate                 = gf("flea_birth_rate",                 o.flea_birth_rate);
        o.larval_maturation_rate          = gf("larval_maturation_rate",          o.larval_maturation_rate);
        o.larval_death_rate               = gf("larval_death_rate",               o.larval_death_rate);
        o.larval_competition_rate         = gf("larval_competition_rate",         o.larval_competition_rate);
        o.fleas_per_rat                   = gf("fleas_per_rat",                   o.fleas_per_rat);
        o.free_flea_death_rate            = gf("free_flea_death_rate",            o.free_flea_death_rate);
        o.modifier_cross_node             = gf("modifier_cross_node",             o.modifier_cross_node);

        o.rat_birth_seasonality_amplitude              = gf("rat_birth_seasonality_amplitude",              o.rat_birth_seasonality_amplitude);
        o.rat_birth_seasonality_phase                  = gf("rat_birth_seasonality_phase",                  o.rat_birth_seasonality_phase);
        o.flea_birth_seasonality_amplitude             = gf("flea_birth_seasonality_amplitude",             o.flea_birth_seasonality_amplitude);
        o.flea_birth_seasonality_phase                 = gf("flea_birth_seasonality_phase",                 o.flea_birth_seasonality_phase);
        o.larval_competition_seasonality_amplitude     = gf("larval_competition_seasonality_amplitude",     o.larval_competition_seasonality_amplitude);
        o.larval_competition_seasonality_phase         = gf("larval_competition_seasonality_phase",         o.larval_competition_seasonality_phase);
        o.rat_natural_death_seasonality_amplitude      = gf("rat_natural_death_seasonality_amplitude",      o.rat_natural_death_seasonality_amplitude);
        o.rat_natural_death_seasonality_phase          = gf("rat_natural_death_seasonality_phase",          o.rat_natural_death_seasonality_phase);
        o.free_flea_death_seasonality_amplitude        = gf("free_flea_death_seasonality_amplitude",        o.free_flea_death_seasonality_amplitude);
        o.free_flea_death_seasonality_phase            = gf("free_flea_death_seasonality_phase",            o.free_flea_death_seasonality_phase);
        o.infectious_flea_death_seasonality_amplitude  = gf("infectious_flea_death_seasonality_amplitude",  o.infectious_flea_death_seasonality_amplitude);
        o.infectious_flea_death_seasonality_phase      = gf("infectious_flea_death_seasonality_phase",      o.infectious_flea_death_seasonality_phase);
        o.larval_death_seasonality_amplitude           = gf("larval_death_seasonality_amplitude",           o.larval_death_seasonality_amplitude);
        o.larval_death_seasonality_phase               = gf("larval_death_seasonality_phase",               o.larval_death_seasonality_phase);
    }

    // stochastic flea infection
    if (root["simulation"]) {
        const auto& s = root["simulation"];
        if (s["stochastic_flea_infection"])
            cfg.stochastic_flea_infection = s["stochastic_flea_infection"].as<bool>();
        if (s["rng_seed"])
            cfg.rng_seed = s["rng_seed"].as<uint64_t>();
    }

    // round-down extinction
    if (root["round_down_compartments"]) {
        const float threshold = root["rounding_down_threshold"]
                                    ? root["rounding_down_threshold"].as<float>()
                                    : 1.0f;
        std::vector<int> indices;
        std::unordered_map<int, std::vector<int>> cascade_map;
        for (const auto& node : root["round_down_compartments"]) {
            int idx;
            if (node.IsScalar()) {
                idx = round_down_index_from_name(node.as<std::string>());
            } else {
                idx = round_down_index_from_name(node["name"].as<std::string>());
                if (node["cascades_to"])
                    for (const auto& c : node["cascades_to"])
                        cascade_map[idx].push_back(
                            compartment_index_from_name(c.as<std::string>()));
            }
            indices.push_back(idx);
        }
        cfg.round_down_cfg = build_round_down_config(indices, threshold, cascade_map);
    }

    // Rat seed
    if (root["rat_seed"]) {
        // All-or-nothing: every field required, no defaults, no unknown keys.
        const auto& r = root["rat_seed"];
        static const char* const fields[] = {
            "day", "nodes", "infected_rats", "hosted_infectious_fleas", "free_infectious_fleas"};
        for (const auto& kv : r) {
            const std::string key = kv.first.as<std::string>();
            if (std::find(std::begin(fields), std::end(fields), key) == std::end(fields))
                throw std::invalid_argument("rat_seed: unknown field '" + key + "'");
        }
        for (const char* f : fields)
            if (!r[f])
                throw std::invalid_argument(std::string("rat_seed: missing field '") + f + "'");
        RatSeed seed;
        seed.day                     = r["day"].as<float>();
        seed.nodes                   = r["nodes"].as<std::vector<int>>();
        seed.infected_rats           = r["infected_rats"].as<float>();
        seed.hosted_infectious_fleas = r["hosted_infectious_fleas"].as<float>();
        seed.free_infectious_fleas   = r["free_infectious_fleas"].as<float>();
        cfg.rat_seed = seed;
    }

    return cfg;
}

// ── HDF5 initial state ────────────────────────────────────────────────────────

std::vector<float> load_initial_state_hdf5(const std::string& h5_path, int n_nodes) {
    H5::H5File file(h5_path, H5F_ACC_RDONLY);
    H5::DataSet ds = file.openDataSet("/initial_state");

    hsize_t dims[2];
    const int rank = ds.getSpace().getSimpleExtentDims(dims);
    if (rank != 2 || static_cast<int>(dims[0]) != n_nodes || static_cast<int>(dims[1]) != N_COMPS)
        throw std::runtime_error("initial_state shape mismatch: expected ["
            + std::to_string(n_nodes) + ", " + std::to_string(N_COMPS) + "]");

    std::vector<float> state(n_nodes * N_COMPS);
    ds.read(state.data(), H5::PredType::NATIVE_FLOAT);
    return state;
}

void write_initial_state_hdf5(const std::string& h5_path,
                               const float* state,
                               int n_nodes) {
    H5::H5File file(h5_path, H5F_ACC_TRUNC);
    hsize_t dims[2] = {static_cast<hsize_t>(n_nodes),
                       static_cast<hsize_t>(N_COMPS)};
    H5::DataSpace dsp(2, dims);
    H5::DataSet ds = file.createDataSet("/initial_state",
                                        H5::PredType::NATIVE_FLOAT, dsp);
    ds.write(state, H5::PredType::NATIVE_FLOAT);
}

}  // namespace plague_rats
