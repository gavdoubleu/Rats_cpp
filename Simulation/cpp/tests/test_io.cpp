#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "plague_rats/state_io.h"
#include "plague_rats/network.h"
#include "plague_rats/output_writer.h"
#include "plague_rats/compartments.h"
#include <cstring>
#include <cmath>
#include <fstream>
#include <filesystem>

using namespace plague_rats;
namespace fs = std::filesystem;

// ── Helpers ───────────────────────────────────────────────────────────────────

static std::string tmp_path(const std::string& name) {
    return (fs::temp_directory_path() / ("plague_rats_test_" + name)).string();
}

// Write a minimal run.yaml to a temp file and return its path.
static std::string write_test_yaml(float rat_death_rate_override = 0.15f) {
    const std::string path = tmp_path("run.yaml");
    std::ofstream f(path);
    f << "model:\n"
      << "  n_juvenile_stages: " << N_JUV  << "\n"
      << "  n_larval_stages: "   << N_LARV << "\n"
      << "simulation:\n"
      << "  t_end: 365.0\n"
      << "  dt: 0.5\n"
      << "input:\n"
      << "  graph_h5: dummy.h5\n"
      << "  initial_state_h5: dummy_ic.h5\n"
      << "output:\n"
      << "  directory: results/\n"
      << "  output_file: state.bin\n"
      << "  snapshot_interval_days: 1.0\n"
      << "  flush_interval_days: 7.0\n"
      << "  compartments: [RS, RI, RR, FS, FE, FI]\n"
      << "ode_params:\n"
      << "  flea_bite_transmission_rate: 0.70\n"
      << "  flea_exposure_rate: 0.30\n"
      << "  rat_recovery_rate: 0.015\n"
      << "  rat_waning_immunity_rate: 0.00737\n"
      << "  rat_death_rate: " << rat_death_rate_override << "\n"
      << "  rat_birth_rate: 0.088\n"
      << "  rat_natural_death_rate: 0.007\n"
      << "  rat_carrying_capacity: 35.0\n"
      << "  rat_maturation_rate: 0.05\n"
      << "  flea_detachment_rate: 2.00\n"
      << "  flea_attachment_rate: 0.50\n"
      << "  infectious_flea_attachment_rate: 1.875\n"
      << "  flea_attachment_half_saturation: 8.75\n"
      << "  flea_progression_rate: 0.25\n"
      << "  infectious_flea_death_rate: 0.10\n"
      << "  flea_immune_response_rate: 0.02\n"
      << "  flea_birth_rate: 0.50\n"
      << "  larval_maturation_rate: 0.07\n"
      << "  larval_death_rate: 0.10\n"
      << "  larval_competition_rate: 0.50\n"
      << "  fleas_per_rat: 10.0\n"
      << "  free_flea_death_rate: 0.014\n"
      << "  modifier_cross_node: 0.02\n"
      << "  rat_birth_seasonality_amplitude: 0.3\n"
      << "  rat_birth_seasonality_phase: 0.0\n"
      << "  flea_birth_seasonality_amplitude: 0.3\n"
      << "  flea_birth_seasonality_phase: 36.5\n"
      << "  larval_competition_seasonality_amplitude: 0.3\n"
      << "  larval_competition_seasonality_phase: 219.0\n"
      << "  rat_natural_death_seasonality_amplitude: 0.3\n"
      << "  rat_natural_death_seasonality_phase: 182.5\n"
      << "  free_flea_death_seasonality_amplitude: 0.3\n"
      << "  free_flea_death_seasonality_phase: 219.0\n"
      << "  infectious_flea_death_seasonality_amplitude: 0.0\n"
      << "  infectious_flea_death_seasonality_phase: 0.0\n"
      << "  larval_death_seasonality_amplitude: 0.0\n"
      << "  larval_death_seasonality_phase: 0.0\n";
    return path;
}


// ── Slice 3.1: YAML param loader ──────────────────────────────────────────────

TEST_CASE("Slice 3.1: load_sim_config round-trips all ODE params from YAML") {
    const std::string yaml_path = write_test_yaml(0.99f);
    SimConfig cfg = load_sim_config(yaml_path);

    CHECK(cfg.dt    == doctest::Approx(0.5f).epsilon(1e-6f));
    CHECK(cfg.t_end == doctest::Approx(365.0f).epsilon(1e-6f));
    CHECK(cfg.n_juvenile_stages == N_JUV);
    CHECK(cfg.n_larval_stages   == N_LARV);

    CHECK(cfg.params.flea_bite_transmission_rate     == doctest::Approx(0.70f).epsilon(1e-6f));
    CHECK(cfg.params.flea_exposure_rate              == doctest::Approx(0.30f).epsilon(1e-6f));
    CHECK(cfg.params.rat_death_rate                  == doctest::Approx(0.99f).epsilon(1e-6f));
    CHECK(cfg.params.rat_birth_seasonality_amplitude == doctest::Approx(0.3f).epsilon(1e-6f));
    CHECK(cfg.params.flea_birth_seasonality_phase    == doctest::Approx(36.5f).epsilon(1e-6f));

    CHECK(cfg.output_compartment_names.size() == 6);
    CHECK(cfg.output_compartment_indices[0] == RS);
    CHECK(cfg.output_compartment_indices[1] == RI);
    CHECK(cfg.output_compartment_indices[2] == RR);
    CHECK(cfg.output_compartment_indices[3] == FS);
    CHECK(cfg.output_compartment_indices[4] == FE);
    CHECK(cfg.output_compartment_indices[5] == FI);

    fs::remove(yaml_path);
}

TEST_CASE("Slice 3.1: compartment_index_from_name maps all fixed and dynamic names correctly") {
    CHECK(compartment_index_from_name("RS")  == RS);
    CHECK(compartment_index_from_name("RI")  == RI);
    CHECK(compartment_index_from_name("FS")  == FS);
    CHECK(compartment_index_from_name("FI")  == FI);
    CHECK(compartment_index_from_name("hSJ") == hSJ);
    CHECK(compartment_index_from_name("J0")  == J_STAGE_0 + 0);
    CHECK(compartment_index_from_name("J3")  == J_STAGE_0 + 3);
    CHECK(compartment_index_from_name("L0")  == L_STAGE_0 + 0);
    CHECK(compartment_index_from_name("L3")  == L_STAGE_0 + 3);
    CHECK_THROWS(compartment_index_from_name("BOGUS"));
}

TEST_CASE("Slice 3.1: mismatched n_juvenile_stages in YAML throws") {
    const std::string path = tmp_path("bad_model.yaml");
    {
        std::ofstream f(path);
        f << "model:\n  n_juvenile_stages: 99\n  n_larval_stages: " << N_LARV << "\n";
    }
    CHECK_THROWS(load_sim_config(path));
    fs::remove(path);
}


// ── Slice 3.2: HDF5 graph loader ──────────────────────────────────────────────

TEST_CASE("Slice 3.2: load_graph_from_hdf5 reads rat_ode_medieval.h5 with correct dimensions") {
    const std::string h5_path = MEDIEVAL_H5_PATH;
    if (!fs::exists(h5_path)) {
        MESSAGE("Skipping graph loader test: " << h5_path << " not found");
        return;
    }

    GraphData g = load_graph_from_hdf5(h5_path);

    CHECK(g.n_nodes == 964841);
    CHECK(static_cast<int>(g.row_ptr.size()) == g.n_nodes + 1);
    CHECK(static_cast<int>(g.col_idx.size()) == 2092496);
    CHECK(static_cast<int>(g.weights.size()) == 2092496);
    // row_ptr must be monotonically non-decreasing
    for (int i = 0; i < g.n_nodes; ++i)
        CHECK(g.row_ptr[i] <= g.row_ptr[i + 1]);
}


// ── Slice 3.3: HDF5 initial state round-trip ──────────────────────────────────

TEST_CASE("Slice 3.3: write then load initial state HDF5 round-trips values exactly") {
    constexpr int n_nodes = 5;
    float original[n_nodes * N_COMPS];
    for (int i = 0; i < n_nodes * N_COMPS; ++i)
        original[i] = static_cast<float>(i) * 0.1f;

    const std::string h5_path = tmp_path("initial_state.h5");
    write_initial_state_hdf5(h5_path, original, n_nodes);

    auto loaded = load_initial_state_hdf5(h5_path, n_nodes);
    REQUIRE(static_cast<int>(loaded.size()) == n_nodes * N_COMPS);
    for (int i = 0; i < n_nodes * N_COMPS; ++i)
        CHECK(loaded[i] == doctest::Approx(original[i]).epsilon(1e-7f));

    fs::remove(h5_path);
}

TEST_CASE("Slice 3.3: load_initial_state_hdf5 throws on shape mismatch") {
    constexpr int n_nodes = 3;
    float dummy[n_nodes * N_COMPS] = {};
    const std::string h5_path = tmp_path("ic_mismatch.h5");
    write_initial_state_hdf5(h5_path, dummy, n_nodes);
    CHECK_THROWS(load_initial_state_hdf5(h5_path, n_nodes + 1));  // wrong n_nodes
    fs::remove(h5_path);
}


// ── Slice 3.4: SnapshotWriter output file size and content ────────────────────

TEST_CASE("Slice 3.4: SnapshotWriter produces correct file size for known run") {
    // 10 Euler steps, dt=0.5, snapshot every 1.0 day → every 2 steps
    // t_end=5.0 → snapshots at t=0,1,2,3,4,5 → 6 snapshots
    constexpr int   n_nodes        = 3;
    constexpr float dt             = 0.5f;
    constexpr float t_end          = 5.0f;
    constexpr float snap_interval  = 1.0f;
    constexpr float flush_interval = 10.0f;  // never flushes mid-run
    const std::vector<int>         comp_idx   = {RS, RI, RR};
    const std::vector<std::string> comp_names = {"RS", "RI", "RR"};
    constexpr int n_out_comps = 3;

    const std::string bin_path  = tmp_path("test_state.bin");
    const std::string meta_path = tmp_path("test_state_meta.yaml");

    {
        SnapshotWriter writer(bin_path, meta_path, n_nodes,
                              comp_idx, comp_names,
                              snap_interval, flush_interval, t_end, dt);

        // Dummy state: all compartments = step index
        float state[n_nodes * N_COMPS];
        const int n_steps = static_cast<int>(std::round(t_end / dt));
        for (int step = 0; step <= n_steps; ++step) {
            std::fill(state, state + n_nodes * N_COMPS, static_cast<float>(step));
            writer.maybe_record(state, step * dt);
        }
        // Destructor flushes remaining buffer and writes meta YAML
    }

    const int expected_snapshots = static_cast<int>(std::round(t_end / snap_interval)) + 1; // 11
    const long expected_bytes = static_cast<long>(expected_snapshots)
                              * n_nodes * n_out_comps * sizeof(float);

    const long actual_bytes = static_cast<long>(fs::file_size(bin_path));
    CHECK(actual_bytes == expected_bytes);

    // Verify first snapshot (t=0): all output comps should equal 0
    std::ifstream f(bin_path, std::ios::binary);
    std::vector<float> snap0(n_nodes * n_out_comps);
    f.read(reinterpret_cast<char*>(snap0.data()), snap0.size() * sizeof(float));
    for (float v : snap0) CHECK(v == doctest::Approx(0.0f).epsilon(1e-7f));

    // Verify second snapshot (t=1, step=2): all output comps should equal 2
    const long snap1_offset = static_cast<long>(n_nodes * n_out_comps) * sizeof(float);
    f.seekg(snap1_offset);
    std::vector<float> snap1(n_nodes * n_out_comps);
    f.read(reinterpret_cast<char*>(snap1.data()), snap1.size() * sizeof(float));
    for (float v : snap1) CHECK(v == doctest::Approx(2.0f).epsilon(1e-7f));

    // Verify meta YAML was written
    CHECK(fs::exists(meta_path));

    fs::remove(bin_path);
    fs::remove(meta_path);
}

TEST_CASE("Slice 3.4: SnapshotWriter flushes in multiple batches correctly") {
    constexpr int   n_nodes        = 2;
    constexpr float dt             = 1.0f;
    constexpr float t_end          = 20.0f;
    constexpr float snap_interval  = 1.0f;
    constexpr float flush_interval = 5.0f;  // flush every 5 snapshots
    const std::vector<int>         comp_idx   = {RS};
    const std::vector<std::string> comp_names = {"RS"};

    const std::string bin_path  = tmp_path("multi_flush.bin");
    const std::string meta_path = tmp_path("multi_flush_meta.yaml");

    {
        SnapshotWriter writer(bin_path, meta_path, n_nodes,
                              comp_idx, comp_names,
                              snap_interval, flush_interval, t_end, dt);

        float state[n_nodes * N_COMPS] = {};
        const int n_steps = static_cast<int>(t_end);
        for (int step = 0; step <= n_steps; ++step) {
            for (int n = 0; n < n_nodes; ++n)
                state[n * N_COMPS + RS] = static_cast<float>(step);
            writer.maybe_record(state, static_cast<float>(step));
        }
    }

    const int expected_snapshots = 21;  // t=0..20 inclusive
    const long expected_bytes = static_cast<long>(expected_snapshots) * n_nodes * 1 * sizeof(float);
    CHECK(static_cast<long>(fs::file_size(bin_path)) == expected_bytes);

    fs::remove(bin_path);
    fs::remove(meta_path);
}
