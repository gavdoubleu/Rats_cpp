#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "plague_rats/state_io.h"
#include "plague_rats/network.h"
#include "plague_rats/output_writer.h"
#include "plague_rats/spatial_binning.h"
#include "plague_rats/compartments.h"
#include <cstring>
#include <cmath>
#include <fstream>
#include <sstream>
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
    // Dynamic sub-stages: test first and last valid index for compiled N_JUV / N_LARV
    CHECK(compartment_index_from_name("J0") == J_STAGE_0);
    CHECK(compartment_index_from_name("J" + std::to_string(N_JUV  - 1)) == J_STAGE_0  + N_JUV  - 1);
    CHECK(compartment_index_from_name("L0") == L_STAGE_0);
    CHECK(compartment_index_from_name("L" + std::to_string(N_LARV - 1)) == L_STAGE_0  + N_LARV - 1);
    // Out-of-bounds and unknown names must throw
    CHECK_THROWS(compartment_index_from_name("J" + std::to_string(N_JUV)));
    CHECK_THROWS(compartment_index_from_name("L" + std::to_string(N_LARV)));
    CHECK_THROWS(compartment_index_from_name("BOGUS"));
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


// ── Spatial binning (grid aggregation for plugin snapshot output) ────────────

TEST_CASE("buildGridBins groups nearby nodes and separates distant ones") {
    GraphData g;
    g.n_nodes = 5;
    g.row_ptr = {0, 0, 0, 0, 0, 0};
    // Nodes 0,1: ~50m apart, same 250m cell.
    // Node 2: ~50km east of nodes 0,1 -> distinct cell.
    // Nodes 3,4: coincide with node 2's location -> same cell as node 2.
    g.latitudes  = {52.000f, 52.000f, 52.000f, 52.000f, 52.000f};
    g.longitudes = {-1.0000f, -0.9995f, -0.2500f, -0.2500f, -0.2500f};

    std::vector<int>   node_to_bin;
    int                n_bins = 0;
    std::vector<float> centroid_lat, centroid_lon;
    buildGridBins(g, 250.0f, node_to_bin, n_bins, centroid_lat, centroid_lon);

    CHECK(n_bins == 2);
    CHECK(node_to_bin[0] == node_to_bin[1]);
    CHECK(node_to_bin[2] == node_to_bin[3]);
    CHECK(node_to_bin[3] == node_to_bin[4]);
    CHECK(node_to_bin[0] != node_to_bin[2]);

    CHECK(static_cast<int>(centroid_lat.size()) == n_bins);
    CHECK(static_cast<int>(centroid_lon.size()) == n_bins);
    const int bin_a = node_to_bin[0];
    const int bin_b = node_to_bin[2];
    CHECK(centroid_lon[bin_a] == doctest::Approx(-0.99975f).epsilon(1e-4));
    CHECK(centroid_lon[bin_b] == doctest::Approx(-0.25f).epsilon(1e-4));
}

TEST_CASE("buildGridBins on real rat_network_sparse.h5 aggregates ~868k nodes down "
          "to a tractable bin count at 250m") {
    const std::string h5_path =
        "/home/gavin/Documents/June_plus_plus/JUNE2/data/data_plague/rat_network_sparse.h5";
    if (!fs::exists(h5_path)) {
        MESSAGE("Skipping real-graph binning test: " << h5_path << " not found");
        return;
    }

    GraphData g = load_graph_from_hdf5(h5_path);
    REQUIRE(!g.latitudes.empty());
    REQUIRE(static_cast<int>(g.latitudes.size()) == g.n_nodes);

    std::vector<int>   node_to_bin;
    int                n_bins = 0;
    std::vector<float> centroid_lat, centroid_lon;
    buildGridBins(g, 250.0f, node_to_bin, n_bins, centroid_lat, centroid_lon);

    CHECK(static_cast<int>(node_to_bin.size()) == g.n_nodes);
    // Independently measured via a Python h5py check during design: 261,955
    // unique 250m cells for this graph. Allow slack for float rounding.
    CHECK(n_bins > 200000);
    CHECK(n_bins < 300000);
    CHECK(n_bins < g.n_nodes);  // aggregation must actually reduce row count

    // Every node's coordinates must fall within 250m (well inside a ~354m
    // diagonal tolerance) of its bin's centroid.
    constexpr double kMetresPerDegreeLat = 111320.0;
    double mean_lat = 0.0;
    for (float lat : g.latitudes) mean_lat += lat;
    mean_lat /= g.n_nodes;
    const double metres_per_degree_lon =
        kMetresPerDegreeLat * std::cos(mean_lat * M_PI / 180.0);
    for (int n = 0; n < g.n_nodes; n += 9973) {  // sample, not exhaustive
        const int bin = node_to_bin[n];
        const double dlat = (g.latitudes[n] - centroid_lat[bin]) * kMetresPerDegreeLat;
        const double dlon = (g.longitudes[n] - centroid_lon[bin]) * metres_per_degree_lon;
        const double dist = std::sqrt(dlat * dlat + dlon * dlon);
        CHECK(dist < 354.0);
    }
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

TEST_CASE("Slice 3.4: SnapshotWriter aggregates nodes into bins via node_to_bin") {
    // 4 nodes -> 2 bins: {0,1} -> bin 0, {2,3} -> bin 1
    constexpr int   n_nodes        = 4;
    constexpr int   n_bins         = 2;
    constexpr float dt             = 1.0f;
    constexpr float t_end          = 2.0f;
    constexpr float snap_interval  = 1.0f;
    constexpr float flush_interval = 10.0f;
    const std::vector<int>         comp_idx    = {RS, RI};
    const std::vector<std::string> comp_names  = {"RS", "RI"};
    const std::vector<int>         node_to_bin = {0, 0, 1, 1};
    const std::vector<float>       bin_lat     = {52.0f, 53.0f};
    const std::vector<float>       bin_lon     = {-1.0f, -2.0f};

    const std::string bin_path  = tmp_path("agg_state.bin");
    const std::string meta_path = tmp_path("agg_state_meta.yaml");

    {
        SnapshotWriter writer(bin_path, meta_path, n_nodes,
                              comp_idx, comp_names,
                              snap_interval, flush_interval, t_end, dt,
                              node_to_bin, n_bins, bin_lat, bin_lon);

        // Node n contributes (RS=n+1, RI=10*(n+1)) at every step.
        float state[n_nodes * N_COMPS] = {};
        for (int step = 0; step <= static_cast<int>(t_end / dt); ++step) {
            for (int n = 0; n < n_nodes; ++n) {
                state[n * N_COMPS + RS] = static_cast<float>(n + 1);
                state[n * N_COMPS + RI] = static_cast<float>(10 * (n + 1));
            }
            writer.maybe_record(state, static_cast<float>(step) * dt);
        }
    }

    // 3 snapshots (t=0,1,2), 2 bins, 2 comps
    const long expected_bytes = 3L * n_bins * 2 * sizeof(float);
    CHECK(static_cast<long>(fs::file_size(bin_path)) == expected_bytes);

    std::ifstream f(bin_path, std::ios::binary);
    std::vector<float> snap0(n_bins * 2);
    f.read(reinterpret_cast<char*>(snap0.data()), snap0.size() * sizeof(float));
    // bin 0 = node0 + node1: RS=1+2=3, RI=10+20=30
    CHECK(snap0[0] == doctest::Approx(3.0f));
    CHECK(snap0[1] == doctest::Approx(30.0f));
    // bin 1 = node2 + node3: RS=3+4=7, RI=30+40=70
    CHECK(snap0[2] == doctest::Approx(7.0f));
    CHECK(snap0[3] == doctest::Approx(70.0f));

    const std::string meta_text = [&] {
        std::ifstream mf(meta_path);
        std::ostringstream ss;
        ss << mf.rdbuf();
        return ss.str();
    }();
    CHECK(meta_text.find("aggregated: true") != std::string::npos);
    CHECK(meta_text.find("bin_centroid_lat") != std::string::npos);

    fs::remove(bin_path);
    fs::remove(meta_path);
}


// ── Round-down config: Erlang chains named as a whole ─────────────────────────

static std::string write_round_down_yaml(const std::string& round_down_block) {
    const std::string path = tmp_path("round_down.yaml");
    std::ofstream f(path);
    f << "rounding_down_threshold: 0.5\n"
      << "round_down_compartments:\n" << round_down_block;
    return path;
}

TEST_CASE("round_down_compartments: 'J' selects the whole juvenile chain") {
    const auto cfg = load_sim_config(write_round_down_yaml(
        "  - FS\n"
        "  - name: J\n"));
    REQUIRE(cfg.round_down_cfg.enabled);
    REQUIRE(cfg.round_down_cfg.entries.size() == 2);
    const auto& juvenile_entry = cfg.round_down_cfg.entries[1];
    CHECK(juvenile_entry.comp_idx      == J_STAGE_0);
    CHECK(juvenile_entry.stage_count   == N_JUV);
    CHECK(juvenile_entry.adj_threshold == 0.5f);
    CHECK(juvenile_entry.cascades_to.empty());
}

TEST_CASE("Juvenile flea-burden compartments no longer exist") {
    CHECK_THROWS_AS(compartment_index_from_name("hSJ"), std::invalid_argument);
    CHECK_THROWS_AS(compartment_index_from_name("hIJ"), std::invalid_argument);
}

TEST_CASE("Old per-rat hosted flea names are rejected with a migration message") {
    CHECK(compartment_index_from_name("HSS") == HSS);
    CHECK(compartment_index_from_name("HIR") == HIR);
    CHECK_THROWS_WITH_AS(compartment_index_from_name("hSS"),
                         doctest::Contains("renamed to 'HSS'"), std::invalid_argument);
    CHECK_THROWS_WITH_AS(compartment_index_from_name("hIR"),
                         doctest::Contains("class totals"), std::invalid_argument);
    CHECK_THROWS_AS(load_sim_config(write_round_down_yaml(
        "  - name: RS\n    cascades_to: [hSS]\n")), std::invalid_argument);
}

TEST_CASE("round_down_compartments: 'L' selects the whole larval chain") {
    const auto cfg = load_sim_config(write_round_down_yaml("  - L\n"));
    REQUIRE(cfg.round_down_cfg.entries.size() == 1);
    CHECK(cfg.round_down_cfg.entries[0].comp_idx    == L_STAGE_0);
    CHECK(cfg.round_down_cfg.entries[0].stage_count == N_LARV);
}

TEST_CASE("round_down_compartments: per-stage names are rejected") {
    CHECK_THROWS_AS(load_sim_config(write_round_down_yaml("  - J0\n")), std::invalid_argument);
    CHECK_THROWS_AS(load_sim_config(write_round_down_yaml("  - name: L0\n")), std::invalid_argument);
}


// ── Rat seed block ────────────────────────────────────────────────────────────

static std::string write_rat_seed_yaml(const std::string& rat_seed_block) {
    const std::string path = tmp_path("rat_seed.yaml");
    std::ofstream f(path);
    f << "simulation:\n  t_end: 30.0\n" << rat_seed_block;
    return path;
}

TEST_CASE("rat_seed: the block's values load into the config") {
    const auto cfg = load_sim_config(write_rat_seed_yaml(
        "rat_seed:\n"
        "  day: 12\n"
        "  nodes: [360638, 360658, 4]\n"
        "  infected_rats: 10\n"
        "  hosted_infectious_fleas: 1.5\n"
        "  free_infectious_fleas: 10\n"));
    REQUIRE(cfg.rat_seed.has_value());
    CHECK(cfg.rat_seed->day == 12.0f);
    CHECK(cfg.rat_seed->nodes == std::vector<int>{360638, 360658, 4});
    CHECK(cfg.rat_seed->infected_rats == 10.0f);
    CHECK(cfg.rat_seed->hosted_infectious_fleas == 1.5f);
    CHECK(cfg.rat_seed->free_infectious_fleas == 10.0f);
}

TEST_CASE("rat_seed: a config with no block has no seed") {
    const auto cfg = load_sim_config(write_rat_seed_yaml(""));
    CHECK_FALSE(cfg.rat_seed.has_value());
}

TEST_CASE("rat_seed: an incomplete block is rejected, naming the missing field") {
    const std::vector<std::string> fields = {
        "day: 12", "nodes: [1, 2]", "infected_rats: 10",
        "hosted_infectious_fleas: 1", "free_infectious_fleas: 10"};
    for (std::size_t missing = 0; missing < fields.size(); ++missing) {
        std::string block = "rat_seed:\n";
        for (std::size_t i = 0; i < fields.size(); ++i)
            if (i != missing) block += "  " + fields[i] + "\n";
        const std::string name = fields[missing].substr(0, fields[missing].find(':'));
        CAPTURE(name);
        CHECK_THROWS_WITH_AS(load_sim_config(write_rat_seed_yaml(block)),
                             doctest::Contains(name.c_str()), std::invalid_argument);
    }
}

TEST_CASE("rat_seed: an unknown field is rejected, so a typo can't go unnoticed") {
    CHECK_THROWS_WITH_AS(load_sim_config(write_rat_seed_yaml(
        "rat_seed:\n"
        "  day: 12\n"
        "  nodes: [1]\n"
        "  infected_rats: 10\n"
        "  hosted_infectious_fleas: 1\n"
        "  free_infectious_fleas: 10\n"
        "  free_infectous_fleas: 3\n")),
        doctest::Contains("free_infectous_fleas"), std::invalid_argument);
}
