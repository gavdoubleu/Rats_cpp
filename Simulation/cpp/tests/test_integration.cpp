#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <H5Cpp.h>
#include "plague_rats/ode.h"
#include "plague_rats/network.h"
#include "plague_rats/state_io.h"
#include "plague_rats/output_writer.h"
#include "plague_rats/compartments.h"
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <vector>

using namespace plague_rats;
namespace fs = std::filesystem;

static std::string tmp(const std::string& name) {
    return (fs::temp_directory_path() / ("plague_rats_integ_" + name)).string();
}

// ── Build 5-node ring CSR ─────────────────────────────────────────────────────
// Topology: i ↔ (i±1) mod 5
static void make_ring5_graph(std::vector<int>& row_ptr,
                              std::vector<int>& col_idx) {
    constexpr int N = 5;
    row_ptr.resize(N + 1);
    col_idx.clear();
    for (int i = 0; i < N; ++i) {
        row_ptr[i] = static_cast<int>(col_idx.size());
        col_idx.push_back((i + N - 1) % N);
        col_idx.push_back((i + 1)     % N);
    }
    row_ptr[N] = static_cast<int>(col_idx.size());
}

// Write a minimal synthetic graph HDF5 (CSR only, no lat/lon needed)
static void write_ring5_h5(const std::string& path) {
    std::vector<int> rp, ci;
    make_ring5_graph(rp, ci);
    std::vector<float> weights(ci.size(), 1.0f);

    H5::H5File file(path, H5F_ACC_TRUNC);

    // metadata/n_nodes
    H5::Group meta = file.createGroup("metadata");
    {
        int n = 5;
        H5::DataSpace scalar(H5S_SCALAR);
        meta.createAttribute("n_nodes", H5::PredType::NATIVE_INT32, scalar).write(H5::PredType::NATIVE_INT32, &n);
    }

    // graph/csr_row_ptr
    H5::Group graph_grp = file.createGroup("graph");
    auto write_int_ds = [&](const char* ds_name, const std::vector<int>& data) {
        hsize_t dim = data.size();
        H5::DataSpace sp(1, &dim);
        graph_grp.createDataSet(ds_name, H5::PredType::NATIVE_INT32, sp)
                 .write(data.data(), H5::PredType::NATIVE_INT32);
    };
    auto write_float_ds = [&](const char* ds_name, const std::vector<float>& data) {
        hsize_t dim = data.size();
        H5::DataSpace sp(1, &dim);
        graph_grp.createDataSet(ds_name, H5::PredType::NATIVE_FLOAT, sp)
                 .write(data.data(), H5::PredType::NATIVE_FLOAT);
    };
    write_int_ds("csr_row_ptr", rp);
    write_int_ds("csr_col_idx", ci);
    write_float_ds("edge_weights", weights);
}

// Build the 5-node initial state (float[5 * N_COMPS])
static void fill_ring5_initial_state(float* state) {
    constexpr int N = 5;
    std::memset(state, 0, N * N_COMPS * sizeof(float));
    for (int n = 0; n < N; ++n) {
        float* ns = &state[n * N_COMPS];
        ns[RS] = 25.0f;
        for (int i = 0; i < N_JUV;  ++i) ns[J_STAGE_0 + i] = 1.0f;
        ns[hSS] = 4.0f;
        ns[FS]  = 40.0f;
        for (int i = 0; i < N_LARV; ++i) ns[L_STAGE_0 + i] = 8.0f;
    }
    // Seed node 0
    state[0 * N_COMPS + RS] = 24.0f;
    state[0 * N_COMPS + RI] =  1.0f;
}

static OdeParams no_seasonality_params() {
    OdeParams p;
    p.rat_birth_seasonality_amplitude             = 0.0f;
    p.flea_birth_seasonality_amplitude            = 0.0f;
    p.larval_competition_seasonality_amplitude    = 0.0f;
    p.rat_natural_death_seasonality_amplitude     = 0.0f;
    p.free_flea_death_seasonality_amplitude       = 0.0f;
    p.infectious_flea_death_seasonality_amplitude = 0.0f;
    p.larval_death_seasonality_amplitude          = 0.0f;
    return p;
}


// ── Slice 5.1: Binary-level integration (library calls, no subprocess) ────────

TEST_CASE("Slice 5.1: end-to-end run produces output file with correct dimensions") {
    constexpr int   N             = 5;
    constexpr float dt            = 0.5f;
    constexpr float t_end         = 5.0f;
    constexpr float snap_interval = 1.0f;
    const int expected_snapshots  = static_cast<int>(std::round(t_end / snap_interval)) + 1; // 6

    // Write synthetic graph HDF5
    const std::string graph_h5 = tmp("graph5.h5");
    write_ring5_h5(graph_h5);

    // Write initial state HDF5
    const std::string ic_h5 = tmp("ic5.h5");
    float state0[N * N_COMPS];
    fill_ring5_initial_state(state0);
    write_initial_state_hdf5(ic_h5, state0, N);

    // Load graph
    GraphData graph = load_graph_from_hdf5(graph_h5);
    REQUIRE(graph.n_nodes == N);

    // Load initial state
    auto state = load_initial_state_hdf5(ic_h5, N);
    REQUIRE(static_cast<int>(state.size()) == N * N_COMPS);

    // Output
    const std::string bin_path  = tmp("output5.bin");
    const std::string meta_path = tmp("output5.meta.yaml");
    const std::vector<int>         comp_idx   = {RS, RI, RR};
    const std::vector<std::string> comp_names = {"RS", "RI", "RR"};

    {
        SnapshotWriter writer(bin_path, meta_path, N, comp_idx, comp_names,
                              snap_interval, 100.0f, t_end, dt);
        OdeParams p = no_seasonality_params();
        const int n_steps = static_cast<int>(std::round(t_end / dt));
        for (int step = 0; step <= n_steps; ++step) {
            const float t = step * dt;
            writer.maybe_record(state.data(), t);
            if (step < n_steps)
                euler_step(state.data(), graph.row_ptr.data(), graph.col_idx.data(),
                           N, p, t, dt);
        }
        CHECK(writer.snapshots_total() == expected_snapshots);
    }  // destructor flushes remaining buffer here

    CHECK(fs::exists(bin_path));
    CHECK(fs::exists(meta_path));

    const long expected_bytes = static_cast<long>(expected_snapshots) * N * 3 * sizeof(float);
    CHECK(static_cast<long>(fs::file_size(bin_path)) == expected_bytes);

    // Cleanup
    fs::remove(graph_h5); fs::remove(ic_h5); fs::remove(bin_path); fs::remove(meta_path);
}


// ── Slice 5.2: Numerical regression vs Python Euler ───────────────────────────

TEST_CASE("Slice 5.2: 5-node Euler trajectory matches Python to 1e-4 relative (20 steps, dt=0.5)") {
    // Python Euler baseline (20 steps, dt=0.5, all seasonality off):
    //   Node0 RS=23.946583 RI=0.448194 RR=0.077787
    //   Node1 RS=25.202950 RI=0.017661
    //   Node4 RS=25.202950 RI=0.017661
    //   Node0 FS=107.449996

    constexpr int N = 5;
    float state[N * N_COMPS];
    fill_ring5_initial_state(state);

    std::vector<int> rp, ci;
    make_ring5_graph(rp, ci);

    OdeParams p = no_seasonality_params();
    const float dt = 0.5f;
    for (int step = 0; step < 20; ++step)
        euler_step(state, rp.data(), ci.data(), N, p, step * dt, dt);

    // Node 0
    CHECK(state[0 * N_COMPS + RS] == doctest::Approx(23.946583f).epsilon(1e-4f));
    CHECK(state[0 * N_COMPS + RI] == doctest::Approx( 0.448194f).epsilon(1e-4f));
    CHECK(state[0 * N_COMPS + RR] == doctest::Approx( 0.077787f).epsilon(1e-4f));
    CHECK(state[0 * N_COMPS + FS] == doctest::Approx(107.449996f).epsilon(1e-4f));
    // Node 1 and 4 should be symmetric (both are equidistant from seed)
    CHECK(state[1 * N_COMPS + RS] == doctest::Approx(25.202950f).epsilon(1e-4f));
    CHECK(state[1 * N_COMPS + RI] == doctest::Approx( 0.017661f).epsilon(1e-4f));
    CHECK(state[4 * N_COMPS + RS] == doctest::Approx(state[1 * N_COMPS + RS]).epsilon(1e-5f));
    CHECK(state[4 * N_COMPS + RI] == doctest::Approx(state[1 * N_COMPS + RI]).epsilon(1e-5f));
}


// ── Slice 5.3: Plague-free stability (no infection seeded) ───────────────────

TEST_CASE("Slice 5.3: RI stays near zero for 200 steps when no infection seeded") {
    constexpr int N = 5;
    float state[N * N_COMPS];
    // No seeded infection: all RS only
    std::memset(state, 0, sizeof(state));
    for (int n = 0; n < N; ++n) {
        state[n * N_COMPS + RS] = 25.0f;
        for (int i = 0; i < N_JUV;  ++i) state[n * N_COMPS + J_STAGE_0 + i] = 1.0f;
        state[n * N_COMPS + hSS] = 4.0f;
        state[n * N_COMPS + FS]  = 40.0f;
        for (int i = 0; i < N_LARV; ++i) state[n * N_COMPS + L_STAGE_0 + i] = 8.0f;
    }

    std::vector<int> rp, ci;
    make_ring5_graph(rp, ci);
    OdeParams p = no_seasonality_params();

    for (int step = 0; step < 200; ++step)
        euler_step(state, rp.data(), ci.data(), N, p, step * 0.5f, 0.5f);

    for (int n = 0; n < N; ++n) {
        CHECK(state[n * N_COMPS + RI] < 1e-6f);
        CHECK(state[n * N_COMPS + RR] < 1e-6f);
    }
}
