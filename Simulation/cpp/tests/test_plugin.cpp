#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "plague_rats/network.h"
#include "plague_rats/rat_seed.h"
#include "plague_rats/state_io.h"
#include "plague_rats/stepper.h"
#include "simulation/compartmental_model_plugin.h"
#include "plague_rats_june_plugin.h"
#include <H5Cpp.h>
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <memory>
#include <stdlib.h>
#include <string>
#include <vector>

using namespace plague_rats;
namespace fs = std::filesystem;

extern "C" {
    june::ICompartmentalModel* create_compartmental_model();
    void destroy_compartmental_model(june::ICompartmentalModel* model);
}

using PluginPtr = std::unique_ptr<june::ICompartmentalModel,
                                  decltype(&destroy_compartmental_model)>;

// ── Helpers ───────────────────────────────────────────────────────────────────

constexpr int   N_NODES         = 2;
constexpr float SUB_STEP_DAYS   = 0.25f;
constexpr float INITIAL_FREE_FI = 0.2f;

static const std::string NO_ROUND_DOWN = "";
static const std::string SMOKE_ROUND_DOWN =
    "round_down_compartments:\n"
    "  - name: RS\n"
    "    cascades_to: [HSS, HES, HIS]\n"
    "  - name: RI\n"
    "    cascades_to: [HSI, HEI, HII]\n"
    "  - name: RR\n"
    "    cascades_to: [HSR, HER, HIR]\n"
    "  - FS\n  - FE\n  - FI\n  - J\n"
    "rounding_down_threshold: 0.3\n";

// Two mutually connected nodes.
static void write_graph_h5(const std::string& path) {
    const std::vector<int>   row_ptr = {0, 1, 2};
    const std::vector<int>   col_idx = {1, 0};
    const std::vector<float> weights = {1.0f, 1.0f};

    H5::H5File file(path, H5F_ACC_TRUNC);
    H5::Group metadata = file.createGroup("metadata");
    const int n_nodes = N_NODES;
    metadata.createAttribute("n_nodes", H5::PredType::NATIVE_INT32, H5::DataSpace(H5S_SCALAR))
            .write(H5::PredType::NATIVE_INT32, &n_nodes);

    H5::Group graph_group = file.createGroup("graph");
    auto write_dataset = [&](const char* name, const void* values, hsize_t size,
                             const H5::PredType& type) {
        graph_group.createDataSet(name, type, H5::DataSpace(1, &size)).write(values, type);
    };
    write_dataset("csr_row_ptr",  row_ptr.data(), row_ptr.size(), H5::PredType::NATIVE_INT32);
    write_dataset("csr_col_idx",  col_idx.data(), col_idx.size(), H5::PredType::NATIVE_INT32);
    write_dataset("edge_weights", weights.data(), weights.size(), H5::PredType::NATIVE_FLOAT);
}

// Node 0: no rats, few infectious free fleas, so FI only declines.
// Node 1: healthy rats with one infected, so most compartments move.
static std::vector<float> make_initial_state() {
    std::vector<float> state(N_NODES * N_COMPS, 0.0f);
    state[FI] = INITIAL_FREE_FI;

    float* rat_node = &state[N_COMPS];
    rat_node[RS]  = 24.0f;
    rat_node[RI]  = 1.0f;
    rat_node[HSS] = 96.0f;
    rat_node[FS]  = 40.0f;
    for (int stage = 0; stage < N_JUV;  ++stage) rat_node[J_STAGE_0 + stage] = 1.0f;
    for (int stage = 0; stage < N_LARV; ++stage) rat_node[L_STAGE_0 + stage] = 8.0f;
    return state;
}

// Writes graph, state and YAML into a fresh directory, removed on destruction.
struct PluginFixture {
    fs::path    directory;
    std::string config_path;

    explicit PluginFixture(const std::string& round_down_yaml,
                           const std::string& extra_yaml = "") {
        std::string name_template =
            (fs::temp_directory_path() / "plague_rats_plugin_XXXXXX").string();
        REQUIRE(mkdtemp(name_template.data()) != nullptr);
        directory   = name_template;
        config_path = (directory / "rats_plugin.yaml").string();

        const std::string graph_path = (directory / "graph.h5").string();
        const std::string state_path = (directory / "initial_state.h5").string();
        write_graph_h5(graph_path);
        write_initial_state_hdf5(state_path, make_initial_state().data(), N_NODES);

        std::ofstream(config_path)
            << "simulation:\n  dt: " << SUB_STEP_DAYS << "\n"
            << "input:\n"
            << "  graph_h5: " << graph_path << "\n"
            << "  initial_state_h5: " << state_path << "\n"
            << round_down_yaml
            << extra_yaml;
    }
    ~PluginFixture() { fs::remove_all(directory); }

    PluginPtr make_plugin() const {
        PluginPtr plugin(create_compartmental_model(), &destroy_compartmental_model);
        june::NodePartition partition;
        partition.owned_node_indices = {0, 1};
        plugin->initialise(partition, config_path);
        return plugin;
    }
};

static std::vector<float> coupling_outputs(const june::ICompartmentalModel& plugin) {
    std::vector<float> outputs(N_NODES, -1.0f);
    plugin.getCouplingOutputs(outputs.data(), N_NODES);
    return outputs;
}


// ── Slice 9: round-down in the JUNE2 plugin ───────────────────────────────────

TEST_CASE("Slice 9.1: plugin zeroes a listed, falling FI below the threshold") {
    PluginFixture fixture(SMOKE_ROUND_DOWN);
    PluginPtr plugin = fixture.make_plugin();
    plugin->advance(SUB_STEP_DAYS, 0.0f);
    CHECK(coupling_outputs(*plugin)[0] == 0.0f);
}

TEST_CASE("Slice 9.2: plugin leaves a falling FI alone when no list is configured") {
    PluginFixture fixture(NO_ROUND_DOWN);
    PluginPtr plugin = fixture.make_plugin();
    plugin->advance(SUB_STEP_DAYS, 0.0f);
    const float free_infectious_fleas = coupling_outputs(*plugin)[0];
    CHECK(free_infectious_fleas > 0.0f);
    CHECK(free_infectious_fleas < INITIAL_FREE_FI);
}

TEST_CASE("Slice 9.3: plugin over uneven slots matches a directly driven Stepper") {
    PluginFixture fixture(SMOKE_ROUND_DOWN);
    PluginPtr plugin = fixture.make_plugin();

    const SimConfig config = load_sim_config(fixture.config_path);
    const GraphData graph  = load_graph_from_hdf5(config.graph_h5);
    std::vector<float> state = make_initial_state();
    Stepper stepper(N_NODES, 0, Stepper::Method::Euler, config.round_down_cfg);

    const std::vector<float> human_pressure = {0.0f, 0.001f};
    plugin->setCouplingInputs(human_pressure.data(), N_NODES);

    const std::vector<float> slot_hours = {1.0f, 8.0f, 4.0f, 11.0f};
    constexpr int N_DAYS = 40;
    float time_days = 0.0f;
    bool  saw_infectious_fleas = false;
    for (int day = 0; day < N_DAYS; ++day) {
        for (float hours : slot_hours) {
            const float slot_days = hours / 24.0f;
            plugin->advance(slot_days, time_days);

            float sub_time = time_days;
            float remaining = slot_days;
            while (remaining > 1e-6f) {
                const float dt = std::min(SUB_STEP_DAYS, remaining);
                stepper.step(state.data(), graph.row_ptr.data(), graph.col_idx.data(),
                             config.params, sub_time, dt, human_pressure.data());
                sub_time  += dt;
                remaining -= dt;
            }
            time_days += slot_days;

            const std::vector<float> outputs = coupling_outputs(*plugin);
            for (int node = 0; node < N_NODES; ++node)
                REQUIRE(outputs[node] == state[node * N_COMPS + FI]);
            saw_infectious_fleas = saw_infectious_fleas || outputs[1] > 0.0f;
        }
    }
    CHECK(saw_infectious_fleas);
}

// ── Slice 10: several ranks ───────────────────────────────────────────────────

TEST_CASE("Slice 10.1: plugin on one rank refuses a partition that leaves nodes unowned") {
    // What a plugin sees under several ranks without MPI: only its own share of nodes.
    PluginFixture fixture(NO_ROUND_DOWN);
    PluginPtr plugin(create_compartmental_model(), &destroy_compartmental_model);
    june::NodePartition partition;
    partition.owned_node_indices = {1};
    CHECK_THROWS_WITH_AS(plugin->initialise(partition, fixture.config_path),
                         doctest::Contains("1 of 2 nodes unowned"), std::runtime_error);
}

// ── Rat seed in the plugin ────────────────────────────────────────────────────

// Lands mid-slot: with slots of 1, 8, 4, 11 hours and 0.25-day sub-steps, no slot
// starts at day 1.1, so the plugin must apply it between sub-steps.
constexpr float SEED_DAY = 1.1f;
static const std::string SEED_YAML =
    "rat_seed:\n"
    "  day: 1.1\n"
    "  nodes: [1]\n"
    "  infected_rats: 5\n"
    "  hosted_infectious_fleas: 2\n"
    "  free_infectious_fleas: 3\n";

static const std::vector<float>& plugin_state(const june::ICompartmentalModel& plugin) {
    return dynamic_cast<const PlagueRatsJunePlugin&>(plugin).state();
}

TEST_CASE("Rat seed: plugin adds the seed once, at the first sub-step starting on or after its day") {
    PluginFixture seeded_fixture(SMOKE_ROUND_DOWN, SEED_YAML);
    PluginFixture unseeded_fixture(SMOKE_ROUND_DOWN);
    PluginPtr seeded   = seeded_fixture.make_plugin();
    PluginPtr unseeded = unseeded_fixture.make_plugin();

    // Reference: a directly driven Stepper, seeded by hand before the first
    // sub-step whose start time is >= SEED_DAY.
    const SimConfig config = load_sim_config(seeded_fixture.config_path);
    REQUIRE(config.rat_seed.has_value());
    const GraphData graph  = load_graph_from_hdf5(config.graph_h5);
    std::vector<float> state = make_initial_state();
    Stepper stepper(N_NODES, 0, Stepper::Method::Euler, config.round_down_cfg);
    bool reference_seeded = false;

    const std::vector<float> human_pressure = {0.0f, 0.001f};
    seeded->setCouplingInputs(human_pressure.data(), N_NODES);
    unseeded->setCouplingInputs(human_pressure.data(), N_NODES);

    const std::vector<float> slot_hours = {1.0f, 8.0f, 4.0f, 11.0f};
    constexpr int N_DAYS = 10;
    float time_days = 0.0f;
    int slots_before = 0, slots_after = 0;
    for (int day = 0; day < N_DAYS; ++day) {
        for (float hours : slot_hours) {
            const float slot_days = hours / 24.0f;
            seeded->advance(slot_days, time_days);
            unseeded->advance(slot_days, time_days);

            float sub_time = time_days;
            float remaining = slot_days;
            while (remaining > 1e-6f) {
                if (!reference_seeded && sub_time >= SEED_DAY) {
                    apply_rat_seed(*config.rat_seed, state.data(), N_NODES);
                    reference_seeded = true;
                }
                const float dt = std::min(SUB_STEP_DAYS, remaining);
                stepper.step(state.data(), graph.row_ptr.data(), graph.col_idx.data(),
                             config.params, sub_time, dt, human_pressure.data());
                sub_time  += dt;
                remaining -= dt;
            }
            time_days += slot_days;

            INFO("t = ", time_days);
            // Applied exactly once: a missing or repeated seed would leave the reference.
            REQUIRE(plugin_state(*seeded) == state);
            if (reference_seeded) {
                CHECK(plugin_state(*seeded) != plugin_state(*unseeded));
                ++slots_after;
            } else {
                CHECK(plugin_state(*seeded) == plugin_state(*unseeded));
                ++slots_before;
            }
        }
    }
    CHECK(slots_before > 0);
    CHECK(slots_after > 0);
}

TEST_CASE("Rat seed: plugin refuses a seed day after t_end") {
    PluginFixture fixture(NO_ROUND_DOWN,
                          "rat_seed:\n  day: 400\n  nodes: [1]\n  infected_rats: 5\n"
                          "  hosted_infectious_fleas: 2\n  free_infectious_fleas: 3\n");
    PluginPtr plugin(create_compartmental_model(), &destroy_compartmental_model);
    june::NodePartition partition;
    partition.owned_node_indices = {0, 1};
    CHECK_THROWS_WITH_AS(plugin->initialise(partition, fixture.config_path),
                         doctest::Contains("after t_end"), std::invalid_argument);
}

TEST_CASE("Rat seed: plugin refuses a seed node outside the network") {
    PluginFixture fixture(NO_ROUND_DOWN,
                          "rat_seed:\n  day: 1\n  nodes: [2]\n  infected_rats: 5\n"
                          "  hosted_infectious_fleas: 2\n  free_infectious_fleas: 3\n");
    PluginPtr plugin(create_compartmental_model(), &destroy_compartmental_model);
    june::NodePartition partition;
    partition.owned_node_indices = {0, 1};
    CHECK_THROWS_WITH_AS(plugin->initialise(partition, fixture.config_path),
                         doctest::Contains("outside the network"), std::invalid_argument);
}
