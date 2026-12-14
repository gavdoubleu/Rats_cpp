// The JUNE2 plugin over several MPI ranks. Run under mpiexec -n 1, 2 and 4:
//   mpiexec -n 4 ./test_plugin_mpi
// Each rank also runs a one-rank reference plugin (MPI_COMM_SELF, owning every
// node), and the replicated network must match it bit for bit.
//
// Optional real-graph check: PLAGUE_RATS_MPI_CONFIG=<rats_plugin.yaml> runs the
// same comparison for PLAGUE_RATS_MPI_DAYS (default 2) simulated days on that graph.
#define DOCTEST_CONFIG_IMPLEMENT
#include "doctest.h"
#include "plague_rats/compartments.h"
#include "plague_rats/state_io.h"
#include "plague_rats_june_plugin.h"

#include <H5Cpp.h>
#include <mpi.h>

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

using namespace plague_rats;
namespace fs = std::filesystem;

namespace {

int world_rank() { int r; MPI_Comm_rank(MPI_COMM_WORLD, &r); return r; }
int world_size() { int s; MPI_Comm_size(MPI_COMM_WORLD, &s); return s; }

constexpr int   N_NODES       = 24;
constexpr float SUB_STEP_DAYS = 0.2f;
const std::vector<float> SLOT_HOURS = {1.0f, 11.0f, 4.0f, 8.0f};  // JUNE2 weekday slots

// A ring with chords, so dispersal crosses any partition of the nodes.
// venues_per_node[i] venues on node i (ids are arbitrary).
void write_graph_h5(const std::string& path, const std::vector<int>& venues_per_node)
{
    std::vector<int> row_ptr = {0}, col_idx;
    for (int node = 0; node < N_NODES; ++node) {
        for (int offset : {1, N_NODES - 1, 5})
            col_idx.push_back((node + offset) % N_NODES);
        row_ptr.push_back(static_cast<int>(col_idx.size()));
    }
    const std::vector<float> weights(col_idx.size(), 1.0f);

    std::vector<int> venue_id_ptr = {0}, venue_id_data;
    for (int node = 0; node < N_NODES; ++node) {
        for (int v = 0; v < venues_per_node[node]; ++v)
            venue_id_data.push_back(1000 + node * 10 + v);
        venue_id_ptr.push_back(static_cast<int>(venue_id_data.size()));
    }

    H5::H5File file(path, H5F_ACC_TRUNC);
    const int n_nodes = N_NODES;
    file.createGroup("metadata")
        .createAttribute("n_nodes", H5::PredType::NATIVE_INT32, H5::DataSpace(H5S_SCALAR))
        .write(H5::PredType::NATIVE_INT32, &n_nodes);
    auto write = [](H5::Group group, const char* name, const void* values, hsize_t size,
                    const H5::PredType& type) {
        group.createDataSet(name, type, H5::DataSpace(1, &size)).write(values, type);
    };
    H5::Group graph = file.createGroup("graph");
    write(graph, "csr_row_ptr",  row_ptr.data(), row_ptr.size(), H5::PredType::NATIVE_INT32);
    write(graph, "csr_col_idx",  col_idx.data(), col_idx.size(), H5::PredType::NATIVE_INT32);
    write(graph, "edge_weights", weights.data(), weights.size(), H5::PredType::NATIVE_FLOAT);
    H5::Group nodes = file.createGroup("nodes");
    write(nodes, "venue_id_ptr",  venue_id_ptr.data(),  venue_id_ptr.size(),  H5::PredType::NATIVE_INT32);
    write(nodes, "venue_id_data", venue_id_data.data(), venue_id_data.size(), H5::PredType::NATIVE_INT32);
}

// Rats everywhere, infection at node 0 only, so it has to spread across ranks.
std::vector<float> make_initial_state()
{
    std::vector<float> state(N_NODES * N_COMPS, 0.0f);
    for (int node = 0; node < N_NODES; ++node) {
        float* s = &state[node * N_COMPS];
        s[RS]  = 20.0f + static_cast<float>(node % 5);
        s[HSS] = 80.0f;
        s[FS]  = 30.0f;
        for (int stage = 0; stage < N_JUV;  ++stage) s[J_STAGE_0 + stage] = 1.0f;
        for (int stage = 0; stage < N_LARV; ++stage) s[L_STAGE_0 + stage] = 6.0f;
    }
    state[RI] = 2.0f;
    state[FI] = 0.5f;
    return state;
}

// Rank 0 writes graph, state and YAML into a fresh directory that every rank
// reads (the ranks share one node's /tmp); removed on destruction.
struct Fixture {
    fs::path    directory;
    std::string config_path;

    explicit Fixture(const std::vector<int>& venues_per_node, const std::string& extra_yaml = "")
    {
        char name[4096] = {0};
        if (world_rank() == 0) {
            std::string name_template =
                (fs::temp_directory_path() / "plague_rats_mpi_XXXXXX").string();
            REQUIRE(mkdtemp(name_template.data()) != nullptr);
            std::strncpy(name, name_template.c_str(), sizeof name - 1);
            directory   = name;
            config_path = (directory / "rats_plugin.yaml").string();
            const std::string graph_path = (directory / "graph.h5").string();
            const std::string state_path = (directory / "initial_state.h5").string();
            write_graph_h5(graph_path, venues_per_node);
            write_initial_state_hdf5(state_path, make_initial_state().data(), N_NODES);
            std::ofstream(config_path)
                << "simulation:\n  dt: " << SUB_STEP_DAYS << "\n"
                << "  stochastic_flea_infection: true\n  rng_seed: 1348\n"
                << "input:\n"
                << "  graph_h5: " << graph_path << "\n"
                << "  initial_state_h5: " << state_path << "\n"
                << "round_down_compartments:\n"
                << "  - name: RS\n    cascades_to: [HSS, HES, HIS]\n"
                << "  - name: RI\n    cascades_to: [HSI, HEI, HII]\n"
                << "  - name: RR\n    cascades_to: [HSR, HER, HIR]\n"
                << "  - FS\n  - FE\n  - FI\n  - J\n"
                << "rounding_down_threshold: 0.5\n"
                << extra_yaml;
        }
        MPI_Bcast(name, sizeof name, MPI_CHAR, 0, MPI_COMM_WORLD);
        directory   = name;
        config_path = (directory / "rats_plugin.yaml").string();
    }
    ~Fixture()
    {
        MPI_Barrier(MPI_COMM_WORLD);
        if (world_rank() == 0) fs::remove_all(directory);
    }
};

std::vector<int> all_nodes(int n_nodes)
{
    std::vector<int> nodes(n_nodes);
    for (int i = 0; i < n_nodes; ++i) nodes[i] = i;
    return nodes;
}

// An arbitrary, scattered owner for each node.
std::vector<int> scattered_partition(int n_nodes)
{
    std::vector<int> owned;
    for (int node = 0; node < n_nodes; ++node)
        if ((node * 7 + 3) % world_size() == world_rank()) owned.push_back(node);
    return owned;
}

june::NodePartition partition_of(std::vector<int> owned)
{
    june::NodePartition partition;
    partition.owned_node_indices = std::move(owned);
    partition.node_venue_ids.resize(partition.owned_node_indices.size());
    return partition;
}

// Deterministic human pressure that varies by node and slot, so the stochastic
// FS->FE draws run on every node.
float human_pressure(int node, int slot) { return 0.002f * static_cast<float>((node * 3 + slot) % 5); }

// Drive a replicated plugin and a one-rank reference through the same slots and
// require bit-identical state after every slot. Returns the reference state.
std::vector<float> run_against_reference(const std::string& config_path, int n_nodes, int n_days)
{
    PlagueRatsJunePlugin reference(MPI_COMM_SELF);
    reference.initialise(partition_of(all_nodes(n_nodes)), config_path);
    PlagueRatsJunePlugin replicated(MPI_COMM_WORLD);
    const std::vector<int> owned = scattered_partition(n_nodes);
    replicated.initialise(partition_of(owned), config_path);
    REQUIRE(replicated.rank_count() == world_size());

    std::vector<float> reference_in(n_nodes), reference_out(n_nodes);
    std::vector<float> owned_in(owned.size()), owned_out(owned.size());
    float t = 0.0f;
    int slot = 0;
    for (int day = 0; day < n_days; ++day) {
        for (float hours : SLOT_HOURS) {
            const float dt = hours / 24.0f;
            reference.advance(dt, t);
            replicated.advance(dt, t);
            t += dt;

            reference.getCouplingOutputs(reference_out.data(), n_nodes);
            replicated.getCouplingOutputs(owned_out.data(), static_cast<int>(owned.size()));
            int identical = std::memcmp(replicated.state().data(), reference.state().data(),
                                        reference.state().size() * sizeof(float)) == 0;
            for (size_t i = 0; i < owned.size(); ++i)
                identical = identical && owned_out[i] == reference_out[owned[i]];
            // Decided together, so a mismatch stops every rank at the same slot
            // instead of leaving the others waiting in the next collective.
            MPI_Allreduce(MPI_IN_PLACE, &identical, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
            INFO("day ", day, ", slot ", slot);
            REQUIRE(identical == 1);

            for (int node = 0; node < n_nodes; ++node)
                reference_in[node] = human_pressure(node, slot);
            for (size_t i = 0; i < owned.size(); ++i)
                owned_in[i] = human_pressure(owned[i], slot);
            reference.setCouplingInputs(reference_in.data(), n_nodes);
            replicated.setCouplingInputs(owned_in.data(), static_cast<int>(owned.size()));
            ++slot;
        }
    }
    return reference.state();
}

}  // namespace

TEST_CASE("replicated rat network over all ranks matches one rank bit for bit") {
    Fixture fixture(std::vector<int>(N_NODES, 1));
    const std::vector<float> final_state = run_against_reference(fixture.config_path, N_NODES, 30);

    // The comparison means something only if infection crossed nodes.
    int nodes_with_infected_rats = 0;
    for (int node = 1; node < N_NODES; ++node)
        if (final_state[node * N_COMPS + RI] > 0.0f) ++nodes_with_infected_rats;
    CHECK(nodes_with_infected_rats > 0);
}

TEST_CASE("a Rat seed lands identically on every rank across its day") {
    // Mid-day (no slot starts at 2.3), on nodes held by different ranks.
    const std::string seed_yaml =
        "rat_seed:\n  day: 2.3\n  nodes: [3, 11, 17]\n  infected_rats: 4\n"
        "  hosted_infectious_fleas: 1\n  free_infectious_fleas: 2\n";
    Fixture seeded(std::vector<int>(N_NODES, 1), seed_yaml);
    const std::vector<float> seeded_state = run_against_reference(seeded.config_path, N_NODES, 6);
    Fixture unseeded(std::vector<int>(N_NODES, 1));
    const std::vector<float> unseeded_state = run_against_reference(unseeded.config_path, N_NODES, 6);
    CHECK(seeded_state != unseeded_state);  // the seed did land
}

TEST_CASE("open-land nodes without venues are fine under several ranks") {
    std::vector<int> venues(N_NODES, 1);
    for (int node = 0; node < N_NODES; node += 3) venues[node] = 0;
    Fixture fixture(venues);
    run_against_reference(fixture.config_path, N_NODES, 3);
}

TEST_CASE("a node with two venues is refused under several ranks only") {
    std::vector<int> venues(N_NODES, 1);
    venues[5] = 2;
    Fixture fixture(venues);
    PlagueRatsJunePlugin plugin(MPI_COMM_WORLD);
    if (world_size() > 1)
        CHECK_THROWS_WITH_AS(plugin.initialise(partition_of(scattered_partition(N_NODES)),
                                               fixture.config_path),
                             doctest::Contains("more than one venue"), std::runtime_error);
    else
        CHECK_NOTHROW(plugin.initialise(partition_of(all_nodes(N_NODES)), fixture.config_path));
}

TEST_CASE("a partition that leaves a node unowned is refused") {
    Fixture fixture(std::vector<int>(N_NODES, 1));
    std::vector<int> owned = scattered_partition(N_NODES);
    owned.erase(std::remove(owned.begin(), owned.end(), 3), owned.end());
    PlagueRatsJunePlugin plugin(MPI_COMM_WORLD);
    CHECK_THROWS_WITH_AS(plugin.initialise(partition_of(owned), fixture.config_path),
                         doctest::Contains("1 of 24 nodes unowned"), std::runtime_error);
}

TEST_CASE("a node owned by two ranks is refused") {
    if (world_size() < 2) return;
    Fixture fixture(std::vector<int>(N_NODES, 1));
    PlagueRatsJunePlugin plugin(MPI_COMM_WORLD);
    CHECK_THROWS_WITH_AS(plugin.initialise(partition_of(all_nodes(N_NODES)), fixture.config_path),
                         doctest::Contains("owned more than once"), std::runtime_error);
}

TEST_CASE("ranks whose rat states differ are stopped at the next day boundary") {
    if (world_size() < 2) return;
    Fixture fixture(std::vector<int>(N_NODES, 1));
    PlagueRatsJunePlugin plugin(MPI_COMM_WORLD);
    plugin.initialise(partition_of(scattered_partition(N_NODES)), fixture.config_path);
    if (world_rank() == 0) plugin.state_for_test()[7 * N_COMPS + FS] += 1.0f;

    float t = 0.0f;
    int thrown_at_slot = -1;
    for (int slot = 0; slot < static_cast<int>(SLOT_HOURS.size()) && thrown_at_slot < 0; ++slot) {
        const float dt = SLOT_HOURS[slot] / 24.0f;
        try {
            plugin.advance(dt, t);
        } catch (const std::runtime_error& error) {
            CHECK(std::string(error.what()).find("differs between ranks at simulated day 1")
                  != std::string::npos);
            thrown_at_slot = slot;
        }
        t += dt;
    }
    CHECK(thrown_at_slot == static_cast<int>(SLOT_HOURS.size()) - 1);  // every rank, last slot of day 0
}

TEST_CASE("real graph (PLAGUE_RATS_MPI_CONFIG) over all ranks matches one rank bit for bit") {
    const char* config_path = std::getenv("PLAGUE_RATS_MPI_CONFIG");
    if (!config_path) return;
    const char* days = std::getenv("PLAGUE_RATS_MPI_DAYS");
    const SimConfig config = load_sim_config(config_path);
    const int n_nodes = load_graph_from_hdf5(config.graph_h5).n_nodes;
    run_against_reference(config_path, n_nodes, days ? std::atoi(days) : 2);
    if (world_rank() == 0)
        MESSAGE("real graph: ", n_nodes, " nodes over ", world_size(), " rank(s): identical");
}

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    doctest::Context context(argc, argv);
    if (world_rank() != 0) context.setOption("out", "/dev/null");
    int failed = context.run();
    int any_failed = 0;
    MPI_Allreduce(&failed, &any_failed, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    MPI_Finalize();
    return any_failed;
}
