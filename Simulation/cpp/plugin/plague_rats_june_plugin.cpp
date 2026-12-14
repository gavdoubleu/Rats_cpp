#include "plague_rats_june_plugin.h"

#include "plague_rats/compartments.h"
#include "plague_rats/spatial_binning.h"
#include "plague_rats/state_io.h"

#include <H5Cpp.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace plague_rats {

uint64_t hash_state(const std::vector<float>& state)
{
    uint64_t hash = 14695981039346656037ULL;
    for (float value : state) {
        uint32_t bits;
        std::memcpy(&bits, &value, sizeof bits);
        hash ^= bits;
        hash *= 1099511628211ULL;
    }
    return hash;
}

namespace {

// Venues per node from /nodes/venue_id_ptr; empty when the graph has none.
std::vector<int> read_venue_id_ptr(const std::string& graph_h5)
{
    H5::H5File file(graph_h5, H5F_ACC_RDONLY);
    if (H5Lexists(file.getId(), "nodes", H5P_DEFAULT) <= 0 ||
        H5Lexists(file.getId(), "nodes/venue_id_ptr", H5P_DEFAULT) <= 0)
        return {};
    H5::DataSet dataset = file.openDataSet("nodes/venue_id_ptr");
    hsize_t dims[1];
    dataset.getSpace().getSimpleExtentDims(dims);
    std::vector<int> venue_id_ptr(dims[0]);
    dataset.read(venue_id_ptr.data(), H5::PredType::NATIVE_INT32);
    return venue_id_ptr;
}

}  // namespace

void PlagueRatsJunePlugin::initialise(const june::NodePartition& partition,
                                      const std::string& config_path)
{
#ifdef PLAGUE_RATS_WITH_MPI
    if (!comm_given_) {
        int initialised = 0, finalised = 0;
        MPI_Initialized(&initialised);
        MPI_Finalized(&finalised);
        comm_ = (initialised && !finalised) ? MPI_COMM_WORLD : MPI_COMM_NULL;
    }
    if (comm_ != MPI_COMM_NULL) {
        MPI_Comm_size(comm_, &n_ranks_);
        MPI_Comm_rank(comm_, &rank_);
    }
#endif

    SimConfig cfg = load_sim_config(config_path);

    graph_  = load_graph_from_hdf5(cfg.graph_h5);
    state_  = load_initial_state_hdf5(cfg.initial_state_h5, graph_.n_nodes);
    params_ = cfg.params;
    sub_step_dt_ = cfg.dt;

    owned_node_indices_ = partition.owned_node_indices;
    check_partition();
    if (n_ranks_ > 1)
        check_one_venue_per_node(cfg.graph_h5);

    // Every rank reads the same config, so a bad seed throws on all of them alike.
    if (cfg.rat_seed) {
        validate_rat_seed(*cfg.rat_seed, graph_.n_nodes);
        check_rat_seed_day(*cfg.rat_seed, cfg.t_end);
    }
    pending_seed_ = PendingRatSeed(cfg.rat_seed);
    cfg_rat_seed_ = cfg.rat_seed;

    owned_pressure_.assign(graph_.n_nodes, 0.0f);
    human_pressure_.assign(graph_.n_nodes, 0.0f);

    if (rank_ == 0) {
        // Logged so a config whose round-down list is missing is noticed.
        std::cout << "[plague_rats] round-down: ";
        if (cfg.round_down_cfg.enabled)
            std::cout << "on, " << cfg.round_down_cfg.entries.size()
                      << " compartments, threshold "
                      << cfg.round_down_cfg.entries.front().adj_threshold << std::endl;
        else
            std::cout << "off" << std::endl;
        std::cout << "[plague_rats] " << n_ranks_ << " rank(s), each stepping all "
                  << graph_.n_nodes << " nodes" << std::endl;
        std::cout << "[plague_rats] rat seed: "
                  << (cfg.rat_seed ? describe_rat_seed(*cfg.rat_seed) : std::string("none"))
                  << std::endl;
    }

    stepper_ = std::make_unique<Stepper>(graph_.n_nodes, 0, Stepper::Method::Euler,
                                         cfg.round_down_cfg);
    // One seed on every rank: each rank steps the whole network and must draw
    // the same numbers, or the copies diverge.
    stepper_->configure_stochastic(cfg.stochastic_flea_infection, cfg.rng_seed);

    // Every rank holds the same state, so one writer is enough.
    if (rank_ == 0 && !cfg.output_directory.empty() &&
        !cfg.output_compartment_indices.empty()) {
        const std::string bin_path  = cfg.output_directory + "/" + cfg.output_file;
        const std::string meta_path = bin_path + ".meta.yaml";

        std::vector<int> node_to_bin;
        int n_bins = 0;
        std::vector<float> bin_centroid_lat, bin_centroid_lon;
        if (cfg.aggregation_cell_size_m > 0.0f) {
            if (graph_.latitudes.empty() || graph_.longitudes.empty())
                throw std::runtime_error(
                    "output.aggregation_cell_size_m set but graph HDF5 has no "
                    "/nodes/latitudes,/nodes/longitudes datasets");
            buildGridBins(graph_, cfg.aggregation_cell_size_m, node_to_bin, n_bins,
                          bin_centroid_lat, bin_centroid_lon);
        }

        snapshot_writer_ = std::make_unique<SnapshotWriter>(
            bin_path, meta_path,
            graph_.n_nodes,
            cfg.output_compartment_indices,
            cfg.output_compartment_names,
            cfg.snapshot_interval_days,
            cfg.flush_interval_days,
            cfg.t_end,
            cfg.dt,
            node_to_bin, n_bins, bin_centroid_lat, bin_centroid_lon);
    }
}

// Every node must be owned by exactly one rank: a node owned twice would have its
// pressure counted twice, a node owned by none would never be coupled. A plugin
// built without MPI must therefore own every node; one that does not is running
// under several ranks and would diverge.
void PlagueRatsJunePlugin::check_partition() const
{
    const int n_nodes = graph_.n_nodes;
    // Last slot counts owned indices outside [0, n_nodes).
    std::vector<int> owners(n_nodes + 1, 0);
    for (int node : owned_node_indices_) {
        if (node >= 0 && node < n_nodes) ++owners[node];
        else ++owners[n_nodes];
    }
#ifdef PLAGUE_RATS_WITH_MPI
    if (n_ranks_ > 1)
        MPI_Allreduce(MPI_IN_PLACE, owners.data(), n_nodes + 1, MPI_INT, MPI_SUM, comm_);
#endif
    int unowned = 0, shared = 0;
    for (int node = 0; node < n_nodes; ++node) {
        if (owners[node] == 0) ++unowned;
        else if (owners[node] > 1) ++shared;
    }
    if (unowned == 0 && shared == 0 && owners[n_nodes] == 0) return;

    std::ostringstream message;
    message << "[plague_rats] node partition is not one owner per node across "
            << n_ranks_ << " rank(s): " << unowned << " of " << n_nodes
            << " nodes unowned, " << shared << " owned more than once, "
            << owners[n_nodes] << " owned indices out of range.";
#ifndef PLAGUE_RATS_WITH_MPI
    if (unowned > 0)
        message << " This plugin was built without MPI (PLAGUE_RATS_MPI=OFF) and"
                   " must own every node; under several ranks each would step its"
                   " own diverging copy of the rat network. Rebuild with"
                   " -DPLAGUE_RATS_MPI=ON or run on one rank.";
#endif
    throw std::runtime_error(message.str());
}

// JUNE2 maps a node's venues to the node only on the rank that owns the node, so
// venues of a node held by any other rank would neither deposit into the rats nor
// feel their force of infection. One venue per node rules that out.
void PlagueRatsJunePlugin::check_one_venue_per_node(const std::string& graph_h5) const
{
    const std::vector<int> venue_id_ptr = read_venue_id_ptr(graph_h5);
    int multi_venue_nodes = 0, example = -1;
    for (size_t node = 0; node + 1 < venue_id_ptr.size(); ++node) {
        if (venue_id_ptr[node + 1] - venue_id_ptr[node] > 1) {
            if (example < 0) example = static_cast<int>(node);
            ++multi_venue_nodes;
        }
    }
    if (multi_venue_nodes == 0) return;

    std::ostringstream message;
    message << "[plague_rats] " << multi_venue_nodes << " node(s) of " << graph_h5
            << " have more than one venue (first: node " << example << "), which "
            << n_ranks_ << " ranks cannot run: JUNE2 couples a node only to the venues"
               " held by the rank that owns it, so venues on other ranks would silently"
               " leave the rat coupling. Run on one rank, or change JUNE2 so every rank"
               " maps the venues it holds to their nodes.";
    throw std::runtime_error(message.str());
}

void PlagueRatsJunePlugin::gather_human_pressure()
{
#ifdef PLAGUE_RATS_WITH_MPI
    if (n_ranks_ > 1) {
        // Each node has one owner, so each sum is one value plus zeros: exact.
        MPI_Allreduce(owned_pressure_.data(), human_pressure_.data(), graph_.n_nodes,
                      MPI_FLOAT, MPI_SUM, comm_);
        return;
    }
#endif
    human_pressure_ = owned_pressure_;
}

void PlagueRatsJunePlugin::check_ranks_agree(long day) const
{
#ifdef PLAGUE_RATS_WITH_MPI
    const uint64_t hash = hash_state(state_);
    // max(hash) and max(~hash) = ~min(hash) in one reduction.
    uint64_t extremes[2] = {hash, ~hash};
    MPI_Allreduce(MPI_IN_PLACE, extremes, 2, MPI_UINT64_T, MPI_MAX, comm_);
    const uint64_t max_hash = extremes[0], min_hash = ~extremes[1];
    if (max_hash == min_hash) return;

    std::ostringstream message;
    message << "[plague_rats] rat state differs between ranks at simulated day " << day
            << " (rank " << rank_ << " hash " << std::hex << hash << ", min " << min_hash
            << ", max " << max_hash << "): the replicated rat network has diverged.";
    throw std::runtime_error(message.str());
#else
    (void)day;
#endif
}

void PlagueRatsJunePlugin::advance(float dt_days, float current_time_days)
{
    gather_human_pressure();

    float remaining = dt_days;
    float t = current_time_days;
    while (remaining > 1e-6f) {
        if (pending_seed_.apply_if_due(state_.data(), graph_.n_nodes, t) && rank_ == 0)
            std::cout << "[plague_rats] rat seed landed at t=" << t << ": "
                      << describe_rat_seed(*cfg_rat_seed_) << std::endl;
        const float dt = std::min(sub_step_dt_, remaining);
        stepper_->step(state_.data(),
                       graph_.row_ptr.data(), graph_.col_idx.data(),
                       params_, t, dt,
                       human_pressure_.data());
        t += dt;
        remaining -= dt;
    }

    if (n_ranks_ > 1) {
        const long day = static_cast<long>(std::floor(current_time_days + dt_days + 1e-4f));
        if (day > last_checked_day_) {
            check_ranks_agree(day);
            last_checked_day_ = day;
        }
    }
}

void PlagueRatsJunePlugin::getCouplingOutputs(float* out, int n_owned_nodes) const
{
    for (int i = 0; i < n_owned_nodes; ++i)
        out[i] = state_[owned_node_indices_[i] * N_COMPS + FI];
}

void PlagueRatsJunePlugin::setCouplingInputs(const float* in, int n_owned_nodes)
{
    // Only owned entries are ever written, so the rest stay zero for the sum.
    for (int i = 0; i < n_owned_nodes; ++i)
        owned_pressure_[owned_node_indices_[i]] = in[i];
}

void PlagueRatsJunePlugin::maybeSnapshot(float current_time_days)
{
    if (snapshot_writer_)
        snapshot_writer_->maybe_record(state_.data(), current_time_days);
}

int PlagueRatsJunePlugin::ownedNodeCount() const
{
    return static_cast<int>(owned_node_indices_.size());
}

}  // namespace plague_rats

extern "C" {
    int compartmental_model_interface_version = june::COMPARTMENTAL_MODEL_INTERFACE_VERSION;

    june::ICompartmentalModel* create_compartmental_model() {
        return new plague_rats::PlagueRatsJunePlugin;
    }

    void destroy_compartmental_model(june::ICompartmentalModel* model) {
        delete model;
    }
}
