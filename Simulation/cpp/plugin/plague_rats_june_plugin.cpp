#include "plague_rats/compartments.h"
#include "plague_rats/network.h"
#include "plague_rats/ode_params.h"
#include "plague_rats/output_writer.h"
#include "plague_rats/spatial_binning.h"
#include "plague_rats/state_io.h"
#include "plague_rats/stepper.h"
#include "simulation/compartmental_model_plugin.h"

#include <algorithm>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using namespace plague_rats;

class PlagueRatsJunePlugin : public june::ICompartmentalModel {
public:
    void initialise(const june::NodePartition& partition,
                    const std::string& config_path) override
    {
        SimConfig cfg = load_sim_config(config_path);

        graph_  = load_graph_from_hdf5(cfg.graph_h5);
        state_  = load_initial_state_hdf5(cfg.initial_state_h5, graph_.n_nodes);
        params_ = cfg.params;
        sub_step_dt_ = cfg.dt;

        owned_node_indices_ = partition.owned_node_indices;
        human_pressure_buf_.assign(graph_.n_nodes, 0.0f);

        // Logged so a config whose round-down list is missing is noticed.
        std::cout << "[plague_rats] round-down: ";
        if (cfg.round_down_cfg.enabled)
            std::cout << "on, " << cfg.round_down_cfg.entries.size()
                      << " compartments, threshold "
                      << cfg.round_down_cfg.entries.front().adj_threshold << std::endl;
        else
            std::cout << "off" << std::endl;

        stepper_ = std::make_unique<Stepper>(graph_.n_nodes, 0, Stepper::Method::Euler,
                                             cfg.round_down_cfg);

        const uint64_t rank_offset = owned_node_indices_.empty()
            ? 0ULL : static_cast<uint64_t>(owned_node_indices_[0]);
        stepper_->configure_stochastic(cfg.stochastic_flea_infection,
                                       cfg.rng_seed + rank_offset);

        if (!cfg.output_directory.empty() && !cfg.output_compartment_indices.empty()) {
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

    void advance(float dt_days, float current_time_days) override
    {
        float remaining = dt_days;
        float t = current_time_days;
        while (remaining > 1e-6f) {
            const float dt = std::min(sub_step_dt_, remaining);
            stepper_->step(state_.data(),
                           graph_.row_ptr.data(), graph_.col_idx.data(),
                           params_, t, dt,
                           human_pressure_buf_.data());
            t += dt;
            remaining -= dt;
        }
    }

    void getCouplingOutputs(float* out, int n_owned_nodes) const override
    {
        for (int i = 0; i < n_owned_nodes; ++i)
            out[i] = state_[owned_node_indices_[i] * N_COMPS + FI];
    }

    void setCouplingInputs(const float* in, int n_owned_nodes) override
    {
        std::fill(human_pressure_buf_.begin(), human_pressure_buf_.end(), 0.0f);
        for (int i = 0; i < n_owned_nodes; ++i)
            human_pressure_buf_[owned_node_indices_[i]] = in[i];
    }

    void maybeSnapshot(float current_time_days) override
    {
        if (snapshot_writer_)
            snapshot_writer_->maybe_record(state_.data(), current_time_days);
    }

    int ownedNodeCount() const override
    {
        return static_cast<int>(owned_node_indices_.size());
    }

private:
    GraphData graph_;
    std::vector<float> state_;
    std::vector<float> human_pressure_buf_;
    OdeParams params_;
    float sub_step_dt_ = 0.5f;
    std::vector<int> owned_node_indices_;
    std::unique_ptr<Stepper> stepper_;
    std::unique_ptr<SnapshotWriter> snapshot_writer_;
};

extern "C" {
    int compartmental_model_interface_version = june::COMPARTMENTAL_MODEL_INTERFACE_VERSION;

    june::ICompartmentalModel* create_compartmental_model() {
        return new PlagueRatsJunePlugin;
    }

    void destroy_compartmental_model(june::ICompartmentalModel* model) {
        delete model;
    }
}
