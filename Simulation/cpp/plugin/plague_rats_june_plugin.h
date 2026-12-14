#pragma once
#include "plague_rats/network.h"
#include "plague_rats/ode_params.h"
#include "plague_rats/output_writer.h"
#include "plague_rats/rat_seed.h"
#include "plague_rats/stepper.h"
#include "simulation/compartmental_model_plugin.h"

#ifdef PLAGUE_RATS_WITH_MPI
#include <mpi.h>
#endif

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace plague_rats {

/// 64-bit FNV-1a over the bit patterns of the floats: equal only for bit-identical states.
uint64_t hash_state(const std::vector<float>& state);

/// Rats model as a JUNE2 compartmental sidecar.
///
/// Under several MPI ranks every rank steps the whole rat network, not only the
/// nodes it owns. Before each advance the ranks sum their owned human pressure
/// into one full-length vector, and all ranks share one RNG seed, so every copy
/// of the network stays bit-identical to the others. A rank then reads FI only
/// for the nodes it owns.
///
/// Guards, all of which throw on every rank alike:
///   - every node must be owned by exactly one rank (a build without MPI must own all);
///   - under several ranks, no node may have more than one venue (JUNE2 couples only
///     the venues held by the owning rank, so the rest would silently drop out);
///   - under several ranks, once per simulated day the state hashes must agree.
///
/// An optional Rat seed (`rat_seed:` in the YAML) is checked in initialise on every
/// rank and added in advance before the first sub-step whose start time is >= its
/// day, identically on every rank.
class PlagueRatsJunePlugin : public june::ICompartmentalModel {
public:
    /// Uses MPI_COMM_WORLD when MPI is initialised (and the plugin built with MPI),
    /// otherwise runs as a single rank.
    PlagueRatsJunePlugin() = default;
#ifdef PLAGUE_RATS_WITH_MPI
    /// For tests: run over a given communicator (e.g. MPI_COMM_SELF for a serial reference).
    explicit PlagueRatsJunePlugin(MPI_Comm comm) : comm_(comm), comm_given_(true) {}
#endif

    void initialise(const june::NodePartition& partition,
                    const std::string& config_path) override;
    void advance(float dt_days, float current_time_days) override;
    void getCouplingOutputs(float* out, int n_owned_nodes) const override;
    void setCouplingInputs(const float* in, int n_owned_nodes) override;
    void maybeSnapshot(float current_time_days) override;
    int ownedNodeCount() const override;

    int rank_count() const { return n_ranks_; }
    const std::vector<float>& state() const { return state_; }
    std::vector<float>& state_for_test() { return state_; }

private:
    void check_partition() const;
    void check_one_venue_per_node(const std::string& graph_h5) const;
    void gather_human_pressure();
    void check_ranks_agree(long day) const;

    GraphData graph_;
    std::vector<float> state_;
    OdeParams params_;
    float sub_step_dt_ = 0.5f;
    std::vector<int> owned_node_indices_;
    std::unique_ptr<Stepper> stepper_;
    std::unique_ptr<SnapshotWriter> snapshot_writer_;
    PendingRatSeed pending_seed_{std::nullopt};
    std::optional<RatSeed> cfg_rat_seed_;  // for the log line when it lands

    std::vector<float> owned_pressure_;  // [n_nodes] this rank's owned inputs, zero elsewhere
    std::vector<float> human_pressure_;  // [n_nodes] summed over ranks, fed to the Stepper
    long last_checked_day_ = 0;

    int n_ranks_ = 1;
    int rank_    = 0;
#ifdef PLAGUE_RATS_WITH_MPI
    MPI_Comm comm_       = MPI_COMM_NULL;
    bool     comm_given_ = false;
#endif
};

}  // namespace plague_rats
