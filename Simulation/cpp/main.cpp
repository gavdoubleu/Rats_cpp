#include "plague_rats/state_io.h"
#include "plague_rats/network.h"
#include "plague_rats/ode.h"
#include "plague_rats/output_writer.h"
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc, char* argv[]) {
    if (argc != 2) {
        std::cerr << "Usage: plague_rats_cpp <config.yaml>\n";
        return 1;
    }

    try {
        const plague_rats::SimConfig cfg = plague_rats::load_sim_config(argv[1]);
        std::cout << "Loaded config: t_end=" << cfg.t_end
                  << " dt=" << cfg.dt << "\n";

        const plague_rats::GraphData graph = plague_rats::load_graph_from_hdf5(cfg.graph_h5);
        std::cout << "Loaded graph: " << graph.n_nodes << " nodes, "
                  << graph.col_idx.size() << " edges\n";

        std::vector<float> state = plague_rats::load_initial_state_hdf5(
            cfg.initial_state_h5, graph.n_nodes);
        std::cout << "Loaded initial state: " << graph.n_nodes
                  << " nodes x " << plague_rats::N_COMPS << " compartments\n";

        std::filesystem::create_directories(cfg.output_directory);
        const std::string bin_path  = cfg.output_directory + cfg.output_file;
        const std::string meta_path = cfg.output_directory + cfg.output_file + ".meta.yaml";

        plague_rats::SnapshotWriter writer(
            bin_path, meta_path,
            graph.n_nodes,
            cfg.output_compartment_indices,
            cfg.output_compartment_names,
            cfg.snapshot_interval_days,
            cfg.flush_interval_days,
            cfg.t_end,
            cfg.dt);

        const int n_steps = static_cast<int>(std::lround(cfg.t_end / cfg.dt));
        for (int step = 0; step <= n_steps; ++step) {
            const float t = step * cfg.dt;
            writer.maybe_record(state.data(), t);
            if (step < n_steps)
                plague_rats::euler_step(
                    state.data(),
                    graph.row_ptr.data(),
                    graph.col_idx.data(),
                    graph.n_nodes,
                    cfg.params,
                    t,
                    cfg.dt);

            if (step % (n_steps / 10 + 1) == 0)
                std::cout << "  t=" << t << " / " << cfg.t_end << "\r" << std::flush;
        }
        writer.flush();
        std::cout << "\nDone. " << writer.snapshots_recorded() << " snapshots written to "
                  << bin_path << "\n";

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
