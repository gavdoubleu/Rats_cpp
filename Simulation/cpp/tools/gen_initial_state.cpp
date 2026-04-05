/// gen_initial_state — generate DFE initial conditions for a plague_rats_cpp run.
///
/// Usage:
///   gen_initial_state <config.yaml> [--seed-node N] [--seed-frac F]
///
/// Reads model/ode_params from config.yaml, loads the graph HDF5 to get n_nodes,
/// computes a DFE initial state, and writes it to the path specified by
/// input.initial_state_h5 in the config.
#include "plague_rats/state_io.h"
#include "plague_rats/network.h"
#include "plague_rats/ic_generator.h"
#include <cstdlib>
#include <iostream>
#include <string>

int main(int argc, char* argv[]) {
    if (argc < 2) {
        std::cerr << "Usage: gen_initial_state <config.yaml> "
                     "[--seed-node N] [--seed-frac F] "
                     "[--rats-per-node R] [--fleas-per-rat F]\n";
        return 1;
    }

    try {
        plague_rats::SimConfig cfg = plague_rats::load_sim_config(argv[1]);

        plague_rats::IcConfig ic;
        for (int i = 2; i < argc - 1; ++i) {
            const std::string flag = argv[i];
            if      (flag == "--seed-node")      ic.seed_node          = std::atoi(argv[++i]);
            else if (flag == "--seed-frac")      ic.seed_infected_frac = std::atof(argv[++i]);
            else if (flag == "--rats-per-node")  ic.rats_per_node      = std::atof(argv[++i]);
            else if (flag == "--fleas-per-rat")  ic.fleas_per_rat_init = std::atof(argv[++i]);
            else { std::cerr << "Unknown flag: " << flag << "\n"; return 1; }
        }

        std::cout << "Loading graph from: " << cfg.graph_h5 << "\n";
        const plague_rats::GraphData graph = plague_rats::load_graph_from_hdf5(cfg.graph_h5);
        std::cout << "  " << graph.n_nodes << " nodes\n";

        std::cout << "Generating DFE initial state (seed node " << ic.seed_node
                  << ", frac=" << ic.seed_infected_frac << ")...\n";
        auto state = plague_rats::generate_dfe_initial_state(graph.n_nodes, cfg.params, ic);

        std::cout << "Writing to: " << cfg.initial_state_h5 << "\n";
        plague_rats::write_initial_state_hdf5(cfg.initial_state_h5, state.data(), graph.n_nodes);

        const double mb = static_cast<double>(state.size()) * sizeof(float) / 1e6;
        std::cout << "Done. Wrote " << graph.n_nodes << " x "
                  << plague_rats::N_COMPS << " = "
                  << state.size() << " floats (" << mb << " MB)\n";

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
