/// gen_initial_state — generate DFE initial conditions for a plague_rats_cpp run.
///
/// Usage:
///   gen_initial_state <config.yaml> [--seed-node N] [--seed-frac F]
///
/// Reads model/ode_params from config.yaml, loads the graph HDF5 to get n_nodes,
/// computes a DFE initial state, and writes it to the path specified by
/// input.initial_state_h5 in the config.
///
/// If init_config.yaml exists in the same directory as config.yaml, it is loaded
/// to set IC parameters and seed compartment overrides.
#include "plague_rats/state_io.h"
#include "plague_rats/network.h"
#include "plague_rats/ic_generator.h"
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>

static void print_help(const char* program_name) {
    std::cout << "Usage: " << program_name << " <config.yaml> [options]\n\n"
              << "Generate a DFE initial state for plague_rats_cpp.\n"
              << "Seed compartments are set via init_config.yaml in the config directory.\n\n"
              << "Options:\n"
              << "  --seed-node N      Node index where infection is seeded.        [default: 0]\n"
              << "  --seed-frac F      Fraction of adults infected at seed node.    [default: 0.01]\n"
              << "  --rats-per-node R  Initial total rats (adults+juveniles)/node.  [default: 25.0]\n"
              << "  --fleas-per-rat F  Initial fleas per adult rat (HSY = F x RY).  [default: 4.0]\n"
              << "  -h, --help         Show this message and exit.\n\n"
              << "Example:\n"
              << "  ./build/gen_initial_state configs/medieval_run/run.yaml --seed-node 42\n";
}

int main(int argc, char* argv[]) {
    if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
        print_help(argv[0]);
        return 0;
    }
    if (argc < 2) {
        std::cerr << "Usage: gen_initial_state <config.yaml> [options]  (--help for more)\n";
        return 1;
    }

    try {
        const std::string yaml_path = argv[1];
        plague_rats::SimConfig cfg = plague_rats::load_sim_config(yaml_path);

        // Auto-discover init_config.yaml in same directory as main config
        plague_rats::IcConfig ic;
        const auto last_slash = yaml_path.rfind('/');
        const std::string config_dir = (last_slash != std::string::npos)
                                     ? yaml_path.substr(0, last_slash)
                                     : ".";
        const std::string ic_yaml = config_dir + "/init_config.yaml";
        if (std::ifstream(ic_yaml)) {
            ic = plague_rats::load_ic_config(ic_yaml);
            std::cout << "Loaded IC config from: " << ic_yaml << "\n";
        }

        for (int i = 2; i < argc - 1; ++i) {
            const std::string flag = argv[i];
            if      (flag == "--seed-node")     ic.seed_node          = std::atoi(argv[++i]);
            else if (flag == "--seed-frac")     ic.seed_infected_frac = std::atof(argv[++i]);
            else if (flag == "--rats-per-node") ic.rats_per_node      = std::atof(argv[++i]);
            else if (flag == "--fleas-per-rat") ic.fleas_per_rat_init = std::atof(argv[++i]);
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
