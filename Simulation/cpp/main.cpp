#include "plague_rats/state_io.h"
#include "plague_rats/network.h"
#include "plague_rats/ode.h"
#include "plague_rats/stepper.h"
#include "plague_rats/output_writer.h"
#include "plague_rats/rat_seed.h"
#include <stdexcept>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <chrono>

static void print_help(const char* program_name) {
    std::cout << "Usage: " << program_name << " <config.yaml>\n\n"
              << "Run the plague-rats spatial ODE simulation.\n\n"
              << "Arguments:\n"
              << "  <config.yaml>   Simulation config (see configs/medieval_run/run.yaml for an example).\n\n"
              << "Options:\n"
              << "  -h, --help      Show this message and exit.\n";
}

int main(int argc, char* argv[]) {
    if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
        print_help(argv[0]);
        return 0;
    }
    if (argc != 2) {
        std::cerr << "Usage: plague_rats_cpp <config.yaml>  (--help for more)\n";
        return 1;
    }
    
    clock_t before = clock();
    
    try {
      
        const plague_rats::SimConfig cfg = plague_rats::load_sim_config(argv[1]);
        std::cout << "Loaded config: t_end=" << cfg.t_end
                  << " dt=" << cfg.dt << "\n";

	const auto t_start = std::chrono::high_resolution_clock::now();
	
        const plague_rats::GraphData graph = plague_rats::load_graph_from_hdf5(cfg.graph_h5);
        std::cout << "Loaded graph: " << graph.n_nodes << " nodes, "
                  << graph.col_idx.size() << " edges\n";

        auto t_mark = std::chrono::high_resolution_clock::now();
	std::cout << "Loading graph took " << std::chrono::duration<double>(t_mark - t_start).count() << " s\n";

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

        plague_rats::Stepper::Method method = plague_rats::Stepper::Method::Euler;
        if (cfg.integrator == "rk4")
            method = plague_rats::Stepper::Method::RK4;
        else if (cfg.integrator != "euler")
            throw std::runtime_error("Unknown integrator: " + cfg.integrator);

        plague_rats::Stepper stepper(graph.n_nodes, 0, method, cfg.round_down_cfg);

        // Rat seed: checked now, added once before the first step starting at or after its day.
        if (cfg.rat_seed) {
            plague_rats::validate_rat_seed(*cfg.rat_seed, graph.n_nodes);
            plague_rats::check_rat_seed_day(*cfg.rat_seed, cfg.t_end);
            std::cout << "Rat seed: " << plague_rats::describe_rat_seed(*cfg.rat_seed) << "\n";
        }
        plague_rats::PendingRatSeed pending_seed(cfg.rat_seed);

        t_mark = std::chrono::high_resolution_clock::now();	
	std::cout << "Full setup took " << std::chrono::duration<double>(t_mark - t_start).count() << " s\n";	

        const int n_steps = static_cast<int>(std::lround(cfg.t_end / cfg.dt));
        double writer_seconds = 0.0;
        for (int step = 0; step <= n_steps; ++step) {
            const float t = step * cfg.dt;
            if (pending_seed.apply_if_due(state.data(), graph.n_nodes, t))
                std::cout << "Rat seed landed at t=" << t << "\n";
            {
                auto tw0 = std::chrono::high_resolution_clock::now();
                writer.maybe_record(state.data(), t);
                writer_seconds += std::chrono::duration<double>(
                    std::chrono::high_resolution_clock::now() - tw0).count();
            }
            if (step < n_steps)
                stepper.step(
                    state.data(),
                    graph.row_ptr.data(),
                    graph.col_idx.data(),
                    cfg.params,
                    t,
                    cfg.dt);

            if (step % (n_steps / 10 + 1) == 0)
                std::cout << "  t=" << t << " / " << cfg.t_end << "               \r" << std::flush;
        }

	const auto t_finish = std::chrono::high_resolution_clock::now();
        const double loop_seconds = std::chrono::duration<double>(t_finish - t_mark).count();
	std::cout << "Step loop took " << loop_seconds
		  << " s,   = " << loop_seconds / (double)n_steps << " s / step\n";
	std::cout << "Full simulation took "
		  << std::chrono::duration<double>(t_finish - t_start).count()
		  << " s\n";

        // ── Diagnostics breakdown ─────────────────────────────────────────────
        const auto& diag = stepper.diagnostics();
        const double stepper_seconds = diag.flea_host_rats_seconds
                                     + diag.accessible_rats_seconds
                                     + diag.compute_rhs_seconds
                                     + diag.state_update_seconds;
        const double total_accounted = stepper_seconds + writer_seconds;
        auto pct = [&](double s) { return 100.0 * s / total_accounted; };
        std::cout << "\n=== Stepper diagnostics ("
                  << n_steps << " steps, "
                  << (cfg.integrator) << ", "
                  << diag.rhs_eval_count << " RHS evals) ===\n";
        std::cout << "  compute_flea_host_rats  : " << diag.flea_host_rats_seconds
                  << " s  (" << pct(diag.flea_host_rats_seconds) << "%)\n";
        std::cout << "  compute_accessible_rats : " << diag.accessible_rats_seconds
                  << " s  (" << pct(diag.accessible_rats_seconds) << "%)\n";
        std::cout << "  compute_rhs             : " << diag.compute_rhs_seconds
                  << " s  (" << pct(diag.compute_rhs_seconds) << "%)\n";
        std::cout << "  state_updates           : " << diag.state_update_seconds
                  << " s  (" << pct(diag.state_update_seconds) << "%)\n";
        std::cout << "  writer.maybe_record     : " << writer_seconds
                  << " s  (" << pct(writer_seconds) << "%)\n";
        std::cout << "  ─────────────────────────────────────────────────────\n";
        std::cout << "  total accounted         : " << total_accounted << " s\n";
	
        writer.flush();
        std::cout << "\nDone. " << writer.snapshots_recorded()
		  << " snapshots written to "
                  << bin_path << "\n";

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
