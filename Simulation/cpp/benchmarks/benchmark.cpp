/// benchmark — time plague_rats_cpp Euler integration on a large graph.
///
/// Usage:
///   benchmark <config.yaml> [--steps N] [--warmup W]
///
/// By default runs the full simulation (all round(t_end/dt) steps) and reports
/// the actual measured wall time. Pass --steps N to run only N steps and
/// extrapolate instead (useful for quick profiling at large node counts).
///
/// Reports:
///   - wall-clock time per step
///   - million node-compartment updates per second
///   - actual or projected time for a full t_end-day run
#include "plague_rats/state_io.h"
#include "plague_rats/network.h"
#include "plague_rats/ode.h"
#include "plague_rats/ic_generator.h"
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>

int main(int argc, char* argv[]) {
    if (argc < 2) {
        std::cerr << "Usage: benchmark <config.yaml> [--steps N] [--warmup W]\n";
        return 1;
    }

    int  n_timed_steps  = -1;  // -1 = full simulation (round(t_end/dt) steps)
    int  n_warmup       = 2;

    for (int i = 2; i < argc - 1; ++i) {
        const std::string flag = argv[i];
        if      (flag == "--steps")  n_timed_steps = std::atoi(argv[++i]);
        else if (flag == "--warmup") n_warmup       = std::atoi(argv[++i]);
        else { std::cerr << "Unknown flag: " << flag << "\n"; return 1; }
    }

    try {
        plague_rats::SimConfig cfg = plague_rats::load_sim_config(argv[1]);

        // Resolve full-run step count from config
        const int n_steps_full = static_cast<int>(std::lround(cfg.t_end / cfg.dt));
        const bool is_full_run = (n_timed_steps < 0);
        if (is_full_run) n_timed_steps = n_steps_full;

        std::cout << "Loading graph: " << cfg.graph_h5 << "\n";
        const plague_rats::GraphData graph = plague_rats::load_graph_from_hdf5(cfg.graph_h5);
        std::cout << "  " << graph.n_nodes << " nodes, "
                  << graph.col_idx.size() << " directed edges\n";

        std::vector<float> state;
        if (!cfg.initial_state_h5.empty()) {
            std::cout << "Loading initial state: " << cfg.initial_state_h5 << "\n";
            try {
                state = plague_rats::load_initial_state_hdf5(cfg.initial_state_h5, graph.n_nodes);
            } catch (...) {
                std::cout << "  (not found — generating DFE state)\n";
                state = plague_rats::generate_dfe_initial_state(
                    graph.n_nodes, cfg.params, plague_rats::IcConfig{});
            }
        } else {
            std::cout << "Generating DFE initial state\n";
            state = plague_rats::generate_dfe_initial_state(
                graph.n_nodes, cfg.params, plague_rats::IcConfig{});
        }

        // Warmup (not timed)
        if (n_warmup > 0) {
            std::cout << "Warming up (" << n_warmup << " steps)...\n";
            for (int s = 0; s < n_warmup; ++s)
                plague_rats::euler_step(state.data(),
                                        graph.row_ptr.data(),
                                        graph.col_idx.data(),
                                        graph.n_nodes,
                                        cfg.params,
                                        static_cast<float>(s) * cfg.dt,
                                        cfg.dt);
        }

        // Timed run
        if (is_full_run)
            std::cout << "Running full simulation (" << n_timed_steps << " steps, t_end="
                      << cfg.t_end << " days)...\n";
        else
            std::cout << "Timing " << n_timed_steps << " steps (extrapolation mode)...\n";

        const auto t_start = std::chrono::high_resolution_clock::now();
        for (int s = 0; s < n_timed_steps; ++s)
            plague_rats::euler_step(state.data(),
                                    graph.row_ptr.data(),
                                    graph.col_idx.data(),
                                    graph.n_nodes,
                                    cfg.params,
                                    static_cast<float>(s + n_warmup) * cfg.dt,
                                    cfg.dt);
        const auto t_end_clock = std::chrono::high_resolution_clock::now();

        const double elapsed_s   = std::chrono::duration<double>(t_end_clock - t_start).count();
        const double ms_per_step = elapsed_s / n_timed_steps * 1e3;
        const double mnc_per_sec = static_cast<double>(n_timed_steps)
                                 * graph.n_nodes * plague_rats::N_COMPS
                                 / elapsed_s / 1e6;

        // For full run: sim_min is the actual measured time.
        // For step-limited: sim_min is extrapolated from the sampled per-step time.
        const double sim_min = ms_per_step * n_steps_full / 60e3;

        std::cout << "\n── Results ──────────────────────────────────────────\n";
        std::cout << "  Steps timed          : " << n_timed_steps << "\n";
        std::cout << "  Total elapsed        : " << elapsed_s     << " s\n";
        std::cout << "  Per step             : " << ms_per_step   << " ms\n";
        std::cout << "  Throughput           : " << mnc_per_sec   << " M node-comps/s\n";
        std::cout << "  dt                   : " << cfg.dt        << " days\n";
        std::cout << "  Steps/sim            : " << n_steps_full  << "\n";
        if (is_full_run)
            std::cout << "  Total sim time       : " << sim_min  << " min\n";
        else
            std::cout << "  Projected 365-day run: " << sim_min  << " min\n";
        std::cout << "─────────────────────────────────────────────────────\n";

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
