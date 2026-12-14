/// burn_in — write the Seasonal disease-free state: a plague-free rat state run
/// forward whole seasonal years until it is on its yearly orbit (t = 0 of a run).
///
/// Usage:
///   burn_in <rats_config.yaml> --start <plague_free.h5> --out <seasonal.h5>
///           [--min-years N] [--max-years N] [--tolerance X] [--floor X]
///
/// The rats config supplies the graph, ODE parameters, round-down and dt, as the
/// JUNE2 plugin reads them; the plugin always steps with Euler, and so does this.
/// Its initial state, output, rat seed and stochastic settings are not used.
#include "plague_rats/burn_in.h"
#include "plague_rats/network.h"
#include "plague_rats/state_io.h"
#include <chrono>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

void print_help(const char* prog) {
    const plague_rats::BurnInLimits d;
    std::cout
        << "Usage: " << prog << " <rats_config.yaml> --start <plague_free.h5> --out <seasonal.h5> [options]\n\n"
        << "Run a plague-free rat state forward whole years (365 days) with the plugin's stepper,\n"
        << "no human pressure and no stochastic infection, until the year-on-year change\n"
        << "max |Δ| / max(|previous|, floor) is below the tolerance. Writes the state at the end of\n"
        << "that year. Fails, writing nothing, if max years pass first.\n\n"
        << "Options:\n"
        << "  --start PATH     Plague-free starting state (HDF5 /initial_state).   [required]\n"
        << "  --out PATH       Output state; must not exist.                       [required]\n"
        << "  --min-years N    Run at least N years.                               [default: " << d.min_years << "]\n"
        << "  --max-years N    Fail after N years without convergence.             [default: " << d.max_years << "]\n"
        << "  --tolerance X    Year-on-year change to stop below.                  [default: " << d.tolerance << "]\n"
        << "  --floor X        Absolute floor under the relative change (animals). [default: " << d.floor << "]\n"
        << "  -h, --help       Show this message and exit.\n";
}

}  // namespace

int main(int argc, char* argv[]) {
    using namespace plague_rats;
    namespace fs = std::filesystem;

    std::string config_path, start_path, out_path;
    BurnInLimits limits;
    try {
        for (int i = 1; i < argc; ++i) {
            const std::string a = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argc) throw std::invalid_argument(a + " needs a value");
                return argv[++i];
            };
            if (a == "-h" || a == "--help") { print_help(argv[0]); return 0; }
            else if (a == "--start")     start_path       = value();
            else if (a == "--out")       out_path         = value();
            else if (a == "--min-years") limits.min_years = std::stoi(value());
            else if (a == "--max-years") limits.max_years = std::stoi(value());
            else if (a == "--tolerance") limits.tolerance = std::stod(value());
            else if (a == "--floor")     limits.floor     = std::stod(value());
            else if (!a.empty() && a[0] == '-') throw std::invalid_argument("unknown option " + a);
            else if (config_path.empty()) config_path = a;
            else throw std::invalid_argument("unexpected argument " + a);
        }
        if (config_path.empty() || start_path.empty() || out_path.empty())
            throw std::invalid_argument("a rats config, --start and --out are required");
    } catch (const std::exception& e) {
        std::cerr << "burn_in: " << e.what() << "  (--help for usage)\n";
        return 1;
    }

    // Refuse before any work: a whole-network Burn-in takes tens of minutes.
    if (fs::exists(out_path)) {
        std::cerr << "burn_in: output " << out_path << " already exists; refusing to overwrite it\n";
        return 1;
    }

    try {
        const SimConfig cfg   = load_sim_config(config_path);
        const GraphData graph = load_graph_from_hdf5(cfg.graph_h5);
        const std::vector<float> start = load_initial_state_hdf5(start_path, graph.n_nodes);

        std::cout << "config:      " << config_path << "\n"
                  << "graph:       " << cfg.graph_h5 << " (" << graph.n_nodes << " nodes)\n"
                  << "start:       " << start_path << "\n"
                  << "out:         " << out_path << "\n"
                  << "stepper:     euler (as the plugin), dt " << cfg.dt << " days\n"
                  << "round-down:  " << (cfg.round_down_cfg.enabled
                                             ? std::to_string(cfg.round_down_cfg.entries.size()) +
                                                   " compartments, threshold " +
                                                   std::to_string(cfg.round_down_cfg.entries.front().adj_threshold)
                                             : std::string("off")) << "\n"
                  << "limits:      min " << limits.min_years << " years, max " << limits.max_years
                  << " years, tolerance " << limits.tolerance << ", floor " << limits.floor << "\n";
        if (cfg.integrator != "euler")
            std::cout << "note:        config integrator '" << cfg.integrator
                      << "' ignored; the plugin steps with Euler\n";
        if (cfg.stochastic_flea_infection)
            std::cout << "note:        config stochastic_flea_infection ignored; the Burn-in is deterministic\n";
        if (cfg.rat_seed)
            std::cout << "note:        config rat_seed ignored; the Burn-in is disease-free\n";
        std::cout << std::flush;

        const auto t0 = std::chrono::steady_clock::now();
        const BurnInResult r = burn_in(start, graph, cfg.params, cfg.round_down_cfg, cfg.dt, limits,
            [&](int year, double change) {
                const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                std::cout << "year " << year << ": change " << change << " (" << s << " s)" << std::endl;
            });

        // Checked again: something may have written it during the run.
        if (fs::exists(out_path)) {
            std::cerr << "burn_in: output " << out_path << " appeared during the run; refusing to overwrite it\n";
            return 1;
        }
        write_initial_state_hdf5(out_path, r.state.data(), graph.n_nodes);

        std::cout << "years run:    " << r.years << "\n"
                  << "final change: " << r.last_change << "\n"
                  << "wrote:        " << out_path << std::endl;
        return 0;
    } catch (const std::exception& e) {
        const std::string msg = e.what();
        std::cerr << (msg.rfind("burn_in:", 0) == 0 ? "" : "burn_in: ") << msg << "\n";
        return 1;
    }
}
