#include "plague_rats/burn_in.h"
#include "plague_rats/compartments.h"
#include "plague_rats/stepper.h"
#include <algorithm>
#include <cmath>
#include <iterator>
#include <sstream>
#include <stdexcept>

namespace plague_rats {

namespace {

constexpr double kDaysPerYear = 365.0;  // the seasonality's period (ode_params.h)

constexpr int kInfectedCompartments[] = {RI, RR, HES, HIS, HEI, HII, HER, HIR, FE, FI};
constexpr const char* kInfectedNames[] = {"RI", "RR", "HES", "HIS", "HEI", "HII", "HER", "HIR", "FE", "FI"};

int steps_per_year(float dt) {
    if (!(dt > 0.0f))
        throw std::invalid_argument("burn_in: dt must be positive");
    const double steps = kDaysPerYear / dt;
    const double rounded = std::round(steps);
    if (std::abs(steps - rounded) > 1e-6 * steps)
        throw std::invalid_argument("burn_in: dt must divide 365 days into whole steps");
    return static_cast<int>(rounded);
}

void check_limits(const BurnInLimits& lim) {
    if (lim.min_years < 1)
        throw std::invalid_argument("burn_in: min_years must be at least 1");
    if (lim.max_years < lim.min_years)
        throw std::invalid_argument("burn_in: max_years must be at least min_years");
    if (!(lim.tolerance > 0.0))
        throw std::invalid_argument("burn_in: tolerance must be positive");
    if (!(lim.floor > 0.0))
        throw std::invalid_argument("burn_in: floor must be positive");
}

}  // namespace

void check_disease_free(const float* state, int n_nodes) {
    for (int n = 0; n < n_nodes; ++n)
        for (std::size_t k = 0; k < std::size(kInfectedCompartments); ++k) {
            const float v = state[n * N_COMPS + kInfectedCompartments[k]];
            if (v != 0.0f) {
                std::ostringstream msg;
                msg << "burn_in: the starting state is not disease-free: node " << n << " has "
                    << kInfectedNames[k] << " = " << v;
                throw std::invalid_argument(msg.str());
            }
        }
}

double year_on_year_change(const float* prev, const float* cur, std::size_t n, double floor) {
    double worst = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double p = prev[i];
        const double change = std::abs(static_cast<double>(cur[i]) - p) / std::max(std::abs(p), floor);
        worst = std::max(worst, change);
    }
    return worst;
}

BurnInResult burn_in(const std::vector<float>& initial_state,
                     const GraphData&          graph,
                     const OdeParams&          params,
                     const RoundDownConfig&    round_down_cfg,
                     float                     dt,
                     const BurnInLimits&       limits,
                     const std::function<void(int year, double change)>& on_year)
{
    check_limits(limits);
    const int n_steps = steps_per_year(dt);
    const int n_nodes = graph.n_nodes;
    if (initial_state.size() != static_cast<std::size_t>(n_nodes) * N_COMPS)
        throw std::invalid_argument("burn_in: the starting state does not match the graph's node count");
    check_disease_free(initial_state.data(), n_nodes);

    // As the plugin: Euler, no ghosts, its round-down. Stochastic infection is
    // off by default, and human pressure is all zero.
    Stepper stepper(n_nodes, 0, Stepper::Method::Euler, round_down_cfg);
    const std::vector<float> no_pressure(n_nodes, 0.0f);

    BurnInResult r;
    r.state = initial_state;
    std::vector<float> year_start;
    for (int year = 1; year <= limits.max_years; ++year) {
        year_start = r.state;
        // The seasonality has period 365, so each year restarts its clock at 0:
        // the t the plugin sees, modulo a year, without float drift.
        for (int i = 0; i < n_steps; ++i)
            stepper.step(r.state.data(), graph.row_ptr.data(), graph.col_idx.data(),
                         params, static_cast<float>(i) * dt, dt, no_pressure.data());

        r.years = year;
        r.last_change = year_on_year_change(year_start.data(), r.state.data(), r.state.size(), limits.floor);
        if (on_year) on_year(year, r.last_change);
        if (year >= limits.min_years && r.last_change < limits.tolerance)
            return r;
    }

    std::ostringstream msg;
    msg << "burn_in: not converged after " << limits.max_years << " years: last year-on-year change "
        << r.last_change << " >= tolerance " << limits.tolerance;
    throw std::runtime_error(msg.str());
}

}  // namespace plague_rats
