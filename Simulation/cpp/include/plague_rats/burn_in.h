#pragma once
#include "plague_rats/network.h"
#include "plague_rats/ode_params.h"
#include "plague_rats/round_down_config.h"
#include <cstddef>
#include <functional>
#include <vector>

namespace plague_rats {

// ── Burn-in ───────────────────────────────────────────────────────────────────
// Runs a disease-free state forward whole seasonal years (365 days) until it is
// on its yearly orbit, so it can serve as t = 0 of a run. Uses the plugin's own
// Stepper (Euler, as the plugin), round-down and ODE parameters, with no human
// pressure and stochastic infection off: deterministic and disease-free.
//
// After each year it measures the year-on-year change, the maximum over nodes and
// compartments of |Δ| / max(|previous|, floor). It stops at the first year, from
// min_years on, whose change is below tolerance. It throws std::runtime_error if
// max_years pass without that, so a state off its orbit is never returned.

struct BurnInLimits {
    int    min_years = 3;
    int    max_years = 20;
    double tolerance = 1e-4;
    double floor     = 1.0;   // absolute floor (animals) under the relative change
};

struct BurnInResult {
    std::vector<float> state;   // at the end of the last whole year (t = 0 of the seasonality)
    int    years       = 0;     // years run
    double last_change = 0.0;   // change over the last year
};

/// Throw std::invalid_argument if any node holds infection: RI, RR, or any
/// exposed or infectious flea (HES, HIS, HEI, HII, HER, HIR, FE, FI).
void check_disease_free(const float* state, int n_nodes);

/// max over i of |cur[i] - prev[i]| / max(|prev[i]|, floor).
double year_on_year_change(const float* prev, const float* cur, std::size_t n, double floor);

/// Run the Burn-in. initial_state is float[graph.n_nodes * N_COMPS], row-major.
/// dt must divide 365 days into a whole number of steps. on_year, if given, is
/// called after each year with the year number and its change.
BurnInResult burn_in(const std::vector<float>& initial_state,
                     const GraphData&          graph,
                     const OdeParams&          params,
                     const RoundDownConfig&    round_down_cfg,
                     float                     dt,
                     const BurnInLimits&       limits,
                     const std::function<void(int year, double change)>& on_year = nullptr);

}  // namespace plague_rats
