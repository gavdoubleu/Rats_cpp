#pragma once
#include <optional>
#include <string>
#include <vector>

namespace plague_rats {

// ── Rat seed ──────────────────────────────────────────────────────────────────
// Plague added to chosen nodes on a chosen day of a running simulation. It only
// adds: at each listed node RI += infected_rats, HSI += infected_rats × HSS/RS
// (the susceptible flea burden the new rats carry; 0 if RS = 0),
// HII += hosted_infectious_fleas, FI += free_infectious_fleas. Every other
// compartment and node is left exactly as it was.
struct RatSeed {
    float            day = 0.0f;  // days since the run start (the seasonality's clock)
    std::vector<int> nodes;       // node indices, each in [0, n_nodes)
    float infected_rats           = 0.0f;  // added to RI at each node
    float hosted_infectious_fleas = 0.0f;  // added to HII at each node
    float free_infectious_fleas   = 0.0f;  // added to FI at each node
};

/// Throw std::invalid_argument if a node is outside [0, n_nodes) or an amount
/// is negative.
void validate_rat_seed(const RatSeed& seed, int n_nodes);

/// Throw std::invalid_argument if the seed's day is after t_end (it would never land).
void check_rat_seed_day(const RatSeed& seed, float t_end);

/// Add the seed to state (float[n_nodes * N_COMPS], row-major). Validates first.
void apply_rat_seed(const RatSeed& seed, float* state, int n_nodes);

/// One line for logs: day, nodes and amounts.
std::string describe_rat_seed(const RatSeed& seed);

// ── When the seed lands ───────────────────────────────────────────────────────
// Holds an optional seed until it is due. Call apply_if_due with the start time
// of each step, before stepping: the seed is added once, at the first call whose
// t >= day. With no seed it never changes the state.
class PendingRatSeed {
public:
    explicit PendingRatSeed(std::optional<RatSeed> seed);

    /// Add the seed if it is due and not yet applied. Returns true if it landed now.
    bool apply_if_due(float* state, int n_nodes, float t);

    bool applied() const { return applied_; }

private:
    std::optional<RatSeed> seed_;
    bool applied_ = false;
};

}  // namespace plague_rats
