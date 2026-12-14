#include "plague_rats/rat_seed.h"
#include "plague_rats/compartments.h"
#include <stdexcept>
#include <string>
#include <sstream>
#include <utility>

namespace plague_rats {

void validate_rat_seed(const RatSeed& seed, int n_nodes) {
    const std::pair<const char*, float> amounts[] = {
        {"infected_rats",           seed.infected_rats},
        {"hosted_infectious_fleas", seed.hosted_infectious_fleas},
        {"free_infectious_fleas",   seed.free_infectious_fleas},
    };
    for (const auto& [name, value] : amounts)
        if (!(value >= 0.0f))
            throw std::invalid_argument(std::string("rat_seed: ") + name + " is "
                                        + std::to_string(value) + ", must be >= 0");
    for (const int node : seed.nodes)
        if (node < 0 || node >= n_nodes)
            throw std::invalid_argument(
                "rat_seed: node " + std::to_string(node) + " is outside the network [0, "
                + std::to_string(n_nodes) + ")");
}

void check_rat_seed_day(const RatSeed& seed, float t_end) {
    if (seed.day > t_end)
        throw std::invalid_argument("rat_seed: day " + std::to_string(seed.day)
                                    + " is after t_end " + std::to_string(t_end));
}

void apply_rat_seed(const RatSeed& seed, float* state, int n_nodes) {
    validate_rat_seed(seed, n_nodes);
    for (const int node : seed.nodes) {
        float* s = state + static_cast<long>(node) * N_COMPS;
        // The new rats carry the node's current susceptible flea burden.
        const float burden = s[RS] > 0.0f ? s[HSS] / s[RS] : 0.0f;
        s[RI]  += seed.infected_rats;
        s[HSI] += seed.infected_rats * burden;
        s[HII] += seed.hosted_infectious_fleas;
        s[FI]  += seed.free_infectious_fleas;
    }
}

std::string describe_rat_seed(const RatSeed& seed) {
    std::ostringstream out;
    out << "day " << seed.day << ", nodes [";
    for (std::size_t i = 0; i < seed.nodes.size(); ++i) out << (i ? ", " : "") << seed.nodes[i];
    out << "], per node: " << seed.infected_rats << " infected rats, "
        << seed.hosted_infectious_fleas << " hosted infectious fleas, "
        << seed.free_infectious_fleas << " free infectious fleas";
    return out.str();
}

PendingRatSeed::PendingRatSeed(std::optional<RatSeed> seed) : seed_(std::move(seed)) {}

bool PendingRatSeed::apply_if_due(float* state, int n_nodes, float t) {
    if (!seed_ || applied_ || t < seed_->day) return false;
    apply_rat_seed(*seed_, state, n_nodes);
    applied_ = true;
    return true;
}

}  // namespace plague_rats
