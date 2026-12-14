#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "plague_rats/rat_seed.h"
#include "plague_rats/compartments.h"
#include <cstring>
#include <stdexcept>
#include <vector>

using namespace plague_rats;

// A 4-node state where every compartment has a distinct, non-zero value, so an
// unintended write anywhere shows up.
static std::vector<float> distinct_state(int n_nodes) {
    std::vector<float> s(n_nodes * N_COMPS);
    for (int i = 0; i < static_cast<int>(s.size()); ++i) s[i] = 1.0f + 0.25f * i;
    return s;
}

static float at(const std::vector<float>& s, int node, int comp) {
    return s[node * N_COMPS + comp];
}

TEST_CASE("Rat seed adds RI, HII, FI and the matching HSI at each listed node, and nothing else") {
    constexpr int N = 4;
    const std::vector<float> before = distinct_state(N);
    std::vector<float> after = before;

    RatSeed seed;
    seed.nodes                   = {1, 3};
    seed.infected_rats           = 10.0f;
    seed.hosted_infectious_fleas = 1.0f;
    seed.free_infectious_fleas   = 7.0f;
    apply_rat_seed(seed, after.data(), N);

    for (int node = 0; node < N; ++node) {
        const bool seeded = node == 1 || node == 3;
        for (int c = 0; c < N_COMPS; ++c) {
            CAPTURE(node);
            CAPTURE(c);
            float expected = at(before, node, c);
            if (seeded) {
                const float burden = at(before, node, HSS) / at(before, node, RS);
                if (c == RI)  expected += 10.0f;
                if (c == HSI) expected += 10.0f * burden;
                if (c == HII) expected += 1.0f;
                if (c == FI)  expected += 7.0f;
            }
            // Bit-identical: the same float operations, so exact equality.
            CHECK(at(after, node, c) == expected);
        }
    }
}

TEST_CASE("Rat seed at a node with no susceptible rats adds no hosted susceptible fleas") {
    constexpr int N = 2;
    std::vector<float> state = distinct_state(N);
    state[1 * N_COMPS + RS] = 0.0f;
    const float hsi_before = at(state, 1, HSI);

    RatSeed seed;
    seed.nodes         = {1};
    seed.infected_rats = 10.0f;
    apply_rat_seed(seed, state.data(), N);

    CHECK(at(state, 1, HSI) == hsi_before);
    CHECK(at(state, 1, RI) == at(distinct_state(N), 1, RI) + 10.0f);
}

TEST_CASE("Rat seed rejects a node outside the network, and leaves the state alone") {
    constexpr int N = 4;
    const std::vector<float> before = distinct_state(N);

    for (const int bad : {-1, N}) {
        CAPTURE(bad);
        std::vector<float> state = before;
        RatSeed seed;
        seed.nodes         = {0, bad};
        seed.infected_rats = 1.0f;
        CHECK_THROWS_AS(validate_rat_seed(seed, N), std::invalid_argument);
        CHECK_THROWS_AS(apply_rat_seed(seed, state.data(), N), std::invalid_argument);
        CHECK(state == before);
    }
}

TEST_CASE("Rat seed rejects a negative amount, and leaves the state alone") {
    constexpr int N = 2;
    const std::vector<float> before = distinct_state(N);

    for (int which = 0; which < 3; ++which) {
        CAPTURE(which);
        std::vector<float> state = before;
        RatSeed seed;
        seed.nodes = {0};
        seed.infected_rats           = which == 0 ? -1.0f : 1.0f;
        seed.hosted_infectious_fleas = which == 1 ? -1.0f : 1.0f;
        seed.free_infectious_fleas   = which == 2 ? -1.0f : 1.0f;
        CHECK_THROWS_AS(validate_rat_seed(seed, N), std::invalid_argument);
        CHECK_THROWS_AS(apply_rat_seed(seed, state.data(), N), std::invalid_argument);
        CHECK(state == before);
    }
}

// ── When the seed lands ───────────────────────────────────────────────────────

TEST_CASE("A pending Rat seed lands once, at the first step starting on or after its day") {
    constexpr int   N  = 3;
    constexpr float dt = 0.25f;
    RatSeed seed;
    seed.day           = 2.0f;
    seed.nodes         = {2};
    seed.infected_rats = 5.0f;
    const float ri0 = at(distinct_state(N), 2, RI);

    std::vector<float> state = distinct_state(N);
    PendingRatSeed pending(seed);
    int landings = 0;
    for (int step = 0; step <= 20; ++step) {
        const float t = step * dt;
        CAPTURE(t);
        const bool landed = pending.apply_if_due(state.data(), N, t);
        landings += landed;
        CHECK(landed == (t == 2.0f));
        CHECK(pending.applied() == (t >= 2.0f));
        CHECK(at(state, 2, RI) == (t >= 2.0f ? ri0 + 5.0f : ri0));
    }
    CHECK(landings == 1);
}

TEST_CASE("A pending Rat seed whose day falls between steps lands at the next step") {
    constexpr int N = 1;
    RatSeed seed;
    seed.day           = 1.3f;
    seed.nodes         = {0};
    seed.infected_rats = 1.0f;
    std::vector<float> state = distinct_state(N);
    PendingRatSeed pending(seed);
    CHECK_FALSE(pending.apply_if_due(state.data(), N, 1.0f));
    CHECK(pending.apply_if_due(state.data(), N, 1.5f));
    CHECK_FALSE(pending.apply_if_due(state.data(), N, 2.0f));
}

TEST_CASE("With no Rat seed, nothing is ever applied") {
    constexpr int N = 2;
    const std::vector<float> before = distinct_state(N);
    std::vector<float> state = before;
    PendingRatSeed pending(std::nullopt);
    for (float t : {0.0f, 1.0f, 1000.0f}) CHECK_FALSE(pending.apply_if_due(state.data(), N, t));
    CHECK_FALSE(pending.applied());
    CHECK(state == before);
}

TEST_CASE("A Rat seed's log line gives its day, nodes and amounts") {
    RatSeed seed;
    seed.day = 12; seed.nodes = {360638, 4};
    seed.infected_rats = 10; seed.hosted_infectious_fleas = 1.5f; seed.free_infectious_fleas = 7;
    CHECK(describe_rat_seed(seed) ==
          "day 12, nodes [360638, 4], per node: 10 infected rats, "
          "1.5 hosted infectious fleas, 7 free infectious fleas");
}
