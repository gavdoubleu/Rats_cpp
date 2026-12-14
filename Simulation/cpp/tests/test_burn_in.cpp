#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "plague_rats/burn_in.h"
#include "plague_rats/compartments.h"
#include <stdexcept>
#include <vector>

using namespace plague_rats;

// A 5-node ring, i <-> (i±1) mod 5, with one extra edge 0 <-> 2 so the nodes do
// not all have the same number of neighbours.
static GraphData small_graph() {
    constexpr int N = 5;
    std::vector<std::vector<int>> nbrs(N);
    for (int i = 0; i < N; ++i) {
        nbrs[i].push_back((i + N - 1) % N);
        nbrs[i].push_back((i + 1) % N);
    }
    nbrs[0].push_back(2);
    nbrs[2].push_back(0);

    GraphData g;
    g.n_nodes = N;
    g.row_ptr.push_back(0);
    for (const auto& ns : nbrs) {
        for (int j : ns) g.col_idx.push_back(j);
        g.row_ptr.push_back(static_cast<int>(g.col_idx.size()));
    }
    return g;
}

// Plague-free, deliberately off the seasonal orbit, and different at each node.
static std::vector<float> plague_free_state(int n_nodes) {
    std::vector<float> s(n_nodes * N_COMPS, 0.0f);
    for (int n = 0; n < n_nodes; ++n) {
        float* ns = &s[n * N_COMPS];
        ns[RS]  = 20.0f + 2.0f * n;
        ns[HSS] = 4.0f * ns[RS];
        ns[FS]  = 40.0f;
        for (int i = 0; i < N_JUV;  ++i) ns[J_STAGE_0 + i] = 1.0f;
        for (int i = 0; i < N_LARV; ++i) ns[L_STAGE_0 + i] = 8.0f;
    }
    return s;
}

// Default OdeParams: seasonality on.
static const OdeParams kParams{};
static const RoundDownConfig kNoRoundDown{};
static constexpr float kDt = 0.5f;

TEST_CASE("Year-on-year change is the largest |Δ| relative to max(|previous|, floor)") {
    const std::vector<float> prev = {100.0f, 0.0f, 0.5f, -4.0f};
    const std::vector<float> cur  = {101.0f, 0.2f, 0.5f, -4.0f};
    // 1/100 = 0.01; 0.2/max(0, 1) = 0.2; 0; 0.
    CHECK(year_on_year_change(prev.data(), cur.data(), prev.size(), 1.0) == doctest::Approx(0.2));
    // With a floor of 10 the zero entry gives 0.02, the 100 entry still 0.01.
    CHECK(year_on_year_change(prev.data(), cur.data(), prev.size(), 10.0) == doctest::Approx(0.02));
    CHECK(year_on_year_change(prev.data(), prev.data(), prev.size(), 1.0) == 0.0);
}

TEST_CASE("Burn-in converges on a seasonal graph: at or after min years, below tolerance, and stays there") {
    const GraphData g = small_graph();
    BurnInLimits lim;
    lim.min_years = 3;
    lim.max_years = 200;
    lim.tolerance = 1e-4;
    lim.floor     = 1.0;

    std::vector<double> changes;
    const BurnInResult r = burn_in(plague_free_state(g.n_nodes), g, kParams, kNoRoundDown, kDt, lim,
                                   [&](int, double c) { changes.push_back(c); });

    CHECK(r.years >= lim.min_years);
    CHECK(r.years <= lim.max_years);
    CHECK(r.last_change < lim.tolerance);
    REQUIRE(static_cast<int>(changes.size()) == r.years);
    CHECK(changes.back() == r.last_change);
    REQUIRE(r.state.size() == static_cast<size_t>(g.n_nodes * N_COMPS));
    CHECK_NOTHROW(check_disease_free(r.state.data(), g.n_nodes));

    // One more year from the output moves it by less than the tolerance.
    BurnInLimits one = lim;
    one.min_years = 1;
    one.max_years = 1;
    BurnInResult again;
    CHECK_NOTHROW(again = burn_in(r.state, g, kParams, kNoRoundDown, kDt, one));
    CHECK(again.years == 1);
    CHECK(again.last_change < lim.tolerance);

    // A larger minimum is honoured even once converged.
    BurnInLimits longer = lim;
    longer.min_years = r.years + 2;
    CHECK(burn_in(plague_free_state(g.n_nodes), g, kParams, kNoRoundDown, kDt, longer).years
          == r.years + 2);
}

TEST_CASE("Burn-in fails when max years pass without convergence") {
    const GraphData g = small_graph();
    BurnInLimits lim;
    lim.min_years = 1;
    lim.max_years = 2;
    lim.tolerance = 1e-12;
    CHECK_THROWS_AS(burn_in(plague_free_state(g.n_nodes), g, kParams, kNoRoundDown, kDt, lim),
                    std::runtime_error);
}

TEST_CASE("Burn-in refuses a starting state with any infection") {
    const GraphData g = small_graph();
    BurnInLimits lim;
    lim.max_years = 5;
    for (const int c : {RI, RR, HES, HIS, HEI, HII, HER, HIR, FE, FI}) {
        CAPTURE(c);
        std::vector<float> s = plague_free_state(g.n_nodes);
        s[3 * N_COMPS + c] = 0.1f;
        CHECK_THROWS_AS(check_disease_free(s.data(), g.n_nodes), std::invalid_argument);
        CHECK_THROWS_AS(burn_in(s, g, kParams, kNoRoundDown, kDt, lim), std::invalid_argument);
    }
    CHECK_NOTHROW(check_disease_free(plague_free_state(g.n_nodes).data(), g.n_nodes));
}

TEST_CASE("Burn-in rejects bad limits, a dt that does not divide a year, and a state of the wrong size") {
    const GraphData g = small_graph();
    const std::vector<float> s = plague_free_state(g.n_nodes);
    BurnInLimits lim;

    BurnInLimits bad = lim;
    bad.min_years = 0;
    CHECK_THROWS_AS(burn_in(s, g, kParams, kNoRoundDown, kDt, bad), std::invalid_argument);
    bad = lim;
    bad.max_years = lim.min_years - 1;
    CHECK_THROWS_AS(burn_in(s, g, kParams, kNoRoundDown, kDt, bad), std::invalid_argument);
    bad = lim;
    bad.tolerance = 0.0;
    CHECK_THROWS_AS(burn_in(s, g, kParams, kNoRoundDown, kDt, bad), std::invalid_argument);
    bad = lim;
    bad.floor = 0.0;
    CHECK_THROWS_AS(burn_in(s, g, kParams, kNoRoundDown, kDt, bad), std::invalid_argument);

    CHECK_THROWS_AS(burn_in(s, g, kParams, kNoRoundDown, 0.7f, lim), std::invalid_argument);
    CHECK_THROWS_AS(burn_in(s, g, kParams, kNoRoundDown, 0.0f, lim), std::invalid_argument);

    const std::vector<float> short_state(s.begin(), s.end() - 1);
    CHECK_THROWS_AS(burn_in(short_state, g, kParams, kNoRoundDown, kDt, lim), std::invalid_argument);
}
