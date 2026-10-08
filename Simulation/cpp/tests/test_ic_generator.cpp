#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "plague_rats/ic_generator.h"
#include "plague_rats/compartments.h"
#include "plague_rats/ode_params.h"
#include <cmath>

using namespace plague_rats;

static OdeParams default_params() { return OdeParams{}; }

TEST_CASE("IC generator: total rats per node matches rats_per_node") {
    const OdeParams p = default_params();
    IcConfig ic;
    ic.rats_per_node = 25.0f;
    ic.seed_node = -1;  // no seed

    auto state = generate_dfe_initial_state(3, p, ic);
    for (int n = 0; n < 3; ++n) {
        const float* ns = &state[n * N_COMPS];
        float j_total = 0.0f;
        for (int i = 0; i < N_JUV; ++i) j_total += ns[J_STAGE_0 + i];
        const float total = ns[RS] + ns[RI] + ns[RR] + j_total;
        CHECK(total == doctest::Approx(25.0f).epsilon(1e-5f));
    }
}

TEST_CASE("IC generator: juvenile fraction matches analytic DFE ratio d_nat/(m+d_nat)") {
    const OdeParams p = default_params();
    IcConfig ic;
    ic.rats_per_node = 30.0f;
    ic.seed_node = -1;

    auto state = generate_dfe_initial_state(1, p, ic);
    const float* ns = state.data();

    const float expected_jfrac = p.rat_natural_death_rate
                                / (p.rat_maturation_rate + p.rat_natural_death_rate);
    float j_total = 0.0f;
    for (int i = 0; i < N_JUV; ++i) j_total += ns[J_STAGE_0 + i];
    const float actual_jfrac = j_total / ic.rats_per_node;
    CHECK(actual_jfrac == doctest::Approx(expected_jfrac).epsilon(1e-5f));
}

TEST_CASE("IC generator: seed node has infected rats; others do not") {
    const OdeParams p = default_params();
    IcConfig ic;
    ic.rats_per_node      = 25.0f;
    ic.seed_node          = 1;
    ic.seed_infected_frac = 0.05f;

    auto state = generate_dfe_initial_state(3, p, ic);
    CHECK(state[0 * N_COMPS + RI] == doctest::Approx(0.0f).epsilon(1e-7f));
    CHECK(state[2 * N_COMPS + RI] == doctest::Approx(0.0f).epsilon(1e-7f));

    const float adult_per_node = ic.rats_per_node * (1.0f - p.rat_natural_death_rate
                                 / (p.rat_maturation_rate + p.rat_natural_death_rate));
    CHECK(state[1 * N_COMPS + RI] == doctest::Approx(adult_per_node * 0.05f).epsilon(1e-4f));
}

TEST_CASE("IC generator: larval L* satisfies equilibrium condition") {
    // At DFE: b_f*H = (m_L + d_L)*L + c_L * L^2 / (c_f * R_L)
    // where H = fleas_per_rat_init * adult rats (juveniles carry no fleas), R_L = rats_per_node
    const OdeParams p = default_params();
    IcConfig ic;
    ic.rats_per_node      = 25.0f;
    ic.fleas_per_rat_init = 4.0f;
    ic.seed_node          = -1;

    auto state = generate_dfe_initial_state(1, p, ic);
    const float* ns = state.data();

    float L_total = 0.0f;
    for (int i = 0; i < N_LARV; ++i) L_total += ns[L_STAGE_0 + i];

    float J_total = 0.0f;
    for (int i = 0; i < N_JUV; ++i) J_total += ns[J_STAGE_0 + i];
    const float H     = ic.fleas_per_rat_init * (ic.rats_per_node - J_total);
    const float R_L   = ic.rats_per_node;
    const float lhs   = p.flea_birth_rate * H;
    const float rhs_v = (p.larval_maturation_rate + p.larval_death_rate) * L_total
                       + p.larval_competition_rate * L_total * L_total / (p.fleas_per_rat * R_L);
    CHECK(lhs == doctest::Approx(rhs_v).epsilon(1e-3f));
}

TEST_CASE("IC generator: initial flea burden matches fleas_per_rat_init on susceptible class") {
    const OdeParams p = default_params();
    IcConfig ic;
    ic.fleas_per_rat_init = 6.0f;
    ic.seed_node = -1;

    auto state = generate_dfe_initial_state(2, p, ic);
    for (int n = 0; n < 2; ++n) {
        const float* ns = &state[n * N_COMPS];
        CHECK(ns[hSS] == doctest::Approx(6.0f).epsilon(1e-7f));
        // Exposed/infected flea burdens start at zero (DFE)
        CHECK(ns[hES] == doctest::Approx(0.0f).epsilon(1e-7f));
        CHECK(ns[hIS] == doctest::Approx(0.0f).epsilon(1e-7f));
    }
}
