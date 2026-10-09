#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "plague_rats/ode.h"
#include "plague_rats/compartments.h"
#include "plague_rats/ode_params.h"
#include "test_helpers.h"
#include "regression_baseline.h"
#include <cstring>
#include <cmath>
#include <numeric>

using namespace plague_rats;

// Full node state used in all single-node regression tests.
// Matches the Python-generated baseline (all seasonality amplitudes = 0, t=0).
static void fill_regression_state(float* state) {
    std::memset(state, 0, N_COMPS * sizeof(float));
    state[RS]  = 20.0f;  state[RI]  = 2.0f;   state[RR]  = 1.0f;
    state[HSS] = 3.0f;   state[HES] = 0.5f;   state[HIS] = 0.2f;
    state[HSI] = 3.0f;   state[HEI] = 0.5f;   state[HII] = 0.1f;
    state[HSR] = 2.5f;   state[HER] = 0.3f;   state[HIR] = 0.1f;
    state[FS]  = 10.0f;  state[FE]  = 2.0f;   state[FI]  = 1.0f;
    for (int i = 0; i < N_JUV;  ++i) state[J_STAGE_0 + i] = 1.5f;
    for (int i = 0; i < N_LARV; ++i) state[L_STAGE_0 + i] = 5.0f;
}

// Flea-host (adult) rats for the regression state: RS+RI+RR; juveniles carry no fleas.
static constexpr float REGRESSION_FLEA_HOST_RATS = 20.0f + 2.0f + 1.0f;

// Attach fluxes for isolated node (no neighbours):
// attach = F / (flea_host_rats + R_half)
static float regression_attach_flux_s() {
    return 10.0f / (REGRESSION_FLEA_HOST_RATS + OdeParams{}.flea_attachment_half_saturation);
}
static float regression_attach_flux_e() {
    return 2.0f  / (REGRESSION_FLEA_HOST_RATS + OdeParams{}.flea_attachment_half_saturation);
}
static float regression_attach_flux_i() {
    return 1.0f  / (REGRESSION_FLEA_HOST_RATS + OdeParams{}.flea_attachment_half_saturation);
}


// ── Slice 1.1: Rat SIR sub-terms ─────────────────────────────────────────────

TEST_CASE("Slice 1.1: dRS sign and magnitude with no fleas and no infected rats") {
    // In a plague-free state (RI=0, HIS=0) with waning=0:
    //   dRS = -d_nat*RS + k*m*J[last] + waning*RR
    float state[N_COMPS] = {};
    state[RS] = 20.0f;
    for (int i = 0; i < N_JUV; ++i) state[J_STAGE_0 + i] = 1.0f;

    OdeParams p = no_seasonality_params();
    float rhs[N_COMPS] = {};
    // isolated node: accessible_rats = flea-host rats = RS
    const float living = 20.0f;
    const float denom  = living + p.flea_attachment_half_saturation;

    compute_node_rhs(state, p, 0.0f, 0.0f, 0.0f, living, compute_seasonal_rates(p, 0.0f), 0.0f, rhs);

    const float stage_rate  = N_JUV * p.rat_maturation_rate;
    const float expected_dRS = -p.rat_natural_death_rate * 20.0f
                               + stage_rate * state[J_STAGE_0 + N_JUV - 1]
                               + p.rat_waning_immunity_rate * 0.0f;
    CHECK(rhs[RS] == doctest::Approx(expected_dRS).epsilon(1e-5f));
    CHECK(rhs[RI] == doctest::Approx(0.0f).epsilon(1e-5f)); // no FOI
    CHECK(rhs[RR] == doctest::Approx(0.0f).epsilon(1e-5f)); // no recovery
}

TEST_CASE("Slice 1.1: dRS + dRI + dRR accounts only for adult rat natural death") {
    // Total adult change = -(d_nat)*(RS+RI+RR) + maturation_inflow
    // Net loss of adults = d_nat*(RS+RI+RR) + plague_death*RI - maturation_inflow
    float state[N_COMPS] = {};
    state[RS] = 20.0f; state[RI] = 2.0f; state[RR] = 1.0f;
    for (int i = 0; i < N_JUV; ++i) state[J_STAGE_0 + i] = 1.0f;
    state[HIS] = 0.5f;  // some infectious fleas on susceptibles

    OdeParams p = no_seasonality_params();
    float rhs[N_COMPS] = {};
    const float living = 23.0f;
    compute_node_rhs(state, p, 0.0f, 0.0f, 0.0f, living, compute_seasonal_rates(p, 0.0f), 0.0f, rhs);

    const float stage_rate        = N_JUV * p.rat_maturation_rate;
    const float maturation_inflow = stage_rate * state[J_STAGE_0 + N_JUV - 1];
    const float natural_loss      = p.rat_natural_death_rate * (20.0f + 2.0f + 1.0f);
    const float plague_loss       = p.rat_death_rate * 2.0f;
    const float expected_sum      = maturation_inflow - natural_loss - plague_loss;
    CHECK(rhs[RS] + rhs[RI] + rhs[RR] == doctest::Approx(expected_sum).epsilon(1e-5f));
}


// ── Slice 1.2: Juvenile chain ─────────────────────────────────────────────────

TEST_CASE("Slice 1.2: Juvenile chain - inflow enters only stage 0") {
    // At DFE: plague-free, all-susceptible adults, no FOI.
    // Birth flux > 0; only J[0] should receive it directly.
    float state[N_COMPS] = {};
    state[RS] = 25.0f;
    for (int i = 0; i < N_JUV; ++i) state[J_STAGE_0 + i] = 2.0f;

    OdeParams p = no_seasonality_params();
    float rhs[N_COMPS] = {};
    const float living = 25.0f;
    compute_node_rhs(state, p, 0.0f, 0.0f, 0.0f, living, compute_seasonal_rates(p, 0.0f), 0.0f, rhs);

    // Stage 0 gets birth flux; stage 1+ only get outflow from previous stage.
    // This check only applies when N_JUV >= 2.
    const float stage_rate = N_JUV * p.rat_maturation_rate;
    const float d_nat = p.rat_natural_death_rate;
    if (N_JUV >= 2) {
        const float expected_dJ1 = stage_rate * state[J_STAGE_0 + 0]
                                   - (stage_rate + d_nat) * state[J_STAGE_0 + 1];
        CHECK(rhs[J_STAGE_0 + 1] == doctest::Approx(expected_dJ1).epsilon(1e-5f));
    }
}

TEST_CASE("Slice 1.2: Last juvenile stage drains into RS") {
    // dRS must include + stage_rate * J[N_JUV-1]
    float state[N_COMPS] = {};
    state[RS] = 20.0f;
    for (int i = 0; i < N_JUV; ++i) state[J_STAGE_0 + i] = 1.0f;

    OdeParams p = no_seasonality_params();
    float rhs[N_COMPS] = {};
    const float living = 20.0f;
    compute_node_rhs(state, p, 0.0f, 0.0f, 0.0f, living, compute_seasonal_rates(p, 0.0f), 0.0f, rhs);

    const float stage_rate = N_JUV * p.rat_maturation_rate;
    // dJ[last]: inflow is stage_rate*J[last-1] for N_JUV>1, birth_flux for N_JUV==1
    if (N_JUV >= 2) {
        const float expected_dJ_last = stage_rate * state[J_STAGE_0 + N_JUV - 2]
                                       - (stage_rate + p.rat_natural_death_rate) * state[J_STAGE_0 + N_JUV - 1];
        CHECK(rhs[J_STAGE_0 + N_JUV - 1] == doctest::Approx(expected_dJ_last).epsilon(1e-5f));
    }
    // dRS always includes + stage_rate * J[last] (valid for any N_JUV)
    const float dRS_with_maturation = -p.rat_natural_death_rate * 20.0f + stage_rate * state[J_STAGE_0 + N_JUV - 1];
    CHECK(rhs[RS] == doctest::Approx(dRS_with_maturation).epsilon(1e-5f));
}


// ── Slice 1.3: Flea burden on susceptible rats ────────────────────────────────

TEST_CASE("Slice 1.3: dh_SS - attachment increases burden, detachment decreases it") {
    float state[N_COMPS] = {};
    state[RS] = 20.0f;
    state[HSS] = 3.0f;

    OdeParams p = no_seasonality_params();
    float rhs[N_COMPS] = {};
    const float living = 20.0f;
    const float attach_s = 5.0f / (living + p.flea_attachment_half_saturation);

    compute_node_rhs(state, p, attach_s, 0.0f, 0.0f, living, compute_seasonal_rates(p, 0.0f), 0.0f, rhs);

    // rho_eff_s = detach + ir*(HSS+HES+HIS)
    const float rho_eff_s = p.flea_detachment_rate
                           + p.flea_immune_response_rate * (3.0f + 0.0f + 0.0f);
    // dh_SS = -rho_eff_s*HSS + attach_rate*attach_flux_s  (no maturation/waning dilution: RS only, no RR or J)
    const float expected = -rho_eff_s * 3.0f + p.flea_attachment_rate * attach_s;
    CHECK(rhs[HSS] == doctest::Approx(expected).epsilon(1e-4f));
}

TEST_CASE("Slice 1.3: dh_IS progression term") {
    // HIS should increase from HES progression
    float state[N_COMPS] = {};
    state[RS] = 20.0f;
    state[HES] = 2.0f;
    state[HIS] = 0.1f;

    OdeParams p = no_seasonality_params();
    float rhs[N_COMPS] = {};
    const float living = 20.0f;
    compute_node_rhs(state, p, 0.0f, 0.0f, 0.0f, living, compute_seasonal_rates(p, 0.0f), 0.0f, rhs);

    // rho_eff_s = detach_rate (no immune: HSS=HES=HIS=0 except HES=2, HIS=0.1)
    const float rho_eff_s = p.flea_detachment_rate
                           + p.flea_immune_response_rate * (0.0f + 2.0f + 0.1f);
    const float expected = -(rho_eff_s + p.infectious_flea_death_rate) * 0.1f
                           + p.flea_progression_rate * 2.0f;
    CHECK(rhs[HIS] == doctest::Approx(expected).epsilon(1e-4f));
}


// ── Slice 1.4: Free flea conservation ────────────────────────────────────────

TEST_CASE("Slice 1.4: Free flea + hosted flea total conserved when birth/death balanced") {
    // Set up: no larvae, no births, no natural death, no plague death.
    // Only detachment ↔ attachment cycling should conserve total flea count.
    float state[N_COMPS] = {};
    state[RS]  = 20.0f;
    state[HSS] = 5.0f;   // hosted susceptible fleas per susceptible rat = 5
    state[FS]  = 10.0f;  // free susceptible fleas

    OdeParams p = no_seasonality_params();
    p.flea_birth_rate            = 0.0f;
    p.rat_natural_death_rate     = 0.0f;
    p.rat_death_rate             = 0.0f;
    p.larval_maturation_rate     = 0.0f;
    p.free_flea_death_rate       = 0.0f;
    p.infectious_flea_death_rate = 0.0f;
    p.flea_progression_rate      = 0.0f;
    p.flea_exposure_rate         = 0.0f;
    p.rat_birth_rate             = 0.0f;
    // Zero immune response: immune response kills fleas (not detach-to-free),
    // which would break conservation. Pure detachment must balance attachment.
    p.flea_immune_response_rate  = 0.0f;

    float rhs[N_COMPS] = {};
    const float living = 20.0f;
    const float attach_s = state[FS] / (living + p.flea_attachment_half_saturation);
    compute_node_rhs(state, p, attach_s, 0.0f, 0.0f, living, compute_seasonal_rates(p, 0.0f), 0.0f, rhs);

    // d(total_S_fleas)/dt = d(HSS * RS)/dt + dFS/dt
    // d(HSS*RS)/dt ≈ dh_SS*RS + HSS*dRS
    // With no birth/death, dRS ≈ 0 (only flea equations matter here)
    // Total = hosted + free.  Detachment → free; attachment → hosted. Should net to 0.
    const float d_hosted_S = rhs[HSS] * state[RS];  // d(HSS*RS)/dt ≈ dh_SS * RS  (dRS≈0)
    const float d_free_S   = rhs[FS];
    CHECK(d_hosted_S + d_free_S == doctest::Approx(0.0f).epsilon(1e-3f));
}


// ── Slice 1.4b: Juveniles carry no fleas ──────────────────────────────────────

static void fill_all_classes_state(float* state, float juvenile_per_stage) {
    std::memset(state, 0, N_COMPS * sizeof(float));
    state[RS]  = 20.0f;  state[RI]  = 3.0f;   state[RR]  = 2.0f;
    state[HSS] = 3.0f;   state[HES] = 0.5f;   state[HIS] = 0.2f;
    state[HSI] = 3.0f;   state[HEI] = 0.5f;   state[HII] = 0.1f;
    state[HSR] = 2.5f;   state[HER] = 0.3f;   state[HIR] = 0.1f;
    state[FS]  = 10.0f;  state[FE]  = 2.0f;   state[FI]  = 1.0f;
    for (int i = 0; i < N_JUV; ++i) state[J_STAGE_0 + i] = juvenile_per_stage;
}

TEST_CASE("Slice 1.4b: dRI does not depend on the juvenile count") {
    const OdeParams p = no_seasonality_params();
    const SeasonalRates seasonal_rates = compute_seasonal_rates(p, 0.0f);
    float state_few_juveniles[N_COMPS], state_many_juveniles[N_COMPS];
    fill_all_classes_state(state_few_juveniles,  0.0f);
    fill_all_classes_state(state_many_juveniles, 10.0f);

    const float flea_host_rats = 25.0f;
    float rhs_few[N_COMPS] = {}, rhs_many[N_COMPS] = {};
    compute_node_rhs(state_few_juveniles,  p, 0.1f, 0.02f, 0.01f, flea_host_rats, seasonal_rates, 0.0f, rhs_few);
    compute_node_rhs(state_many_juveniles, p, 0.1f, 0.02f, 0.01f, flea_host_rats, seasonal_rates, 0.0f, rhs_many);
    CHECK(rhs_few[RI] == doctest::Approx(rhs_many[RI]).epsilon(1e-6f));
}

TEST_CASE("Slice 1.4b: compute_flea_host_rats counts adults only") {
    float state[N_COMPS];
    fill_all_classes_state(state, 7.0f);
    float flea_host_rats = -1.0f;
    compute_flea_host_rats(state, 1, &flea_host_rats);
    CHECK(flea_host_rats == doctest::Approx(25.0f).epsilon(1e-7f));
}

TEST_CASE("Slice 1.4b: total fleas conserved across all classes, incl. maturation, waning, recovery, infection") {
    // With flea births, all deaths, progression, immune response and human forcing
    // off, fleas only move between hosts and the free pool, so the total
    //   sum_X sum_Y hXY * R_Y + FS + FE + FI
    // is conserved. Maturing juveniles join RS flea-free, so maturation must not
    // create or destroy fleas; attachment conserves only if R_A excludes juveniles.
    OdeParams p = no_seasonality_params();
    p.flea_birth_rate            = 0.0f;
    p.rat_birth_rate             = 0.0f;
    p.rat_natural_death_rate     = 0.0f;
    p.rat_death_rate             = 0.0f;
    p.free_flea_death_rate       = 0.0f;
    p.infectious_flea_death_rate = 0.0f;
    p.flea_progression_rate      = 0.0f;
    p.flea_immune_response_rate  = 0.0f;
    p.larval_maturation_rate     = 0.0f;

    float state[N_COMPS];
    fill_all_classes_state(state, 2.0f);   // juveniles present and maturing

    float flea_host_rats = 0.0f;
    compute_flea_host_rats(state, 1, &flea_host_rats);
    const float denominator = flea_host_rats + p.flea_attachment_half_saturation;
    float rhs[N_COMPS] = {};
    compute_node_rhs(state, p, state[FS] / denominator, state[FE] / denominator, state[FI] / denominator,
                     flea_host_rats, compute_seasonal_rates(p, 0.0f), 0.0f, rhs);

    // Sanity: maturation into RS is active.
    REQUIRE(rhs[RS] != doctest::Approx(0.0f));

    const int host_of_burden_group[3] = {RS, RI, RR};
    const int first_burden_of_group[3] = {HSS, HSI, HSR};
    float total_flea_rate = rhs[FS] + rhs[FE] + rhs[FI];
    for (int group = 0; group < 3; ++group) {
        const int host = host_of_burden_group[group];
        for (int flea_class = 0; flea_class < 3; ++flea_class) {
            const int burden = first_burden_of_group[group] + flea_class;
            total_flea_rate += rhs[burden] * state[host] + state[burden] * rhs[host];
        }
    }
    CHECK(total_flea_rate == doctest::Approx(0.0f).epsilon(1e-4f).scale(1.0f));
}


// ── Slice 1.5: Larval chain ───────────────────────────────────────────────────

TEST_CASE("Slice 1.5: Larval stage 0 receives flea birth flux, stage 1+ do not directly") {
    float state[N_COMPS] = {};
    state[RS]  = 20.0f;
    state[HSS] = 3.0f;
    for (int i = 0; i < N_LARV; ++i) state[L_STAGE_0 + i] = 1.0f;

    OdeParams p = no_seasonality_params();
    float rhs[N_COMPS] = {};
    const float living = 20.0f;
    compute_node_rhs(state, p, 0.0f, 0.0f, 0.0f, living, compute_seasonal_rates(p, 0.0f), 0.0f, rhs);

    const float stage_rate    = N_LARV * p.larval_maturation_rate;
    const float L_total       = N_LARV * 1.0f;
    const float larval_cap    = p.fleas_per_rat * living;
    const float d_eff         = p.larval_death_rate
                               + p.larval_competition_rate * L_total / larval_cap;
    const float hosted_total  = state[HSS] * state[RS]; // 60.0 hosted fleas
    const float birth_flux    = p.flea_birth_rate * hosted_total;

    // L[1]: inflow = stage_rate*L[0], not birth_flux — only meaningful when N_LARV >= 2
    if (N_LARV >= 2) {
        const float expected_dL1 = stage_rate * state[L_STAGE_0 + 0]
                                   - (stage_rate + d_eff) * state[L_STAGE_0 + 1];
        CHECK(rhs[L_STAGE_0 + 1] == doctest::Approx(expected_dL1).epsilon(1e-4f));
    }

    // L[0]: inflow = birth_flux
    const float expected_dL0 = birth_flux - (stage_rate + d_eff) * state[L_STAGE_0 + 0];
    CHECK(rhs[L_STAGE_0 + 0] == doctest::Approx(expected_dL0).epsilon(1e-3f));
}


// ── Slice 1.6: Full single-node regression vs Python dydt_node ───────────────

TEST_CASE("Slice 1.6: Full node RHS matches Python dydt_node to 1e-4 relative tolerance") {
    // Expected values generated by Python ode.py with all seasonality amplitudes=0, t=0.
    // See scripts/gen_regression_baseline.py
    const float* expected = REGRESSION_NODE_RHS;

    float state[N_COMPS];
    fill_regression_state(state);

    OdeParams p = no_seasonality_params();
    float rhs[N_COMPS] = {};

    compute_node_rhs(state, p,
                     regression_attach_flux_s(),
                     regression_attach_flux_e(),
                     regression_attach_flux_i(),
                     REGRESSION_FLEA_HOST_RATS,
                     compute_seasonal_rates(p, 0.0f), 0.0f, rhs);

    const float abs_threshold = 1e-3f;  // for near-zero values
    for (int i = 0; i < N_COMPS; ++i) {
        const float abs_expected = std::fabs(expected[i]);
        if (abs_expected < abs_threshold) {
            CHECK(std::fabs(rhs[i] - expected[i]) < abs_threshold);
        } else {
            CHECK(rhs[i] == doctest::Approx(expected[i]).epsilon(1e-4f));
        }
    }
}

// ── Slice 1.7: SeasonalRates hoisted — same results via explicit SeasonalRates ─

TEST_CASE("Slice 1.7: compute_node_rhs with pre-hoisted SeasonalRates matches Slice 1.6") {
    // Verifies that calling compute_seasonal_rates once and passing SeasonalRates
    // produces identical output to passing t directly.
    const float* expected = REGRESSION_NODE_RHS;

    float state[N_COMPS];
    fill_regression_state(state);

    OdeParams p = no_seasonality_params();
    float rhs[N_COMPS] = {};

    const SeasonalRates sr = compute_seasonal_rates(p, 0.0f);
    compute_node_rhs(state, p,
                     regression_attach_flux_s(),
                     regression_attach_flux_e(),
                     regression_attach_flux_i(),
                     REGRESSION_FLEA_HOST_RATS,
                     sr, 0.0f, rhs);

    const float abs_threshold = 1e-3f;
    for (int i = 0; i < N_COMPS; ++i) {
        const float abs_expected = std::fabs(expected[i]);
        if (abs_expected < abs_threshold) {
            CHECK(std::fabs(rhs[i] - expected[i]) < abs_threshold);
        } else {
            CHECK(rhs[i] == doctest::Approx(expected[i]).epsilon(1e-4f));
        }
    }
}
