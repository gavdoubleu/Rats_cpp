#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "plague_rats/ode.h"
#include "plague_rats/compartments.h"
#include "plague_rats/ode_params.h"
#include "test_helpers.h"
#include "regression_baseline.h"
#include <cstring>
#include <cmath>
#include <vector>

using namespace plague_rats;

// ── 3-node ring graph helpers ─────────────────────────────────────────────────
// Topology: 0↔1, 0↔2, 1↔2  (undirected, bidirectional CSR)
// row_ptr = [0, 2, 4, 6]
// col_idx = [1, 2,  0, 2,  0, 1]

static std::vector<int> ring3_row_ptr() { return {0, 2, 4, 6}; }
static std::vector<int> ring3_col_idx() { return {1, 2, 0, 2, 0, 1}; }
static constexpr int    RING3_NODES = 3;

// Build the 3-node flat state matching the Python regression baseline.
// Node n: RS=20+2n, RI=2, RR=1, J[i]=1.5, hosted flea totals/free fleas as below.
// L stages differ per node: L[i]=5+n.
static void fill_ring3_state(float* state) {
    std::memset(state, 0, RING3_NODES * N_COMPS * sizeof(float));
    for (int n = 0; n < RING3_NODES; ++n) {
        float* ns = &state[n * N_COMPS];
        ns[RS]  = 20.0f + n * 2.0f;
        ns[RI]  = 2.0f;
        ns[RR]  = 1.0f;
        for (int i = 0; i < N_JUV;  ++i) ns[J_STAGE_0 + i] = 1.5f;
        // Hosted flea class totals: per-rat burden × class size.
        ns[HSS] = 3.0f * ns[RS];  ns[HES] = 0.5f * ns[RS];  ns[HIS] = 0.2f * ns[RS];
        ns[HSI] = 3.0f * ns[RI];  ns[HEI] = 0.5f * ns[RI];  ns[HII] = 0.1f * ns[RI];
        ns[HSR] = 2.5f * ns[RR];  ns[HER] = 0.3f * ns[RR];  ns[HIR] = 0.1f * ns[RR];
        ns[FS]  = 10.0f + n;  ns[FE] = 2.0f;  ns[FI] = 1.0f;
        for (int i = 0; i < N_LARV; ++i) ns[L_STAGE_0 + i] = 5.0f + n;
    }
}


// ── Slice 2.1: compute_accessible_rats ───────────────────────────────────────

TEST_CASE("Slice 2.1: accessible_rats is flea_host_rats plus modifier * neighbour flea_host_rats") {
    // flea_host_rats (arbitrary inputs): node0=29, node1=31, node2=33
    const float living[RING3_NODES] = {29.0f, 31.0f, 33.0f};

    auto rp = ring3_row_ptr();
    auto ci = ring3_col_idx();
    float accessible[RING3_NODES] = {};

    const OdeParams p = no_seasonality_params();
    compute_accessible_rats(living, rp.data(), ci.data(), RING3_NODES,
                            p.modifier_cross_node, accessible);

    // accessible[0] = 29 + 0.02*31 + 0.02*33
    CHECK(accessible[0] == doctest::Approx(30.28000000f).epsilon(1e-6f));
    // accessible[1] = 31 + 0.02*29 + 0.02*33
    CHECK(accessible[1] == doctest::Approx(32.24000000f).epsilon(1e-6f));
    // accessible[2] = 33 + 0.02*29 + 0.02*31
    CHECK(accessible[2] == doctest::Approx(34.20000000f).epsilon(1e-6f));
}

TEST_CASE("Slice 2.1: isolated node (no neighbours) accessible_rats equals flea_host_rats") {
    const float living[1] = {42.0f};
    const int rp[2] = {0, 0};   // no edges
    float accessible[1] = {};

    compute_accessible_rats(living, rp, nullptr, 1, 0.02f, accessible);

    CHECK(accessible[0] == doctest::Approx(42.0f).epsilon(1e-7f));
}


// ── Slice 2.2: compute_attachment_flux conservation ───────────────────────────

TEST_CASE("Slice 2.2: attachment flux at node n includes cross-node contribution") {
    // Python baseline attach_flux_s for the 3-node ring
    const float expected_afs[RING3_NODES] = {0.26716822f, 0.27907029f, 0.28988607f};
    const float expected_afe[RING3_NODES] = {0.05314980f, 0.05074856f, 0.04856647f};
    const float expected_afi[RING3_NODES] = {0.02657490f, 0.02537428f, 0.02428324f};

    float state[RING3_NODES * N_COMPS];
    fill_ring3_state(state);

    const float accessible[RING3_NODES] = {30.28f, 32.24f, 34.20f};
    auto rp = ring3_row_ptr();
    auto ci = ring3_col_idx();

    const OdeParams p = no_seasonality_params();

    float flux_s[RING3_NODES] = {}, flux_e[RING3_NODES] = {}, flux_i[RING3_NODES] = {};
    compute_attachment_flux(state, FS, accessible, rp.data(), ci.data(), RING3_NODES,
                            p.modifier_cross_node, p.flea_attachment_half_saturation, flux_s);
    compute_attachment_flux(state, FE, accessible, rp.data(), ci.data(), RING3_NODES,
                            p.modifier_cross_node, p.flea_attachment_half_saturation, flux_e);
    compute_attachment_flux(state, FI, accessible, rp.data(), ci.data(), RING3_NODES,
                            p.modifier_cross_node, p.flea_attachment_half_saturation, flux_i);

    for (int n = 0; n < RING3_NODES; ++n) {
        CHECK(flux_s[n] == doctest::Approx(expected_afs[n]).epsilon(1e-5f));
        CHECK(flux_e[n] == doctest::Approx(expected_afe[n]).epsilon(1e-5f));
        CHECK(flux_i[n] == doctest::Approx(expected_afi[n]).epsilon(1e-5f));
    }
}

TEST_CASE("Slice 2.2: attachment flux with modifier=0 equals isolated-node flux") {
    float state[RING3_NODES * N_COMPS];
    fill_ring3_state(state);

    const float accessible[RING3_NODES] = {29.0f, 31.0f, 33.0f};
    auto rp = ring3_row_ptr();
    auto ci = ring3_col_idx();

    OdeParams p = no_seasonality_params();
    p.modifier_cross_node = 0.0f;

    float flux_s_network[RING3_NODES] = {};
    compute_attachment_flux(state, FS, accessible, rp.data(), ci.data(), RING3_NODES,
                            0.0f, p.flea_attachment_half_saturation, flux_s_network);

    // With modifier=0, each node's flux is just F_S[n] / (accessible[n] + R_h)
    for (int n = 0; n < RING3_NODES; ++n) {
        const float expected = state[n * N_COMPS + FS]
                              / (accessible[n] + p.flea_attachment_half_saturation);
        CHECK(flux_s_network[n] == doctest::Approx(expected).epsilon(1e-6f));
    }
}

TEST_CASE("Slice 2.2: summed neighbour contributions reproduce the attachment flux exactly") {
    float state[RING3_NODES * N_COMPS];
    fill_ring3_state(state);

    const float accessible[RING3_NODES] = {30.28f, 32.24f, 34.20f};
    auto rp = ring3_row_ptr();
    auto ci = ring3_col_idx();
    const OdeParams p = no_seasonality_params();

    float contributions[RING3_NODES * N_FLEA_STATES] = {};
    compute_neighbour_flux_contributions(state, accessible, RING3_NODES, p.modifier_cross_node,
                                         p.flea_attachment_half_saturation, contributions);

    const int flea_compartments[N_FLEA_STATES] = {FS, FE, FI};
    for (int flea_state = 0; flea_state < N_FLEA_STATES; ++flea_state) {
        float expected[RING3_NODES] = {};
        compute_attachment_flux(state, flea_compartments[flea_state], accessible,
                                rp.data(), ci.data(), RING3_NODES, p.modifier_cross_node,
                                p.flea_attachment_half_saturation, expected);
        for (int n = 0; n < RING3_NODES; ++n) {
            float flux = state[n * N_COMPS + flea_compartments[flea_state]]
                       / (accessible[n] + p.flea_attachment_half_saturation);
            for (int e = rp[n]; e < rp[n + 1]; ++e)
                flux += contributions[ci[e] * N_FLEA_STATES + flea_state];
            CHECK(flux == expected[n]);
        }
    }
}


// ── Slice 2.3: Full compute_rhs regression on 3-node ring ────────────────────

TEST_CASE("Slice 2.3: compute_rhs matches Python dydt on 3-node ring to 1e-4 relative") {
    const float* expected[RING3_NODES] = {
        REGRESSION_RING3_RHS_0, REGRESSION_RING3_RHS_1, REGRESSION_RING3_RHS_2};

    float state[RING3_NODES * N_COMPS];
    fill_ring3_state(state);

    auto rp = ring3_row_ptr();
    auto ci = ring3_col_idx();
    OdeParams p = no_seasonality_params();

    float rhs[RING3_NODES * N_COMPS] = {};
    compute_rhs(state, rp.data(), ci.data(), RING3_NODES, p, 0.0f, rhs);

    const float abs_threshold = 1e-3f;
    for (int n = 0; n < RING3_NODES; ++n) {
        const float* exp_n = expected[n];
        const float* got_n = &rhs[n * N_COMPS];
        for (int i = 0; i < N_COMPS; ++i) {
            if (std::fabs(exp_n[i]) < abs_threshold) {
                CHECK(std::fabs(got_n[i] - exp_n[i]) < abs_threshold);
            } else {
                CHECK(got_n[i] == doctest::Approx(exp_n[i]).epsilon(1e-4f));
            }
        }
    }
}


// ── Slice 2.4 (bonus): Euler step on 3-node ring ─────────────────────────────

TEST_CASE("Slice 2.4: euler_step advances state correctly for one step (dt=0.5)") {
    float state[RING3_NODES * N_COMPS];
    fill_ring3_state(state);

    auto rp = ring3_row_ptr();
    auto ci = ring3_col_idx();
    OdeParams p = no_seasonality_params();

    euler_step(state, rp.data(), ci.data(), RING3_NODES, p, 0.0f, EULER_DT);

    // Python Euler baseline: state_after = state + EULER_DT * dydt(state, t=0)
    CHECK(state[0 * N_COMPS + RS] == doctest::Approx(RING3_EULER_NODE0_RS).epsilon(1e-4f));
    CHECK(state[0 * N_COMPS + RI] == doctest::Approx(RING3_EULER_NODE0_RI).epsilon(1e-4f));
    CHECK(state[1 * N_COMPS + RS] == doctest::Approx(RING3_EULER_NODE1_RS).epsilon(1e-4f));
}
