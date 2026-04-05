#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "plague_rats/ode.h"
#include "plague_rats/compartments.h"
#include "plague_rats/ode_params.h"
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

static OdeParams no_seasonality_params() {
    OdeParams p;
    p.rat_birth_seasonality_amplitude             = 0.0f;
    p.flea_birth_seasonality_amplitude            = 0.0f;
    p.larval_competition_seasonality_amplitude    = 0.0f;
    p.rat_natural_death_seasonality_amplitude     = 0.0f;
    p.free_flea_death_seasonality_amplitude       = 0.0f;
    p.infectious_flea_death_seasonality_amplitude = 0.0f;
    p.larval_death_seasonality_amplitude          = 0.0f;
    return p;
}

// Build the 3-node flat state matching the Python regression baseline.
// Node n: RS=20+2n, RI=2, RR=1, J[i]=1.5, flea burdens/free fleas as below.
// L stages differ per node: L[i]=5+n.
static void fill_ring3_state(float* state) {
    std::memset(state, 0, RING3_NODES * N_COMPS * sizeof(float));
    for (int n = 0; n < RING3_NODES; ++n) {
        float* ns = &state[n * N_COMPS];
        ns[RS]  = 20.0f + n * 2.0f;
        ns[RI]  = 2.0f;
        ns[RR]  = 1.0f;
        for (int i = 0; i < N_JUV;  ++i) ns[J_STAGE_0 + i] = 1.5f;
        ns[hSS] = 3.0f;  ns[hES] = 0.5f;  ns[hIS] = 0.2f;
        ns[hSI] = 3.0f;  ns[hEI] = 0.5f;  ns[hII] = 0.1f;
        ns[hSR] = 2.5f;  ns[hER] = 0.3f;  ns[hIR] = 0.1f;
        ns[FS]  = 10.0f + n;  ns[FE] = 2.0f;  ns[FI] = 1.0f;
        ns[hSJ] = 2.0f;  ns[hEJ] = 0.2f;  ns[hIJ] = 0.05f;
        for (int i = 0; i < N_LARV; ++i) ns[L_STAGE_0 + i] = 5.0f + n;
    }
}


// ── Slice 2.1: compute_accessible_rats ───────────────────────────────────────

TEST_CASE("Slice 2.1: accessible_rats is living_rats plus modifier * neighbour living_rats") {
    // living_rats: node0=29, node1=31, node2=33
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

TEST_CASE("Slice 2.1: isolated node (no neighbours) accessible_rats equals living_rats") {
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


// ── Slice 2.3: Full compute_rhs regression on 3-node ring ────────────────────

TEST_CASE("Slice 2.3: compute_rhs matches Python dydt on 3-node ring to 1e-4 relative") {
    static const float expected_rhs_0[N_COMPS] = {
        -2.63263000f, +2.66600000f, +0.01563000f,
        -6.10360014f, -1.13999880f, -0.26225892f,
        -6.98241589f, -0.23442510f, +0.09762793f,
        -4.99641589f, -0.65982510f, -0.09097207f,
        +159.84443262f, +23.93368652f, +8.20754973f,
        -0.04620000f, -0.06300000f, -0.06300000f, -0.06300000f,
        -4.06201589f, -0.44298510f, -0.01006207f,
        +46.72758621f, -0.67241379f, -0.67241379f, -0.67241379f,
    };
    static const float expected_rhs_1[N_COMPS] = {
        -2.92663000f, +2.94600000f, +0.01563000f,
        -6.09626872f, -1.14078363f, -0.26430218f,
        -6.97646485f, -0.23562572f, +0.10937677f,
        -4.99046485f, -0.66102572f, -0.09322323f,
        +171.70556685f, +25.92996670f, +8.99025006f,
        -0.13168571f, -0.06300000f, -0.06300000f, -0.06300000f,
        -4.02756962f, -0.44133620f, -0.01160085f,
        +49.98774194f, -0.83225806f, -0.83225806f, -0.83225806f,
    };
    static const float expected_rhs_2[N_COMPS] = {
        -3.22063000f, +3.22600000f, +0.01563000f,
        -6.08971051f, -1.14152818f, -0.26617464f,
        -6.97105696f, -0.23671676f, +0.12133107f,
        -4.98505696f, -0.66211676f, -0.09526893f,
        +183.56185157f, +27.92722526f, +9.77478487f,
        -0.23728571f, -0.06300000f, -0.06300000f, -0.06300000f,
        -3.98696173f, -0.43890724f, -0.01276655f,
        +53.24303030f, -0.99696970f, -0.99696970f, -0.99696970f,
    };
    const float* expected[RING3_NODES] = {expected_rhs_0, expected_rhs_1, expected_rhs_2};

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

    euler_step(state, rp.data(), ci.data(), RING3_NODES, p, 0.0f, 0.5f);

    // Python Euler baseline: state_after = state + 0.5 * dydt(state, t=0)
    CHECK(state[0 * N_COMPS + RS] == doctest::Approx(18.68368500f).epsilon(1e-4f));
    CHECK(state[0 * N_COMPS + RI] == doctest::Approx(3.33300000f).epsilon(1e-4f));
    CHECK(state[1 * N_COMPS + RS] == doctest::Approx(20.53668500f).epsilon(1e-4f));
}
