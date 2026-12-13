#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "plague_rats/stepper.h"
#include "plague_rats/ode.h"
#include "plague_rats/compartments.h"
#include "plague_rats/ode_params.h"
#include "plague_rats/round_down_config.h"
#include "test_helpers.h"
#include <algorithm>
#include <cstring>
#include <cmath>
#include <unordered_map>
#include <vector>

using namespace plague_rats;

// ── 5-node ring graph ─────────────────────────────────────────────────────────
// i ↔ (i±1) mod 5

static void make_ring5_graph(std::vector<int>& row_ptr, std::vector<int>& col_idx) {
    constexpr int N = 5;
    row_ptr.resize(N + 1);
    col_idx.clear();
    for (int i = 0; i < N; ++i) {
        row_ptr[i] = static_cast<int>(col_idx.size());
        col_idx.push_back((i + N - 1) % N);
        col_idx.push_back((i + 1)     % N);
    }
    row_ptr[N] = static_cast<int>(col_idx.size());
}

static void fill_ring5_state(float* state) {
    constexpr int N = 5;
    std::memset(state, 0, N * N_COMPS * sizeof(float));
    for (int n = 0; n < N; ++n) {
        float* ns = &state[n * N_COMPS];
        ns[RS] = 25.0f;
        for (int i = 0; i < N_JUV;  ++i) ns[J_STAGE_0 + i] = 1.0f;
        ns[FS]  = 40.0f;
        for (int i = 0; i < N_LARV; ++i) ns[L_STAGE_0 + i] = 8.0f;
    }
    state[0 * N_COMPS + RS] = 24.0f;
    state[0 * N_COMPS + RI] =  1.0f;
    // Hosted flea class totals: 4 susceptible fleas per susceptible rat.
    for (int n = 0; n < N; ++n) state[n * N_COMPS + HSS] = 4.0f * state[n * N_COMPS + RS];
}


// ── Slice 6.1: Stepper Euler matches euler_step exactly ───────────────────────

TEST_CASE("Slice 6.1: Stepper Euler produces identical trajectory to euler_step") {
    constexpr int   N_NODES   = 5;
    constexpr float dt        = 0.5f;
    constexpr int   N_STEPS   = 20;

    std::vector<int> rp, ci;
    make_ring5_graph(rp, ci);

    OdeParams p = no_seasonality_params();

    // Reference: plain euler_step
    float state_ref[N_NODES * N_COMPS];
    fill_ring5_state(state_ref);
    for (int s = 0; s < N_STEPS; ++s)
        euler_step(state_ref, rp.data(), ci.data(), N_NODES, p, s * dt, dt);

    // Under test: Stepper
    float state_st[N_NODES * N_COMPS];
    fill_ring5_state(state_st);
    Stepper stepper(N_NODES);
    for (int s = 0; s < N_STEPS; ++s)
        stepper.step(state_st, rp.data(), ci.data(), p, s * dt, dt);

    for (int i = 0; i < N_NODES * N_COMPS; ++i)
        CHECK(state_st[i] == doctest::Approx(state_ref[i]).epsilon(1e-6f));
}


// ── Slice 6.2: Stepper halo callback is invoked once per step ─────────────────

TEST_CASE("Slice 6.2: halo_fn is called exactly once per step") {
    constexpr int N_NODES = 5;
    constexpr float dt    = 0.5f;

    std::vector<int> rp, ci;
    make_ring5_graph(rp, ci);

    float state[N_NODES * N_COMPS];
    fill_ring5_state(state);
    OdeParams p = no_seasonality_params();

    int call_count = 0;
    Stepper stepper(N_NODES, /*n_ghost=*/0);
    auto halo_fn = [&](const float* /*local*/, float* /*ghost*/) { ++call_count; };

    constexpr int N_STEPS = 5;
    for (int s = 0; s < N_STEPS; ++s)
        stepper.step(state, rp.data(), ci.data(), p, s * dt, dt, nullptr, halo_fn);

    CHECK(call_count == N_STEPS);
}


// ── Slice 6.3: halo_fn receives correct flea_host_rats values ─────────────────

TEST_CASE("Slice 6.3: halo_fn receives flea_host_rats matching RS+RI+RR (juveniles excluded)") {
    constexpr int N_NODES = 5;
    constexpr float dt    = 0.5f;

    std::vector<int> rp, ci;
    make_ring5_graph(rp, ci);

    float state[N_NODES * N_COMPS];
    fill_ring5_state(state);
    OdeParams p = no_seasonality_params();

    // Compute expected flea_host_rats from the PRE-STEP state (halo_fn fires before mutation)
    std::vector<float> expected_living(N_NODES);
    for (int n = 0; n < N_NODES; ++n) {
        const float* ns = &state[n * N_COMPS];
        expected_living[n] = ns[RS] + ns[RI] + ns[RR];
    }

    std::vector<float> captured_living(N_NODES, -1.0f);
    auto halo_fn = [&](const float* local_living, float* /*ghost*/) {
        std::memcpy(captured_living.data(), local_living, N_NODES * sizeof(float));
    };

    Stepper stepper(N_NODES);
    stepper.step(state, rp.data(), ci.data(), p, 0.0f, dt, nullptr, halo_fn);

    for (int n = 0; n < N_NODES; ++n)
        CHECK(captured_living[n] == doctest::Approx(expected_living[n]).epsilon(1e-6f));
}


// ── Slice 6.4: Stepper scratch capacity stable across steps (no realloc) ──────

TEST_CASE("Slice 6.4: Stepper scratch buffer capacity is unchanged after 10 steps") {
    constexpr int N_NODES = 5;
    constexpr float dt    = 0.5f;

    std::vector<int> rp, ci;
    make_ring5_graph(rp, ci);
    OdeParams p = no_seasonality_params();

    float state[N_NODES * N_COMPS];
    fill_ring5_state(state);

    Stepper stepper(N_NODES);
    const size_t cap_before = stepper.scratch_rhs_capacity();

    for (int s = 0; s < 10; ++s)
        stepper.step(state, rp.data(), ci.data(), p, s * dt, dt);

    CHECK(stepper.scratch_rhs_capacity() == cap_before);
}


// ── Slice 6.5: RK4 is more accurate than Euler at the same dt ─────────────────
// Reference: fine-dt Euler (dt=0.05, 200 steps, t_end=10).
// Under test: RK4 and Euler at coarse dt=0.5 (20 steps).
// Assert: L2 error of RK4 < L2 error of Euler.

TEST_CASE("Slice 6.5: RK4 at dt=0.5 is more accurate than Euler at dt=0.5") {
    constexpr int   N_NODES   = 5;
    constexpr float dt_coarse = 0.5f;
    constexpr float dt_fine   = 0.05f;
    constexpr float t_end     = 10.0f;

    std::vector<int> rp, ci;
    make_ring5_graph(rp, ci);
    OdeParams p = no_seasonality_params();

    // --- Reference: fine-dt Euler ---
    float state_ref[N_NODES * N_COMPS];
    fill_ring5_state(state_ref);
    {
        const int n_steps = static_cast<int>(std::round(t_end / dt_fine));
        for (int s = 0; s < n_steps; ++s)
            euler_step(state_ref, rp.data(), ci.data(), N_NODES, p, s * dt_fine, dt_fine);
    }

    // --- Euler at coarse dt ---
    float state_euler[N_NODES * N_COMPS];
    fill_ring5_state(state_euler);
    {
        Stepper stepper(N_NODES, 0, Stepper::Method::Euler);
        const int n_steps = static_cast<int>(std::round(t_end / dt_coarse));
        for (int s = 0; s < n_steps; ++s)
            stepper.step(state_euler, rp.data(), ci.data(), p, s * dt_coarse, dt_coarse);
    }

    // --- RK4 at coarse dt ---
    float state_rk4[N_NODES * N_COMPS];
    fill_ring5_state(state_rk4);
    {
        Stepper stepper(N_NODES, 0, Stepper::Method::RK4);
        const int n_steps = static_cast<int>(std::round(t_end / dt_coarse));
        for (int s = 0; s < n_steps; ++s)
            stepper.step(state_rk4, rp.data(), ci.data(), p, s * dt_coarse, dt_coarse);
    }

    // --- Compare L2 errors ---
    double error_euler = 0.0, error_rk4 = 0.0;
    for (int i = 0; i < N_NODES * N_COMPS; ++i) {
        const double diff_euler = state_euler[i] - state_ref[i];
        const double diff_rk4  = state_rk4[i]   - state_ref[i];
        error_euler += diff_euler * diff_euler;
        error_rk4   += diff_rk4  * diff_rk4;
    }
    CHECK(error_rk4 < error_euler);
}


// ── Slice 7 helpers ───────────────────────────────────────────────────────────

// Single isolated node: row_ptr={0,0}, col_idx={} (no edges)
static void make_isolated_graph(std::vector<int>& row_ptr, std::vector<int>& col_idx) {
    row_ptr = {0, 0};
    col_idx = {};
}


// ── Slice 7.1: extensive compartment decaying below threshold is zeroed ────────

TEST_CASE("Slice 7.1: RI decaying below threshold is zeroed") {
    std::vector<int> rp, ci;
    make_isolated_graph(rp, ci);

    float state[N_COMPS] = {};
    state[RI] = 0.8f;   // below threshold=1, decays via death terms only

    OdeParams p = no_seasonality_params();
    // dRI/dt = -(recovery + death + natural_death) * RI ≈ -0.172 * 0.8 < 0
    // After dt=0.5: RI_after ≈ 0.731 < 1.0 and < 0.8 → should be zeroed

    RoundDownConfig rd = build_round_down_config({RI}, 1.0f);
    Stepper stepper(1, 0, Stepper::Method::Euler, rd);
    stepper.step(state, rp.data(), ci.data(), p, 0.0f, 0.5f);

    CHECK(state[RI] == 0.0f);
}


// ── Slice 7.2: extensive compartment increasing through threshold is NOT zeroed ─

TEST_CASE("Slice 7.2: RI increasing through threshold is not zeroed") {
    std::vector<int> rp, ci;
    make_isolated_graph(rp, ci);

    // RS=10, HIS=0.5 (0.05 per rat) → foi = 0.70*0.05*10 = 0.35 > death terms on RI=0.5
    // dRI/dt = 0.35 - 0.172*0.5 = +0.264  →  RI increases despite being below 1
    float state[N_COMPS] = {};
    state[RS]  = 10.0f;
    state[RI]  = 0.5f;
    state[HIS] = 0.5f;

    OdeParams p = no_seasonality_params();
    RoundDownConfig rd = build_round_down_config({RI}, 1.0f);
    Stepper stepper(1, 0, Stepper::Method::Euler, rd);
    stepper.step(state, rp.data(), ci.data(), p, 0.0f, 0.5f);

    CHECK(state[RI] > 0.0f);
}


// ── Slice 7.3: extensive compartment above threshold is not zeroed ─────────────

TEST_CASE("Slice 7.3: RI above threshold is not zeroed even while decreasing") {
    std::vector<int> rp, ci;
    make_isolated_graph(rp, ci);

    // RI=5 with only death terms → decreasing but well above threshold=1
    float state[N_COMPS] = {};
    state[RI] = 5.0f;

    OdeParams p = no_seasonality_params();
    RoundDownConfig rd = build_round_down_config({RI}, 1.0f);
    Stepper stepper(1, 0, Stepper::Method::Euler, rd);
    stepper.step(state, rp.data(), ci.data(), p, 0.0f, 0.5f);

    CHECK(state[RI] > 1.0f);
}


// ── Slice 7.4: hosted flea total below threshold → zeroed ─────────────────────

TEST_CASE("Slice 7.4: HIS total below threshold and decreasing is zeroed") {
    std::vector<int> rp, ci;
    make_isolated_graph(rp, ci);

    // HIS=0.6 fleas in total on RS=2 → 0.6 < 1.0; HIS decays via detachment
    float state[N_COMPS] = {};
    state[RS]  = 2.0f;
    state[HIS] = 0.6f;

    OdeParams p = no_seasonality_params();
    RoundDownConfig rd = build_round_down_config({HIS}, 1.0f);
    Stepper stepper(1, 0, Stepper::Method::Euler, rd);
    stepper.step(state, rp.data(), ci.data(), p, 0.0f, 0.1f);

    CHECK(state[HIS] == 0.0f);
}


// ── Slice 7.5: hosted flea total above threshold → NOT zeroed ─────────────────

TEST_CASE("Slice 7.5: HIS total above threshold is not zeroed") {
    std::vector<int> rp, ci;
    make_isolated_graph(rp, ci);

    // HIS=1.5 fleas in total on RS=5 → 1.5 > 1.0 → must not be zeroed
    float state[N_COMPS] = {};
    state[RS]  = 5.0f;
    state[HIS] = 1.5f;

    OdeParams p = no_seasonality_params();
    RoundDownConfig rd = build_round_down_config({HIS}, 1.0f);
    Stepper stepper(1, 0, Stepper::Method::Euler, rd);
    stepper.step(state, rp.data(), ci.data(), p, 0.0f, 0.1f);

    CHECK(state[HIS] > 0.0f);
}


// ── Slice 7.5b: threshold compares stored total, not total × host count ───────

TEST_CASE("Slice 7.5b: HIS total below threshold is zeroed however many hosts") {
    std::vector<int> rp, ci;
    make_isolated_graph(rp, ci);

    // HIS=0.6 total on RS=100: a host multiply would give 60 and keep it
    float state[N_COMPS] = {};
    state[RS]  = 100.0f;
    state[HIS] = 0.6f;

    OdeParams p = no_seasonality_params();
    RoundDownConfig rd = build_round_down_config({HIS}, 1.0f);
    Stepper stepper(1, 0, Stepper::Method::Euler, rd);
    stepper.step(state, rp.data(), ci.data(), p, 0.0f, 0.1f);

    CHECK(state[HIS] == 0.0f);
}


// ── Slice 7.5c: cascade releases exactly the stored hosted total ──────────────

TEST_CASE("Slice 7.5c: zeroing RS releases stored HSS/HES/HIS totals to FS/FE/FI") {
    std::vector<int> rp, ci;
    make_isolated_graph(rp, ci);

    // RS=0.8 decays below threshold; its hosted fleas must move to free pools
    float initial[N_COMPS] = {};
    initial[RS]  = 0.8f;
    initial[HSS] = 3.0f;
    initial[HES] = 2.0f;
    initial[HIS] = 1.5f;

    OdeParams p = no_seasonality_params();

    // Reference step without round-down gives the pre-cascade state
    float reference[N_COMPS];
    std::copy(initial, initial + N_COMPS, reference);
    Stepper reference_stepper(1, 0, Stepper::Method::Euler);
    reference_stepper.step(reference, rp.data(), ci.data(), p, 0.0f, 0.5f);
    REQUIRE(reference[RS] < 0.8f);

    float state[N_COMPS];
    std::copy(initial, initial + N_COMPS, state);
    const std::unordered_map<int, std::vector<int>> cascade_map{{RS, {HSS, HES, HIS}}};
    RoundDownConfig rd = build_round_down_config({RS}, 1.0f, cascade_map);
    Stepper stepper(1, 0, Stepper::Method::Euler, rd);
    stepper.step(state, rp.data(), ci.data(), p, 0.0f, 0.5f);

    CHECK(state[RS]  == 0.0f);
    CHECK(state[HSS] == 0.0f);
    CHECK(state[HES] == 0.0f);
    CHECK(state[HIS] == 0.0f);
    CHECK(state[FS] == doctest::Approx(reference[FS] + reference[HSS]).epsilon(1e-6f));
    CHECK(state[FE] == doctest::Approx(reference[FE] + reference[HES]).epsilon(1e-6f));
    CHECK(state[FI] == doctest::Approx(reference[FI] + reference[HIS]).epsilon(1e-6f));
}


// ── Slice 7.6: juvenile Erlang chain is rounded down by its total ─────────────

TEST_CASE("Slice 7.6a: J chain total below threshold and decreasing zeroes every stage") {
    std::vector<int> rp, ci;
    make_isolated_graph(rp, ci);

    // Total J = 0.5 < 1.0 spread over all stages; no adults → no births,
    // so the chain total only falls (natural death, maturation out).
    float state[N_COMPS] = {};
    for (int stage = 0; stage < N_JUV; ++stage)
        state[J_STAGE_0 + stage] = 0.5f / N_JUV;

    OdeParams p = no_seasonality_params();
    RoundDownConfig rd = build_round_down_config({J_STAGE_0}, 1.0f);
    Stepper stepper(1, 0, Stepper::Method::Euler, rd);
    stepper.step(state, rp.data(), ci.data(), p, 0.0f, 1.0f);

    for (int stage = 0; stage < N_JUV; ++stage)
        CHECK(state[J_STAGE_0 + stage] == 0.0f);
}

TEST_CASE("Slice 7.6b: tiny J stage is kept while the chain total is above threshold") {
    std::vector<int> rp, ci;
    make_isolated_graph(rp, ci);

    // First stage tiny, last stage holds the bulk: total ≈ 5 > 1.0.
    // Under the old per-stage rule the first stage would have been zeroed.
    float state[N_COMPS] = {};
    state[J_STAGE_0]             = 0.01f;
    state[J_STAGE_0 + N_JUV - 1] += 5.0f;

    OdeParams p = no_seasonality_params();
    RoundDownConfig rd = build_round_down_config({J_STAGE_0}, 1.0f);
    Stepper stepper(1, 0, Stepper::Method::Euler, rd);
    stepper.step(state, rp.data(), ci.data(), p, 0.0f, 1.0f);

    float juvenile_total = 0.0f;
    for (int stage = 0; stage < N_JUV; ++stage) juvenile_total += state[J_STAGE_0 + stage];
    CHECK(juvenile_total > 1.0f);
    CHECK(state[J_STAGE_0] > 0.0f);
}

TEST_CASE("Slice 7.6c: J chain total below threshold but rising is not zeroed") {
    std::vector<int> rp, ci;
    make_isolated_graph(rp, ci);

    // RS=10 → birth flux ≈ 0.088·10·(1 − 10.5/35) ≈ 0.62/day into J[0],
    // far above juvenile losses (≈ 0.06·0.5), so the total rises.
    float state[N_COMPS] = {};
    state[RS] = 10.0f;
    for (int stage = 0; stage < N_JUV; ++stage)
        state[J_STAGE_0 + stage] = 0.5f / N_JUV;

    OdeParams p = no_seasonality_params();
    RoundDownConfig rd = build_round_down_config({J_STAGE_0}, 1.0f);
    Stepper stepper(1, 0, Stepper::Method::Euler, rd);
    stepper.step(state, rp.data(), ci.data(), p, 0.0f, 0.5f);

    float juvenile_total = 0.0f;
    for (int stage = 0; stage < N_JUV; ++stage) juvenile_total += state[J_STAGE_0 + stage];
    CHECK(juvenile_total > 0.5f);
}

TEST_CASE("Slice 7.6d: any J stage index selects the whole chain") {
    const RoundDownConfig rd = build_round_down_config({J_STAGE_0 + N_JUV - 1}, 1.0f);
    REQUIRE(rd.entries.size() == 1);
    CHECK(rd.entries[0].comp_idx    == J_STAGE_0);
    CHECK(rd.entries[0].stage_count == N_JUV);
    CHECK(rd.entries[0].adj_threshold == 1.0f);
}


// ── Slice 7.7: rounding disabled → nothing zeroed ─────────────────────────────

TEST_CASE("Slice 7.7: disabled round-down config leaves decaying RI unchanged") {
    std::vector<int> rp, ci;
    make_isolated_graph(rp, ci);

    float state[N_COMPS] = {};
    state[RI] = 0.1f;

    OdeParams p = no_seasonality_params();
    RoundDownConfig rd = build_round_down_config({}, 1.0f);   // empty → disabled
    Stepper stepper(1, 0, Stepper::Method::Euler, rd);
    stepper.step(state, rp.data(), ci.data(), p, 0.0f, 0.5f);

    CHECK(state[RI] > 0.0f);
}


// ── Slice 7.8: only selected compartments are rounded ─────────────────────────

TEST_CASE("Slice 7.8: only listed compartments are rounded; others are untouched") {
    std::vector<int> rp, ci;
    make_isolated_graph(rp, ci);

    // Both RS=0.5 and RI=0.5 are below threshold and decreasing.
    // Only RS is in the rounding list.
    float state[N_COMPS] = {};
    state[RS] = 0.5f;
    state[RI] = 0.5f;

    OdeParams p = no_seasonality_params();
    RoundDownConfig rd = build_round_down_config({RS}, 1.0f);
    Stepper stepper(1, 0, Stepper::Method::Euler, rd);
    stepper.step(state, rp.data(), ci.data(), p, 0.0f, 0.5f);

    CHECK(state[RS] == 0.0f);
    CHECK(state[RI] > 0.0f);
}


// ── Slice 7.9: RK4 stepper also applies rounding ──────────────────────────────

TEST_CASE("Slice 7.9: RK4 stepper zeros a decaying RI below threshold") {
    std::vector<int> rp, ci;
    make_isolated_graph(rp, ci);

    float state[N_COMPS] = {};
    state[RI] = 0.8f;   // same setup as 7.1 but with RK4

    OdeParams p = no_seasonality_params();
    RoundDownConfig rd = build_round_down_config({RI}, 1.0f);
    Stepper stepper(1, 0, Stepper::Method::RK4, rd);
    stepper.step(state, rp.data(), ci.data(), p, 0.0f, 0.5f);

    CHECK(state[RI] == 0.0f);
}


// ── Slice 6.6: RK4-only scratch buffers are allocated iff method == RK4 ───────

TEST_CASE("Slice 6.6: state_temp and k_accum allocated for RK4, empty for Euler") {
    constexpr int N_NODES = 5;

    Stepper euler_stepper(N_NODES, 0, Stepper::Method::Euler);
    CHECK(euler_stepper.scratch_state_temp_capacity() == 0);
    CHECK(euler_stepper.scratch_k_accum_capacity()    == 0);

    Stepper rk4_stepper(N_NODES, 0, Stepper::Method::RK4);
    CHECK(rk4_stepper.scratch_state_temp_capacity() > 0);
    CHECK(rk4_stepper.scratch_k_accum_capacity()    > 0);
}


// ── Subnormal flushing ────────────────────────────────────────────────────────

TEST_CASE("Stepper zeroes subnormals and restores every thread's floating-point mode") {
    // Enough isolated nodes that every OpenMP thread owns some.
    const int n_nodes = 256;
    std::vector<int>   row_ptr(n_nodes + 1, 0);
    std::vector<float> state(n_nodes * N_COMPS, 0.0f);
    const float subnormal = 1e-40f;
    for (int n = 0; n < n_nodes; ++n) state[n * N_COMPS + RI] = subnormal;

    const OdeParams params;
    for (auto method : {Stepper::Method::Euler, Stepper::Method::RK4}) {
        std::vector<float> stepped = state;
        Stepper(n_nodes, 0, method).step(stepped.data(), row_ptr.data(), nullptr,
                                         params, 0.0f, 0.1f);
        int non_zero = 0;
        for (int n = 0; n < n_nodes; ++n) non_zero += stepped[n * N_COMPS + RI] != 0.0f;
        CHECK(non_zero == 0);
    }

    // Subnormal arithmetic must work again on all threads after the step.
    int flushing_threads = 0;
    #pragma omp parallel reduction(+:flushing_threads)
    {
        volatile float value = subnormal;
        volatile float halved = value * 0.5f;
        flushing_threads += (halved == 0.0f);
    }
    CHECK(flushing_threads == 0);
}


// ── Negligible values ─────────────────────────────────────────────────────────

TEST_CASE("Stepper zeroes state values below 1e-30 and keeps larger ones") {
    const std::vector<int> row_ptr = {0, 0, 0};
    const OdeParams params;
    for (auto method : {Stepper::Method::Euler, Stepper::Method::RK4}) {
        std::vector<float> state(2 * N_COMPS, 0.0f);
        state[RI]           = 1e-36f;  // normal float: not caught by the subnormal flush
        state[N_COMPS + RI] = 1e-28f;
        Stepper(2, 0, method).step(state.data(), row_ptr.data(), nullptr,
                                   params, 0.0f, 0.1f);
        CHECK(state[RI] == 0.0f);
        CHECK(state[N_COMPS + RI] > 0.0f);
    }
}
