#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "plague_rats/stepper.h"
#include "plague_rats/ode.h"
#include "plague_rats/compartments.h"
#include "plague_rats/ode_params.h"
#include "test_helpers.h"
#include <cstring>
#include <cmath>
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
        ns[hSS] = 4.0f;
        ns[FS]  = 40.0f;
        for (int i = 0; i < N_LARV; ++i) ns[L_STAGE_0 + i] = 8.0f;
    }
    state[0 * N_COMPS + RS] = 24.0f;
    state[0 * N_COMPS + RI] =  1.0f;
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
        stepper.step(state, rp.data(), ci.data(), p, s * dt, dt, halo_fn);

    CHECK(call_count == N_STEPS);
}


// ── Slice 6.3: halo_fn receives correct living_rats values ────────────────────

TEST_CASE("Slice 6.3: halo_fn receives living_rats matching RS+RI+RR+J_total") {
    constexpr int N_NODES = 5;
    constexpr float dt    = 0.5f;

    std::vector<int> rp, ci;
    make_ring5_graph(rp, ci);

    float state[N_NODES * N_COMPS];
    fill_ring5_state(state);
    OdeParams p = no_seasonality_params();

    // Compute expected living_rats from the PRE-STEP state (halo_fn fires before mutation)
    std::vector<float> expected_living(N_NODES);
    for (int n = 0; n < N_NODES; ++n) {
        const float* ns = &state[n * N_COMPS];
        float j_total = 0.0f;
        for (int i = 0; i < N_JUV; ++i) j_total += ns[J_STAGE_0 + i];
        expected_living[n] = ns[RS] + ns[RI] + ns[RR] + j_total;
    }

    std::vector<float> captured_living(N_NODES, -1.0f);
    auto halo_fn = [&](const float* local_living, float* /*ghost*/) {
        std::memcpy(captured_living.data(), local_living, N_NODES * sizeof(float));
    };

    Stepper stepper(N_NODES);
    stepper.step(state, rp.data(), ci.data(), p, 0.0f, dt, halo_fn);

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
