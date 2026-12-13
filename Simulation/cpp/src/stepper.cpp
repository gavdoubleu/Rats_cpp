#include "plague_rats/stepper.h"
#include "plague_rats/ode.h"
#include "plague_rats/compartments.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <random>
#ifdef _OPENMP
#include <omp.h>
#endif
#if defined(__x86_64__)
#include <xmmintrin.h>
#endif

using Clock    = std::chrono::high_resolution_clock;
using Seconds  = std::chrono::duration<double>;

namespace plague_rats {

namespace {

// Infection spreading from seeded nodes leaves values below ~1e-38 (subnormals),
// which are several times slower to compute with. Treats them as zero on every
// OpenMP thread while in scope, then restores each thread's floating-point mode
// so that a host process (JUNE2) is unaffected. No-op off x86-64.
class FlushSubnormalsScope {
public:
    FlushSubnormalsScope() {
#if defined(__x86_64__)
        #pragma omp parallel
        {
            saved_mode_ = _mm_getcsr();
            _mm_setcsr(saved_mode_ | FLUSH_TO_ZERO | DENORMALS_ARE_ZERO);
        }
#endif
    }
    ~FlushSubnormalsScope() {
#if defined(__x86_64__)
        #pragma omp parallel
        _mm_setcsr(saved_mode_);
#endif
    }
    FlushSubnormalsScope(const FlushSubnormalsScope&) = delete;
    FlushSubnormalsScope& operator=(const FlushSubnormalsScope&) = delete;

private:
#if defined(__x86_64__)
    static constexpr unsigned FLUSH_TO_ZERO      = 0x8000;
    static constexpr unsigned DENORMALS_ARE_ZERO = 0x0040;
    static thread_local unsigned saved_mode_;
#endif
};

#if defined(__x86_64__)
thread_local unsigned FlushSubnormalsScope::saved_mode_ = 0;
#endif

// State values smaller than this are set to zero after every step. Without it,
// infection that has died out stalls near 1e-37: its per-step change is
// subnormal and so is flushed, leaving the value neither falling (Round-down
// only acts on falling values) nor zero.
constexpr float SMALLEST_NONZERO_STATE = 1e-30f;

inline float zero_if_negligible(float value) {
    return std::fabs(value) < SMALLEST_NONZERO_STATE ? 0.0f : value;
}

}  // namespace

Stepper::Stepper(int n_local_nodes, int n_ghost_nodes, Method method,
                 RoundDownConfig round_down_cfg)
    : n_local_(n_local_nodes)
    , n_ghost_(n_ghost_nodes)
    , method_(method)
    , round_down_config_(std::move(round_down_cfg))
    , all_flea_host_rats_(n_local_nodes + n_ghost_nodes, 0.0f)
    , accessible_rats_(n_local_nodes, 0.0f)
    , neighbour_flux_contributions_(static_cast<size_t>(n_local_nodes) * N_FLEA_STATES, 0.0f)
    , rhs_(static_cast<size_t>(n_local_nodes) * N_COMPS, 0.0f)
    , state_before_(round_down_config_.enabled
                        ? static_cast<size_t>(n_local_nodes) * N_COMPS
                        : 0, 0.0f)
{
    if (method_ == Method::RK4) {
        state_temp_.assign(static_cast<size_t>(n_local_nodes) * N_COMPS, 0.0f);
        k_accum_.assign(static_cast<size_t>(n_local_nodes) * N_COMPS, 0.0f);
    }
}

void Stepper::configure_stochastic(bool enabled, uint64_t seed)
{
    stochastic_flea_infection_ = enabled;
    if (enabled) {
        rng_.seed(seed);
        stochastic_human_to_flea_.resize(n_local_, 0.0f);
    }
}

void Stepper::eval_rhs_internal(
        const float*     state,
        const int*       row_ptr,
        const int*       col_idx,
        const OdeParams& params,
        float            t,
        HaloExchangeFn&  halo_fn,
        const float*     human_to_flea_override_buf)
{
    auto t0 = Clock::now();
    compute_flea_host_rats(state, n_local_, all_flea_host_rats_.data());
    auto t1 = Clock::now();
    if (halo_fn)
        halo_fn(all_flea_host_rats_.data(), all_flea_host_rats_.data() + n_local_);
    compute_accessible_rats(all_flea_host_rats_.data(), row_ptr, col_idx, n_local_,
                            params.modifier_cross_node, accessible_rats_.data());
    auto t2 = Clock::now();
    compute_neighbour_flux_contributions(state, accessible_rats_.data(), n_local_,
                                         params.modifier_cross_node,
                                         params.flea_attachment_half_saturation,
                                         neighbour_flux_contributions_.data());
    compute_rhs(state, row_ptr, col_idx, n_local_, params, t,
                accessible_rats_.data(), neighbour_flux_contributions_.data(),
                rhs_.data(), human_pressure_buf_,
                human_to_flea_override_buf);
    auto t3 = Clock::now();

    diagnostics_.flea_host_rats_seconds     += Seconds(t1 - t0).count();
    diagnostics_.accessible_rats_seconds += Seconds(t2 - t1).count();
    diagnostics_.compute_rhs_seconds     += Seconds(t3 - t2).count();
    ++diagnostics_.rhs_eval_count;
}

void Stepper::apply_round_down(float* state)
{
    if (!round_down_config_.enabled) return;

    const int total = n_local_ * N_COMPS;
    for (int n = 0; n < n_local_; ++n) {
        float*       ns        = &state        [n * N_COMPS];
        const float* ns_before = &state_before_[n * N_COMPS];

        // Phase 1: collect flags — decisions based on pre-cascade state only.
        bool zero_flag[N_COMPS] = {};

        for (const auto& e : round_down_config_.entries) {
            float eff_before, eff_after;
            if (e.stage_count > 1) {
                eff_before = 0.0f;
                eff_after  = 0.0f;
                for (int stage = 0; stage < e.stage_count; ++stage) {
                    eff_before += ns_before[e.comp_idx + stage];
                    eff_after  += ns       [e.comp_idx + stage];
                }
            } else {
                eff_before = ns_before[e.comp_idx];
                eff_after  = ns       [e.comp_idx];
            }
            if (eff_after < e.adj_threshold && eff_after < eff_before)
                for (int stage = 0; stage < e.stage_count; ++stage)
                    zero_flag[e.comp_idx + stage] = true;
        }

        // Phase 2: cascade — for each zeroed host, zero its HXY compartments
        // and release their stored totals to FX.
        for (const auto& e : round_down_config_.entries) {
            if (!zero_flag[e.comp_idx]) continue;
            for (const auto& ct : e.cascades_to) {
                ns[ct.f_idx] += ns[ct.h_idx];
                zero_flag[ct.h_idx] = true;
            }
        }

        // Phase 3: apply flags.
        for (int i = 0; i < N_COMPS; ++i)
            if (zero_flag[i]) ns[i] = 0.0f;
    }
    (void)total;
}

void Stepper::euler_step_internal(
        float*           state,
        const int*       row_ptr,
        const int*       col_idx,
        const OdeParams& params,
        float            t,
        float            dt,
        HaloExchangeFn&  halo_fn,
        const float*     human_to_flea_override_buf)
{
    if (round_down_config_.enabled)
        std::copy(state, state + n_local_ * N_COMPS, state_before_.data());

    eval_rhs_internal(state, row_ptr, col_idx, params, t, halo_fn, human_to_flea_override_buf);

    const int total = n_local_ * N_COMPS;
    auto t_upd0 = Clock::now();
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < total; ++i)
        state[i] = zero_if_negligible(state[i] + dt * rhs_[i]);
    diagnostics_.state_update_seconds += Seconds(Clock::now() - t_upd0).count();

    apply_round_down(state);
}

void Stepper::rk4_step_internal(
        float*           state,
        const int*       row_ptr,
        const int*       col_idx,
        const OdeParams& params,
        float            t,
        float            dt,
        HaloExchangeFn&  halo_fn,
        const float*     human_to_flea_override_buf)
{
    if (round_down_config_.enabled)
        std::copy(state, state + n_local_ * N_COMPS, state_before_.data());

    const int total = n_local_ * N_COMPS;

    auto t_upd = Clock::now();

    // k1 = f(state, t)
    eval_rhs_internal(state, row_ptr, col_idx, params, t, halo_fn, human_to_flea_override_buf);
    t_upd = Clock::now();
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < total; ++i) {
        k_accum_[i]    = rhs_[i];                         // k_accum = k1
        state_temp_[i] = state[i] + 0.5f * dt * rhs_[i]; // temp = state + dt/2*k1
    }
    diagnostics_.state_update_seconds += Seconds(Clock::now() - t_upd).count();

    // k2 = f(state + dt/2*k1, t + dt/2)
    eval_rhs_internal(state_temp_.data(), row_ptr, col_idx, params, t + 0.5f * dt, halo_fn,
                      human_to_flea_override_buf);
    t_upd = Clock::now();
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < total; ++i) {
        k_accum_[i]    += 2.0f * rhs_[i];                 // k_accum += 2*k2
        state_temp_[i]  = state[i] + 0.5f * dt * rhs_[i]; // temp = state + dt/2*k2
    }
    diagnostics_.state_update_seconds += Seconds(Clock::now() - t_upd).count();

    // k3 = f(state + dt/2*k2, t + dt/2)
    eval_rhs_internal(state_temp_.data(), row_ptr, col_idx, params, t + 0.5f * dt, halo_fn,
                      human_to_flea_override_buf);
    t_upd = Clock::now();
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < total; ++i) {
        k_accum_[i]    += 2.0f * rhs_[i];                 // k_accum += 2*k3
        state_temp_[i]  = state[i] + dt * rhs_[i];        // temp = state + dt*k3
    }
    diagnostics_.state_update_seconds += Seconds(Clock::now() - t_upd).count();

    // k4 = f(state + dt*k3, t + dt)
    eval_rhs_internal(state_temp_.data(), row_ptr, col_idx, params, t + dt, halo_fn,
                      human_to_flea_override_buf);
    t_upd = Clock::now();
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < total; ++i) {
        k_accum_[i] += rhs_[i];                           // k_accum = k1 + 2k2 + 2k3 + k4
        state[i]     = zero_if_negligible(state[i] + (dt / 6.0f) * k_accum_[i]);
    }
    diagnostics_.state_update_seconds += Seconds(Clock::now() - t_upd).count();

    apply_round_down(state);
}

void Stepper::step(
        float*           state,
        const int*       row_ptr,
        const int*       col_idx,
        const OdeParams& params,
        float            t,
        float            dt,
        const float*     human_pressure_buf,
        HaloExchangeFn   halo_fn)
{
    const FlushSubnormalsScope flush_subnormals;
    human_pressure_buf_ = human_pressure_buf;

    if (stochastic_flea_infection_ && human_pressure_buf) {
        for (int i = 0; i < n_local_; ++i) {
            const float ns_FS  = state[i * N_COMPS + FS];
            const float lambda = human_pressure_buf[i] * ns_FS * dt;
            const int   draw   = (lambda > 0.0f)
                                 ? std::poisson_distribution<int>(
                                       static_cast<double>(lambda))(rng_)
                                 : 0;
            stochastic_human_to_flea_[i] = std::min(static_cast<float>(draw) / dt,
                                                     ns_FS / dt);
        }
        stochastic_human_to_flea_buf_ = stochastic_human_to_flea_.data();
    } else {
        stochastic_human_to_flea_buf_ = nullptr;
    }

    switch (method_) {
        case Method::Euler:
            euler_step_internal(state, row_ptr, col_idx, params, t, dt, halo_fn,
                                stochastic_human_to_flea_buf_);
            break;
        case Method::RK4:
            rk4_step_internal(state, row_ptr, col_idx, params, t, dt, halo_fn,
                              stochastic_human_to_flea_buf_);
            break;
    }
}

}  // namespace plague_rats
