#include "plague_rats/stepper.h"
#include "plague_rats/ode.h"
#include "plague_rats/compartments.h"
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#endif

using Clock    = std::chrono::high_resolution_clock;
using Seconds  = std::chrono::duration<double>;

namespace plague_rats {

Stepper::Stepper(int n_local_nodes, int n_ghost_nodes, Method method)
    : n_local_(n_local_nodes)
    , n_ghost_(n_ghost_nodes)
    , method_(method)
    , all_living_rats_(n_local_nodes + n_ghost_nodes, 0.0f)
    , accessible_rats_(n_local_nodes, 0.0f)
    , rhs_(static_cast<size_t>(n_local_nodes) * N_COMPS, 0.0f)
{
    if (method_ == Method::RK4) {
        state_temp_.assign(static_cast<size_t>(n_local_nodes) * N_COMPS, 0.0f);
        k_accum_.assign(static_cast<size_t>(n_local_nodes) * N_COMPS, 0.0f);
    }
}

void Stepper::eval_rhs_internal(
        const float*     state,
        const int*       row_ptr,
        const int*       col_idx,
        const OdeParams& params,
        float            t,
        HaloExchangeFn&  halo_fn)
{
    auto t0 = Clock::now();
    compute_living_rats(state, n_local_, all_living_rats_.data());
    auto t1 = Clock::now();
    if (halo_fn)
        halo_fn(all_living_rats_.data(), all_living_rats_.data() + n_local_);
    compute_accessible_rats(all_living_rats_.data(), row_ptr, col_idx, n_local_,
                            params.modifier_cross_node, accessible_rats_.data());
    auto t2 = Clock::now();
    compute_rhs(state, row_ptr, col_idx, n_local_, params, t,
                accessible_rats_.data(), rhs_.data());
    auto t3 = Clock::now();

    diagnostics_.living_rats_seconds     += Seconds(t1 - t0).count();
    diagnostics_.accessible_rats_seconds += Seconds(t2 - t1).count();
    diagnostics_.compute_rhs_seconds     += Seconds(t3 - t2).count();
    ++diagnostics_.rhs_eval_count;
}

void Stepper::euler_step_internal(
        float*           state,
        const int*       row_ptr,
        const int*       col_idx,
        const OdeParams& params,
        float            t,
        float            dt,
        HaloExchangeFn&  halo_fn)
{
    eval_rhs_internal(state, row_ptr, col_idx, params, t, halo_fn);

    const int total = n_local_ * N_COMPS;
    auto t_upd0 = Clock::now();
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < total; ++i)
        state[i] += dt * rhs_[i];
    diagnostics_.state_update_seconds += Seconds(Clock::now() - t_upd0).count();
}

void Stepper::rk4_step_internal(
        float*           state,
        const int*       row_ptr,
        const int*       col_idx,
        const OdeParams& params,
        float            t,
        float            dt,
        HaloExchangeFn&  halo_fn)
{
    const int total = n_local_ * N_COMPS;

    auto t_upd = Clock::now();

    // k1 = f(state, t)
    eval_rhs_internal(state, row_ptr, col_idx, params, t, halo_fn);
    t_upd = Clock::now();
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < total; ++i) {
        k_accum_[i]    = rhs_[i];                         // k_accum = k1
        state_temp_[i] = state[i] + 0.5f * dt * rhs_[i]; // temp = state + dt/2*k1
    }
    diagnostics_.state_update_seconds += Seconds(Clock::now() - t_upd).count();

    // k2 = f(state + dt/2*k1, t + dt/2)
    eval_rhs_internal(state_temp_.data(), row_ptr, col_idx, params, t + 0.5f * dt, halo_fn);
    t_upd = Clock::now();
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < total; ++i) {
        k_accum_[i]    += 2.0f * rhs_[i];                 // k_accum += 2*k2
        state_temp_[i]  = state[i] + 0.5f * dt * rhs_[i]; // temp = state + dt/2*k2
    }
    diagnostics_.state_update_seconds += Seconds(Clock::now() - t_upd).count();

    // k3 = f(state + dt/2*k2, t + dt/2)
    eval_rhs_internal(state_temp_.data(), row_ptr, col_idx, params, t + 0.5f * dt, halo_fn);
    t_upd = Clock::now();
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < total; ++i) {
        k_accum_[i]    += 2.0f * rhs_[i];                 // k_accum += 2*k3
        state_temp_[i]  = state[i] + dt * rhs_[i];        // temp = state + dt*k3
    }
    diagnostics_.state_update_seconds += Seconds(Clock::now() - t_upd).count();

    // k4 = f(state + dt*k3, t + dt)
    eval_rhs_internal(state_temp_.data(), row_ptr, col_idx, params, t + dt, halo_fn);
    t_upd = Clock::now();
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < total; ++i) {
        k_accum_[i] += rhs_[i];                           // k_accum = k1 + 2k2 + 2k3 + k4
        state[i]    += (dt / 6.0f) * k_accum_[i];
    }
    diagnostics_.state_update_seconds += Seconds(Clock::now() - t_upd).count();
}

void Stepper::step(
        float*           state,
        const int*       row_ptr,
        const int*       col_idx,
        const OdeParams& params,
        float            t,
        float            dt,
        HaloExchangeFn   halo_fn)
{
    switch (method_) {
        case Method::Euler:
            euler_step_internal(state, row_ptr, col_idx, params, t, dt, halo_fn);
            break;
        case Method::RK4:
            rk4_step_internal(state, row_ptr, col_idx, params, t, dt, halo_fn);
            break;
    }
}

}  // namespace plague_rats
