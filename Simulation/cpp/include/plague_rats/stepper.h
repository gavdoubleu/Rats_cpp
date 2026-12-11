#pragma once
#include "plague_rats/ode_params.h"
#include "plague_rats/round_down_config.h"
#include <functional>
#include <random>
#include <vector>

namespace plague_rats {

/// Accumulated wall-clock seconds for each sub-phase of the stepper.
struct StepperDiagnostics {
    double flea_host_rats_seconds     = 0.0;
    double accessible_rats_seconds = 0.0;
    double compute_rhs_seconds     = 0.0;
    double state_update_seconds    = 0.0;
    long   rhs_eval_count          = 0;   ///< #times eval_rhs_internal was called
};

/// Pre-allocated ODE stepper for a network of nodes.
///
/// Eliminates per-step heap allocation by owning all scratch buffers.
/// Supports MPI-distributed simulation via an optional halo exchange callback
/// injected between the living-rats computation and the accessible-rats pass.
///
/// MPI usage pattern:
///   1. Partition graph: rank owns n_local nodes; ghost nodes (neighbours owned
///      by other ranks) appear in col_idx with indices [n_local, n_local+n_ghost).
///   2. Construct Stepper(n_local, n_ghost, method).
///   3. Per step: call stepper.step(..., halo_fn) where halo_fn performs
///      MPI_Sendrecv to fill ghost flea_host_rats from remote ranks.
///
/// Single-rank usage: pass halo_fn = nullptr (default).
class Stepper {
public:
    enum class Method { Euler, RK4 };

    /// Callback called once per step, between computing local flea_host_rats and
    /// computing accessible_rats. Fills ghost entries so neighbours are current.
    ///   local_flea_host_rats — [n_local] read-only input
    ///   ghost_flea_host_rats — [n_ghost] to be written by caller
    using HaloExchangeFn = std::function<void(
        const float* local_flea_host_rats,
        float*       ghost_flea_host_rats
    )>;

    /// Construct a Stepper for n_local_nodes local nodes plus n_ghost_nodes ghost
    /// neighbours (zero for single-rank). method defaults to Euler.
    /// round_down_cfg controls per-compartment extinction rounding (disabled by default).
    explicit Stepper(int             n_local_nodes,
                     int             n_ghost_nodes   = 0,
                     Method          method          = Method::Euler,
                     RoundDownConfig round_down_cfg  = {});

    /// Advance state one step in-place using the configured method.
    /// human_pressure_buf: optional [n_local] external forcing from june deposition (nullptr = zero).
    /// halo_fn may be nullptr (no ghost exchange — single-rank or no ghosts).
    void step(float*           state,         // [n_local * N_COMPS], modified in-place
              const int*       row_ptr,
              const int*       col_idx,
              const OdeParams& params,
              float            t,
              float            dt,
              const float*     human_pressure_buf = nullptr,
              HaloExchangeFn   halo_fn = nullptr);

    /// Enable Poisson tau-leaping for the FS→FE human-contact step.
    /// seed is combined with a rank offset in the plugin before calling.
    void configure_stochastic(bool enabled, uint64_t seed);

    /// Accumulated timing for each sub-phase across all steps.
    const StepperDiagnostics& diagnostics() const { return diagnostics_; }

    /// Capacity of the internal RHS scratch buffer (floats). Useful for verifying
    /// no reallocation occurs across steps (see test_stepper Slice 6.4).
    size_t scratch_rhs_capacity()        const { return rhs_.capacity(); }

    /// Capacity of RK4-only scratch buffers — 0 for Euler steppers.
    size_t scratch_state_temp_capacity() const { return state_temp_.capacity(); }
    size_t scratch_k_accum_capacity()    const { return k_accum_.capacity(); }

private:
    /// Compute flea_host_rats → halo_fn → accessible_rats → neighbour flux
    /// contributions → rhs_ (no alloc).
    void eval_rhs_internal(const float* state, const int* row_ptr, const int* col_idx,
                           const OdeParams& params, float t, HaloExchangeFn& halo_fn,
                           const float* human_to_flea_override_buf = nullptr);

    void euler_step_internal(float* state, const int* row_ptr, const int* col_idx,
                             const OdeParams& params, float t, float dt,
                             HaloExchangeFn& halo_fn,
                             const float* human_to_flea_override_buf = nullptr);

    void rk4_step_internal(float* state, const int* row_ptr, const int* col_idx,
                           const OdeParams& params, float t, float dt,
                           HaloExchangeFn& halo_fn,
                           const float* human_to_flea_override_buf = nullptr);

    int             n_local_;
    int             n_ghost_;
    Method          method_;
    RoundDownConfig round_down_config_;
    const float*    human_pressure_buf_ = nullptr;  // set per step, not owned

    // Stochastic FS→FE contact (tau-leaping)
    bool                stochastic_flea_infection_       = false;
    std::mt19937_64     rng_;
    std::vector<float>  stochastic_human_to_flea_;       // [n_local], pre-computed each step
    const float*        stochastic_human_to_flea_buf_   = nullptr;

    // Pre-allocated scratch — [n_local + n_ghost] for living-rats (ghost slots
    // filled by halo_fn), [n_local] for accessible_rats, [n_local*N_COMPS] for rhs.
    std::vector<float> all_flea_host_rats_;   // [n_local + n_ghost]
    std::vector<float> accessible_rats_;   // [n_local]
    std::vector<float> neighbour_flux_contributions_;  // [n_local * N_FLEA_STATES]
    std::vector<float> rhs_;              // [n_local * N_COMPS]
    std::vector<float> state_before_;     // [n_local * N_COMPS] — pre-step snapshot for rounding

    // RK4-only scratch (empty for Euler)
    std::vector<float> state_temp_;       // [n_local * N_COMPS]
    std::vector<float> k_accum_;          // [n_local * N_COMPS]

    StepperDiagnostics diagnostics_;

    /// Apply the round-down extinction rule in-place.
    /// Uses state_before_ (filled before each step) and the post-step state.
    void apply_round_down(float* state);
};

}  // namespace plague_rats
