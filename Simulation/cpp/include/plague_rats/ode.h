#pragma once
#include "plague_rats/ode_params.h"
#include <vector>

namespace plague_rats {

// ── Seasonal rates pre-computed once per timestep ─────────────────────────────
struct SeasonalRates {
    float rat_birth_rate;
    float flea_birth_rate;
    float larval_competition_rate;
    float rat_natural_death_rate;
    float free_flea_death_rate;
    float infectious_flea_death_rate;
    float larval_death_rate;
};

/// Compute seasonal multipliers for all rates at time t.
/// Returns a SeasonalRates struct for use in compute_node_rhs.
SeasonalRates compute_seasonal_rates(const OdeParams& params, float t);

/// Compute flea-host rats per node: RS[n] + RI[n] + RR[n]. Juveniles carry no
/// fleas, so are excluded (they still count as living rats for births and
/// larval capacity inside compute_node_rhs).
/// Extracted so Stepper can call this before the MPI halo exchange.
void compute_flea_host_rats(
    const float* state,               // [n_nodes * N_COMPS]
    int          n_nodes,
    float*       flea_host_rats_out   // [n_nodes]
);

/// Compute accessible rats at each node: R_A[n] = R_H[n] + modifier * sum_{m in N(n)} R_H[m],
/// where R_H is the flea-host (adult) rat count.
/// flea_host_rats_per_node must be precomputed (length n_local_nodes).
/// For MPI: col_idx may reference ghost node indices [n_local, n_local+n_ghost);
/// those entries in flea_host_rats_per_node must be pre-filled by the halo exchange.
void compute_accessible_rats(
    const float* flea_host_rats_per_node,
    const int*   row_ptr,
    const int*   col_idx,
    int          n_nodes,
    float        modifier_cross_node,
    float*       accessible_rats_out   // length n_nodes
);

/// Compute attachment flux for one free-flea compartment (FS, FE, or FI).
/// Returns attach_flux[n] for all nodes (length n_nodes).
void compute_attachment_flux(
    const float* state,                // [n_nodes * N_COMPS]
    int          flea_compartment_idx,
    const float* accessible_rats,      // [n_nodes]
    const int*   row_ptr,
    const int*   col_idx,
    int          n_nodes,
    float        modifier_cross_node,
    float        flea_attachment_half_saturation,
    float*       flux_out              // [n_nodes]
);

/// Compute what each node adds to every neighbour's attachment flux, per flea state:
/// modifier * F_f[n] / (R_A[n] + half_saturation), for f in S, E, I.
void compute_neighbour_flux_contributions(
    const float* state,                // [n_nodes * N_COMPS]
    const float* accessible_rats,      // [n_nodes]
    int          n_nodes,
    float        modifier_cross_node,
    float        flea_attachment_half_saturation,
    float*       neighbour_flux_contributions_out  // [n_nodes * N_FLEA_STATES]
);

/// Compute RHS for a single node.
/// attach_flux_{s,e,i} and accessible_rats_n are precomputed network quantities.
/// sr must be pre-computed via compute_seasonal_rates(params, t) — hoisted outside
/// the node loop so trig evaluations happen once per timestep, not once per node.
void compute_node_rhs(
    const float*        node_state,         // [N_COMPS]
    const OdeParams&    params,
    float               attach_flux_s,
    float               attach_flux_e,
    float               attach_flux_i,
    float               accessible_rats_n,
    const SeasonalRates& sr,
    float               human_pressure,     // person-hours/day from june deposition
    float*              node_rhs,           // [N_COMPS], output
    float               human_to_flea_override = -1.0f  // <0 → compute from human_pressure*FS
);

/// Compute RHS for all nodes (OpenMP parallel, two-phase).
/// Allocates scratch buffers internally — convenient but allocates each call.
/// human_pressure_buf: optional [n_nodes] external forcing from june deposition (nullptr = zero).
void compute_rhs(
    const float*     state,            // [n_nodes * N_COMPS]
    const int*       row_ptr,
    const int*       col_idx,
    int              n_nodes,
    const OdeParams& params,
    float            t,
    float*           rhs_out,          // [n_nodes * N_COMPS]
    const float*     human_pressure_buf = nullptr
);

/// Compute RHS given pre-computed accessible_rats and neighbour_flux_contributions
/// — no heap allocation.
/// Use from Stepper to avoid per-step allocations.
/// human_pressure_buf: optional [n_nodes] external forcing from june deposition (nullptr = zero).
/// human_to_flea_override_buf: optional [n_nodes] pre-computed FS→FE flux overrides (nullptr = auto).
void compute_rhs(
    const float*     state,            // [n_nodes * N_COMPS]
    const int*       row_ptr,
    const int*       col_idx,
    int              n_nodes,
    const OdeParams& params,
    float            t,
    const float*     accessible_rats,  // [n_nodes], pre-computed
    const float*     neighbour_flux_contributions,  // [n_nodes * N_FLEA_STATES], pre-computed
    float*           rhs_out,          // [n_nodes * N_COMPS]
    const float*     human_pressure_buf          = nullptr,
    const float*     human_to_flea_override_buf  = nullptr
);

/// Advance state one Euler step in-place.
void euler_step(
    float*           state,            // [n_nodes * N_COMPS], modified in-place
    const int*       row_ptr,
    const int*       col_idx,
    int              n_nodes,
    const OdeParams& params,
    float            t,
    float            dt,
    const float*     human_pressure_buf = nullptr
);

}  // namespace plague_rats
