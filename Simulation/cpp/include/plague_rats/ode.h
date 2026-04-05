#pragma once
#include "plague_rats/ode_params.h"
#include <vector>

namespace plague_rats {

/// Compute accessible rats at each node: R_A[n] = R_L[n] + modifier * sum_{m in N(n)} R_L[m]
/// living_rats_per_node must be precomputed (length n_nodes).
void compute_accessible_rats(
    const float* living_rats_per_node,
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

/// Compute RHS for a single node.
/// attach_flux_{s,e,i} and accessible_rats_n are precomputed network quantities.
void compute_node_rhs(
    const float*     node_state,       // [N_COMPS]
    const OdeParams& params,
    float            attach_flux_s,
    float            attach_flux_e,
    float            attach_flux_i,
    float            accessible_rats_n,
    float            t,
    float*           node_rhs          // [N_COMPS], output
);

/// Compute RHS for all nodes (OpenMP parallel, two-phase).
void compute_rhs(
    const float*     state,            // [n_nodes * N_COMPS]
    const int*       row_ptr,
    const int*       col_idx,
    int              n_nodes,
    const OdeParams& params,
    float            t,
    float*           rhs_out           // [n_nodes * N_COMPS]
);

/// Advance state one Euler step in-place.
void euler_step(
    float*           state,            // [n_nodes * N_COMPS], modified in-place
    const int*       row_ptr,
    const int*       col_idx,
    int              n_nodes,
    const OdeParams& params,
    float            t,
    float            dt
);

}  // namespace plague_rats
