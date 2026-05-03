#pragma once
#include "plague_rats/compartments.h"
#include <string>
#include <vector>

namespace plague_rats {

/// Describes how to evaluate the "effective population" for one compartment
/// when deciding whether to apply the round-down extinction rule.
///
/// Extensive compartments (RS, RI, RR, FS, FE, FI, J stages, L stages):
///   effective_value = state[comp_idx]
///
/// Intensive h-compartments on a single rat class (hSS..hIR):
///   effective_value = state[comp_idx] * state[host_idx]
///   (host_idx is RS, RI, or RR)
///
/// Intensive h-compartments on juveniles (hSJ, hEJ, hIJ):
///   effective_value = state[comp_idx] * J_total
///   (host_is_J_total == true)
struct RoundDownEntry {
    int   comp_idx;        ///< compartment index to conditionally zero
    int   host_idx;        ///< >=0: multiply by state[host_idx]; -1 otherwise
    bool  host_is_J_total; ///< true for hSJ/hEJ/hIJ: multiply by J_total
    float adj_threshold;   ///< extinction fires when effective_value < adj_threshold
};

struct RoundDownConfig {
    bool                        enabled = false;
    std::vector<RoundDownEntry> entries;
};

/// Build a RoundDownConfig from pre-resolved compartment indices and a base threshold.
/// Classifies each index into its compartment type and computes adj_threshold.
/// Returns a disabled config when indices is empty.
inline RoundDownConfig build_round_down_config(
        const std::vector<int>& compartment_indices,
        float                   threshold)
{
    RoundDownConfig cfg;
    if (compartment_indices.empty()) return cfg;

    cfg.enabled = true;
    for (const int idx : compartment_indices) {
        RoundDownEntry e;
        e.comp_idx       = idx;
        e.host_is_J_total = false;

        if (idx >= hSS && idx <= hIS) {
            e.host_idx     = RS;
            e.adj_threshold = threshold;
        } else if (idx >= hSI && idx <= hII) {
            e.host_idx     = RI;
            e.adj_threshold = threshold;
        } else if (idx >= hSR && idx <= hIR) {
            e.host_idx     = RR;
            e.adj_threshold = threshold;
        } else if (idx == hSJ || idx == hEJ || idx == hIJ) {
            e.host_idx      = -1;
            e.host_is_J_total = true;
            e.adj_threshold  = threshold;
        } else if (idx >= J_STAGE_0 && idx < J_STAGE_0 + N_JUV) {
            e.host_idx     = -1;
            e.adj_threshold = threshold / static_cast<float>(N_JUV);
        } else if (idx >= L_STAGE_0 && idx < L_STAGE_0 + N_LARV) {
            e.host_idx     = -1;
            e.adj_threshold = threshold / static_cast<float>(N_LARV);
        } else {
            e.host_idx     = -1;
            e.adj_threshold = threshold;
        }

        cfg.entries.push_back(e);
    }
    return cfg;
}

}  // namespace plague_rats
