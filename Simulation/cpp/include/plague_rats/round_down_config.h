#pragma once
#include "plague_rats/compartments.h"
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace plague_rats {

/// When a host compartment is zeroed, cascade-zero each listed h-compartment
/// and release its extensive value (h * host_count) to the corresponding free-
/// flea compartment.
struct CascadeTarget {
    int  h_idx;           ///< intensive compartment to zero
    int  f_idx;           ///< FS/FE/FI to receive released fleas
    int  host_idx;        ///< host compartment index; -1 if host_is_J_total
    bool host_is_J_total; ///< true for hSJ/hEJ/hIJ
};

/// Build a CascadeTarget from an h-compartment index.
/// The free-flea compartment and host are determined by the fixed compartment
/// layout: within each hXY group, offset 0/1/2 maps to S/E/I flea type →
/// FS/FE/FI.
inline CascadeTarget make_cascade_target(int h_idx) {
    if (h_idx >= hSS && h_idx <= hIS) return {h_idx, FS + (h_idx - hSS), RS, false};
    if (h_idx >= hSI && h_idx <= hII) return {h_idx, FS + (h_idx - hSI), RI, false};
    if (h_idx >= hSR && h_idx <= hIR) return {h_idx, FS + (h_idx - hSR), RR, false};
    if (h_idx >= hSJ && h_idx <= hIJ) return {h_idx, FS + (h_idx - hSJ), -1, true};
    throw std::invalid_argument("not an h-compartment: " + std::to_string(h_idx));
}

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
    std::vector<CascadeTarget> cascades_to; ///< zero these (and release to FX) when comp_idx is zeroed
};

struct RoundDownConfig {
    bool                        enabled = false;
    std::vector<RoundDownEntry> entries;
};

/// Build a RoundDownConfig from pre-resolved compartment indices and a base threshold.
/// Classifies each index into its compartment type and computes adj_threshold.
/// cascade_map: maps a host compartment index to a list of h-compartment indices
/// that should be cascade-zeroed (with fleas released to FX) when that host is zeroed.
/// Returns a disabled config when indices is empty.
inline RoundDownConfig build_round_down_config(
        const std::vector<int>&                              compartment_indices,
        float                                                threshold,
        const std::unordered_map<int, std::vector<int>>&    cascade_map = {})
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

        auto it = cascade_map.find(idx);
        if (it != cascade_map.end())
            for (int h_idx : it->second)
                e.cascades_to.push_back(make_cascade_target(h_idx));

        cfg.entries.push_back(e);
    }
    return cfg;
}

}  // namespace plague_rats
