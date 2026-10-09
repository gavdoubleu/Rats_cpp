#pragma once
#include "plague_rats/compartments.h"
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace plague_rats {

/// When a host compartment is zeroed, cascade-zero each listed hosted flea
/// compartment and release its stored total to the corresponding free-flea
/// compartment.
struct CascadeTarget {
    int h_idx;  ///< hosted flea compartment (class total) to zero
    int f_idx;  ///< FS/FE/FI to receive released fleas
};

/// Build a CascadeTarget from a hosted flea compartment index.
/// The free-flea compartment is determined by the fixed compartment layout:
/// within each HXY group, offset 0/1/2 maps to S/E/I flea type → FS/FE/FI.
inline CascadeTarget make_cascade_target(int h_idx) {
    if (h_idx >= HSS && h_idx <= HIS) return {h_idx, FS + (h_idx - HSS)};
    if (h_idx >= HSI && h_idx <= HII) return {h_idx, FS + (h_idx - HSI)};
    if (h_idx >= HSR && h_idx <= HIR) return {h_idx, FS + (h_idx - HSR)};
    throw std::invalid_argument("not a hosted flea compartment: " + std::to_string(h_idx));
}

/// Describes how to evaluate the "effective population" for one compartment
/// when deciding whether to apply the round-down extinction rule.
///
/// Single compartments (RS, RI, RR, FS, FE, FI, and hosted flea class totals
/// HSS..HIR):
///   effective_value = state[comp_idx]
///
/// Erlang chains (juvenile J, larval L), stage_count > 1:
///   effective_value = sum of state[comp_idx .. comp_idx + stage_count - 1]
///   All stages are zeroed together. The stages only shape the maturation-time
///   distribution, so the chain total is the biologically meaningful count.
struct RoundDownEntry {
    int   comp_idx;        ///< compartment index to conditionally zero
    int   stage_count;     ///< >1: comp_idx is the first stage of an Erlang chain
    float adj_threshold;   ///< extinction fires when effective_value < adj_threshold
    std::vector<CascadeTarget> cascades_to; ///< zero these (and release to FX) when comp_idx is zeroed
};

struct RoundDownConfig {
    bool                        enabled = false;
    std::vector<RoundDownEntry> entries;
};

/// Build a RoundDownConfig from pre-resolved compartment indices and a base threshold.
/// Classifies each index into its compartment type and computes adj_threshold.
/// Any stage index of an Erlang chain (J or L) selects the whole chain; the
/// entry is keyed on the chain's first stage (J_STAGE_0 / L_STAGE_0).
/// cascade_map: maps a host compartment index to a list of hosted flea indices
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
    for (int idx : compartment_indices) {
        if (idx >= J_STAGE_0 && idx < J_STAGE_0 + N_JUV)   idx = J_STAGE_0;
        if (idx >= L_STAGE_0 && idx < L_STAGE_0 + N_LARV)  idx = L_STAGE_0;

        RoundDownEntry e;
        e.comp_idx        = idx;
        e.stage_count     = 1;
        e.adj_threshold   = threshold;

        if (idx == J_STAGE_0)       e.stage_count = N_JUV;
        else if (idx == L_STAGE_0)  e.stage_count = N_LARV;

        auto it = cascade_map.find(idx);
        if (it != cascade_map.end())
            for (int h_idx : it->second)
                e.cascades_to.push_back(make_cascade_target(h_idx));

        cfg.entries.push_back(e);
    }
    return cfg;
}

}  // namespace plague_rats
