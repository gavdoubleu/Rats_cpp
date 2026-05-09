#include "plague_rats/ode.h"
#include "plague_rats/compartments.h"
#include <cmath>
#include <cstring>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace plague_rats {

// ── Seasonal multiplier: 1 + A*sin(2π*(t-phase)/365) ─────────────────────────
static inline float seasonal_multiplier(float base, float amplitude, float phase, float t) {
    static constexpr float TWO_PI_OVER_365 = 6.283185307179586f / 365.0f;
    return base * (1.0f + amplitude * std::sin(TWO_PI_OVER_365 * (t - phase)));
}

SeasonalRates compute_seasonal_rates(const OdeParams& p, float t) {
    return {
        seasonal_multiplier(p.rat_birth_rate,          p.rat_birth_seasonality_amplitude,             p.rat_birth_seasonality_phase,             t),
        seasonal_multiplier(p.flea_birth_rate,         p.flea_birth_seasonality_amplitude,            p.flea_birth_seasonality_phase,            t),
        seasonal_multiplier(p.larval_competition_rate, p.larval_competition_seasonality_amplitude,    p.larval_competition_seasonality_phase,    t),
        seasonal_multiplier(p.rat_natural_death_rate,  p.rat_natural_death_seasonality_amplitude,     p.rat_natural_death_seasonality_phase,     t),
        seasonal_multiplier(p.free_flea_death_rate,    p.free_flea_death_seasonality_amplitude,       p.free_flea_death_seasonality_phase,       t),
        seasonal_multiplier(p.infectious_flea_death_rate, p.infectious_flea_death_seasonality_amplitude, p.infectious_flea_death_seasonality_phase, t),
        seasonal_multiplier(p.larval_death_rate,       p.larval_death_seasonality_amplitude,          p.larval_death_seasonality_phase,          t),
    };
}

// ── Network pre-computation ───────────────────────────────────────────────────

void compute_living_rats(const float* state, int n_nodes, float* living_rats_out) {
    #pragma omp parallel for schedule(static)
    for (int n = 0; n < n_nodes; ++n) {
        const float* ns = &state[n * N_COMPS];
        float jt = 0.0f;
        for (int i = 0; i < N_JUV; ++i) jt += ns[J_STAGE_0 + i];
        living_rats_out[n] = ns[RS] + ns[RI] + ns[RR] + jt;
    }
}

void compute_accessible_rats(
        const float* living_rats_per_node,
        const int*   row_ptr,
        const int*   col_idx,
        int          n_nodes,
        float        modifier_cross_node,
        float*       accessible_rats_out)
{
    #pragma omp parallel for schedule(static)
    for (int node = 0; node < n_nodes; ++node) {
        float acc = living_rats_per_node[node];
        for (int edge = row_ptr[node]; edge < row_ptr[node + 1]; ++edge)
            acc += modifier_cross_node * living_rats_per_node[col_idx[edge]];
        accessible_rats_out[node] = acc;
    }
}

void compute_attachment_flux(
        const float* state,
        int          flea_comp_idx,
        const float* accessible_rats,
        const int*   row_ptr,
        const int*   col_idx,
        int          n_nodes,
        float        modifier_cross_node,
        float        flea_attachment_half_saturation,
        float*       flux_out)
{
    #pragma omp parallel for schedule(static)
    for (int node = 0; node < n_nodes; ++node) {
        const float denom_n = accessible_rats[node] + flea_attachment_half_saturation;
        float flux = state[node * N_COMPS + flea_comp_idx] / denom_n;
        for (int edge = row_ptr[node]; edge < row_ptr[node + 1]; ++edge) {
            const int   nbr     = col_idx[edge];
            const float denom_m = accessible_rats[nbr] + flea_attachment_half_saturation;
            flux += modifier_cross_node * state[nbr * N_COMPS + flea_comp_idx] / denom_m;
        }
        flux_out[node] = flux;
    }
}

// ── Per-node ODE ──────────────────────────────────────────────────────────────

void compute_node_rhs(
        const float*         ns,   // node_state[N_COMPS]
        const OdeParams&     p,
        float                attach_s,
        float                attach_e,
        float                attach_i,
        float                accessible_rats_n,
        const SeasonalRates& sr,
        float                human_pressure,
        float*               d,    // node_rhs[N_COMPS]
        float                human_to_flea_override)
{
    constexpr float near_zero = 1e-12f;

    // ── Aggregate counts ─────────────────────────────────────────────────────
    float J_total = 0.0f;
    for (int i = 0; i < N_JUV; ++i) J_total += ns[J_STAGE_0 + i];

    const float living_rats        = ns[RS] + ns[RI] + ns[RR] + J_total;
    const float healthy_adult_rats = ns[RS] + ns[RR];

    // ── Logistic birth flux (into J[0]) ───────────────────────────────────────
    float birth_flux = sr.rat_birth_rate * healthy_adult_rats
                      * (1.0f - living_rats / p.rat_carrying_capacity);
    if (birth_flux < 0.0f) birth_flux = 0.0f;

    // ── Force of infection ────────────────────────────────────────────────────
    const float beta          = p.flea_bite_transmission_rate;
    const float foi_adult     = beta * ns[hIS] * ns[RS];

    float foi_j_total = 0.0f;
    float foi_j[N_JUV];
    for (int i = 0; i < N_JUV; ++i) {
        foi_j[i]  = beta * ns[hIJ] * ns[J_STAGE_0 + i];
        foi_j_total += foi_j[i];
    }

    // ── Dilution factors ──────────────────────────────────────────────────────
    const float stage_rate = N_JUV * p.rat_maturation_rate;
    const float infection_dilution  = ns[RI] < 1.0f ? 0.0f : foi_adult / ns[RI];
    const float recovery_dilution   = p.rat_recovery_rate * ns[RI] / std::max(ns[RR], 1.0f);
    const float maturation_dilution = stage_rate * ns[J_STAGE_0 + N_JUV - 1] / std::max(ns[RS], 1.0f);
    const float waning_dilution     = p.rat_waning_immunity_rate * ns[RR] / std::max(ns[RS], 1.0f);
    const float birth_dilution      = birth_flux / std::max(J_total, 1.0f);

    // ── Effective detachment rates (density-dependent immune response) ────────
    const float ir        = p.flea_immune_response_rate;
    const float rho_eff_s = p.flea_detachment_rate + ir * (ns[hSS] + ns[hES] + ns[hIS]);
    const float rho_eff_i = p.flea_detachment_rate + ir * (ns[hSI] + ns[hEI] + ns[hII]);
    const float rho_eff_r = p.flea_detachment_rate + ir * (ns[hSR] + ns[hER] + ns[hIR]);
    const float rho_eff_j = p.flea_detachment_rate + ir * (ns[hSJ] + ns[hEJ] + ns[hIJ]);

    // ── Hosted-flea total and larval capacity ─────────────────────────────────
    const float hosted_total = (ns[hSS] + ns[hES] + ns[hIS]) * ns[RS]
                             + (ns[hSI] + ns[hEI] + ns[hII]) * ns[RI]
                             + (ns[hSR] + ns[hER] + ns[hIR]) * ns[RR]
                             + (ns[hSJ] + ns[hEJ] + ns[hIJ]) * J_total;
    const float larval_cap = p.fleas_per_rat * std::max(living_rats, near_zero);

    // ── Larval total for density-dependent mortality ───────────────────────────
    float L_total = 0.0f;
    for (int i = 0; i < N_LARV; ++i) L_total += ns[L_STAGE_0 + i];
    const float d_eff_larval = sr.larval_death_rate
                              + p.larval_competition_rate * L_total / std::max(larval_cap, near_zero);

    // ── Michaelis-Menten saturation factor for free flea attachment ───────────
    const float sat_factor    = accessible_rats_n / (accessible_rats_n + p.flea_attachment_half_saturation);
    const float attach_rate_s = p.flea_attachment_rate            * sat_factor;
    const float attach_rate_i = p.infectious_flea_attachment_rate * sat_factor;

    // ── Detach totals for free flea equations ─────────────────────────────────
    const float detach_S = ns[hSS]*ns[RS] + ns[hSI]*ns[RI] + ns[hSR]*ns[RR] + ns[hSJ]*J_total;
    const float detach_E = ns[hES]*ns[RS] + ns[hEI]*ns[RI] + ns[hER]*ns[RR] + ns[hEJ]*J_total;
    const float detach_I = ns[hIS]*ns[RS] + ns[hII]*ns[RI] + ns[hIR]*ns[RR] + ns[hIJ]*J_total;

    const float nat_rel_S = sr.rat_natural_death_rate * (ns[hSJ]*J_total + ns[hSS]*ns[RS] + ns[hSI]*ns[RI] + ns[hSR]*ns[RR]);
    const float nat_rel_E = sr.rat_natural_death_rate * (ns[hEJ]*J_total + ns[hES]*ns[RS] + ns[hEI]*ns[RI] + ns[hER]*ns[RR]);
    const float nat_rel_I = sr.rat_natural_death_rate * (ns[hIJ]*J_total + ns[hIS]*ns[RS] + ns[hII]*ns[RI] + ns[hIR]*ns[RR]);

    const float larval_emergence = (N_LARV * p.larval_maturation_rate) * ns[L_STAGE_0 + N_LARV - 1];

    // ════════════════════════════════════════════════════════════════════════
    // Write derivatives
    // ════════════════════════════════════════════════════════════════════════

    // ── Adult rats [RS, RI, RR] ───────────────────────────────────────────────
    d[RS] = -foi_adult
            - sr.rat_natural_death_rate * ns[RS]
            + stage_rate * ns[J_STAGE_0 + N_JUV - 1]
            + p.rat_waning_immunity_rate * ns[RR];

    d[RI] = foi_adult + foi_j_total
            - (p.rat_recovery_rate + p.rat_death_rate + sr.rat_natural_death_rate) * ns[RI];

    d[RR] = p.rat_recovery_rate * ns[RI]
            - (sr.rat_natural_death_rate + p.rat_waning_immunity_rate) * ns[RR];

    // ── Flea burden on susceptible adults [hSS, hES, hIS] ────────────────────
    d[hSS] = -rho_eff_s * ns[hSS]
             + maturation_dilution * (ns[hSJ] - ns[hSS])
             + waning_dilution     * (ns[hSR] - ns[hSS])
             + p.flea_attachment_rate * attach_s;

    d[hES] = -(rho_eff_s + p.flea_progression_rate) * ns[hES]
             + maturation_dilution * (ns[hEJ] - ns[hES])
             + waning_dilution     * (ns[hER] - ns[hES])
             + p.flea_attachment_rate * attach_e;

    d[hIS] = -(rho_eff_s + sr.infectious_flea_death_rate) * ns[hIS]
             + p.flea_progression_rate * ns[hES]
             + maturation_dilution * (ns[hIJ] - ns[hIS])
             + waning_dilution     * (ns[hIR] - ns[hIS])
             + p.infectious_flea_attachment_rate * attach_i;

    // ── Flea burden on infected adults [hSI, hEI, hII] ───────────────────────
    d[hSI] = -(rho_eff_i + p.flea_exposure_rate) * ns[hSI]
             + infection_dilution * (ns[hSS] - ns[hSI])
             + p.flea_attachment_rate * attach_s;

    d[hEI] = -(rho_eff_i + p.flea_progression_rate) * ns[hEI]
             + p.flea_exposure_rate * ns[hSI]
             + infection_dilution * (ns[hES] - ns[hEI])
             + p.flea_attachment_rate * attach_e;

    d[hII] = -(rho_eff_i + sr.infectious_flea_death_rate) * ns[hII]
             + p.flea_progression_rate * ns[hEI]
             + infection_dilution * (ns[hIS] - ns[hII])
             + p.infectious_flea_attachment_rate * attach_i;

    // ── Flea burden on recovered adults [hSR, hER, hIR] ─────────────────────
    d[hSR] = -rho_eff_r * ns[hSR]
             + recovery_dilution * (ns[hSI] - ns[hSR])
             + p.flea_attachment_rate * attach_s;

    d[hER] = -(rho_eff_r + p.flea_progression_rate) * ns[hER]
             + recovery_dilution * (ns[hEI] - ns[hER])
             + p.flea_attachment_rate * attach_e;

    d[hIR] = -(rho_eff_r + sr.infectious_flea_death_rate) * ns[hIR]
             + p.flea_progression_rate * ns[hER]
             + recovery_dilution * (ns[hII] - ns[hIR])
             + p.infectious_flea_attachment_rate * attach_i;

    // ── Human-to-flea forcing (FS → FE) ──────────────────────────────────────
    // human_pressure already carries the rate (coupling_coeff × deposition_rate);
    // no additional rate constant needed here.
    const float human_to_flea = (human_to_flea_override >= 0.0f)
                                ? human_to_flea_override
                                : human_pressure * ns[FS];

    // ── Free fleas [FS, FE, FI] ───────────────────────────────────────────────
    d[FS] = p.flea_detachment_rate * detach_S
            + p.rat_death_rate * ns[hSI] * ns[RI]
            + nat_rel_S
            + larval_emergence
            - (attach_rate_s + sr.free_flea_death_rate) * ns[FS]
            - human_to_flea;

    d[FE] = p.flea_detachment_rate * detach_E
            + p.rat_death_rate * ns[hEI] * ns[RI]
            + nat_rel_E
            + human_to_flea
            - (p.flea_progression_rate + attach_rate_s + sr.free_flea_death_rate) * ns[FE];

    d[FI] = p.flea_detachment_rate * detach_I
            + p.rat_death_rate * ns[hII] * ns[RI]
            + nat_rel_I
            + p.flea_progression_rate * ns[FE]
            - (attach_rate_i + sr.infectious_flea_death_rate) * ns[FI];

    // ── Juvenile rat Erlang chain [J_STAGE_0 .. J_STAGE_0+N_JUV-1] ───────────
    for (int i = 0; i < N_JUV; ++i) {
        const float inflow = (i == 0)
            ? birth_flux
            : stage_rate * ns[J_STAGE_0 + i - 1];
        d[J_STAGE_0 + i] = inflow
                          - (stage_rate + sr.rat_natural_death_rate) * ns[J_STAGE_0 + i]
                          - foi_j[i];
    }

    // ── Flea burden on juveniles [hSJ, hEJ, hIJ] ─────────────────────────────
    d[hSJ] = -rho_eff_j * ns[hSJ]
             - birth_dilution * ns[hSJ]
             + p.flea_attachment_rate * attach_s;

    d[hEJ] = -(rho_eff_j + p.flea_progression_rate) * ns[hEJ]
             - birth_dilution * ns[hEJ]
             + p.flea_attachment_rate * attach_e;

    d[hIJ] = -(rho_eff_j + sr.infectious_flea_death_rate) * ns[hIJ]
             + p.flea_progression_rate * ns[hEJ]
             - birth_dilution * ns[hIJ]
             + p.infectious_flea_attachment_rate * attach_i;

    // ── Flea larval Erlang chain [L_STAGE_0 .. L_STAGE_0+N_LARV-1] ───────────
    const float larval_stage_rate = N_LARV * p.larval_maturation_rate;
    for (int i = 0; i < N_LARV; ++i) {
        const float inflow = (i == 0)
            ? sr.flea_birth_rate * hosted_total
            : larval_stage_rate * ns[L_STAGE_0 + i - 1];
        d[L_STAGE_0 + i] = inflow - (larval_stage_rate + d_eff_larval) * ns[L_STAGE_0 + i];
    }
}

// ── Full network RHS ──────────────────────────────────────────────────────────

// Phase 2 inner loop — requires pre-computed accessible_rats, no heap alloc.
void compute_rhs(
        const float*     state,
        const int*       row_ptr,
        const int*       col_idx,
        int              n_nodes,
        const OdeParams& params,
        float            t,
        const float*     accessible_rats,
        float*           rhs_out,
        const float*     human_pressure_buf,
        const float*     human_to_flea_override_buf)
{
    const SeasonalRates sr = compute_seasonal_rates(params, t);

    #pragma omp parallel for schedule(static)
    for (int n = 0; n < n_nodes; ++n) {
        const float* ns    = &state[n * N_COMPS];
        const float  R_A   = accessible_rats[n];
        const float  R_h   = params.flea_attachment_half_saturation;
        const float  mod   = params.modifier_cross_node;
        const float  denom_n = R_A + R_h;

        auto attach_flux_for = [&](int flea_idx) -> float {
            float flux = ns[flea_idx] / denom_n;
            for (int e = row_ptr[n]; e < row_ptr[n + 1]; ++e) {
                const int   m       = col_idx[e];
                const float denom_m = accessible_rats[m] + R_h;
                flux += mod * state[m * N_COMPS + flea_idx] / denom_m;
            }
            return flux;
        };

        const float hp       = human_pressure_buf         ? human_pressure_buf[n]         : 0.0f;
        const float htf_ovrd = human_to_flea_override_buf ? human_to_flea_override_buf[n] : -1.0f;
        compute_node_rhs(ns, params,
                         attach_flux_for(FS),
                         attach_flux_for(FE),
                         attach_flux_for(FI),
                         R_A, sr, hp, &rhs_out[n * N_COMPS], htf_ovrd);
    }
}

// Convenience wrapper: allocates living_rats and accessible_rats internally.
void compute_rhs(
        const float*     state,
        const int*       row_ptr,
        const int*       col_idx,
        int              n_nodes,
        const OdeParams& params,
        float            t,
        float*           rhs_out,
        const float*     human_pressure_buf)
{
    std::vector<float> living_rats(n_nodes);
    compute_living_rats(state, n_nodes, living_rats.data());

    std::vector<float> accessible_rats(n_nodes);
    compute_accessible_rats(living_rats.data(), row_ptr, col_idx, n_nodes,
                            params.modifier_cross_node, accessible_rats.data());

    compute_rhs(state, row_ptr, col_idx, n_nodes, params, t,
                accessible_rats.data(), rhs_out, human_pressure_buf);
}

// ── Euler step ────────────────────────────────────────────────────────────────

void euler_step(
        float*           state,
        const int*       row_ptr,
        const int*       col_idx,
        int              n_nodes,
        const OdeParams& params,
        float            t,
        float            dt,
        const float*     human_pressure_buf)
{
    std::vector<float> rhs(n_nodes * N_COMPS);
    compute_rhs(state, row_ptr, col_idx, n_nodes, params, t, rhs.data(), human_pressure_buf);
    const int total = n_nodes * N_COMPS;
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < total; ++i)
        state[i] += dt * rhs[i];
}


}  // namespace plague_rats
