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

// Juveniles carry no fleas, so only adults count as flea hosts.
void compute_flea_host_rats(const float* state, int n_nodes, float* flea_host_rats_out) {
    #pragma omp parallel for schedule(static)
    for (int n = 0; n < n_nodes; ++n) {
        const float* ns = &state[n * N_COMPS];
        flea_host_rats_out[n] = ns[RS] + ns[RI] + ns[RR];
    }
}

void compute_accessible_rats(
        const float* flea_host_rats_per_node,
        const int*   row_ptr,
        const int*   col_idx,
        int          n_nodes,
        float        modifier_cross_node,
        float*       accessible_rats_out)
{
    #pragma omp parallel for schedule(static)
    for (int node = 0; node < n_nodes; ++node) {
        float acc = flea_host_rats_per_node[node];
        for (int edge = row_ptr[node]; edge < row_ptr[node + 1]; ++edge)
            acc += modifier_cross_node * flea_host_rats_per_node[col_idx[edge]];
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

// Dividing here, once per node, spares compute_rhs a division per edge.
void compute_neighbour_flux_contributions(
        const float* state,
        const float* accessible_rats,
        int          n_nodes,
        float        modifier_cross_node,
        float        flea_attachment_half_saturation,
        float*       neighbour_flux_contributions_out)
{
    #pragma omp parallel for schedule(static)
    for (int node = 0; node < n_nodes; ++node) {
        const float* ns    = &state[node * N_COMPS];
        const float  denom = accessible_rats[node] + flea_attachment_half_saturation;
        float* contributions = &neighbour_flux_contributions_out[node * N_FLEA_STATES];
        contributions[0] = modifier_cross_node * ns[FS] / denom;
        contributions[1] = modifier_cross_node * ns[FE] / denom;
        contributions[2] = modifier_cross_node * ns[FI] / denom;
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

    // ── Per-rat flea burden h = H / R, derived from class totals ──────────────
    // Each burden divides by its own class only, so the guard just avoids 0/0:
    // it can slow a flux out of a near-empty class but never creates fleas.
    constexpr float empty_class_guard = 1e-6f;
    const float susceptible_rats_guarded = std::max(ns[RS], empty_class_guard);
    const float infected_rats_guarded    = std::max(ns[RI], empty_class_guard);
    const float recovered_rats_guarded   = std::max(ns[RR], empty_class_guard);

    // ── Infection (juveniles carry no fleas, so are never infected) ───────────
    // S rats and their fleas leave S at one shared per-capita rate.
    const float beta           = p.flea_bite_transmission_rate;
    const float infection_rate = beta * ns[HIS] / susceptible_rats_guarded;
    const float foi_adult      = infection_rate * ns[RS];
    const float stage_rate     = N_JUV * p.rat_maturation_rate;

    // ── Per-capita class exit rates shared by rats and their fleas ───────────
    // Maturing juveniles join RS flea-free, so maturation adds no fleas.
    const float exit_rate_s = infection_rate + sr.rat_natural_death_rate;
    const float exit_rate_i = p.rat_recovery_rate + p.rat_death_rate + sr.rat_natural_death_rate;
    const float exit_rate_r = p.rat_waning_immunity_rate + sr.rat_natural_death_rate;

    // ── Effective detachment rates (density-dependent immune response) ────────
    const float ir        = p.flea_immune_response_rate;
    const float rho_eff_s = p.flea_detachment_rate
                          + ir * (ns[HSS] + ns[HES] + ns[HIS]) / susceptible_rats_guarded;
    const float rho_eff_i = p.flea_detachment_rate
                          + ir * (ns[HSI] + ns[HEI] + ns[HII]) / infected_rats_guarded;
    const float rho_eff_r = p.flea_detachment_rate
                          + ir * (ns[HSR] + ns[HER] + ns[HIR]) / recovered_rats_guarded;

    // ── Hosted-flea total and larval capacity ─────────────────────────────────
    const float hosted_total = ns[HSS] + ns[HES] + ns[HIS]
                             + ns[HSI] + ns[HEI] + ns[HII]
                             + ns[HSR] + ns[HER] + ns[HIR];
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
    const float detach_S = ns[HSS] + ns[HSI] + ns[HSR];
    const float detach_E = ns[HES] + ns[HEI] + ns[HER];
    const float detach_I = ns[HIS] + ns[HII] + ns[HIR];

    const float nat_rel_S = sr.rat_natural_death_rate * detach_S;
    const float nat_rel_E = sr.rat_natural_death_rate * detach_E;
    const float nat_rel_I = sr.rat_natural_death_rate * detach_I;

    const float larval_emergence = (N_LARV * p.larval_maturation_rate) * ns[L_STAGE_0 + N_LARV - 1];

    // ════════════════════════════════════════════════════════════════════════
    // Write derivatives
    // ════════════════════════════════════════════════════════════════════════

    // ── Adult rats [RS, RI, RR] ───────────────────────────────────────────────
    d[RS] = -foi_adult
            - sr.rat_natural_death_rate * ns[RS]
            + stage_rate * ns[J_STAGE_0 + N_JUV - 1]
            + p.rat_waning_immunity_rate * ns[RR];

    d[RI] = foi_adult
            - exit_rate_i * ns[RI];

    d[RR] = p.rat_recovery_rate * ns[RI]
            - exit_rate_r * ns[RR];

    // ── Hosted fleas on susceptible adults [HSS, HES, HIS] ──────────────────
    // Attachment gain scales with class size, so an empty class gains none.
    d[HSS] = -(rho_eff_s + exit_rate_s) * ns[HSS]
             + p.rat_waning_immunity_rate * ns[HSR]
             + p.flea_attachment_rate * attach_s * ns[RS];

    d[HES] = -(rho_eff_s + p.flea_progression_rate + exit_rate_s) * ns[HES]
             + p.rat_waning_immunity_rate * ns[HER]
             + p.flea_attachment_rate * attach_e * ns[RS];

    d[HIS] = -(rho_eff_s + sr.infectious_flea_death_rate + exit_rate_s) * ns[HIS]
             + p.flea_progression_rate * ns[HES]
             + p.rat_waning_immunity_rate * ns[HIR]
             + p.infectious_flea_attachment_rate * attach_i * ns[RS];

    // ── Hosted fleas on infected adults [HSI, HEI, HII] ─────────────────────
    d[HSI] = -(rho_eff_i + p.flea_exposure_rate + exit_rate_i) * ns[HSI]
             + infection_rate * ns[HSS]
             + p.flea_attachment_rate * attach_s * ns[RI];

    d[HEI] = -(rho_eff_i + p.flea_progression_rate + exit_rate_i) * ns[HEI]
             + p.flea_exposure_rate * ns[HSI]
             + infection_rate * ns[HES]
             + p.flea_attachment_rate * attach_e * ns[RI];

    d[HII] = -(rho_eff_i + sr.infectious_flea_death_rate + exit_rate_i) * ns[HII]
             + p.flea_progression_rate * ns[HEI]
             + infection_rate * ns[HIS]
             + p.infectious_flea_attachment_rate * attach_i * ns[RI];

    // ── Hosted fleas on recovered adults [HSR, HER, HIR] ────────────────────
    d[HSR] = -(rho_eff_r + exit_rate_r) * ns[HSR]
             + p.rat_recovery_rate * ns[HSI]
             + p.flea_attachment_rate * attach_s * ns[RR];

    d[HER] = -(rho_eff_r + p.flea_progression_rate + exit_rate_r) * ns[HER]
             + p.rat_recovery_rate * ns[HEI]
             + p.flea_attachment_rate * attach_e * ns[RR];

    d[HIR] = -(rho_eff_r + sr.infectious_flea_death_rate + exit_rate_r) * ns[HIR]
             + p.flea_progression_rate * ns[HER]
             + p.rat_recovery_rate * ns[HII]
             + p.infectious_flea_attachment_rate * attach_i * ns[RR];

    // ── Human-to-flea forcing (FS → FE) ──────────────────────────────────────
    // human_pressure already carries the rate (coupling_coeff × deposition_rate);
    // no additional rate constant needed here.
    const float human_to_flea = (human_to_flea_override >= 0.0f)
                                ? human_to_flea_override
                                : human_pressure * ns[FS];

    // ── Free fleas [FS, FE, FI] ───────────────────────────────────────────────
    d[FS] = p.flea_detachment_rate * detach_S
            + p.rat_death_rate * ns[HSI]
            + nat_rel_S
            + larval_emergence
            - (attach_rate_s + sr.free_flea_death_rate) * ns[FS]
            - human_to_flea;

    d[FE] = p.flea_detachment_rate * detach_E
            + p.rat_death_rate * ns[HEI]
            + nat_rel_E
            + human_to_flea
            - (p.flea_progression_rate + attach_rate_s + sr.free_flea_death_rate) * ns[FE];

    d[FI] = p.flea_detachment_rate * detach_I
            + p.rat_death_rate * ns[HII]
            + nat_rel_I
            + p.flea_progression_rate * ns[FE]
            - (attach_rate_i + sr.infectious_flea_death_rate) * ns[FI];

    // ── Juvenile rat Erlang chain [J_STAGE_0 .. J_STAGE_0+N_JUV-1] ───────────
    for (int i = 0; i < N_JUV; ++i) {
        const float inflow = (i == 0)
            ? birth_flux
            : stage_rate * ns[J_STAGE_0 + i - 1];
        d[J_STAGE_0 + i] = inflow
                          - (stage_rate + sr.rat_natural_death_rate) * ns[J_STAGE_0 + i];
    }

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

// Phase 2 inner loop — requires pre-computed accessible_rats and
// neighbour_flux_contributions, no heap alloc.
void compute_rhs(
        const float*     state,
        const int*       row_ptr,
        const int*       col_idx,
        int              n_nodes,
        const OdeParams& params,
        float            t,
        const float*     accessible_rats,
        const float*     neighbour_flux_contributions,
        float*           rhs_out,
        const float*     human_pressure_buf,
        const float*     human_to_flea_override_buf)
{
    const SeasonalRates sr = compute_seasonal_rates(params, t);

    #pragma omp parallel for schedule(static)
    for (int n = 0; n < n_nodes; ++n) {
        const float* ns    = &state[n * N_COMPS];
        const float  R_A   = accessible_rats[n];
        const float  denom_n = R_A + params.flea_attachment_half_saturation;

        float attach_s = ns[FS] / denom_n;
        float attach_e = ns[FE] / denom_n;
        float attach_i = ns[FI] / denom_n;
        for (int e = row_ptr[n]; e < row_ptr[n + 1]; ++e) {
            const float* contributions = &neighbour_flux_contributions[col_idx[e] * N_FLEA_STATES];
            attach_s += contributions[0];
            attach_e += contributions[1];
            attach_i += contributions[2];
        }

        const float hp       = human_pressure_buf         ? human_pressure_buf[n]         : 0.0f;
        const float htf_ovrd = human_to_flea_override_buf ? human_to_flea_override_buf[n] : -1.0f;
        compute_node_rhs(ns, params,
                         attach_s, attach_e, attach_i,
                         R_A, sr, hp, &rhs_out[n * N_COMPS], htf_ovrd);
    }
}

// Convenience wrapper: allocates all scratch buffers internally.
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
    std::vector<float> flea_host_rats(n_nodes);
    compute_flea_host_rats(state, n_nodes, flea_host_rats.data());

    std::vector<float> accessible_rats(n_nodes);
    compute_accessible_rats(flea_host_rats.data(), row_ptr, col_idx, n_nodes,
                            params.modifier_cross_node, accessible_rats.data());

    std::vector<float> neighbour_flux_contributions(static_cast<size_t>(n_nodes) * N_FLEA_STATES);
    compute_neighbour_flux_contributions(state, accessible_rats.data(), n_nodes,
                                         params.modifier_cross_node,
                                         params.flea_attachment_half_saturation,
                                         neighbour_flux_contributions.data());

    compute_rhs(state, row_ptr, col_idx, n_nodes, params, t, accessible_rats.data(),
                neighbour_flux_contributions.data(), rhs_out, human_pressure_buf);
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
