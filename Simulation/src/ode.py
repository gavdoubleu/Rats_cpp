"""
ODE functions for the rat-flea plague model.

Compartment indices are read from src.compartments (_C).
Call src.compartments.setup(n_juv, n_larv) before using these functions.
"""
import numpy as np
from src import compartments as _C

# -- Layer 1: Network pre-computation -----------------------------------------

def compute_living_rats(state):
    """Living rat count per node (all juvenile sub-stages included).  Shape: (N,)"""
    return (state[:, _C.RS] + state[:, _C.RI] + state[:, _C.RR]
            + state[:, _C.J_stages].sum(axis=1))


def compute_accessible_rats(living_rats, adj, modifier_cross_node):
    """Rats accessible to fleas at each node (self + modifier_cross_node * neighbours).  Shape: (N,)"""
    accessible_rats = living_rats.copy()
    for node_idx in range(len(adj)):
        for neighbour_idx in adj[node_idx]:
            accessible_rats[node_idx] += modifier_cross_node * living_rats[neighbour_idx]
    return accessible_rats


def compute_attachment_flux_saturating(state, flea_compartment_idx, accessible_rats, adj,
                                       modifier_cross_node, flea_attachment_half_saturation):
    """
    Saturating attachment flux for free-flea compartment flea_compartment_idx.  Shape: (N,)

    K_f[n] = F_f[n]/(R_A[n]+R_h)  +  modifier_cross_node * sum_{m in N(n)} F_f[m]/(R_A[m]+R_h)

    where R_h = flea_attachment_half_saturation.  The (R_A + R_h) denominator replaces the old
    R_A denominator: it is always >= R_h > 0, so no near-zero clamp is needed.

    Used in the h-burden source terms as:
        dh_XY[n]/dt |_attach = alpha * K_f[n]

    Conservation proof (network-wide, attachment terms only):
    ─────────────────────────────────────────────────────────
    Total F drain = Σ_n  alpha * R_A[n]/(R_A[n]+R_h) * F[n]

    Total h gain  = Σ_n [alpha * F[n]/(R_A[n]+R_h) * R_total[n]
                        + alpha*mod * Σ_m F[m]/(R_A[m]+R_h) * R_total[n]]
                  = Σ_n  alpha * F[n]/(R_A[n]+R_h) * [R_total[n] + mod*Σ_m R_total[m]]
                  = Σ_n  alpha * F[n] * R_A[n]/(R_A[n]+R_h)
                  = Total F drain  ✓

    The cross-node h gain at n (from F[m]) is matched by F[m] draining at node m —
    no fleas are spontaneously created.
    """
    denom = accessible_rats + flea_attachment_half_saturation
    attachment_flux = state[:, flea_compartment_idx] / denom
    for node_idx in range(len(adj)):
        for neighbour_idx in adj[node_idx]:
            attachment_flux[node_idx] += (
                modifier_cross_node * state[neighbour_idx, flea_compartment_idx]
                / denom[neighbour_idx]
            )
    return attachment_flux


def compute_network_quantities(state, adj, params):
    """
    Pre-compute all network-level quantities for one dydt call.
    Returns living_rats, accessible_rats, attach_flux_s, attach_flux_e, attach_flux_i.
    """
    modifier_cross_node             = params['modifier_cross_node']
    flea_attachment_half_saturation = params['flea_attachment_half_saturation']
    living_rats     = compute_living_rats(state)
    accessible_rats = compute_accessible_rats(living_rats, adj, modifier_cross_node)
    attach_flux_s   = compute_attachment_flux_saturating(
        state, _C.FS, accessible_rats, adj, modifier_cross_node, flea_attachment_half_saturation)
    attach_flux_e   = compute_attachment_flux_saturating(
        state, _C.FE, accessible_rats, adj, modifier_cross_node, flea_attachment_half_saturation)
    attach_flux_i   = compute_attachment_flux_saturating(
        state, _C.FI, accessible_rats, adj, modifier_cross_node, flea_attachment_half_saturation)
    return living_rats, accessible_rats, attach_flux_s, attach_flux_e, attach_flux_i


# -- Layer 2: Per-node ODE group functions ------------------------------------

def drat_dt(node_state, params, foi_j):
    """
    d/dt [R_S, R_I, R_R]

    Maturation: only the last juvenile sub-stage _C.J_stages[-1] drains into R_S,
    at the stage rate k*m (same mean throughput as the single-stage model).
    foi_j: total force of infection from all juvenile sub-stages, pre-computed.
    """
    flea_bite_transmission_rate = params['flea_bite_transmission_rate']
    rat_recovery_rate           = params['rat_recovery_rate']
    rat_death_rate              = params['rat_death_rate']
    rat_natural_death_rate      = params['rat_natural_death_rate']
    rat_maturation_rate         = params['rat_maturation_rate']
    rat_waning_immunity_rate    = params['rat_waning_immunity_rate']
    force_of_infection = flea_bite_transmission_rate * node_state[_C.hIS] * node_state[_C.RS]
    stage_rate = _C.N_JUVENILE_STAGES * rat_maturation_rate

    drat_dt = np.array([
        -force_of_infection
        - rat_natural_death_rate * node_state[_C.RS]
        + stage_rate             * node_state[_C.J_stages[-1]]
        + rat_waning_immunity_rate * node_state[_C.RR],

        +force_of_infection + foi_j
        - (rat_recovery_rate + rat_death_rate + rat_natural_death_rate) * node_state[_C.RI],

        +rat_recovery_rate * node_state[_C.RI]
        - (rat_natural_death_rate + rat_waning_immunity_rate) * node_state[_C.RR],
    ])

    return drat_dt


def djuv_chain_dt(node_state, params, foi_j_per_stage, birth_flux):
    """
    d/dt [_C.J_stages[0] .. _C.J_stages[k-1]]  — Erlang-k maturation chain

    Birth enters stage 0 only.  Each stage drains to the next at rate k*m.
    The last stage drains into R_S (accounted for in drat_dt).
    Infection removes rats from each stage proportionally.
    """
    k          = _C.N_JUVENILE_STAGES
    stage_rate = k * params['rat_maturation_rate']
    d_nat      = params['rat_natural_death_rate']
    derivs     = np.empty(k)
    for i, j_idx in enumerate(_C.J_stages):
        J_i    = node_state[j_idx]
        inflow = birth_flux if i == 0 else stage_rate * node_state[_C.J_stages[i - 1]]
        derivs[i] = inflow - (stage_rate + d_nat) * J_i - foi_j_per_stage[i]
    return derivs


def dh_S_dt(node_state, params, attach_flux_s, attach_flux_e, attach_flux_i,
            rho_eff_s, maturation_dilution, waning_dilution):
    """d/dt [h_SS, h_ES, h_IS]  — flea burden on susceptible rats"""
    flea_attachment_rate            = params['flea_attachment_rate']
    infectious_flea_attachment_rate = params['infectious_flea_attachment_rate']
    flea_progression_rate           = params['flea_progression_rate']
    infectious_flea_death_rate      = params['infectious_flea_death_rate']
    return np.array([
        -rho_eff_s * node_state[_C.hSS]
        + maturation_dilution * (node_state[_C.hSJ] - node_state[_C.hSS])
        + waning_dilution     * (node_state[_C.hSR] - node_state[_C.hSS])
        + flea_attachment_rate * attach_flux_s,

        -(rho_eff_s + flea_progression_rate) * node_state[_C.hES]
        + maturation_dilution * (node_state[_C.hEJ] - node_state[_C.hES])
        + waning_dilution     * (node_state[_C.hER] - node_state[_C.hES])
        + flea_attachment_rate * attach_flux_e,

        -(rho_eff_s + infectious_flea_death_rate) * node_state[_C.hIS]
        + flea_progression_rate * node_state[_C.hES]
        + maturation_dilution * (node_state[_C.hIJ] - node_state[_C.hIS])
        + waning_dilution     * (node_state[_C.hIR] - node_state[_C.hIS])
        + infectious_flea_attachment_rate * attach_flux_i,
    ])


def dh_I_dt(node_state, params, attach_flux_s, attach_flux_e, attach_flux_i,
            infection_dilution, rho_eff_i):
    """d/dt [h_SI, h_EI, h_II]  — flea burden on infected rats"""
    flea_attachment_rate            = params['flea_attachment_rate']
    infectious_flea_attachment_rate = params['infectious_flea_attachment_rate']
    flea_exposure_rate              = params['flea_exposure_rate']
    flea_progression_rate           = params['flea_progression_rate']
    infectious_flea_death_rate      = params['infectious_flea_death_rate']
    return np.array([
        -(rho_eff_i + flea_exposure_rate) * node_state[_C.hSI]
        + infection_dilution * (node_state[_C.hSS] - node_state[_C.hSI])
        + flea_attachment_rate * attach_flux_s,

        -(rho_eff_i + flea_progression_rate) * node_state[_C.hEI]
        + flea_exposure_rate * node_state[_C.hSI]
        + infection_dilution * (node_state[_C.hES] - node_state[_C.hEI])
        + flea_attachment_rate * attach_flux_e,

        -(rho_eff_i + infectious_flea_death_rate) * node_state[_C.hII]
        + flea_progression_rate * node_state[_C.hEI]
        + infection_dilution * (node_state[_C.hIS] - node_state[_C.hII])
        + infectious_flea_attachment_rate * attach_flux_i,
    ])


def dh_R_dt(node_state, params, attach_flux_s, attach_flux_e, attach_flux_i,
            recovery_dilution, rho_eff_r):
    """d/dt [h_SR, h_ER, h_IR]  — flea burden on recovered rats"""
    flea_attachment_rate            = params['flea_attachment_rate']
    infectious_flea_attachment_rate = params['infectious_flea_attachment_rate']
    flea_progression_rate           = params['flea_progression_rate']
    infectious_flea_death_rate      = params['infectious_flea_death_rate']
    return np.array([
        -rho_eff_r * node_state[_C.hSR]
        + recovery_dilution * (node_state[_C.hSI] - node_state[_C.hSR])
        + flea_attachment_rate * attach_flux_s,

        -(rho_eff_r + flea_progression_rate) * node_state[_C.hER]
        + recovery_dilution * (node_state[_C.hEI] - node_state[_C.hER])
        + flea_attachment_rate * attach_flux_e,

        -(rho_eff_r + infectious_flea_death_rate) * node_state[_C.hIR]
        + flea_progression_rate * node_state[_C.hER]
        + recovery_dilution * (node_state[_C.hII] - node_state[_C.hIR])
        + infectious_flea_attachment_rate * attach_flux_i,
    ])


def dh_J_dt(node_state, params, attach_flux_s, attach_flux_e, attach_flux_i,
            rho_eff_j, birth_dilution):
    """
    d/dt [_C.hSJ, _C.hEJ, _C.hIJ]  — shared flea burden across all juvenile sub-stages

    All J sub-stages are treated as carrying the same per-rat burden h_{f|J}.
    Birth dilution: new J_1 rats born with zero fleas reduce the pool average.
    Maturation does not change h_{f|J} (departing and remaining rats have equal burden).
    """
    flea_attachment_rate            = params['flea_attachment_rate']
    infectious_flea_attachment_rate = params['infectious_flea_attachment_rate']
    flea_progression_rate           = params['flea_progression_rate']
    infectious_flea_death_rate      = params['infectious_flea_death_rate']
    return np.array([
        -rho_eff_j * node_state[_C.hSJ]
        - birth_dilution * node_state[_C.hSJ]
        + flea_attachment_rate * attach_flux_s,

        -(rho_eff_j + flea_progression_rate) * node_state[_C.hEJ]
        - birth_dilution * node_state[_C.hEJ]
        + flea_attachment_rate * attach_flux_e,

        -(rho_eff_j + infectious_flea_death_rate) * node_state[_C.hIJ]
        + flea_progression_rate * node_state[_C.hEJ]
        - birth_dilution * node_state[_C.hIJ]
        + infectious_flea_attachment_rate * attach_flux_i,
    ])


def dfree_flea_dt(node_state, params, J_total, accessible_rats_n):
    """
    d/dt [F_S, F_E, F_I]  — free flea absolute counts

    J_total: sum of all juvenile sub-stages, pre-computed in dydt_node.
    accessible_rats_n: R_A at this node (local + modifier * neighbour rats), pre-computed.
    Larval emergence: from the last L sub-stage at rate _C.N_LARVAL_STAGES * larval_maturation_rate.

    Attachment drain uses Michaelis-Menten saturation:
        drain = alpha * R_A / (R_A + R_half) * F
    Goes to zero as R_A → 0 (plague-driven extinction); saturates at alpha as R_A → ∞.
    """
    flea_detachment_rate            = params['flea_detachment_rate']
    flea_attachment_rate            = params['flea_attachment_rate']
    infectious_flea_attachment_rate = params['infectious_flea_attachment_rate']
    flea_progression_rate           = params['flea_progression_rate']
    infectious_flea_death_rate      = params['infectious_flea_death_rate']
    rat_death_rate                  = params['rat_death_rate']
    rat_natural_death_rate          = params['rat_natural_death_rate']
    free_flea_death_rate            = params['free_flea_death_rate']
    larval_maturation_rate          = params['larval_maturation_rate']
    flea_attachment_half_saturation = params['flea_attachment_half_saturation']

    saturation_factor   = accessible_rats_n / (accessible_rats_n + flea_attachment_half_saturation)
    attach_rate_eff     = flea_attachment_rate            * saturation_factor
    attach_rate_i_eff   = infectious_flea_attachment_rate * saturation_factor

    total_detach_s = (node_state[_C.hSS]*node_state[_C.RS]
                      + node_state[_C.hSI]*node_state[_C.RI]
                      + node_state[_C.hSR]*node_state[_C.RR]
                      + node_state[_C.hSJ]*J_total)
    total_detach_e = (node_state[_C.hES]*node_state[_C.RS]
                      + node_state[_C.hEI]*node_state[_C.RI]
                      + node_state[_C.hER]*node_state[_C.RR]
                      + node_state[_C.hEJ]*J_total)
    total_detach_i = (node_state[_C.hIS]*node_state[_C.RS]
                      + node_state[_C.hII]*node_state[_C.RI]
                      + node_state[_C.hIR]*node_state[_C.RR]
                      + node_state[_C.hIJ]*J_total)

    natural_release_s = rat_natural_death_rate * (
        node_state[_C.hSJ]*J_total + node_state[_C.hSS]*node_state[_C.RS]
        + node_state[_C.hSI]*node_state[_C.RI] + node_state[_C.hSR]*node_state[_C.RR])
    natural_release_e = rat_natural_death_rate * (
        node_state[_C.hEJ]*J_total + node_state[_C.hES]*node_state[_C.RS]
        + node_state[_C.hEI]*node_state[_C.RI] + node_state[_C.hER]*node_state[_C.RR])
    natural_release_i = rat_natural_death_rate * (
        node_state[_C.hIJ]*J_total + node_state[_C.hIS]*node_state[_C.RS]
        + node_state[_C.hII]*node_state[_C.RI] + node_state[_C.hIR]*node_state[_C.RR])

    larval_emergence = (_C.N_LARVAL_STAGES * larval_maturation_rate) * node_state[_C.L_stages[-1]]

    return np.array([
        flea_detachment_rate * total_detach_s
        + rat_death_rate * node_state[_C.hSI]*node_state[_C.RI]
        + natural_release_s
        + larval_emergence
        - (attach_rate_eff + free_flea_death_rate) * node_state[_C.FS],

        flea_detachment_rate * total_detach_e
        + rat_death_rate * node_state[_C.hEI]*node_state[_C.RI]
        + natural_release_e
        - (flea_progression_rate + attach_rate_eff + free_flea_death_rate) * node_state[_C.FE],

        flea_detachment_rate * total_detach_i
        + rat_death_rate * node_state[_C.hII]*node_state[_C.RI]
        + natural_release_i
        + flea_progression_rate * node_state[_C.FE]
        - (attach_rate_i_eff + infectious_flea_death_rate) * node_state[_C.FI],
    ])


def dlarval_chain_dt(node_state, params, flea_birth_rate_eff, larval_competition_rate_eff,
                     hosted_total, larval_capacity):
    """
    d/dt [_C.L_stages[0] .. _C.L_stages[k-1]]  — Erlang-k larval development chain

    Eggs enter stage 0 only.  Each stage drains to the next at rate k*m_L.
    Density-dependent mortality is distributed uniformly across stages as an
    effective death rate: d_eff = d_L + c * L_total / K_larval.
    Only the last stage produces adult free fleas (via dfree_flea_dt).
    """
    k          = _C.N_LARVAL_STAGES
    stage_rate = k * params['larval_maturation_rate']
    d_L        = params['larval_death_rate']
    near_zero  = 1e-12
    L_total    = sum(node_state[l] for l in _C.L_stages)
    d_eff      = d_L + larval_competition_rate_eff * L_total / max(larval_capacity, near_zero)
    derivs     = np.empty(k)
    for i, l_idx in enumerate(_C.L_stages):
        L_i    = node_state[l_idx]
        inflow = flea_birth_rate_eff * hosted_total if i == 0 else stage_rate * node_state[_C.L_stages[i - 1]]
        derivs[i] = inflow - (stage_rate + d_eff) * L_i
    return derivs


# -- Layer 3: Single-node full derivative -------------------------------------

def dydt_node(node_state, params, attach_flux_s, attach_flux_e, attach_flux_i,
              accessible_rats_n, t=0.0):
    """
    d/dt of all _C.N_COMPS compartments for one node.

    Parameters
    ----------
    node_state                              : array (_C.N_COMPS,)
    params                                  : dict
    attach_flux_s, attach_flux_e, attach_flux_i : float  pre-computed for this node
    accessible_rats_n                       : float  R_A at this node, pre-computed
    t                                       : float  current time in days

    Returns
    -------
    node_deriv : array (_C.N_COMPS,)
    """
    near_zero = 1e-12

    # ── Juvenile total (all sub-stages) ───────────────────────────────────────
    J_total = sum(node_state[j] for j in _C.J_stages)

    # ── Living rats ───────────────────────────────────────────────────────────
    living_rats        = node_state[_C.RS] + node_state[_C.RI] + node_state[_C.RR] + J_total
    healthy_adult_rats = node_state[_C.RS] + node_state[_C.RR]

    # ── Seasonal rate multipliers  (1 + A*sin(2π*(t-φ)/365)) ─────────────────
    _TWO_PI_OVER_365 = 6.283185307179586 / 365.0
    _seasonal = lambda base, amp_key, phase_key: (
        base * (1.0 + params[amp_key] * np.sin(_TWO_PI_OVER_365 * (t - params[phase_key])))
    )
    rat_birth_rate_eff = _seasonal(
        params['rat_birth_rate'],
        'rat_birth_seasonality_amplitude', 'rat_birth_seasonality_phase')
    flea_birth_rate_eff = _seasonal(
        params['flea_birth_rate'],
        'flea_birth_seasonality_amplitude', 'flea_birth_seasonality_phase')
    larval_competition_rate_eff = _seasonal(
        params['larval_competition_rate'],
        'larval_competition_seasonality_amplitude', 'larval_competition_seasonality_phase')
    rat_natural_death_rate_eff = _seasonal(
        params['rat_natural_death_rate'],
        'rat_natural_death_seasonality_amplitude', 'rat_natural_death_seasonality_phase')
    free_flea_death_rate_eff = _seasonal(
        params['free_flea_death_rate'],
        'free_flea_death_seasonality_amplitude', 'free_flea_death_seasonality_phase')
    infectious_flea_death_rate_eff = _seasonal(
        params['infectious_flea_death_rate'],
        'infectious_flea_death_seasonality_amplitude', 'infectious_flea_death_seasonality_phase')
    larval_death_rate_eff = _seasonal(
        params['larval_death_rate'],
        'larval_death_seasonality_amplitude', 'larval_death_seasonality_phase')

    # Build effective-params dict with seasonal death rates substituted in
    eff_params = params.copy()
    eff_params['rat_natural_death_rate']    = rat_natural_death_rate_eff
    eff_params['free_flea_death_rate']      = free_flea_death_rate_eff
    eff_params['infectious_flea_death_rate'] = infectious_flea_death_rate_eff
    eff_params['larval_death_rate']         = larval_death_rate_eff

    # ── Logistic birth flux (enters _C.J_stages[0]) ──────────────────────────────
    birth_flux = (rat_birth_rate_eff * healthy_adult_rats
                  * (1.0 - living_rats / params['rat_carrying_capacity']))
    birth_flux = max(birth_flux, 0.0)

    # ── Force of infection on juveniles: per-stage array and total ────────────
    beta            = params['flea_bite_transmission_rate']
    foi_j_per_stage = np.array([beta * node_state[_C.hIJ] * node_state[j] for j in _C.J_stages])
    foi_j_total     = foi_j_per_stage.sum()

    # ── Dilution factors ──────────────────────────────────────────────────────
    infection_dilution  = (beta * node_state[_C.hIS] * node_state[_C.RS]
                           / max(node_state[_C.RI], 1.0))
    recovery_dilution   = (params['rat_recovery_rate'] * node_state[_C.RI]
                           / max(node_state[_C.RR], 1.0))
    maturation_dilution = ((_C.N_JUVENILE_STAGES * params['rat_maturation_rate'])
                           * node_state[_C.J_stages[-1]] / max(node_state[_C.RS], 1.0))
    waning_dilution     = (params['rat_waning_immunity_rate'] * node_state[_C.RR]
                           / max(node_state[_C.RS], 1.0))
    birth_dilution      = birth_flux / max(J_total, 1.0)

    # ── Effective detachment rates ────────────────────────────────────────────
    ir        = params['flea_immune_response_rate']
    rho_eff_s = params['flea_detachment_rate'] + ir * (node_state[_C.hSS] + node_state[_C.hES] + node_state[_C.hIS])
    rho_eff_i = params['flea_detachment_rate'] + ir * (node_state[_C.hSI] + node_state[_C.hEI] + node_state[_C.hII])
    rho_eff_r = params['flea_detachment_rate'] + ir * (node_state[_C.hSR] + node_state[_C.hER] + node_state[_C.hIR])
    rho_eff_j = params['flea_detachment_rate'] + ir * (node_state[_C.hSJ] + node_state[_C.hEJ] + node_state[_C.hIJ])

    # ── Hosted-flea total and larval capacity (for larval chain) ──────────────
    hosted_total = (
        (node_state[_C.hSS] + node_state[_C.hES] + node_state[_C.hIS]) * node_state[_C.RS]
      + (node_state[_C.hSI] + node_state[_C.hEI] + node_state[_C.hII]) * node_state[_C.RI]
      + (node_state[_C.hSR] + node_state[_C.hER] + node_state[_C.hIR]) * node_state[_C.RR]
      + (node_state[_C.hSJ] + node_state[_C.hEJ] + node_state[_C.hIJ]) * J_total
    )
    larval_capacity = params['fleas_per_rat'] * max(living_rats, near_zero)  # C_f^n = c * R_L

    node_deriv = np.empty(_C.N_COMPS)
    node_deriv[_C.RS  : _C.RR  + 1] = drat_dt(node_state, eff_params, foi_j_total)
    node_deriv[_C.hSS : _C.hIS + 1] = dh_S_dt(node_state, eff_params,
                                          attach_flux_s, attach_flux_e, attach_flux_i,
                                          rho_eff_s, maturation_dilution, waning_dilution)
    node_deriv[_C.hSI : _C.hII + 1] = dh_I_dt(node_state, eff_params,
                                          attach_flux_s, attach_flux_e, attach_flux_i,
                                          infection_dilution, rho_eff_i)
    node_deriv[_C.hSR : _C.hIR + 1] = dh_R_dt(node_state, eff_params,
                                          attach_flux_s, attach_flux_e, attach_flux_i,
                                          recovery_dilution, rho_eff_r)
    node_deriv[_C.FS  : _C.FI  + 1] = dfree_flea_dt(node_state, eff_params, J_total, accessible_rats_n)
    node_deriv[_C.J_stages]       = djuv_chain_dt(node_state, eff_params, foi_j_per_stage, birth_flux)
    node_deriv[_C.hSJ : _C.hIJ + 1] = dh_J_dt(node_state, eff_params,
                                          attach_flux_s, attach_flux_e, attach_flux_i,
                                          rho_eff_j, birth_dilution)
    node_deriv[_C.L_stages]       = dlarval_chain_dt(node_state, eff_params,
                                          flea_birth_rate_eff, larval_competition_rate_eff,
                                          hosted_total, larval_capacity)
    return node_deriv


# -- Layer 4: Full system derivative ------------------------------------------

def dydt(state, params, adj, t=0.0):
    """d(state)/dt for the full rat-flea network."""
    _, accessible_rats, attach_flux_s, attach_flux_e, attach_flux_i = (
        compute_network_quantities(state, adj, params)
    )
    state_deriv = np.empty_like(state)
    for node_idx in range(len(adj)):
        state_deriv[node_idx] = dydt_node(
            state[node_idx], params,
            attach_flux_s[node_idx], attach_flux_e[node_idx], attach_flux_i[node_idx],
            accessible_rats[node_idx], t
        )
    return state_deriv
