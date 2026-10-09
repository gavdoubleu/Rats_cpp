"""
ODE functions for the rat-flea plague model.

Compartment indices are read from src.compartments (_C).
Call src.compartments.setup(n_juv, n_larv) before using these functions.
"""
import numpy as np
from src import compartments as _C

# Guards 0/0 when deriving per-rat flea burden h = H / R for an empty class.
EMPTY_CLASS_GUARD = 1e-6

# -- Layer 1: Network pre-computation -----------------------------------------

def compute_flea_host_rats(state):
    """Flea-host rat count per node: adults only (juveniles carry no fleas).  Shape: (N,)"""
    return state[:, _C.RS] + state[:, _C.RI] + state[:, _C.RR]


def compute_accessible_rats(flea_host_rats, adj, modifier_cross_node):
    """Rats accessible to fleas at each node (self + modifier_cross_node * neighbours).  Shape: (N,)"""
    accessible_rats = flea_host_rats.copy()
    for node_idx in range(len(adj)):
        for neighbour_idx in adj[node_idx]:
            accessible_rats[node_idx] += modifier_cross_node * flea_host_rats[neighbour_idx]
    return accessible_rats


def compute_attachment_flux_saturating(state, flea_compartment_idx, accessible_rats, adj,
                                       modifier_cross_node, flea_attachment_half_saturation):
    """
    Saturating attachment flux for free-flea compartment flea_compartment_idx.  Shape: (N,)

    K_f[n] = F_f[n]/(R_A[n]+R_h)  +  modifier_cross_node * sum_{m in N(n)} F_f[m]/(R_A[m]+R_h)

    where R_h = flea_attachment_half_saturation.  The (R_A + R_h) denominator replaces the old
    R_A denominator: it is always >= R_h > 0, so no near-zero clamp is needed.

    Used in the hosted-flea source terms as:
        dH_{f|x}[n]/dt |_attach = alpha * K_f[n] * R_x[n]

    Conservation proof (network-wide, attachment terms only):
    ─────────────────────────────────────────────────────────
    Total F drain = Σ_n  alpha * R_A[n]/(R_A[n]+R_h) * F[n]

    Total H gain  = Σ_n [alpha * F[n]/(R_A[n]+R_h) * R_total[n]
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
    Returns flea_host_rats, accessible_rats, attach_flux_s, attach_flux_e, attach_flux_i.
    """
    modifier_cross_node             = params['modifier_cross_node']
    flea_attachment_half_saturation = params['flea_attachment_half_saturation']
    flea_host_rats  = compute_flea_host_rats(state)
    accessible_rats = compute_accessible_rats(flea_host_rats, adj, modifier_cross_node)
    attach_flux_s   = compute_attachment_flux_saturating(
        state, _C.FS, accessible_rats, adj, modifier_cross_node, flea_attachment_half_saturation)
    attach_flux_e   = compute_attachment_flux_saturating(
        state, _C.FE, accessible_rats, adj, modifier_cross_node, flea_attachment_half_saturation)
    attach_flux_i   = compute_attachment_flux_saturating(
        state, _C.FI, accessible_rats, adj, modifier_cross_node, flea_attachment_half_saturation)
    return flea_host_rats, accessible_rats, attach_flux_s, attach_flux_e, attach_flux_i


# -- Layer 2: Per-node ODE group functions ------------------------------------

def drat_dt(node_state, params):
    """
    d/dt [R_S, R_I, R_R]

    Maturation: only the last juvenile sub-stage _C.J_stages[-1] drains into R_S,
    at the stage rate k*m (same mean throughput as the single-stage model).
    Juveniles carry no fleas, so only adults R_S are infected.
    """
    flea_bite_transmission_rate = params['flea_bite_transmission_rate']
    rat_recovery_rate           = params['rat_recovery_rate']
    rat_death_rate              = params['rat_death_rate']
    rat_natural_death_rate      = params['rat_natural_death_rate']
    rat_maturation_rate         = params['rat_maturation_rate']
    rat_waning_immunity_rate    = params['rat_waning_immunity_rate']
    infection_rate     = (flea_bite_transmission_rate * node_state[_C.HIS]
                          / max(node_state[_C.RS], EMPTY_CLASS_GUARD))
    force_of_infection = infection_rate * node_state[_C.RS]
    stage_rate = _C.N_JUVENILE_STAGES * rat_maturation_rate

    drat_dt = np.array([
        -force_of_infection
        - rat_natural_death_rate * node_state[_C.RS]
        + stage_rate             * node_state[_C.J_stages[-1]]
        + rat_waning_immunity_rate * node_state[_C.RR],

        +force_of_infection
        - (rat_recovery_rate + rat_death_rate + rat_natural_death_rate) * node_state[_C.RI],

        +rat_recovery_rate * node_state[_C.RI]
        - (rat_natural_death_rate + rat_waning_immunity_rate) * node_state[_C.RR],
    ])

    return drat_dt


def djuv_chain_dt(node_state, params, birth_flux):
    """
    d/dt [_C.J_stages[0] .. _C.J_stages[k-1]]  — Erlang-k maturation chain

    Birth enters stage 0 only.  Each stage drains to the next at rate k*m.
    The last stage drains into R_S (accounted for in drat_dt).
    Juveniles carry no fleas, so are never infected.
    """
    k          = _C.N_JUVENILE_STAGES
    stage_rate = k * params['rat_maturation_rate']
    d_nat      = params['rat_natural_death_rate']
    derivs     = np.empty(k)
    for i, j_idx in enumerate(_C.J_stages):
        J_i    = node_state[j_idx]
        inflow = birth_flux if i == 0 else stage_rate * node_state[_C.J_stages[i - 1]]
        derivs[i] = inflow - (stage_rate + d_nat) * J_i
    return derivs


def dH_S_dt(node_state, params, attach_flux_s, attach_flux_e, attach_flux_i,
            rho_eff_s, exit_rate_s):
    """
    d/dt [H_SS, H_ES, H_IS]  — hosted flea totals on susceptible rats

    Maturing juveniles join R_S flea-free, so maturation adds no fleas.
    Waning brings recovered rats' fleas with them; attachment scales with R_S.
    """
    flea_attachment_rate            = params['flea_attachment_rate']
    infectious_flea_attachment_rate = params['infectious_flea_attachment_rate']
    flea_progression_rate           = params['flea_progression_rate']
    infectious_flea_death_rate      = params['infectious_flea_death_rate']
    rat_waning_immunity_rate        = params['rat_waning_immunity_rate']
    susceptible_rats                = node_state[_C.RS]
    return np.array([
        -(rho_eff_s + exit_rate_s) * node_state[_C.HSS]
        + rat_waning_immunity_rate * node_state[_C.HSR]
        + flea_attachment_rate * attach_flux_s * susceptible_rats,

        -(rho_eff_s + flea_progression_rate + exit_rate_s) * node_state[_C.HES]
        + rat_waning_immunity_rate * node_state[_C.HER]
        + flea_attachment_rate * attach_flux_e * susceptible_rats,

        -(rho_eff_s + infectious_flea_death_rate + exit_rate_s) * node_state[_C.HIS]
        + flea_progression_rate * node_state[_C.HES]
        + rat_waning_immunity_rate * node_state[_C.HIR]
        + infectious_flea_attachment_rate * attach_flux_i * susceptible_rats,
    ])


def dH_I_dt(node_state, params, attach_flux_s, attach_flux_e, attach_flux_i,
            infection_rate, rho_eff_i, exit_rate_i):
    """
    d/dt [H_SI, H_EI, H_II]  — hosted flea totals on infected rats

    Infection moves S rats' fleas at the rats' per-capita rate infection_rate.
    """
    flea_attachment_rate            = params['flea_attachment_rate']
    infectious_flea_attachment_rate = params['infectious_flea_attachment_rate']
    flea_exposure_rate              = params['flea_exposure_rate']
    flea_progression_rate           = params['flea_progression_rate']
    infectious_flea_death_rate      = params['infectious_flea_death_rate']
    infected_rats                   = node_state[_C.RI]
    return np.array([
        -(rho_eff_i + flea_exposure_rate + exit_rate_i) * node_state[_C.HSI]
        + infection_rate * node_state[_C.HSS]
        + flea_attachment_rate * attach_flux_s * infected_rats,

        -(rho_eff_i + flea_progression_rate + exit_rate_i) * node_state[_C.HEI]
        + flea_exposure_rate * node_state[_C.HSI]
        + infection_rate * node_state[_C.HES]
        + flea_attachment_rate * attach_flux_e * infected_rats,

        -(rho_eff_i + infectious_flea_death_rate + exit_rate_i) * node_state[_C.HII]
        + flea_progression_rate * node_state[_C.HEI]
        + infection_rate * node_state[_C.HIS]
        + infectious_flea_attachment_rate * attach_flux_i * infected_rats,
    ])


def dH_R_dt(node_state, params, attach_flux_s, attach_flux_e, attach_flux_i,
            rho_eff_r, exit_rate_r):
    """d/dt [H_SR, H_ER, H_IR]  — hosted flea totals on recovered rats"""
    flea_attachment_rate            = params['flea_attachment_rate']
    infectious_flea_attachment_rate = params['infectious_flea_attachment_rate']
    flea_progression_rate           = params['flea_progression_rate']
    infectious_flea_death_rate      = params['infectious_flea_death_rate']
    rat_recovery_rate               = params['rat_recovery_rate']
    recovered_rats                  = node_state[_C.RR]
    return np.array([
        -(rho_eff_r + exit_rate_r) * node_state[_C.HSR]
        + rat_recovery_rate * node_state[_C.HSI]
        + flea_attachment_rate * attach_flux_s * recovered_rats,

        -(rho_eff_r + flea_progression_rate + exit_rate_r) * node_state[_C.HER]
        + rat_recovery_rate * node_state[_C.HEI]
        + flea_attachment_rate * attach_flux_e * recovered_rats,

        -(rho_eff_r + infectious_flea_death_rate + exit_rate_r) * node_state[_C.HIR]
        + flea_progression_rate * node_state[_C.HER]
        + rat_recovery_rate * node_state[_C.HII]
        + infectious_flea_attachment_rate * attach_flux_i * recovered_rats,
    ])


def dfree_flea_dt(node_state, params, accessible_rats_n):
    """
    d/dt [F_S, F_E, F_I]  — free flea absolute counts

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

    total_detach_s = node_state[_C.HSS] + node_state[_C.HSI] + node_state[_C.HSR]
    total_detach_e = node_state[_C.HES] + node_state[_C.HEI] + node_state[_C.HER]
    total_detach_i = node_state[_C.HIS] + node_state[_C.HII] + node_state[_C.HIR]

    natural_release_s = rat_natural_death_rate * total_detach_s
    natural_release_e = rat_natural_death_rate * total_detach_e
    natural_release_i = rat_natural_death_rate * total_detach_i

    larval_emergence = (_C.N_LARVAL_STAGES * larval_maturation_rate) * node_state[_C.L_stages[-1]]

    return np.array([
        flea_detachment_rate * total_detach_s
        + rat_death_rate * node_state[_C.HSI]
        + natural_release_s
        + larval_emergence
        - (attach_rate_eff + free_flea_death_rate) * node_state[_C.FS],

        flea_detachment_rate * total_detach_e
        + rat_death_rate * node_state[_C.HEI]
        + natural_release_e
        - (flea_progression_rate + attach_rate_eff + free_flea_death_rate) * node_state[_C.FE],

        flea_detachment_rate * total_detach_i
        + rat_death_rate * node_state[_C.HII]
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

    beta = params['flea_bite_transmission_rate']

    # ── Per-rat flea burden h = H / R, derived from class totals ──────────────
    # Each burden divides by its own class only, so the guard just avoids 0/0.
    susceptible_rats_guarded = max(node_state[_C.RS], EMPTY_CLASS_GUARD)
    infected_rats_guarded    = max(node_state[_C.RI], EMPTY_CLASS_GUARD)
    recovered_rats_guarded   = max(node_state[_C.RR], EMPTY_CLASS_GUARD)

    # ── Per-capita class exit rates shared by rats and their fleas ───────────
    infection_rate = beta * node_state[_C.HIS] / susceptible_rats_guarded
    exit_rate_s    = infection_rate + rat_natural_death_rate_eff
    exit_rate_i    = params['rat_recovery_rate'] + params['rat_death_rate'] + rat_natural_death_rate_eff
    exit_rate_r    = params['rat_waning_immunity_rate'] + rat_natural_death_rate_eff

    # ── Effective detachment rates ────────────────────────────────────────────
    ir        = params['flea_immune_response_rate']
    rho_eff_s = params['flea_detachment_rate'] + ir * (
        node_state[_C.HSS] + node_state[_C.HES] + node_state[_C.HIS]) / susceptible_rats_guarded
    rho_eff_i = params['flea_detachment_rate'] + ir * (
        node_state[_C.HSI] + node_state[_C.HEI] + node_state[_C.HII]) / infected_rats_guarded
    rho_eff_r = params['flea_detachment_rate'] + ir * (
        node_state[_C.HSR] + node_state[_C.HER] + node_state[_C.HIR]) / recovered_rats_guarded

    # ── Hosted-flea total and larval capacity (for larval chain) ──────────────
    hosted_total = sum(node_state[_C.HSS : _C.HIR + 1])
    larval_capacity = params['fleas_per_rat'] * max(living_rats, near_zero)  # C_f^n = c * R_L

    node_deriv = np.empty(_C.N_COMPS)
    node_deriv[_C.RS  : _C.RR  + 1] = drat_dt(node_state, eff_params)
    node_deriv[_C.HSS : _C.HIS + 1] = dH_S_dt(node_state, eff_params,
                                          attach_flux_s, attach_flux_e, attach_flux_i,
                                          rho_eff_s, exit_rate_s)
    node_deriv[_C.HSI : _C.HII + 1] = dH_I_dt(node_state, eff_params,
                                          attach_flux_s, attach_flux_e, attach_flux_i,
                                          infection_rate, rho_eff_i, exit_rate_i)
    node_deriv[_C.HSR : _C.HIR + 1] = dH_R_dt(node_state, eff_params,
                                          attach_flux_s, attach_flux_e, attach_flux_i,
                                          rho_eff_r, exit_rate_r)
    node_deriv[_C.FS  : _C.FI  + 1] = dfree_flea_dt(node_state, eff_params, accessible_rats_n)
    node_deriv[_C.J_stages]       = djuv_chain_dt(node_state, eff_params, birth_flux)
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
