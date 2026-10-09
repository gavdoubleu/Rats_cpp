"""
Round-down extinction rule, based on the C++ Stepper::apply_round_down
(cpp/src/stepper.cpp, cpp/include/plague_rats/round_down_config.h).

After each full time step, a listed compartment is zeroed when its value is
below the threshold AND has decreased since the previous step. Erlang chains
(J, L) are judged and zeroed as a whole by their total. When a rat class is
zeroed, its listed hosted flea totals are cascade-zeroed and released
unchanged to the matching free pool (H_{f|x} -> F_f).

Flea state totals (fleas_S, fleas_E, fleas_I) are judged and zeroed as a whole
regardless of location: fleas_f = F_f + H_{f|S} + H_{f|I} + H_{f|R}. A cascade
moves fleas within a flea state total, so it never changes that total.

Optional final stage, infection extinction: when a node's infection mass
(R_I + all exposed and infectious fleas, free and hosted) is below its own
threshold and has decreased, R_I is zeroed (its hosted susceptible fleas
cascade to F_S) and all exposed and infectious fleas are destroyed.

Optional numerical floor, applied last: every compartment with |x| below
numerical_floor_rate * dt is zeroed, whether or not it is decreasing.
Numerical hygiene, not biological extinction: removes vanishing residues
(e.g. ~1e-300 left after infection fade-out) and tiny negatives. Scaling by dt
makes the largest inflow it blocks from zero numerical_floor_rate per day,
independent of dt. A floored rat class cascades its hosted fleas to the free
pool, as round-down does.

Flea state totals, infection extinction and the numerical floor are
Python-only; the C++ stepper does not yet implement them.

Call src.compartments.setup() before building entries.
"""
import numpy as np
import src.compartments as compartments


def _single_compartment_indices():
    return {
        'R_S': compartments.RS, 'R_I': compartments.RI, 'R_R': compartments.RR,
        'H_SS': compartments.HSS, 'H_ES': compartments.HES, 'H_IS': compartments.HIS,
        'H_SI': compartments.HSI, 'H_EI': compartments.HEI, 'H_II': compartments.HII,
        'H_SR': compartments.HSR, 'H_ER': compartments.HER, 'H_IR': compartments.HIR,
        'F_S': compartments.FS, 'F_E': compartments.FE, 'F_I': compartments.FI,
    }


def _flea_state_total_indices():
    """Free + hosted indices for each flea state, keyed by round-down name."""
    return {
        'fleas_S': [compartments.FS, compartments.HSS, compartments.HSI, compartments.HSR],
        'fleas_E': [compartments.FE, compartments.HES, compartments.HEI, compartments.HER],
        'fleas_I': [compartments.FI, compartments.HIS, compartments.HII, compartments.HIR],
    }


def _compartment_indices(name):
    """Indices summed for the effective population of a round-down name."""
    if name == 'J':
        return list(compartments.J_stages)
    if name == 'L':
        return list(compartments.L_stages)
    flea_state_totals = _flea_state_total_indices()
    if name in flea_state_totals:
        return flea_state_totals[name]
    single = _single_compartment_indices()
    if name not in single:
        raise ValueError(f"Unknown round-down compartment '{name}'. "
                         f"Valid keys: {sorted(single) + sorted(flea_state_totals) + ['J', 'L']} "
                         f"(per-stage J/L names are not allowed)")
    return [single[name]]


def _cascade_target(hosted_name):
    """(hosted index, free index) for a hosted flea key H_{f}{x} -> F_{f}."""
    if not (hosted_name.startswith('H_') and len(hosted_name) == 4):
        raise ValueError(f"Not a hosted flea compartment: '{hosted_name}'")
    single = _single_compartment_indices()
    return single[hosted_name], single['F_' + hosted_name[2]]


def build_round_down_entries(round_down_compartments):
    """
    Resolve a config list of round-down names or dicts {name, cascades_to}
    into entries {name, indices, cascades: [(hosted_idx, free_idx), ...]}.
    """
    entries = []
    for item in round_down_compartments:
        if isinstance(item, str):
            item = dict(name=item)
        entries.append(dict(
            name=item['name'],
            indices=_compartment_indices(item['name']),
            cascades=[_cascade_target(h) for h in item.get('cascades_to', [])],
        ))
    return entries


def _flea_indices():
    """All flea compartments: hosted, free and larval."""
    return (list(range(compartments.HSS, compartments.HIR + 1))
            + [compartments.FS, compartments.FE, compartments.FI]
            + list(compartments.L_stages))


def _infection_indices():
    """R_I plus every exposed and infectious flea compartment."""
    flea_state_totals = _flea_state_total_indices()
    return [compartments.RI] + flea_state_totals['fleas_E'] + flea_state_totals['fleas_I']


def _apply_infection_extinction(state, state_before, threshold, zeroed_mask):
    """
    In place: clear infection in nodes whose infection mass is below threshold
    and decreased. Returns fleas destroyed per node.
    """
    infection_idx = _infection_indices()
    mass_after  = state[:, infection_idx].sum(axis=1)
    mass_before = state_before[:, infection_idx].sum(axis=1)
    flag = (mass_after > 0.0) & (mass_after < threshold) & (mass_after < mass_before)

    # Susceptible fleas on the zeroed R_I class cascade to the free pool.
    state[:, compartments.FS] += np.where(flag, state[:, compartments.HSI], 0.0)
    state[:, compartments.HSI] = np.where(flag, 0.0, state[:, compartments.HSI])
    zeroed_mask[:, compartments.HSI] |= flag

    infected_flea_idx = infection_idx[1:]
    destroyed_fleas = np.where(flag[:, None], state[:, infected_flea_idx], 0.0).sum(axis=1)
    state[np.ix_(flag, infection_idx)] = 0.0
    zeroed_mask[np.ix_(flag, infection_idx)] = True
    return destroyed_fleas


def _rat_class_cascades():
    """(rat index, [(hosted index, free index), ...]) for each flea host rat class."""
    single = _single_compartment_indices()
    return [(single['R_' + rat], [_cascade_target(f'H_{flea}{rat}') for flea in 'SEI'])
            for rat in 'SIR']


def _apply_numerical_floor(state, floor, zeroed_mask):
    """
    In place: zero every compartment with 0 < |x| < floor, unconditionally.
    A floored rat class first cascades its hosted fleas to the free pool; the
    free pool is then judged on its post-cascade value. Returns fleas
    destroyed per node.
    """
    for rat_idx, cascades in _rat_class_cascades():
        flag = (state[:, rat_idx] != 0.0) & (np.abs(state[:, rat_idx]) < floor)
        for hosted_idx, free_idx in cascades:
            state[:, free_idx] += np.where(flag, state[:, hosted_idx], 0.0)
            state[:, hosted_idx] = np.where(flag, 0.0, state[:, hosted_idx])
            zeroed_mask[:, hosted_idx] |= flag

    floor_mask = (state != 0.0) & (np.abs(state) < floor)
    flea_idx = _flea_indices()
    destroyed_fleas = np.where(floor_mask[:, flea_idx], state[:, flea_idx], 0.0).sum(axis=1)
    state[floor_mask] = 0.0
    zeroed_mask |= floor_mask
    return destroyed_fleas


def apply_round_down(state, state_before, entries, threshold,
                     infection_extinction_threshold=None,
                     numerical_floor_rate=None, dt=None):
    """
    Apply round-down in place to state[N_NODES, N_COMPS], then infection
    extinction if infection_extinction_threshold is not None, then the
    numerical floor (|x| < numerical_floor_rate * dt) if numerical_floor_rate
    is not None; dt is then required.

    Returns (zeroed_mask, destroyed_fleas):
      zeroed_mask     bool[N_NODES, N_COMPS], compartments zeroed this step
      destroyed_fleas float[N_NODES], fleas removed by zeroing (cascaded
                      hosted fleas are moved, not destroyed, unless their
                      receiving free pool is also zeroed)
    """
    n_nodes, n_comps = state.shape
    zeroed_mask = np.zeros((n_nodes, n_comps), dtype=bool)

    # Phase 1: flags, decided on the pre-cascade state only.
    entry_flags = []
    for entry in entries:
        effective_after  = state[:, entry['indices']].sum(axis=1)
        effective_before = state_before[:, entry['indices']].sum(axis=1)
        flag = (effective_after < threshold) & (effective_after < effective_before)
        zeroed_mask[:, entry['indices']] |= flag[:, None]
        entry_flags.append(flag)

    # Phase 2: cascade hosted flea totals of zeroed hosts to the free pool.
    for entry, flag in zip(entries, entry_flags):
        for hosted_idx, free_idx in entry['cascades']:
            state[:, free_idx] += np.where(flag, state[:, hosted_idx], 0.0)
            state[:, hosted_idx] = np.where(flag, 0.0, state[:, hosted_idx])
            zeroed_mask[:, hosted_idx] |= flag

    # Phase 3: zero flagged compartments. Cascaded hosted fleas are already
    # zero here, so only fleas actually removed are counted.
    flea_idx = _flea_indices()
    destroyed_fleas = np.where(zeroed_mask[:, flea_idx], state[:, flea_idx], 0.0).sum(axis=1)
    state[zeroed_mask] = 0.0

    # Phase 4: infection extinction, judged on the post-round-down state.
    if infection_extinction_threshold is not None:
        destroyed_fleas += _apply_infection_extinction(
            state, state_before, infection_extinction_threshold, zeroed_mask)

    # Phase 5: numerical floor, last of all.
    if numerical_floor_rate is not None:
        if dt is None:
            raise ValueError("numerical_floor_rate requires dt")
        destroyed_fleas += _apply_numerical_floor(state, numerical_floor_rate * dt, zeroed_mask)
    return zeroed_mask, destroyed_fleas
