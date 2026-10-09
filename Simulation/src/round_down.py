"""
Round-down extinction rule, mirroring the C++ Stepper::apply_round_down
(cpp/src/stepper.cpp, cpp/include/plague_rats/round_down_config.h).

After each full time step, a listed compartment is zeroed when its value is
below the threshold AND has decreased since the previous step. Erlang chains
(J, L) are judged and zeroed as a whole by their total. When a rat class is
zeroed, its listed hosted flea totals are cascade-zeroed and released
unchanged to the matching free pool (H_{f|x} -> F_f).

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


def _compartment_indices(name):
    """Indices summed for the effective population of a COMP key."""
    if name == 'J':
        return list(compartments.J_stages)
    if name == 'L':
        return list(compartments.L_stages)
    single = _single_compartment_indices()
    if name not in single:
        raise ValueError(f"Unknown round-down compartment '{name}'. "
                         f"Valid keys: {sorted(single) + ['J', 'L']} "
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
    Resolve a config list of COMP keys or dicts {name, cascades_to} into
    entries {name, indices, cascades: [(hosted_idx, free_idx), ...]}.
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
    return ([compartments.FS, compartments.FE, compartments.FI]
            + list(compartments.L_stages))


def apply_round_down(state, state_before, entries, threshold):
    """
    Apply round-down in place to state[N_NODES, N_COMPS].

    Returns (zeroed_mask, destroyed_fleas):
      zeroed_mask     bool[N_NODES, N_COMPS], compartments zeroed this step
      destroyed_fleas float[N_NODES], free/larval fleas removed by zeroing
                      (cascaded hosted fleas are moved, not destroyed, unless
                      their receiving free pool is also zeroed)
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
            zeroed_mask[:, hosted_idx] |= flag

    # Phase 3: zero flagged compartments.
    flea_idx = _flea_indices()
    destroyed_fleas = np.where(zeroed_mask[:, flea_idx], state[:, flea_idx], 0.0).sum(axis=1)
    state[zeroed_mask] = 0.0
    return zeroed_mask, destroyed_fleas
