"""
Burn-in to the seasonal disease-free state.

Integrates the disease-free system (with round-down) for a whole number of
years from a guessed state, so the returned state lies on the annual periodic
orbit at day-of-year 0. Seasonality is periodic, so there is no fixed-point
equilibrium; year N is compared with year N-1 to judge convergence.

Call src.compartments.setup() before use.
"""
import numpy as np
import src.compartments as compartments
from src.integrator import rk4_step
from src.round_down import apply_round_down

DAYS_PER_YEAR = 365.0


def _living_rats(state):
    """J + R_S + R_I + R_R per node."""
    return (state[:, [compartments.RS, compartments.RI, compartments.RR]].sum(axis=1)
            + state[:, compartments.J_stages].sum(axis=1))


def _total_fleas(state):
    """Hosted + free + larval fleas per node."""
    return (state[:, compartments.HSS:compartments.FI + 1].sum(axis=1)
            + state[:, compartments.L_stages].sum(axis=1))


def run_burn_in(state_guess, params, adj, dt, n_years, round_down_entries, threshold,
                infection_extinction_threshold=None, numerical_floor_rate=None):
    """
    Integrate from state_guess for n_years whole years (t = 0 to 365*n_years).

    Returns dict:
      state                 state at t = 365*n_years (day-of-year 0)
      state_previous_year   state at t = 365*(n_years-1)
      last_year_times       day-of-year for each step of the final year [steps+1]
      last_year_living_rats living rats per node over the final year [steps+1, nodes]
      last_year_total_fleas total fleas per node over the final year [steps+1, nodes]
      round_down_counts     round-down fires per node x compartment [nodes, comps]
    """
    if n_years < 1:
        raise ValueError(f"n_years must be >= 1, got {n_years}")
    steps_per_year = int(round(DAYS_PER_YEAR / dt))
    if abs(steps_per_year * dt - DAYS_PER_YEAR) > 1e-9:
        raise ValueError(f"dt = {dt} does not divide {DAYS_PER_YEAR} days; "
                         f"year boundaries would miss the seasonal phase")

    state = state_guess.copy()
    round_down_counts = np.zeros(state.shape, dtype=int)
    state_previous_year = state.copy()
    last_year_living_rats = np.zeros((steps_per_year + 1, state.shape[0]))
    last_year_total_fleas = np.zeros((steps_per_year + 1, state.shape[0]))

    for year_idx in range(n_years):
        is_last_year = year_idx == n_years - 1
        if is_last_year:
            state_previous_year = state.copy()
            last_year_living_rats[0] = _living_rats(state)
            last_year_total_fleas[0] = _total_fleas(state)
        for step_idx in range(steps_per_year):
            time = (year_idx * steps_per_year + step_idx) * dt
            new_state = rk4_step(state, params, adj, dt, time)
            zeroed_mask, _ = apply_round_down(new_state, state, round_down_entries, threshold,
                                              infection_extinction_threshold,
                                              numerical_floor_rate, dt)
            round_down_counts += zeroed_mask
            state = new_state
            if is_last_year:
                last_year_living_rats[step_idx + 1] = _living_rats(state)
                last_year_total_fleas[step_idx + 1] = _total_fleas(state)

    return dict(
        state=state,
        state_previous_year=state_previous_year,
        last_year_times=np.arange(steps_per_year + 1) * dt,
        last_year_living_rats=last_year_living_rats,
        last_year_total_fleas=last_year_total_fleas,
        round_down_counts=round_down_counts,
    )


def year_on_year_change(burn_in_result):
    """max |x_N - x_{N-1}| / max(x_N, 1) over all nodes and compartments."""
    state = burn_in_result['state']
    previous = burn_in_result['state_previous_year']
    return (np.abs(state - previous) / np.maximum(state, 1.0)).max()


def seed_infection(state, node_idx, infected_fraction):
    """
    In place: move infected_fraction of R_S at node_idx to R_I, carrying the
    same fraction of each hosted flea count H_{f|S} -> H_{f|I}. Conserves rats
    and fleas; per-rat burden is equal across the two classes.
    """
    moved_rats = infected_fraction * state[node_idx, compartments.RS]
    state[node_idx, compartments.RS] -= moved_rats
    state[node_idx, compartments.RI] += moved_rats
    for from_idx, to_idx in [(compartments.HSS, compartments.HSI),
                             (compartments.HES, compartments.HEI),
                             (compartments.HIS, compartments.HII)]:
        moved_fleas = infected_fraction * state[node_idx, from_idx]
        state[node_idx, from_idx] -= moved_fleas
        state[node_idx, to_idx] += moved_fleas
