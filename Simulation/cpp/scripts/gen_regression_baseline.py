#!/usr/bin/env python3
"""
Generate tests/regression_baseline.h with expected ODE RHS values.

CMake invokes this whenever compartments.h changes:
    python3 gen_regression_baseline.py <compartments.h> <output_header>

The script reads N_JUV and N_LARV from compartments.h, runs the Python ODE
reference implementation, and writes a C++ header containing:
  - REGRESSION_NODE_RHS[N_COMPS]     — single isolated-node baseline (Slices 1.6, 1.7)
  - REGRESSION_NODE_RHS_LOW_OCCUPANCY — same node with RS=0, RI=0.4, RR=0.5
  - REGRESSION_RING3_RHS_{0,1,2}[]  — 3-node ring baseline (Slice 2.3)
"""
import sys
import re
import pathlib
import numpy as np

# ── Locate the Simulation Python source ──────────────────────────────────────
# Script lives at  <repo>/cpp/scripts/gen_regression_baseline.py
# Python src lives at <repo>/src/
script_dir     = pathlib.Path(__file__).resolve().parent
simulation_dir = script_dir.parent.parent  # .../Simulation/
sys.path.insert(0, str(simulation_dir))

from src import compartments as C
from src import ode

# ── Parse N_JUV and N_LARV from compartments.h ───────────────────────────────
compartments_h_path = pathlib.Path(sys.argv[1])
source_text = compartments_h_path.read_text()

def extract_constexpr_int(name, text):
    match = re.search(rf'constexpr\s+int\s+{name}\s*=\s*(\d+)', text)
    if not match:
        raise ValueError(f"Could not find 'constexpr int {name}' in {compartments_h_path}")
    return int(match.group(1))

n_juv  = extract_constexpr_int('N_JUV',  source_text)
n_larv = extract_constexpr_int('N_LARV', source_text)
C.setup(n_juv, n_larv)

# ── ODE params: match defaults in ode_params.h; all seasonality amplitudes = 0 ─
params = {
    'flea_bite_transmission_rate':              0.70,
    'flea_exposure_rate':                       0.30,
    'rat_recovery_rate':                        0.015,
    'rat_waning_immunity_rate':                 0.00737,
    'rat_death_rate':                           0.15,
    'rat_birth_rate':                           0.088,
    'rat_natural_death_rate':                   0.007,
    'rat_carrying_capacity':                    35.0,
    'rat_maturation_rate':                      0.05,
    'flea_detachment_rate':                     2.00,
    'flea_attachment_rate':                     0.50,
    'infectious_flea_attachment_rate':          1.875,
    'flea_attachment_half_saturation':          8.75,
    'flea_progression_rate':                    0.25,
    'infectious_flea_death_rate':               0.10,
    'flea_immune_response_rate':                0.02,
    'flea_birth_rate':                          0.50,
    'larval_maturation_rate':                   0.07,
    'larval_death_rate':                        0.10,
    'larval_competition_rate':                  0.50,
    'fleas_per_rat':                            10.0,
    'free_flea_death_rate':                     0.014,
    'modifier_cross_node':                      0.02,
    # Seasonality amplitudes all zero (matches no_seasonality_params() in test_helpers.h)
    'rat_birth_seasonality_amplitude':              0.0,
    'rat_birth_seasonality_phase':                  0.0,
    'flea_birth_seasonality_amplitude':             0.0,
    'flea_birth_seasonality_phase':                 36.5,
    'larval_competition_seasonality_amplitude':     0.0,
    'larval_competition_seasonality_phase':         219.0,
    'rat_natural_death_seasonality_amplitude':      0.0,
    'rat_natural_death_seasonality_phase':          182.5,
    'free_flea_death_seasonality_amplitude':        0.0,
    'free_flea_death_seasonality_phase':            219.0,
    'infectious_flea_death_seasonality_amplitude':  0.0,
    'infectious_flea_death_seasonality_phase':      0.0,
    'larval_death_seasonality_amplitude':           0.0,
    'larval_death_seasonality_phase':               0.0,
}

# ── State builders (mirror fill_regression_state / fill_ring3_state in tests) ─
# Hosted flea compartments hold class totals: per-rat burden × class size.
PER_RAT_BURDENS = {
    'HSS': 3.0, 'HES': 0.5, 'HIS': 0.2,
    'HSI': 3.0, 'HEI': 0.5, 'HII': 0.1,
    'HSR': 2.5, 'HER': 0.3, 'HIR': 0.1,
}
HOST_CLASS_OF = {'S': 'RS', 'I': 'RI', 'R': 'RR'}

def set_hosted_totals(node_state):
    for name, burden in PER_RAT_BURDENS.items():
        host_idx = getattr(C, HOST_CLASS_OF[name[2]])
        node_state[getattr(C, name)] = burden * node_state[host_idx]

def make_single_node_state():
    state = np.zeros((1, C.N_COMPS))
    state[0, C.RS]  = 20.0;  state[0, C.RI]  = 2.0;   state[0, C.RR]  = 1.0
    set_hosted_totals(state[0])
    state[0, C.FS]  = 10.0;  state[0, C.FE]  = 2.0;   state[0, C.FI]  = 1.0
    for j_idx in C.J_stages: state[0, j_idx] = 1.5
    for l_idx in C.L_stages: state[0, l_idx] = 5.0
    return state

def make_low_occupancy_state():
    """Post-outbreak tail: no S adults, under one I and R rat, juveniles maturing."""
    state = make_single_node_state()
    state[0, C.RS] = 0.0;  state[0, C.RI] = 0.4;  state[0, C.RR] = 0.5
    set_hosted_totals(state[0])
    return state

def make_ring3_state():
    state = np.zeros((3, C.N_COMPS))
    for node_idx in range(3):
        state[node_idx, C.RS]  = 20.0 + node_idx * 2.0
        state[node_idx, C.RI]  = 2.0;   state[node_idx, C.RR]  = 1.0
        for j_idx in C.J_stages: state[node_idx, j_idx] = 1.5
        set_hosted_totals(state[node_idx])
        state[node_idx, C.FS]  = 10.0 + node_idx
        state[node_idx, C.FE]  = 2.0;   state[node_idx, C.FI]  = 1.0
        for l_idx in C.L_stages: state[node_idx, l_idx] = 5.0 + node_idx
    return state

# ── Compute RHS ───────────────────────────────────────────────────────────────
adj_ring3 = [[1, 2], [0, 2], [0, 1]]
node_rhs  = ode.dydt(make_single_node_state(), params, adj=[[]], t=0.0)[0]
low_occupancy_rhs = ode.dydt(make_low_occupancy_state(), params, adj=[[]], t=0.0)[0]
ring3_state = make_ring3_state()
ring3_rhs   = ode.dydt(ring3_state, params, adj=adj_ring3, t=0.0)

# Euler step: state_after = state + dt * rhs  (Slice 2.4 checks, dt=0.5)
EULER_DT = 0.5
ring3_after = ring3_state + EULER_DT * ring3_rhs

# ── Compartment labels for comments ──────────────────────────────────────────
def build_compartment_labels():
    labels = ['RS', 'RI', 'RR',
              'HSS', 'HES', 'HIS',
              'HSI', 'HEI', 'HII',
              'HSR', 'HER', 'HIR',
              'FS', 'FE', 'FI']
    labels += [f'J{i}' for i in range(n_juv)]
    labels += [f'L{i}' for i in range(n_larv)]
    return labels

def format_float_array(variable_name, values, labels):
    lines = [f'static constexpr float {variable_name}[] = {{']
    for value, label in zip(values, labels):
        lines.append(f'    {value:+.8f}f,  // {label}')
    lines.append('};')
    return '\n'.join(lines)

# ── Write header ──────────────────────────────────────────────────────────────
labels      = build_compartment_labels()
output_path = pathlib.Path(sys.argv[2])

euler_dt_str = f'{EULER_DT}f'
header_lines = [
    '// AUTO-GENERATED by scripts/gen_regression_baseline.py — do not edit manually.',
    '// Regenerated by CMake whenever compartments.h changes.',
    f'// Generated for: N_JUV={n_juv}, N_LARV={n_larv}',
    '#pragma once',
    '#include "plague_rats/compartments.h"',
    '',
    'namespace plague_rats {',
    '',
    f'static_assert(N_JUV  == {n_juv},',
    f'    "Regression baseline was generated for N_JUV={n_juv}; '
    f'rebuild to regenerate (CMake will do this automatically).");',
    f'static_assert(N_LARV == {n_larv},',
    f'    "Regression baseline was generated for N_LARV={n_larv}; '
    f'rebuild to regenerate (CMake will do this automatically).");',
    '',
    '// ── Single-node baseline (Slices 1.6 and 1.7) ───────────────────────────────',
    format_float_array('REGRESSION_NODE_RHS', node_rhs, labels),
    '',
    '// ── Single-node low-occupancy baseline: RS=0, RI=0.4, RR=0.5 ─────────────────',
    format_float_array('REGRESSION_NODE_RHS_LOW_OCCUPANCY', low_occupancy_rhs, labels),
    '',
    '// ── 3-node ring RHS baseline (Slice 2.3) ────────────────────────────────────',
    format_float_array('REGRESSION_RING3_RHS_0', ring3_rhs[0], labels),
    '',
    format_float_array('REGRESSION_RING3_RHS_1', ring3_rhs[1], labels),
    '',
    format_float_array('REGRESSION_RING3_RHS_2', ring3_rhs[2], labels),
    '',
    f'// ── 3-node ring Euler step (dt={EULER_DT}) spot checks (Slice 2.4) ─────────',
    f'static constexpr float EULER_DT = {euler_dt_str};',
    f'static constexpr float RING3_EULER_NODE0_RS = {ring3_after[0, C.RS]:+.8f}f;',
    f'static constexpr float RING3_EULER_NODE0_RI = {ring3_after[0, C.RI]:+.8f}f;',
    f'static constexpr float RING3_EULER_NODE1_RS = {ring3_after[1, C.RS]:+.8f}f;',
    '',
    '}  // namespace plague_rats',
]

output_path.write_text('\n'.join(header_lines) + '\n')
print(f"Wrote {output_path}  (N_JUV={n_juv}, N_LARV={n_larv}, N_COMPS={C.N_COMPS})")
