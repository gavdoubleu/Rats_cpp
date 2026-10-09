"""Run the real plague_rats_cpp binary on a single isolated node and return time series.

Builds a one-node graph HDF5, writes the initial state and a config YAML into a work
directory, runs build/plague_rats_cpp and reads back every compartment.
"""
import os
import re
import subprocess
import tempfile

import h5py
import numpy as np
import yaml

CPP_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
BINARY = os.path.join(CPP_ROOT, "build", "plague_rats_cpp")


def read_erlang_stage_counts():
    """Read N_JUV and N_LARV from compartments.h so the layout matches the binary."""
    with open(os.path.join(CPP_ROOT, "include", "plague_rats", "compartments.h")) as header_file:
        header_text = header_file.read()
    return tuple(int(re.search(rf"constexpr\s+int\s+{name}\s*=\s*(\d+)", header_text).group(1))
                 for name in ("N_JUV", "N_LARV"))


N_JUV, N_LARV = read_erlang_stage_counts()
names = ["RS", "RI", "RR", "HSS", "HES", "HIS", "HSI", "HEI", "HII", "HSR", "HER", "HIR",
         "FS", "FE", "FI"] + [f"J{i}" for i in range(N_JUV)] + [f"L{i}" for i in range(N_LARV)]
ix = {name: i for i, name in enumerate(names)}

# Seasonality off, so a single node shows the bare dynamics.
NO_SEASONS = {f"{rate}_seasonality_amplitude": 0.0 for rate in (
    "rat_birth", "rat_natural_death", "flea_birth", "free_flea_death",
    "larval_death", "larval_competition", "infectious_flea_death")}

# Round-down rule as in configs/medieval_run/run.yaml.
MEDIEVAL_ROUND_DOWN = [
    {"name": "RS", "cascades_to": ["HSS", "HES", "HIS"]},
    {"name": "RI", "cascades_to": ["HSI", "HEI", "HII"]},
    {"name": "RR", "cascades_to": ["HSR", "HER", "HIR"]},
    "FS", "FE", "FI",
    "J",
]


def write_single_node_graph(path):
    with h5py.File(path, "w") as graph_file:
        graph_file.create_group("metadata").attrs.create("n_nodes", 1, dtype="int32")
        graph_file.create_dataset("graph/csr_row_ptr", data=np.array([0, 0], dtype="int32"))
        graph_file.create_dataset("graph/csr_col_idx", data=np.zeros(0, dtype="int32"))
        graph_file.create_dataset("graph/edge_weights", data=np.zeros(0, dtype="float32"))


def run(initial_state, t_end, ode_params=None, round_down=True, threshold=0.5,
        dt=0.2, integrator="euler", snapshot_days=0.2):
    """Return (times, states[n_snapshots, N_COMPS]) for one node."""
    with tempfile.TemporaryDirectory() as work_dir:
        graph_path = os.path.join(work_dir, "graph.h5")
        state_path = os.path.join(work_dir, "initial_state.h5")
        write_single_node_graph(graph_path)
        with h5py.File(state_path, "w") as state_file:
            state_file.create_dataset("initial_state",
                                      data=np.asarray(initial_state, dtype="float32").reshape(1, -1))
        config = {
            "input": {"graph_h5": graph_path, "initial_state_h5": state_path},
            "simulation": {"dt": dt, "t_end": float(t_end), "integrator": integrator},
            "output": {"directory": work_dir + "/", "output_file": "run.bin",
                       "snapshot_interval_days": snapshot_days, "flush_interval_days": 50.0,
                       "compartments": names},
            "ode_params": {**NO_SEASONS, **(ode_params or {})},
        }
        if round_down:
            config["round_down_compartments"] = MEDIEVAL_ROUND_DOWN
            config["rounding_down_threshold"] = threshold
        config_path = os.path.join(work_dir, "run.yaml")
        with open(config_path, "w") as config_file:
            yaml.safe_dump(config, config_file)
        subprocess.run([BINARY, config_path], cwd=CPP_ROOT, check=True,
                       stdout=subprocess.DEVNULL)
        with open(os.path.join(work_dir, "run.bin.meta.yaml")) as meta_file:
            meta = yaml.safe_load(meta_file)
        states = np.fromfile(os.path.join(work_dir, "run.bin"), dtype=np.float32)
        states = states.reshape(meta["n_snapshots"], meta["n_nodes"], len(meta["compartments"]))[:, 0, :]
    times = np.arange(len(states)) * snapshot_days
    return times, states


def disease_free_state(ode_params=None, settle_days=3000):
    """Settle 25 rats (4 fleas per adult) to the disease-free state, transmission off."""
    state = np.zeros(len(names))
    state[ix["RS"]] = 22.0
    state[ix["J0"]:ix["J0"] + N_JUV] = 3.0 / N_JUV
    state[ix["HSS"]] = 4.0 * state[ix["RS"]]
    state[ix["L0"]:ix["L0"] + N_LARV] = 10.0 / N_LARV
    _, states = run(state, settle_days, {**(ode_params or {}),
                                         "flea_bite_transmission_rate": 0.0,
                                         "flea_exposure_rate": 0.0},
                    round_down=False, snapshot_days=settle_days / 10)
    return states[-1].astype(float)


def seeded(state, infected_rats, infectious_fleas=None):
    """Move `infected_rats` from RS to RI, carrying their share of each hosted S-rat flea total.

    If `infectious_fleas` is given, the infected rats instead carry only that many fleas, all in HII.
    """
    state = state.copy()
    moved_fraction = infected_rats / state[ix["RS"]]
    for flea in "SEI":
        moved_fleas = moved_fraction * state[ix[f"H{flea}S"]]
        state[ix[f"H{flea}S"]] -= moved_fleas
        state[ix[f"H{flea}I"]] += moved_fleas
    if infectious_fleas is not None:
        for flea in "SEI":
            state[ix[f"H{flea}I"]] = 0.0
        state[ix["HII"]] = infectious_fleas
    state[ix["RS"]] -= infected_rats
    state[ix["RI"]] += infected_rats
    return state
