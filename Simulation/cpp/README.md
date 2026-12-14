# plague_rats_cpp

Spatial ODE simulator for bubonic plague dynamics in rat–flea populations on a geographic graph.
Each graph node represents a spatial location; the ODE system models SIR-class rat epidemics coupled
to an on-host/off-host flea lifecycle with seasonal forcing and cross-node flea dispersal.

---

## Model overview

### State variables (23 compartments per node, default)

| Block | Compartments | Description |
|-------|-------------|-------------|
| Rat SIR | `RS`, `RI`, `RR` | Susceptible, infected, recovered adult rats |
| Hosted fleas — on susceptible rats | `HSS`, `HES`, `HIS` | S/E/I fleas on susceptible rats |
| Hosted fleas — on infected rats | `HSI`, `HEI`, `HII` | S/E/I fleas on infected rats |
| Hosted fleas — on recovered rats | `HSR`, `HER`, `HIR` | S/E/I fleas on recovered rats |
| Free fleas | `FS`, `FE`, `FI` | S/E/I fleas off-host |
| Juvenile rats | `J[0..N_JUV-1]` | Erlang chain (default 4 stages); carry no fleas |
| Flea larvae | `L[0..N_LARV-1]` | Erlang chain (default 4 stages) |

**`N_JUV` and `N_LARV`** are compile-time constants in `include/plague_rats/compartments.h`.
Changing them and rebuilding changes the total compartment count.

### Dynamics

- **Rat SIR** — logistic birth into the juvenile chain; infected rats die at elevated rate `rat_death_rate`; recovered rats wane immunity at rate `rat_waning_immunity_rate`.
- **Flea SEI** — fleas attach/detach between free pool and hosts; exposed fleas progress to infectious at rate `flea_progression_rate`; infectious fleas transmit to susceptible rats at rate `flea_bite_transmission_rate`.
- **Erlang chains** — juvenile rats and flea larvae pass through linear chains of sub-stages (gamma-distributed sojourn times), preventing unrealistically fast maturation.
- **Seasonal forcing** — seven rates are modulated by `1 + A·sin(2π(t − φ)/365)`. Seasonal amplitudes and phases are configurable per-rate in the YAML.
- **Cross-node dispersal** — the accessible-rat count at each node is `R_local + modifier_cross_node · Σ R_neighbour`. Free fleas disperse proportionally. `modifier_cross_node` controls dispersal strength.

### Integration

| Method | Flag in YAML | Notes |
|--------|-------------|-------|
| Forward Euler | `integrator: euler` (default) | Fast; use small `dt` (≤ 0.5 day) |
| RK4 | `integrator: rk4` | ~4× the work per step; allows larger `dt` with better fidelity |

---

## Dependencies

| Library | Minimum version | Notes |
|---------|----------------|-------|
| C++17 compiler | GCC ≥ 9 / Clang ≥ 10 | |
| CMake | 3.16 | |
| HDF5 C++ | 1.10 | `libhdf5-dev` on Debian/Ubuntu |
| yaml-cpp | 0.6 | `libyaml-cpp-dev` |
| OpenMP | any | Usually bundled with compiler |

MPI is **not yet required** but the `Stepper` API is designed for it (see [MPI roadmap](#mpi-roadmap)).

---

## Build

```bash
git clone <repo>
cd cpp
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j$(nproc)
```

**Important:** when building `libplague_rats_june_plugin.so` for use as a JUNE2
`compartmental_model_sidecar` plugin, build it in the **same environment**
(same conda env / same HDF5 install) as `disease_sim`. JUNE2 `dlopen`s this
library into its own process; if the two are linked against different HDF5
C++ builds, the duplicate `DataSpace::ALL_` singleton corrupts HDF5's
internal state and aborts with `DataSpace::getConstant is being invoked on
an allocated ALL_`.

### Building the JUNE2 plugin on a different machine

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DJUNE2_INCLUDE_DIR=/path/to/june2/include
cmake --build build -j$(nproc) --target plague_rats_june_plugin
```

`JUNE2_INCLUDE_DIR` must point to `june2/include` on that machine. Configure
against the same HDF5 that machine's `disease_sim` links (see caveat above),
not just any HDF5 on the system.

### Running the JUNE2 plugin over several MPI ranks

Build with `-DPLAGUE_RATS_MPI=ON`, against the same MPI as `disease_sim`
(on NCC: system OpenMPI, so configure and build on a compute node; the login
node has no MPI):

```bash
cmake -B build-mpi -DCMAKE_BUILD_TYPE=Release -DPLAGUE_RATS_MPI=ON \
      -DJUNE2_INCLUDE_DIR=/path/to/june2/include
cmake --build build-mpi -j$(nproc) --target plague_rats_june_plugin test_plugin_mpi
```

Every rank then steps the **whole** rat network: before each `advance` the
ranks sum their owned human pressure into one full-length vector
(`MPI_Allreduce`, exact because each node has one owner), and all ranks use
the same RNG seed, so every copy stays bit-identical. A rank reads `FI` only for
the nodes it owns. The rat model costs the same on every rank as on one; only
the human side is split. The plugin throws (on every rank alike) when:

- a node is owned by no rank or by several. A plugin built **without** MPI must
  own every node, so one loaded under several ranks refuses to start instead
  of stepping a diverging copy;
- under several ranks, a graph node has more than one venue. JUNE2 couples a
  node only to the venues held by the rank that owns it, so venues on other
  ranks would silently drop out of the coupling;
- under several ranks, the state hashes differ at a simulated-day boundary.

Rat snapshots are written by rank 0 only.

### Rebuilding the initial state HDF5

```bash
./build/gen_initial_state <config.yaml> [--seed-node N] [--seed-frac F] \
                                         [--rats-per-node R] [--fleas-per-rat F]
```

Writes to the `input.initial_state_h5` path given in `<config.yaml>`.

Binaries land in `build/`:
- `plague_rats_cpp` — main simulation runner
- `gen_initial_state` — initial condition generator
- `burn_in` — Burn-in to the Seasonal disease-free state
- `benchmark` — throughput measurement
- `test_ode`, `test_network`, `test_io`, `test_integration`, `test_stepper`, `test_ic_generator`, `test_rat_seed`, `test_burn_in` — test suites
- `test_plugin` — plugin test suite, built only when `JUNE2_INCLUDE_DIR` is set

---

## Executables

### `plague_rats_cpp`

```
plague_rats_cpp <config.yaml>
```

Loads graph and initial state from the paths in the config, runs the ODE forward, and writes
snapshots to a flat binary file.

### `gen_initial_state`

```
gen_initial_state <config.yaml> [--seed-node N] [--seed-frac F]
                                [--rats-per-node R] [--fleas-per-rat F]
```

Generates a disease-free equilibrium (DFE) initial state and seeds infection at one node.
Writes the result to `input.initial_state_h5` from the config.

| Flag | Default | Description |
|------|---------|-------------|
| `--seed-node N` | 0 | Node index where plague is seeded |
| `--seed-frac F` | 0.01 | Fraction of adult rats infected at seed node |
| `--rats-per-node R` | 25.0 | Initial adult rat count per node |
| `--fleas-per-rat F` | 4.0 | Initial susceptible flea burden per rat |

### `burn_in`

```
burn_in <rats_config.yaml> --start <plague_free.h5> --out <seasonal.h5>
        [--min-years N] [--max-years N] [--tolerance X] [--floor X]
```

Runs a plague-free state forward whole seasonal years (365 days, the seasonality clock restarting
at 0 each year) and writes the **Seasonal disease-free state**: the state at t = 0 of a run, on its
yearly orbit. It reads the graph, `ode_params`, round-down and `dt` from the rats config, as the
JUNE2 plugin does, and steps the whole network with the plugin's Stepper (Euler, whatever
`integrator` says), no human pressure and no stochastic infection. The config's
`initial_state_h5`, output, `rat_seed` and stochastic settings are not used.

After each year it prints the year-on-year change, max over nodes and compartments of
|Δ| / max(|previous|, floor). It stops at the first year from `--min-years` on whose change is below
`--tolerance`, writes through the initial-state HDF5 writer, and prints the years run and the final
change. It fails, writing nothing, if `--max-years` pass first. It refuses a starting state with any
RI, RR or exposed or infectious flea (HES, HIS, HEI, HII, HER, HIR, FE, FI), and an `--out` that
already exists. `dt` must divide 365 days into whole steps.

| Flag | Default | Description |
|------|---------|-------------|
| `--start PATH` | required | Plague-free starting state (`/initial_state`) |
| `--out PATH` | required | Output state; must not exist |
| `--min-years N` | 3 | Run at least N years |
| `--max-years N` | 20 | Fail after N years without convergence |
| `--tolerance X` | 1e-4 | Year-on-year change to stop below |
| `--floor X` | 1.0 | Absolute floor (animals) under the relative change, so zeros and round-down give no infinities |

Pass the limits explicitly in any documented run, so the record does not depend on the defaults.

### `benchmark`

```
benchmark <config.yaml> [--steps N] [--warmup W]
```

Runs N timed Euler steps (default 10) after W warmup steps (default 2) and reports:
- ms per step
- M node-compartment updates per second
- Projected time for a 365-day run

---

## Config YAML reference

```yaml
model:
  n_juvenile_stages: 4       # must match compiled N_JUV
  n_larval_stages:   4       # must match compiled N_LARV

simulation:
  t_end:      365.0          # days
  dt:         0.5            # timestep (days); use ≤ 0.5 for Euler
  integrator: euler          # "euler" or "rk4"

input:
  graph_h5:          path/to/graph.h5
  initial_state_h5:  path/to/initial_state.h5

output:
  directory:              results/
  output_file:            state.bin
  snapshot_interval_days: 1.0
  flush_interval_days:    7.0
  compartments:           # which compartments to record (any subset)
    - RS
    - RI
    - RR
    - FS
    - FE
    - FI

ode_params:
  # Transmission
  flea_bite_transmission_rate:     0.70
  flea_exposure_rate:              0.30

  # Rat epidemic
  rat_recovery_rate:               0.015
  rat_waning_immunity_rate:        0.00737
  rat_death_rate:                  0.15
  rat_birth_rate:                  0.088
  rat_natural_death_rate:          0.007
  rat_carrying_capacity:           35.0
  rat_maturation_rate:             0.05

  # Flea on-host
  flea_detachment_rate:            2.00
  flea_attachment_rate:            0.50
  infectious_flea_attachment_rate: 1.875
  flea_attachment_half_saturation: 8.75
  flea_progression_rate:           0.25
  infectious_flea_death_rate:      0.10
  flea_immune_response_rate:       0.02

  # Free fleas and larvae
  flea_birth_rate:                 0.50
  larval_maturation_rate:          0.07
  larval_death_rate:               0.10
  larval_competition_rate:         0.50
  fleas_per_rat:                   10.0
  free_flea_death_rate:            0.014

  # Cross-node dispersal
  modifier_cross_node:             0.02

  # Seasonal forcing: rate(t) = base * (1 + A * sin(2π*(t - phase)/365))
  # phase is in days; A=0 disables seasonality for that rate
  rat_birth_seasonality_amplitude:              0.3
  rat_birth_seasonality_phase:                  0.0
  flea_birth_seasonality_amplitude:             0.3
  flea_birth_seasonality_phase:                 36.5
  larval_competition_seasonality_amplitude:     0.3
  larval_competition_seasonality_phase:         219.0
  rat_natural_death_seasonality_amplitude:      0.3
  rat_natural_death_seasonality_phase:          182.5
  free_flea_death_seasonality_amplitude:        0.3
  free_flea_death_seasonality_phase:            219.0
  infectious_flea_death_seasonality_amplitude:  0.0
  infectious_flea_death_seasonality_phase:      0.0
  larval_death_seasonality_amplitude:           0.0
  larval_death_seasonality_phase:               0.0
```

All `ode_params` keys are optional; omitted keys take the defaults shown above.

### `rat_seed:` (optional)

Adds plague to chosen nodes on a chosen day of the run. With no block, nothing is seeded and the run
is unchanged. If the block is present, every field is required and unknown fields are rejected when the config
loads.

```yaml
rat_seed:
  day: 0                         # days since the run start (the seasonality's clock, t = 0)
  nodes: [360638, 360658]        # node indices, each in [0, n_nodes)
  infected_rats: 10              # added to RI at each node
  hosted_infectious_fleas: 1     # added to HII at each node
  free_infectious_fleas: 10      # added to FI at each node
```

The seed only adds and takes nothing from other compartments. At each listed node, RI, HII and FI rise by the
amounts given. HSI rises by `infected_rats × HSS/RS` at that moment, which is the susceptible flea burden the new rats
carry (0 if RS = 0). Every other compartment and node is left exactly as it was. The seed is added once, before the
first step whose start time is ≥ `day`, so the snapshot at that time already includes it. A node outside the
network, a negative amount, or a `day` after `t_end` stops the run at start-up. `plague_rats_cpp` logs the seed at
start-up and again when it lands (`Rat seed landed at t=...`).

The JUNE2 plugin reads the same block from its `rats_plugin.yaml`, with the same semantics. JUNE2 calls `advance` once
per time slot, and the plugin sub-steps each slot at `simulation.dt`. The seed lands before the first **sub-step** whose
start time is ≥ `day`, which can fall inside a slot. The plugin checks the block in `initialise` on every rank, so a bad
seed stops all of them alike (`t_end` there is only an upper bound, since JUNE2 sets the real end, but the check still
applies). Under several MPI ranks every rank adds the seed at the same sub-step, so the copies stay bit-identical. Rank 0
logs `[plague_rats] rat seed: ...` at start-up (`none` without a block) and `[plague_rats] rat seed landed at t=...: ...`, each with day, nodes and amounts.

---

## Graph HDF5 format

The graph file must contain:

| Path | Type | Shape | Description |
|------|------|-------|-------------|
| `metadata` (group) | — | — | |
| `metadata/n_nodes` (attribute) | int32 | scalar | Number of nodes |
| `graph/csr_row_ptr` | int32 | `[n_nodes+1]` | CSR row pointer |
| `graph/csr_col_idx` | int32 | `[n_edges]` | CSR column indices |
| `graph/edge_weights` | float32 | `[n_edges]` | Edge weights (currently unused in ODE; reserved) |

Edge weights are loaded but not applied to the ODE — dispersal strength is controlled globally
by `modifier_cross_node`.

---

## Output format

Snapshots are written as a flat binary (`state.bin`) alongside a metadata YAML (`state.bin.meta.yaml`).

### Binary layout

```
[snapshot_0_node_0_comp_0, snapshot_0_node_0_comp_1, ...,
 snapshot_0_node_1_comp_0, ...,
 snapshot_1_node_0_comp_0, ...]
```

- Dtype: `float32`, little-endian
- Shape: `[n_snapshots, n_nodes, n_selected_compartments]`
- Compartment order matches the `output.compartments` list in the config

### Reading with NumPy

```python
import numpy as np, yaml

with open("results/state.bin.meta.yaml") as f:
    meta = yaml.safe_load(f)

snapshots = np.fromfile(
    "results/state.bin", dtype=np.float32
).reshape(meta["n_snapshots"], meta["n_nodes"], len(meta["compartments"]))

# e.g. time series of RI at node 42:
comp_names = meta["compartments"]
ri_idx = comp_names.index("RI")
ri_node42 = snapshots[:, 42, ri_idx]
```

---

## Running tests

```bash
cd build
./test_ode          # single-node ODE correctness (10 tests)
./test_network      # cross-node terms and attachment fluxes (6 tests)
./test_io           # YAML config and HDF5 I/O (requires graph HDF5 at compile-time path)
./test_integration  # end-to-end run + Python Euler regression (3 tests)
./test_stepper      # Stepper class: Euler/RK4, halo callback, scratch stability (6 tests)
./test_ic_generator # DFE initial condition generator (5 tests)
./test_rat_seed     # Rat seed: what it adds, what it rejects, when it lands
./test_burn_in      # Burn-in: convergence, failure at max years, refusing infection
```

With `-DPLAGUE_RATS_MPI=ON`, `test_plugin_mpi` checks the replicated network
over several ranks bit for bit against a one-rank reference, and the guards:

```bash
for n in 1 2 4; do mpiexec -n $n ./test_plugin_mpi; done
# Same comparison on a real graph, for PLAGUE_RATS_MPI_DAYS simulated days:
PLAGUE_RATS_MPI_CONFIG=rats_plugin.yaml PLAGUE_RATS_MPI_DAYS=2 mpiexec -n 4 ./test_plugin_mpi
```

To run all (excluding `test_io` which needs a data file):

```bash
for t in test_ode test_network test_integration test_stepper test_ic_generator; do
    echo "=== $t ==="; ./$t; done
```

---

## Benchmarking

Generate an initial state for a large graph, then run the benchmark:

```bash
./gen_initial_state my_config.yaml --seed-node 0 --seed-frac 0.01
./benchmark my_config.yaml --steps 20 --warmup 5
```

Expected throughput on a modern 8-core CPU with OpenMP:

| Node count | dt (days) | ~ms/step | ~M node-comps/s |
|-----------|-----------|----------|----------------|
| 10 000 | 0.5 | < 1 | > 200 |
| 100 000 | 0.5 | ~ 5 | ~ 500 |
| 1 000 000 | 0.5 | ~ 50 | ~ 500 |

---

## MPI roadmap

The JUNE2 plugin does not use this path: it replicates the whole network on
every rank instead (see "Running the JUNE2 plugin over several MPI ranks"),
since the rats are a small share of a coupled run's cost.

The `Stepper` class is designed to accept an MPI halo exchange without internal MPI calls:

```cpp
// Single-rank (default)
Stepper stepper(n_local_nodes);
stepper.step(state, row_ptr, col_idx, params, t, dt);

// Multi-rank: inject halo exchange between living_rats and accessible_rats
Stepper stepper(n_local_nodes, n_ghost_nodes);
stepper.step(state, row_ptr, col_idx, params, t, dt,
    [&](const float* local_living_rats, float* ghost_living_rats) {
        // MPI_Sendrecv or MPI_Alltoallv here
    });
```

Ghost node indices in `col_idx` must be in `[n_local, n_local + n_ghost)`.
The halo callback fires once per Euler step and four times per RK4 step (once per stage).
