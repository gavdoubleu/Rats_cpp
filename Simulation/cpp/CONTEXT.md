# Rat Epidemic Simulation Output

Vocabulary for how the C++ rat-plague ODE simulation represents and writes spatial state, consumed downstream by the Animations plotting code.

## Language

**Node**:
A single point in the raw simulation graph (loaded from HDF5), carrying its own compartment state (RS/RI/FS/FI) and lat/lon.
_Avoid_: Point, vertex (when referring to simulation state specifically).

**Output bin**:
A ~250m grid cell that one or more nodes are aggregated into at write-time (`buildGridBins`), when the writer is configured to spatially aggregate. Each output bin has a single summed compartment state and a `bin_centroid_lat`/`bin_centroid_lon`. When aggregation is on, `state.bin` rows are output bins, not nodes.
_Avoid_: Grid cell, bin (ambiguous — use "output bin" to disambiguate from render cell), grid.

**Render cell**:
A cell in the unrelated, downstream heatmap grid built by the Animations plotting code (`compute_grid_indices`, `grid_resolution`) purely for visual rasterisation. Has no relationship to output bins other than both eventually holding a value per geographic cell.
_Avoid_: Grid cell, bin, grid (ambiguous with output bin).

**Aggregated run**:
A simulation run whose `state.bin.meta.yaml` has `aggregated: true` — rows are output bins (count `n_rows`), coordinates come from `bin_centroid_lat`/`bin_centroid_lon` in the meta YAML, not from the HDF5 graph's node coordinates.

**Row**:
A generic term for one entry along `state.bin`'s second axis — a **Node** in a non-aggregated run, an **Output bin** in an **Aggregated run**. Used in code/logs that operate the same way regardless of which one it is (e.g. coordinate lookup, bounding-box filtering).

**Region query**:
Filtering **Output bins** to those within a radius (km, haversine great-circle) of a supplied lat/lon, then summing compartments across the surviving bins per snapshot — used by `plot_snapshot.py`'s `--lat/--lon/--radius-km` mode. Only valid for an **Aggregated run** (needs `bin_centroid_lat`/`bin_centroid_lon`); errors on a non-aggregated run or a radius matching zero bins, rather than silently plotting zeros. If `--radius-km` is omitted, falls back to the single nearest **Output bin** to the supplied lat/lon (no summing).
_Avoid_: "filter", "catchment" (use "region query" so it's greppable alongside the other terms here).

**Flea host rats**:
The adult rats at a **Node** (R_S + R_I + R_R) — the only rats that carry fleas or catch plague. Sets the accessible-rat pool R_A for flea attachment and the initial hosted-flea load.
_Avoid_: "rats", "living rats" when only hosts are meant.

**Living rats**:
All rats at a **Node** including juveniles (J + R_S + R_I + R_R). Drives logistic rat births and larval carrying capacity. Juveniles are living rats but never **Flea host rats**.
_Avoid_: "total rats" (ambiguous with **Flea host rats** in per-rat flea ratios).

**Hosted flea count**:
The number of fleas of a given infection state (S/E/I) on all rats of a given **Flea host rats** class (S/I/R) at a **Node**, H_{f|x}. The model's state for hosted fleas. Moves with rats when rats change class, so rat transitions conserve fleas exactly.
_Avoid_: "burden" (that is the per-rat quantity), "load" without qualification.

**Flea burden**:
Mean fleas per rat within one rat class, h_{f|x} = H_{f|x} / R_x. Derived from **Hosted flea count**, never stored. Used only where a per-rat quantity is meant (immune detachment, force of infection).
_Avoid_: using "burden" for the class total.

**Round-down**:
Extinction rule applied once per full time step: a listed compartment is zeroed when its value is below the rounding-down threshold and has decreased since the previous step. An Erlang chain (J, L) is judged and zeroed as a whole by its total.
_Avoid_: "rounding", "truncation", "flooring" (it never rounds to integers).

**Cascade**:
When **Round-down** zeroes a **Flea host rats** class, that class's **Hosted flea counts** are zeroed and released unchanged to the free pool of matching flea state (H_{f|x} → F_f). Conserves fleas; only zeroed flea compartments destroy fleas.

**Flea state total**:
All fleas of one infection state in a node, free or hosted: fleas_f = F_f + H_{f|S} + H_{f|I} + H_{f|R}, for f ∈ {S, E, I}. **Round-down** judges and zeroes it as a whole; a **Cascade** moves fleas within it. Python only (`src/round_down.py`).

**Infection extinction**:
Final stage after **Round-down**: when a node's R_I plus all exposed and infectious fleas (free and hosted) is below the infection extinction threshold and has decreased, R_I is zeroed (H_{S|I} cascades to F_S) and all exposed and infectious fleas are destroyed. Python only (`src/round_down.py`).
_Avoid_: "fade-out" for this rule (fade-out is the epidemiological outcome, not the mechanism).

**Numerical floor**:
Numerical hygiene applied last, after **Infection extinction**: every compartment with |x| < floor rate × dt is zeroed unconditionally (no decreasing condition; catches tiny negatives). The floor rate (per day) is the largest inflow from zero it blocks, independent of dt. A floored **Flea host rats** class **Cascades** its hosted fleas first. Not an extinction rule. Python only (`src/round_down.py`).
_Avoid_: calling it **Round-down**.

**Seasonal disease-free state**:
The state on the annual periodic orbit of the disease-free system (no infected rats or fleas), sampled at t = 0 of the seasonality: the run start (under JUNE2, the simulation's first day), not 1 January. Used as the pre-seeding initial condition so compartments start where they would naturally sit in their yearly cycle.
_Avoid_: "equilibrium", "steady state", "DFE" (only valid when all seasonal amplitudes are 0).

**Burn-in**:
Integrating the disease-free system for a whole number of years from a guessed state to reach the **Seasonal disease-free state**. Discarded; not part of the reported run.
_Avoid_: "warm-up", "spin-up".

## Relationships

- A **Node** is aggregated into exactly one **Output bin** (many-to-one), only in an **Aggregated run**.
- An **Output bin**'s coordinates are its member nodes' centroid, stored in the meta YAML — not derivable from the HDF5 graph.
- A **Render cell** is populated by rasterising either raw **Node** values or **Output bin** values, depending on whether the run was aggregated; it never contains a reference back to nodes or output bins.

## Example dialogue

> **Dev:** "The animation script loads node coordinates from the H5 graph and indexes into the frame array — why is that failing?"
> **Domain expert:** "Because that run is an **Aggregated run** — the frame array holds one row per **Output bin**, not per **Node**. You need the `bin_centroid_lat`/`bin_centroid_lon` from the meta YAML, not the H5 node coordinates."

## Flagged ambiguities

- "grid" and "bin" were used for both the write-time spatial aggregation and the downstream render heatmap — resolved: **Output bin** (write-time, 250m, from `buildGridBins`) vs **Render cell** (render-time, `grid_resolution`, purely visual). Code and docs should use these terms, not bare "grid"/"bin"/"node" when the meaning is ambiguous.
