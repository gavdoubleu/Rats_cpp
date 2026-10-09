# Plan: Extensive hosted flea counts

> Source PRD: `tmp/prds/extensive_hosted_flea_counts.md`. ADR: `cpp/docs/adr/0001-extensive-hosted-flea-counts.md`. Glossary: `cpp/CONTEXT.md`.

## Architectural decisions

- **State**: 9 hosted-flea compartments keep layout/count/indices; renamed `hXY` → `HXY` (`HSS HES HIS HSI HEI HII HSR HER HIR`); hold class totals `H_{f|x}`, f ∈ {S,E,I}, x ∈ {S,I,R}.
- **Derived burden**: `h_{f|x} = H_{f|x} / max(R_x, ε)`, ε ≈ 1e-6, never stored. Fallback if RK4 stiff: `h = 0` when `R_x < ε`.
- **Transfers**: fleas move with rats at rats' per-capita rate (infection `λ = β·h_{I|S}`, recovery γ, waning ω, natural death μ, plague death δ). Maturation adds rats, no fleas. No term divides by destination class; no `max(R,1)` or `R<1 → 0` anywhere.
- **Detachment**: `(ρ + ι·Σ_f h_{f|x})·H_{f|x}`; ρ part → free fleas, immune part lost (unchanged fate).
- **Attachment**: gain to class x = `α·K_f·R_x`.
- **Config names**: old `hXY` rejected with migration message (renamed; now class totals).
- **IC**: `fleas_per_rat_init` stays per rat; generator writes `HXY = fleas_per_rat_init × R_x`. Config IC values for `HXY` are totals.
- **Round-down**: `HXY` effective value = stored total (no host multiply); cascade releases stored total to matching `FX`.
- **Output**: `HXY` written as stored totals; no derived per-rat columns.
- **HDF5 initial state**: positional `[nodes, N_COMPS]`, no names → shipped files regenerated, not migrated.
- **Lockstep**: C++ RHS and Python reference RHS change in same phase.

---

## Phase 1: Rename `hXY` → `HXY`, reject old names

**User stories**: 10, 11, 23 (names only)

### What to build

Pure rename, no physics change. C++ indices, name→index lookup, Python compartment exports, baseline generator, tests, shipped run configs (output lists, round-down lists, cascades), figure helper `cpp/docs/figures/src/run_cpp.py`. Name lookup rejects any old `hXY` name with a clear message: renamed to `HXY`, values now class totals. Values still per-rat in this phase.

### Acceptance criteria

- [ ] No `hXY` compartment name remains in C++, Python reference, configs, figure scripts or tests (stale notebooks out of scope)
- [ ] Config naming e.g. `hSS` (output, round-down, cascade) fails with migration message; test covers it
- [ ] All existing tests pass with unchanged numerical values
- [ ] Shipped run configs load and run

---

## Phase 2: Extensive RHS in C++ and Python

**User stories**: 1, 2, 3, 4, 5, 6, 7, 8, 9, 16, 17, 18, 25

### What to build

Per-node RHS in C++ and Python reference both switch to totals per equations in Architectural decisions. Delete all dilution terms. Hosted flea total for births/larval dynamics = `ΣHXY`. Death releases to free fleas as now. Python→C++ generated baseline gains a low-occupancy state (e.g. RS=0, RI=0.4, RR=0.5) beside the current one; both regenerated from new Python RHS.

Full simulations temporarily inconsistent (IC/round-down still per-rat) until Phase 3. Test fixtures that set state directly (stepper, integration) converted to totals here; `test_integration` 5.2 trajectory (pure RHS) re-recorded here for (4,4) and (1,1), old→new in commit.

### Acceptance criteria

- [ ] Conservation sweep: flea births/deaths zeroed, maturation inflow > 0, non-zero H on every class → `d(ΣH + ΣF)/dt = 0` for RS, RI, RR ∈ {0, 0.4, 30} independently
- [ ] Infection-only check: `dH_{f|S}/H_{f|S} = dRS/RS`
- [ ] Maturation alone leaves `dH_{f|S} = 0` contribution (adds no fleas)
- [ ] C++ RHS matches Python for both baseline states, incl. RI<1
- [ ] No `max(R, 1)` or `R<1 → 0` switch in any flea transfer term (C++ and Python)
- [ ] Existing ODE tests updated to total semantics and pass; states with all classes ≫1 rat give same per-rat dynamics as before up to float rounding

---

## Phase 3: Totals through IC, round-down, output; regenerate baselines

**User stories**: 12, 13, 14, 15, 23 (comments, cascades, total semantics), 24

### What to build

IC generator writes `HXY = fleas_per_rat_init × R_x`; IC config values for `HXY` read as totals. Round-down compares stored `HXY` total with threshold directly; cascade releases stored total to matching free flea compartment. Output writes stored totals. Update shipped run/init config comments explaining effective values. Regenerate shipped `initial_state.h5` files (`medieval_run/` seeded node 119377 as before, `sparse_run/` unseeded); delete stale 5-node `cpp/configs/initial_state.h5` (its graph is gone, cannot be regenerated). Regenerate C++ regression baseline if affected; commit message records old→new values (none affected: baselines are pure RHS).

### Acceptance criteria

- [ ] IC generator test: `HXY = fleas_per_rat_init × R_x` per node
- [ ] Round-down test: `HXY` below threshold zeroed on stored total; cascade adds exactly stored total to `FX`
- [ ] Output contains `HXY` totals, no per-rat columns
- [ ] No host multiply remains in round-down config
- [ ] Shipped `initial_state.h5` regenerated; `medieval_run` and `sparse_run` configs run end to end
- [ ] Any baseline still affected by IC/round-down changes regenerated; old→new values in commit message
- [ ] Full test suite passes

---

## Phase 4: Figure script

**User stories**: 19, 20

### What to build

Single-node model in `cpp/docs/figures/src/single_node.py` uses extensive equations (matching Python reference). Replace single-letter names with descriptive ones. Regenerate affected figures.

Scope extension: `run_cpp.py` (drives C++ binary for `dead_rat_cascade.svg`) also per-rat: `disease_free_state` seeds `HSS = 4 x RS`; `seeded` moves fraction `infected/RS` of each `HfS` into `HfI`. `gen_figures.py` indexes C++ output via `run_cpp.ix`, sums all juvenile stages.

Cascade figure: at medieval params the disease-free load is ~0.5 fleas/rat and a lone nest cannot sustain plague (also true pre-branch, `dd8c124`). Figure-only overrides `flea_detachment_rate = 0.5`, `fleas_per_rat = 35` give ~2.5 fleas/rat; seed 1 infected rat carrying 2.5 infectious fleas (`HII`).

### Acceptance criteria

- [x] Figure-script RHS uses totals, no dilution, no floors
- [x] No single-letter variable names except standard (indices, plot x/y)
- [x] Figures regenerate without error

---

## Phase 5: Reference notebook

**User stories**: 21

### What to build

`plague_simulation.ipynb` uses `HXY` compartments and runs top to bottom. Plots/labels distinguish totals vs per-adult-rat burden (derived where shown per rat).

### Acceptance criteria

- [ ] Notebook runs top to bottom on clean kernel
- [ ] Every hosted-flea label states total or per adult rat correctly

---

## Phase 6: Model docs

**User stories**: 22

### What to build

`src/ode.md` and `cpp/docs/model_summary.md` give extensive equations, derived-burden definition, conservation argument; remove dilution terms and floor discussion.

### Acceptance criteria

- [ ] Both docs give equations matching code
- [ ] No `hXY` per-rat notation or dilution terms remain

---

## Unresolved questions

Resolved: stale notebooks (`cpp/benchmarks/*.ipynb`, `cpp/scripts/plot_snapshot.ipynb`, `tools/analyse_nodes.ipynb`) left untouched; no h5 version attribute, regeneration only.

1. Python reference uses `hXY` in `src/compartments.py` exports — any external code/notebooks outside repo depending on those names?
