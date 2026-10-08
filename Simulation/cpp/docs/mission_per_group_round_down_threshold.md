# Mission: per-group round-down threshold

## Goal
Allow each entry in `round_down_compartments` to set its own threshold, so infection groups (RI, FE, FI) can be cleared at a higher level than healthy rats. The point is to end the smouldering infection tail without wiping out the colony.

## Why
Single-node C++ runs (default params, seasons off, 1 infected rat seeded into a settled disease-free node) leave RI near 0.9 from about day 60 to day 200. Survivors' pups are bitten by leftover infectious fleas, which gives an endemic equilibrium with R near 1. It sits above the global threshold of 0.5, so round-down never fires until about day 211. With `configs/medieval_run/run.yaml` params it never clears. Raising the global `rounding_down_threshold` to 1.0 or more clears the infection but also zeroes RS, RR and J0, so the whole colony dies out. Retuning transmission params barely moves the equilibrium. Full analysis: `docs/model_summary.md` cascade section, figure `docs/figures/dead_rat_cascade.svg`.

## Code to change
- `src/state_io.cpp:139-160`: YAML parsing of `round_down_compartments`.
  - Accept an optional `threshold:` key in map entries, e.g. `{name: RI, cascades_to: [...], threshold: 1.5}`.
  - Scalar entries and entries without the key keep using the global `rounding_down_threshold`.
- `include/plague_rats/round_down_config.h`, in `build_round_down_config`:
  - Add an optional `std::unordered_map<int, float> threshold_overrides = {}` parameter.
  - Keep the Erlang `/ N_JUV` and `/ N_LARV` scaling applied to overridden values.
  - Keep existing call sites (`tests/test_stepper.cpp`) compiling unchanged.
- `src/stepper.cpp:72` `apply_round_down`: should need no change, because `adj_threshold` is already per entry. Verify this.
- Configs `configs/medieval_run/run.yaml` and `configs/sparse_run/run.yaml`:
  - Add `threshold:` to RI, FE and FI. Start at 1.5 and pick the value from the validation below.
  - Update the comment block above `round_down_compartments` to document the key.

## Tests
Add doctest cases to `tests/test_stepper.cpp`, following the "Slice 7.x" style:
- An override on RI zeroes RI = 1.2 decaying, while RS = 1.2 decaying with no override and a 0.5 base threshold survives.
- An override on an Erlang stage is still divided by N_JUV.

Add one case to `tests/test_io.cpp` checking that YAML parsing sets `adj_threshold` from the `threshold:` key and falls back to the global value.

Build in `build/` and run all `test_*` binaries. They must pass.

## Validation (use the real binary, not the Python port)
Use `docs/figures/src/run_cpp.py`:
- `run(seeded(disease_free_state(), 1.0), 600, ...)`.
- Extend `MEDIEVAL_ROUND_DOWN` there to carry the new `threshold` keys.

Run with both default params and the medieval `ode_params`, with seasonality keys excluded. Report a table of RI threshold vs peak RI, peak FI, min adults, extinction day of RI, and adults at day 600.

Success means:
- RI reaches exactly 0 well before day 150 in both param sets.
- Adults recover to about 28 by day 600.
- Peak RI and peak FI are within a few % of the 0.5-threshold run, so the outbreak itself is unchanged.

Also check whether RI comes back as tiny non-zero values after being zeroed. Baseline shows about 1e-23 at day 600, leaking from hIS/hIJ, which are not rounded on their own. Report the source; fix only if trivial.

## Afterwards
Set the cascade figure's round-down in `run_cpp.py` to match the new medieval config. Regenerate with `python docs/figures/src/gen_figures.py docs/figures` and check that the RI curve reaches zero. Update the cascade paragraph in `docs/model_summary.md`, which currently says "four rats in five gone", "peak about 27 on day 41" and "step near day 35", to match the new output. Plain UK English, no bold.

## Constraints
- UK English in code comments. Use descriptive names.
- Do not change ODE rates or `ode_params` values.
- Do not commit. Report changes and results concisely.
