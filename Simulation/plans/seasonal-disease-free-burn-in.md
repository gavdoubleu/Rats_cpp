# Plan: Seasonal disease-free burn-in for round-down notebook

Scope: `plague_simulation_round_down.ipynb` + new `src/burn_in.py`. `plague_simulation.ipynb` untouched.
Terms: **Seasonal disease-free state**, **Burn-in** (see `cpp/CONTEXT.md`).

## Why
Analytic DFE ICs (cell 11) ignore seasonality → main run starts off its annual orbit; early transient is artefact. Burn-in puts compartments where they sit at day-of-year 0 of their yearly cycle.

## Decisions
- Burn-in guess = current cell 11 analytic state, no infection. `N_RATS_PER_NODE`, `N_FLEAS_PER_RAT` become guess params only (comment says so).
- Length `BURN_IN_YEARS = 5`, whole years only → t = 365·N ≡ day 0; main run still starts t=0.
- Round-down applied during burn-in (same entries/threshold). Fires counted + printed as tripwire.
- Full network, `t` passed to `rk4_step` every step.
- Convergence: max |x_N − x_{N−1}| / max(x_N, 1) over all comps/nodes; warn (not assert) if > 1%, suggest raising `BURN_IN_YEARS`.
- Seeding after burn-in at `SEED_NODE`: move fraction p = `SEED_INFECTED_FRAC` of R_S → R_I and p·H_{f|S} → H_{f|I} for f ∈ {S,E,I}. Conserves rats + fleas.
- No ADR (easy to reverse).

## Steps
1. `src/burn_in.py`
   - `run_burn_in(state_guess, params, adj, dt, n_years, round_down_entries, threshold)` → dict: `state` (year N), `state_previous_year` (year N−1), `last_year_times`, `last_year_living_rats` [steps, nodes], `round_down_counts`.
   - Assert `365/dt` integer-ish so year boundaries land on steps.
   - `seed_infection(state, node, fraction)` → in-place R_S→R_I + hosted fleas H_{·|S}→H_{·|I}.
2. Notebook cell 6: import + reload `src.burn_in`.
3. Cell 11: build guess as now but with `SEED_INFECTED_FRAC` not applied (all adults R_S). Rename `state0` → `state_guess`. Comment: guess for burn-in only.
4. New cell after round-down config (needs `round_down_entries`) + cell 11: `BURN_IN_YEARS = 5`; run burn-in; print convergence metric + warning, round-down fires; `state0 = burn_in['state'].copy()`; `seed_infection(state0, SEED_NODE, SEED_INFECTED_FRAC)`; print state0 summary (rats, J, hosted, free, larvae per node).
5. Cell 12: retitle "Non-seasonal analytic reference"; add comparison: R_L* vs burn-in R_L at t=0 and last-year annual mean (node 0 + max rel diff across nodes).
6. Cell 27 check #3: delete separate 1000-day run; assert |mean_year(R_L) − R_L*| / R_L* < 0.25 per node using burn-in output.
7. Markdown cell 0 / section 2: note ICs come from burn-in.
8. Verify: run notebook end-to-end (`jupyter nbconvert --execute` to scratch copy); check convergence < 1%, zero burn-in round-down fires, flea conservation PASS, all checks pass. Spot check: with all seasonal amplitudes 0, burn-in R_L ≈ R_L* (analytic) closely.

## Resolved
1. Convergence metric floor max(x, 1): yes.
2. Burn-in = new cell 12, burn-in plot 13, analytic reference 14.
3. Plot final burn-in year: yes.
4. Commit on current branch `extensive-hosted-flea-counts`.

## Result
Year-on-year change 5.8e-16 after 5 yr; 0 burn-in round-down fires; annual-mean R_L within 2.3% of R_L*. With `SEED_INFECTED_FRAC = 0.1` all diagnostics pass.
