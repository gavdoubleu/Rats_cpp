# Rat–Flea Plague Network Simulation

A compartmental ODE model of *Yersinia pestis* transmission through rat–flea dynamics across a spatial network of rat colonies. Intended as a component of a broader study of the Black Death in medieval England.

---

## Biological motivation

Bubonic plague spreads primarily via the bite of infected fleas. Rat colonies serve as the reservoir host: fleas feed on infected rats, acquire the bacterium, and transmit it to susceptible rats or humans at subsequent bites. Flea gut blockage (development of a blood clot in the proventriculus) increases biting frequency and transmission efficiency. This model tracks the full flea infection cycle — susceptible, exposed, and infectious flea states — alongside rat SIRS dynamics, juvenile demography, and flea larval development.

---

## Model structure

Each spatial node represents a single rat colony, with a territory centred on a household or section of a field. Edges between nodes represent flea dispersal pathways between adjacent colonies.

### Rat compartments (per node)

| Compartment | Description |
|-------------|-------------|
| $J_1, \ldots, J_k$ | Juvenile rats (Erlang-$k$ maturation chain) |
| $R_S$ | Susceptible adults |
| $R_I$ | Infected adults (plague) |
| $R_R$ | Recovered adults (temporary immunity) |

Rat dynamics follow an **SIRS** structure. Recovered rats develop enhanced antibody-mediated resistance to *Y. pestis*, but this wanes over time as antibody titres decline, returning rats to the susceptible pool. Only healthy adults ($R_S + R_R$) reproduce; infected and juvenile rats contribute zero births.

### Flea compartments (per node)

Fleas are tracked in two ways:

**Hosted fleas** — as per-rat burden $h_{f|x}$ (fleas of infection state $f$ per rat of type $x$):

| Burden | Carried by |
|--------|-----------|
| $h_{f|J}$ | Juvenile rats |
| $h_{f|S}$ | Susceptible adults |
| $h_{f|I}$ | Infected adults |
| $h_{f|R}$ | Recovered adults |

where $f \in \{S, E, I\}$ (susceptible / exposed / infectious flea).

**Free fleas** — absolute counts of unattached fleas: $F_S$, $F_E$, $F_I$.

**Larval fleas** — $L_1, \ldots, L_{k_L}$ (Erlang-$k_L$ development chain).

### Erlang chain trick

Juvenile rat maturation and flea larval development are each modelled as Erlang-$k$ chains rather than single exponential compartments. This gives the same mean development time but reduces variance by a factor of $k$, producing more realistic stage-duration distributions. Stage counts are set by `N_JUVENILE_STAGES` and `N_LARVAL_STAGES` in the notebook (both default to 4).

### Inter-node coupling

Free fleas disperse between adjacent colonies. The dispersal weight `modifier_cross_node` $\in [0, 1]$ scales the contribution of neighbouring nodes to local flea reattachment. Setting it to 0 fully isolates colonies; 1 gives maximum dispersal.

### Key assumptions and limitations

- Parameters are illustrative starting points, not calibrated to historical data.
- Nodes are spatially unstructured — only graph topology (connectivity) matters, not geographic distance.
- Human hosts are not modelled; the simulation covers only the rat–flea reservoir.
- Seasonal forcing is sinusoidal; more complex environmental drivers are not included.
- The model does not track pneumonic or septicaemic plague transmission routes.

---

## Repository structure

```
Simulation/
├── plague_simulation.ipynb   # main notebook: parameters, initial conditions, plots
└── src/
    ├── compartments.py       # compartment index registry; call setup() before use
    ├── ode.py                # ODE functions (network pre-computation, per-node derivatives)
    ├── ode.md                # full mathematical documentation of all equations
    ├── integrator.py         # RK4 step function
    └── integrator.md         # integrator documentation
```

---

## How to run

**Dependencies** (standard scientific Python stack):

```bash
pip install numpy matplotlib jupyter
```

**Launch:**

```bash
cd Simulation
jupyter notebook plague_simulation.ipynb
```

Run cells sequentially. Parameters are concentrated in Cell 8 (biological) and Cell 10 (initial conditions). Edit these and re-run the simulation cell to explore different scenarios.

**Key parameters to vary:**

| Parameter | Effect |
|-----------|--------|
| `N_NODES` | Number of rat colonies in the network |
| `modifier_cross_node` | Inter-colony flea dispersal (0 = isolated, 1 = maximum) |
| `flea_bite_transmission_rate` | Transmission intensity |
| `rat_waning_immunity_rate` | Speed of immunity loss in recovered rats |
| `rat_carrying_capacity` | Maximum colony size |
| Seasonality amplitudes (`*_seasonality_amplitude`) | Strength of seasonal forcing |

---

## Mathematical documentation

Full ODE derivations, symbol table, and equation structure are in `src/ode.md`. The document covers:

- Section 3.1: Symbol table and derived quantities (attachment flux, dilution factors, carrying capacity)
- Section 3.2–3.4: Flea burden equations on susceptible, infected, and recovered rats
- Section 3.5: Free flea dynamics
- Section 3.6: Rat SIRS demographics, Erlang juvenile chain, larval dynamics, seasonality
