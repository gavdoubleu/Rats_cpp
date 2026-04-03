# Yersinia Pestis Rat–Flea ODE Equations

## Model Overview

A 16-compartment per-node ODE system for plague spread through rats and fleas. Nodes are spatial units (manors/venues) connected by a graph whose topology is determined by the network builder. Inter-node coupling enters only through free flea reattachment.

---

## Compartments (16 per node)

### Rats (4) — absolute counts
- `R_S` — susceptible rats
- `R_I` — infected rats
- `R_R` — recovered (permanently immune) rats
- `R_D` — dead rats (absorbing; tracked for bookkeeping)

### Hosted fleas (9) — flea burden per rat, i.e. h_{flea state | rat type}
Flea states: S = susceptible, E = exposed/incubating, I = infectious (gut-blocked)

| | on susceptible rat | on infected rat | on recovered rat |
|---|---|---|---|
| Susceptible flea | h_{S\|S} | h_{S\|I} | h_{S\|R} |
| Exposed flea | h_{E\|S} | h_{E\|I} | h_{E\|R} |
| Infectious flea | h_{I\|S} | h_{I\|I} | h_{I\|R} |

Note: these are fleas **per rat of that type**, not absolute counts. Absolute count: `H_{f|x} = h_{f|x} * R_x`.

### Free fleas (3) — absolute counts
- `F_S`, `F_E`, `F_I`

Dead fleas are a pure sink (not tracked as a compartment).

---

## Parameters

| Symbol | Process |
|--------|---------|
| β | flea-to-rat transmission rate (per h_{I\|S} flea per time) |
| ω | rat-to-flea exposure rate (per h_{S\|I} flea per time) |
| γ | rat recovery rate |
| δ | rat plague-death rate |
| ρ | spontaneous flea detachment rate from live host |
| α | flea reattachment rate |
| σ | flea latency progression rate (E → I); applies to hosted and free fleas equally |
| ξ | infectious flea death rate |

---

## Notation

```
R_L^n  = R_S^n + R_I^n + R_R^n                    (living rats in node n)
R_A^n  = R_L^n + Σ_{m ∈ N(n)} R_L^m               (living rats accessible to fleas in n)
N(n)   = graph neighbours of n (CSR adjacency, binary reachability)
```

### Attachment flux factors

The rate at which free fleas of state f in node n (and its neighbours) arrive per rat in node n:

```
K_f^n = F_f^n / R_A^n  +  Σ_{m ∈ N(n)} F_f^m / R_A^m
```

When a free flea attaches to node n, it attaches to rat type x with probability R_x^n / R_L^n. The full attachment gain to h_{f|x}^n is therefore α K_f^n (independent of x — the R_x cancels).

### Dilution factors

When susceptible rats become infected they enter R_I carrying their flea burden h_{f|S}. This shifts the mean flea burden of the infected pool:

```
Λ^n = β h_{I|S}^n * (R_S^n / R_I^n)
```

When infected rats recover they enter R_R carrying flea burden h_{f|I}:

```
Γ^n = γ * (R_I^n / R_R^n)
```

Both are singular when their denominator is zero (R_I = 0 at epidemic onset, R_R = 0 before first recovery). Guards required in solver. Initialise h_{f|I} = h_{f|S} and h_{f|R} = h_{f|I} so dilution terms start at zero.

---

## ODEs — node superscript n dropped throughout

### Rat equations

```
∂_t R_S = -β h_{I|S} R_S

∂_t R_I = +β h_{I|S} R_S  -  (γ + δ) R_I

∂_t R_R = +γ R_I

∂_t R_D = +δ R_I
```

The force of infection on rats is `β h_{I|S} R_S` because `h_{I|S}` is infectious fleas per susceptible rat; multiplying by `R_S` gives the total infectious-flea–susceptible-rat encounters.

---

### Flea burden on susceptible rats — fully linear, no β terms

```
∂_t h_{S|S} = -ρ h_{S|S}  +  α K_S

∂_t h_{E|S} = -ρ h_{E|S}  -  σ h_{E|S}  +  α K_E

∂_t h_{I|S} = -ρ h_{I|S}  -  ξ h_{I|S}  +  σ h_{E|S}  +  α K_I
```

The β terms that would appear (bilinear in h) cancel exactly when the `h * ∂_t R_S / R_S` correction is applied.

---

### Flea burden on infected rats — dilution from newly infected rats

```
∂_t h_{S|I} = -ρ h_{S|I}  -  ω h_{S|I}  +  Λ (h_{S|S} - h_{S|I})  +  α K_S

∂_t h_{E|I} = -ρ h_{E|I}  -  σ h_{E|I}  +  ω h_{S|I}  +  Λ (h_{E|S} - h_{E|I})  +  α K_E

∂_t h_{I|I} = -ρ h_{I|I}  -  ξ h_{I|I}  +  σ h_{E|I}  +  Λ (h_{I|S} - h_{I|I})  +  α K_I
```

The δ (rat death) and γ (rat recovery) terms cancel: when a rat dies or recovers, it takes its fleas with it, leaving the burden per remaining infected rat unchanged.

The Λ dilution term: `Λ (h_{f|S} - h_{f|I})` drives h_{f|I} toward h_{f|S} at the rate of new infections. If newly infected rats arrive with a higher burden than the existing infected pool, the mean rises; if lower, it falls.

---

### Flea burden on recovered rats — dilution from recovered rats

```
∂_t h_{S|R} = -ρ h_{S|R}  +  Γ (h_{S|I} - h_{S|R})  +  α K_S

∂_t h_{E|R} = -ρ h_{E|R}  -  σ h_{E|R}  +  Γ (h_{E|I} - h_{E|R})  +  α K_E

∂_t h_{I|R} = -ρ h_{I|R}  -  ξ h_{I|R}  +  σ h_{E|R}  +  Γ (h_{I|I} - h_{I|R})  +  α K_I
```

Same structure as |I, with Γ driving h_{f|R} toward h_{f|I} at the recovery rate.

---

### Free flea equations — absolute counts

Detachment feeds free fleas from all hosted pools. Death-release (δ) releases fleas from dying infected rats' hosted pool.

```
∂_t F_S = ρ (h_{S|S} R_S  +  h_{S|I} R_I  +  h_{S|R} R_R)
         + δ h_{S|I} R_I
         - α F_S

∂_t F_E = ρ (h_{E|S} R_S  +  h_{E|I} R_I  +  h_{E|R} R_R)
         + δ h_{E|I} R_I
         - σ F_E
         - α F_E

∂_t F_I = ρ (h_{I|S} R_S  +  h_{I|I} R_I  +  h_{I|R} R_R)
         + δ h_{I|I} R_I
         + σ F_E
         - α F_I
         - ξ F_I
```

The `-α F_f` loss term accounts for all attachment, regardless of destination node (local or neighbour). The destination is encoded in K_f, which appears as the gain side in the hosted equations.

---

## Conservation

For a single isolated node, total living fleas = Σ_x h_{f|x} R_x + F_f summed over all flea states:

```
∂_t (all living fleas) = -ξ (h_{I|S} R_S + h_{I|I} R_I + h_{I|R} R_R + F_I)
```

Only infectious fleas die. ✓

Global conservation across all nodes: the total inter-node attachment flux is conserved — fleas leaving F^n at rate α are fully absorbed into H compartments across all nodes (verified by swapping summation index in the K_f terms).

---

## Inter-node coupling summary

The only inter-node terms are in K_f^n:

```
K_f^n = F_f^n / R_A^n  +  Σ_{m ∈ N(n)} F_f^m / R_A^m
```

Node n's hosted flea equations see contributions from free fleas in neighbouring nodes. Node n's free flea equations have no explicit inter-node terms — the loss `-α F_f^n` is the total departure, and the destination is implicit in K_f of whichever node the flea arrives at.

Graph edge weights `w_{nm}` determine graph topology only (which edges exist in the CSR structure). They do not appear explicitly in the ODEs.

---

## Bugs fixed relative to prior documents

### `rat_ode_equations.md`
- Removed `∂_t R_D` from inside algebraic RHS expressions (dimensional inconsistency: rats/time ≠ rats)
- Removed incorrect grouping of detachment, infection, and attachment inside a single multiplicative bracket

### `flea_equations_audit.md`
- Added missing `-δ H_{f|I}` sink terms in hosted flea equations (the audit added sources in F but omitted the corresponding sinks in H, violating conservation)
- Reformulated hosted fleas as per-rat burden h to eliminate bilinear terms and the R_S = 0 singularity

---

## Unresolved questions

1. **σ for free fleas**: Does flea gut blockage progress while unattached (no blood meal)? Currently σ applies to F_E and H_{E|·} equally.
2. **Dead rat carcasses**: Fleas released on rat death are assumed instant. A H_{·|D} compartment with slow release rate ε could be added (3 extra compartments).
3. **Edge weight role**: w_{nm} currently unused in ODEs. If spatial gradients should reduce inter-node flea flux, reinstate p_{nm} ∝ w_{nm} R_L^m rather than binary reachability.
4. **β parameterisation**: β has units of (flea·time)⁻¹. Confirm against literature values before numerical integration.
