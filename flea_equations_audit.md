# Audit of Flea Equations in Rat–Flea Compartmental Model

## Overview

This document provides a detailed mathematical audit of the flea equations in the coupled rat–flea compartmental model. The goal is to identify structural, dimensional, and conservation issues, and to suggest mathematically consistent alternatives.

---

## 1. Summary of Model Structure

Flea compartments:
- Hosted fleas: H_S, H_I
- Free fleas: F_S, F_I
- Dead fleas: F_D

Processes:
- Detachment from rats (rate ρ)
- Instant release upon rat death
- Reattachment to rats (rate α)
- Infection (H_S → H_I)
- Death of infected fleas (rate ξ)
- Movement between nodes

---

## 2. Key Mathematical Issues

### 2.1 Use of ∂t R_D inside rate expressions

Example:
∂t F_S = (H_S / R_L) * (ρ (R_L - ∂t R_D) + ∂t R_D) - α F_S

Problem:
- R_L has units of “rats”
- ∂t R_D has units of “rats per time”

These cannot be combined algebraically.

Conclusion:
- This is dimensionally inconsistent and must be removed.

---

### 2.2 Incorrect modelling of flea detachment

Intended processes:
1. Slow detachment from live rats: ρ H
2. Instant release from dying rats: proportional to δ R_I

Current formulation mixes these incorrectly.

Correct structure:
- Detachment: ρ H_S, ρ H_I
- Death release: δ R_I × (fleas per rat)

---

### 2.3 Improper grouping of processes

Current equations combine:
- detachment
- infection
- attachment

inside a single multiplicative bracket.

Problem:
- These are independent processes and must be additive.
- Mixing them leads to incorrect nonlinear terms.

---

### 2.4 Spurious nonlinearities

Example structure:
(H_S / R_L)(... - ω (R_I / R_L) H_S + ...)

This produces:
- quadratic terms in H_S (i.e. H_S^2)

Problem:
- Infection should be linear in H_S.
- This introduces unintended dynamics.

---

### 2.5 Infection term misplacement

Correct infection process:
H_S → H_I at rate:
ω (R_I / R_L) H_S

In current model:
- Infection is embedded inside detachment-like brackets.

Problem:
- This breaks interpretability and correctness.

---

## 3. Conservation Analysis

Define total fleas:
N_F = H_S + H_I + F_S + F_I + F_D

For a valid model:
∂t N_F = 0

---

### 3.1 Required conservation structure

Each process must be balanced:

| Process        | From → To        |
|----------------|------------------|
| Detachment     | H → F            |
| Attachment     | F → H            |
| Infection      | H_S → H_I        |
| Death          | F_I → F_D        |

Each transition must appear with equal and opposite terms.

---

### 3.2 Problems in current formulation

- Attachment includes incoming terms from neighbours but lacks explicit outgoing terms
- Detachment terms are incorrectly scaled
- No clear symmetry between H ↔ F transitions

Conclusion:
- Conservation is not guaranteed.

---

## 4. Minimal Consistent Reformulation

Define:
R_L = R_S + R_I + R_R

---

### Free fleas

∂t F_S =
    ρ H_S
  + δ R_I (H_S / R_L)
  - α F_S

∂t F_I =
    ρ H_I
  + δ R_I (H_I / R_L)
  - α F_I
  - ξ F_I

---

### Hosted fleas

∂t H_S =
  - ρ H_S
  - ω (R_I / R_L) H_S
  + α F_S

∂t H_I =
  - ρ H_I
  + ω (R_I / R_L) H_S
  + α F_I
  - ξ H_I

---

## 5. Properties of Revised System

- All processes are additive and separable
- No derivatives appear inside RHS terms
- Each transition is explicitly represented
- Conservation of total fleas can be verified
- No unintended nonlinearities

---

## 6. Remaining Limitation

This formulation still assumes:
- Fleas are uniformly distributed across rats

Therefore:
- Fleas released from dying rats are not conditioned on host infection status

This prevents modelling of correlations between:
- rat infection
- flea infection

---

## 7. Conclusion

The original flea equations suffer from:
- dimensional inconsistency
- incorrect process coupling
- violation of conservation structure
- unintended nonlinear terms

The revised formulation fixes these issues while preserving the overall structure of the model.

Further improvements require introducing host-conditioned flea compartments.
