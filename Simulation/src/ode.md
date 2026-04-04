## 3. ODE equations

### 3.1 Notation

**Symbol table**

| Symbol | Parameter | Units | Description |
|--------|-----------|-------|-------------|
| $\beta$ | `flea_bite_transmission_rate` | (flea·day)$^{-1}$ | Flea-to-rat transmission rate |
| $\nu$ | `flea_exposure_rate` | day$^{-1}$ | Rat-to-flea exposure rate ($h_{S|I} \to h_{E|I}$) |
| $\gamma$ | `rat_recovery_rate` | day$^{-1}$ | Rat recovery rate ($R_I \to R_R$) |
| $\omega$ | `rat_waning_immunity_rate` | day$^{-1}$ | Immunity waning rate ($R_R \to R_S$) |
| $\delta$ | `rat_death_rate` | day$^{-1}$ | Plague death rate of infected rats |
| $\rho$ | `flea_detachment_rate` | day$^{-1}$ | Spontaneous flea detachment from live hosts |
| $\alpha_U$ | `flea_attachment_rate` | day$^{-1}$ | Asymptotic reattachment rate for $F_S$, $F_E$ |
| $\alpha_I$ | `infectious_flea_attachment_rate` | day$^{-1}$ | Asymptotic reattachment rate for $F_I$ (typically $\geq \alpha_U$) |
| $\sigma$ | `flea_progression_rate` | day$^{-1}$ | Flea latency progression ($F_E \to F_I$; gut blockage develops) |
| $\xi$ | `infectious_flea_death_rate` | day$^{-1}$ | Death rate of gut-blocked infectious fleas |
| $b_r$ | `rat_birth_rate` | day$^{-1}$ | Gross birth rate per healthy adult rat |
| $d_r$ | `rat_natural_death_rate` | day$^{-1}$ | Natural (non-plague) rat death rate |
| $K_r$ | `rat_carrying_capacity` | rats | Per-node rat carrying capacity |
| $m_r$ | `rat_maturation_rate` | day$^{-1}$ | Mean juvenile maturation rate ($J \to R_S$) |
| $b_f$ | `flea_birth_rate` | day$^{-1}$ | Egg-laying rate per hosted adult flea |
| $m_L$ | `larval_maturation_rate` | day$^{-1}$ | Larval development rate ($L \to F_S$) |
| $d_L$ | `larval_death_rate` | day$^{-1}$ | Base larval mortality rate |
| $c_L$ | `larval_competition_rate` | day$^{-1}$ | Density-dependent larval mortality coefficient |
| $c$ | `fleas_per_rat` | fleas/rat | Flea carrying-capacity coefficient: $C_f^n = c \cdot R_L^n$ |
| $d_{ff}$ | `free_flea_death_rate` | day$^{-1}$ | Starvation death rate for free $F_S$, $F_E$ |
| $R_h$ | `flea_attachment_half_saturation` | rats | Half-saturation constant for Michaelis–Menten attachment |
| $\iota$ | `flea_immune_response_rate` | (flea·day)$^{-1}$ | Density-dependent detachment increment per unit flea burden |
| $p_m$ | `modifier_cross_node` | — | Inter-node flea dispersal weight $\in [0, 1]$ |

**Derived quantities**

For node $n$ with neighbour set $\mathcal{N}(n)$:

$$R_L^n = J^n + R_S^n + R_I^n + R_R^n \qquad \text{(total living rats, including juveniles)}$$

$$R_A^n = R_L^n + p_m \sum_{m \in \mathcal{N}(n)} R_L^m \qquad \text{(rats accessible to fleas at node } n \text{)}$$

**Attachment flux factor** — rate at which free fleas of state $f$ arrive per unit rat density at node $n$,
using Michaelis–Menten saturation to prevent divergence at low rat density:

$$K_f^n = \frac{F_f^n}{R_A^n + R_h} + p_m \sum_{m \in \mathcal{N}(n)} \frac{F_f^m}{R_A^m + R_h}$$

Fleas attaching at node $n$ land on rat type $x$ with probability $R_x^n / R_L^n$, giving an attachment
gain $\alpha_U K_f^n$ (for $f = S, E$) or $\alpha_I K_f^n$ (for $f = I$) to $h_{f|x}^n$.
$p_m = 1$: maximum inter-colony dispersal. $p_m = 0$: fully isolated colonies.

**Dilution factors** — when rats transition between compartments they carry their flea burden,
shifting the destination pool's mean per-rat burden:

$$\Lambda^n = \beta\, h_{I|S}^n \cdot \frac{R_S^n}{\max(R_I^n,\, \varepsilon)} \qquad \text{(infection: drives } h_{f|I} \text{ toward } h_{f|S}\text{)}$$

$$\Gamma^n = \gamma \cdot \frac{R_I^n}{\max(R_R^n,\, \varepsilon)} \qquad \text{(recovery: drives } h_{f|R} \text{ toward } h_{f|I}\text{)}$$

$$M^n = \frac{k\, m_r\, J_k^n}{\max(R_S^n,\, \varepsilon)} \qquad \text{(maturation: drives } h_{f|S} \text{ toward } h_{f|J}\text{)}$$

$$W^n = \frac{\omega\, R_R^n}{\max(R_S^n,\, \varepsilon)} \qquad \text{(waning: drives } h_{f|S} \text{ toward } h_{f|R}\text{)}$$

$$\Lambda_b^n = \frac{b_r(R_S^n+R_R^n)(1-R_L^n/K_r)}{\max(J^n,\, \varepsilon)} \qquad \text{(birth: dilutes } h_{f|J} \text{ as zero-burden neonates enter } J_1\text{)}$$

**Effective detachment rate** (grooming and immune response increases detachment with flea load):

$$\rho_\text{eff}(x) = \rho + \iota \cdot \bigl(h_{S|x} + h_{E|x} + h_{I|x}\bigr)$$

**Flea carrying capacity** (maximum sustainable hosted flea population, scales with living rats):

$$C_f^n = c \cdot R_L^n \qquad (c = \texttt{fleas\_per\_rat})$$

---

### 3.2 Flea burden on susceptible rats — $h_{f|S}$

These equations are fully linear: the bilinear $\beta$ terms cancel when the burden-dilution correction
is applied. The $M$ term accounts for maturing juveniles joining the susceptible pool with their
flea burden; the $W$ term accounts for recovered rats re-entering the susceptible pool as immunity wanes.

$$\partial_t h_{S|S} = -\rho_\text{eff}(S)\, h_{S|S} + M(h_{S|J} - h_{S|S}) + W(h_{S|R} - h_{S|S}) + \alpha_U K_S$$

$$\partial_t h_{E|S} = -(\rho_\text{eff}(S) + \sigma)\, h_{E|S} + M(h_{E|J} - h_{E|S}) + W(h_{E|R} - h_{E|S}) + \alpha_U K_E$$

$$\partial_t h_{I|S} = -(\rho_\text{eff}(S) + \xi)\, h_{I|S} + \sigma\, h_{E|S} + M(h_{I|J} - h_{I|S}) + W(h_{I|R} - h_{I|S}) + \alpha_I K_I$$

---

### 3.3 Flea burden on infected rats — $h_{f|I}$

When a susceptible rat becomes infected it carries its flea burden $h_{f|S}$ into the infected pool.
The $\Lambda$ term drives $h_{f|I}$ toward $h_{f|S}$ at the rate of new infections.
Dying and recovering rats take their fleas with them, leaving the per-rat burden of remaining
infected rats unchanged ($\delta$ and $\gamma$ terms cancel).

$$\partial_t h_{S|I} = -(\rho_\text{eff}(I) + \nu)\, h_{S|I} + \Lambda(h_{S|S} - h_{S|I}) + \alpha_U K_S$$

$$\partial_t h_{E|I} = -(\rho_\text{eff}(I) + \sigma)\, h_{E|I} + \nu\, h_{S|I} + \Lambda(h_{E|S} - h_{E|I}) + \alpha_U K_E$$

$$\partial_t h_{I|I} = -(\rho_\text{eff}(I) + \xi)\, h_{I|I} + \sigma\, h_{E|I} + \Lambda(h_{I|S} - h_{I|I}) + \alpha_I K_I$$

---

### 3.4 Flea burden on recovered rats — $h_{f|R}$

Same structure: $\Gamma$ drives $h_{f|R}$ toward $h_{f|I}$ at the recovery rate.
No new flea infection occurs on recovered hosts.

$$\partial_t h_{S|R} = -\rho_\text{eff}(R)\, h_{S|R} + \Gamma(h_{S|I} - h_{S|R}) + \alpha_U K_S$$

$$\partial_t h_{E|R} = -(\rho_\text{eff}(R) + \sigma)\, h_{E|R} + \Gamma(h_{E|I} - h_{E|R}) + \alpha_U K_E$$

$$\partial_t h_{I|R} = -(\rho_\text{eff}(R) + \xi)\, h_{I|R} + \sigma\, h_{E|R} + \Gamma(h_{I|I} - h_{I|R}) + \alpha_I K_I$$

---

### 3.5 Free flea equations

Free fleas are absolute counts. Sources: detachment ($\rho$), plague rat-death ($\delta$, only $|I$ pool),
natural rat-death ($d_r$, all pools), and larval emergence ($k_L m_L L_{k_L}$).
Losses: Michaelis–Menten reattachment and death.

Let $\text{det}_f = h_{f|J}J + h_{f|S}R_S + h_{f|I}R_I + h_{f|R}R_R$ (total detachment source for flea state $f$).

$$\partial_t F_S = (\rho + d_r)\,\text{det}_S + \delta\, h_{S|I}R_I + k_L m_L L_{k_L}
  - \left(\alpha_U \frac{R_A}{R_A+R_h} + d_{ff}\right) F_S$$

$$\partial_t F_E = (\rho + d_r)\,\text{det}_E + \delta\, h_{E|I}R_I
  - \left(\sigma + \alpha_U \frac{R_A}{R_A+R_h} + d_{ff}\right) F_E$$

$$\partial_t F_I = (\rho + d_r)\,\text{det}_I + \delta\, h_{I|I}R_I + \sigma F_E
  - \left(\alpha_I \frac{R_A}{R_A+R_h} + \xi\right) F_I$$

Note: $F_I$ is not subject to starvation ($d_{ff}$); gut-blocked fleas die at rate $\xi$.

---

### 3.6 Demographic dynamics

**Rat SIRS dynamics with demographics:**

$$\partial_t R_S = -\beta h_{I|S} R_S - d_r R_S + k m_r J_k + \omega R_R$$

$$\partial_t R_I = \beta h_{I|S} R_S + \beta h_{I|J} J - (\gamma + \delta + d_r) R_I$$

$$\partial_t R_R = \gamma R_I - (d_r + \omega) R_R$$

where $J_k$ is the last juvenile sub-stage and $k =$ `N_JUVENILE_STAGES`.

The SIRS structure reflects the biology of rat plague immunity: recovered rats develop enhanced
antibody-mediated resistance, but this wanes over time (rate $\omega$) as antibody titres decline,
returning rats to the susceptible pool.

Only healthy adults ($R_S + R_R$) contribute to births; infected rats are too debilitated to
reproduce at normal rates, and juvenile rats are pre-reproductive.

---

**Erlang-$k$ juvenile chain** (`N_JUVENILE_STAGES` $= k$, default $k = 4$, set in Cell 6 of the notebook):

The Erlang-$k$ trick replaces a single exponential compartment $J$ with $k$ sub-stages
$J_1, J_2, \ldots, J_k$, each with exponential residence time at rate $k m_r$.
The total maturation time $J_1 \to R_S$ then follows an Erlang-$k$ distribution: same mean $1/m_r$
as the single-stage model, but variance reduced by a factor of $k$ and coefficient of variation
$1/\sqrt{k}$ (vs 1 for pure exponential). This produces more realistic, less dispersed maturation timing.

$$\partial_t J_1 = b_r(R_S+R_R)\!\left(1-\frac{R_L}{K_r}\right) - (k m_r + d_r) J_1 - \beta h_{I|J} J_1$$

$$\partial_t J_i = k m_r J_{i-1} - (k m_r + d_r) J_i - \beta h_{I|J} J_i \qquad (i = 2, \ldots, k)$$

Only $J_k$ matures into $R_S$ (at rate $k m_r$). Example for $k = 4$:

$$J_1 \xrightarrow{4m_r} J_2 \xrightarrow{4m_r} J_3 \xrightarrow{4m_r} J_4 \xrightarrow{4m_r} R_S$$

Mean time in $J$: $1/m_r$. Coefficient of variation: $1/2$ (vs 1 for single exponential stage).
The flea larval pool uses the same trick; its stage count is set by `N_LARVAL_STAGES`.

---

**Flea burden on juvenile rats $h_{f|J}$** — all sub-stages share one per-rat burden.
Newborn rats enter $J_1$ with zero fleas, diluting the juvenile pool at birth rate $\Lambda_b$:

$$\partial_t h_{S|J} = -\rho_\text{eff}(J)\, h_{S|J} - \Lambda_b\, h_{S|J} + \alpha_U K_S$$

$$\partial_t h_{E|J} = -(\rho_\text{eff}(J) + \sigma)\, h_{E|J} - \Lambda_b\, h_{E|J} + \alpha_U K_E$$

$$\partial_t h_{I|J} = -(\rho_\text{eff}(J) + \xi)\, h_{I|J} + \sigma\, h_{E|J} - \Lambda_b\, h_{I|J} + \alpha_I K_I$$

---

**Flea larval compartment** (Erlang-$k_L$ chain, $k_L =$ `N_LARVAL_STAGES`, default $k_L = 4$):

$$H_\text{hosted} = \sum_{x \in \{J,S,I,R\}} \bigl(h_{S|x}+h_{E|x}+h_{I|x}\bigr) R_x$$

$$\partial_t L_1 = b_f H_\text{hosted} - (k_L m_L + d_\text{eff}) L_1$$

$$\partial_t L_i = k_L m_L L_{i-1} - (k_L m_L + d_\text{eff}) L_i \qquad (i = 2, \ldots, k_L)$$

where $d_\text{eff} = d_L + c_L\, L_\text{total} / C_f^n$ is the density-dependent larval death rate.
Only $L_{k_L}$ produces adult free fleas (at rate $k_L m_L$).

---

**Seasonality:** all birth and death rates are modulated by a sinusoidal multiplier
$r_\text{eff}(t) = r_0\bigl(1 + A\sin(2\pi(t-\phi)/365)\bigr)$.
Amplitudes $A$ and phase offsets $\phi$ are listed in the Parameters section of the notebook (Cell 8).
Set $A = 0$ to disable seasonality for any rate.
