## 3. ODE equations

### 3.1 Notation

For node $n$ with neighbour set $\mathcal{N}(n)$:

$$R_L^n = J^n + R_S^n + R_I^n + R_R^n \qquad \text{(living rats, including juveniles)}$$

$$R_A^n = R_L^n + p_\text{cross} \sum_{m \in \mathcal{N}(n)} R_L^m \qquad \text{(rats accessible to fleas in node } n\text{)}$$

**Attachment flux factor** — rate at which free fleas of state $f$ arrive per rat at node $n$,
summed over local fleas and neighbouring-node fleas:

$$K_f^n = \frac{F_f^n}{R_A^n} + p_\text{cross} \sum_{m \in \mathcal{N}(n)} \frac{F_f^m}{R_A^m}$$

When a flea from any source attaches to node $n$, it lands on rat type $x$ with probability $R_x^n / R_L^n$,
giving an attachment gain $\alpha_U K_f^n$ (for $f = S, E$) or $\alpha_I K_f^n$ (for $f = I$) to $h_{f|x}^n$ (the $R_x$ factors cancel). Using separate rates allows gut-blocked infectious fleas to reattach more aggressively than susceptible or exposed fleas.
$p_\text{cross} \in [0, 1]$ scales inter-node dispersal: $p_\text{cross}=1$ gives maximum dispersal (current default); $p_\text{cross}=0$ fully decouples nodes so fleas only re-attach locally. The free-flea loss $\alpha F_f^n$ is independent of $p_\text{cross}$.

**Dilution factors** — arise because newly infected/recovered rats enter a pool carrying their
previous flea burden, shifting the pool's mean:

$$\Lambda^n = \beta\, h_{I|S}^n \cdot \frac{R_S^n}{R_I^n} \qquad \text{(guards: set to 0 if } R_I^n < \varepsilon)$$

$$\Gamma^n = \gamma \cdot \frac{R_I^n}{R_R^n} \qquad \text{(guards: set to 0 if } R_R^n < \varepsilon)$$

---

### 3.2 Rat equations

$$\partial_t R_S = -\beta\, h_{I|S}\, R_S$$

$$\partial_t R_I = +\beta\, h_{I|S}\, R_S - (\gamma + \delta)\, R_I$$

$$\partial_t R_R = +\gamma\, R_I \qquad\qquad \partial_t R_D = +\delta\, R_I$$

The force of infection is $\beta\, h_{I|S}\, R_S$ because $h_{I|S}$ is infectious fleas *per susceptible rat*;
multiplying by $R_S$ gives total infectious-flea–susceptible-rat encounters.
Note: no division by $R_L$ is needed — it cancels in the host-stratified formulation.

---

### 3.3 Flea burden on susceptible rats — $h_{f|S}$

These equations are **fully linear**: the bilinear $\beta$ terms that appear in the absolute-count
formulation cancel exactly when the $h \cdot \partial_t R_S / R_S$ correction is applied.

$$\partial_t h_{S|S} = -\rho\, h_{S|S} + \alpha K_S$$

$$\partial_t h_{E|S} = -\rho\, h_{E|S} - \sigma\, h_{E|S} + \alpha K_E$$

$$\partial_t h_{I|S} = -\rho\, h_{I|S} - \xi\, h_{I|S} + \sigma\, h_{E|S} + \alpha_I K_I$$

---

### 3.4 Flea burden on infected rats — $h_{f|I}$

When a susceptible rat becomes infected, it carries its flea burden $h_{f|S}$ into the infected pool.
The $\Lambda$ term drives $h_{f|I}$ toward $h_{f|S}$ at the rate of new infections.
The $\delta$ and $\gamma$ terms cancel (a dying/recovering rat takes its fleas with it, leaving the
burden per *remaining* infected rat unchanged).

$$\partial_t h_{S|I} = -\rho\, h_{S|I} - \omega\, h_{S|I} + \Lambda(h_{S|S} - h_{S|I}) + \alpha K_S$$

$$\partial_t h_{E|I} = -\rho\, h_{E|I} - \sigma\, h_{E|I} + \omega\, h_{S|I} + \Lambda(h_{E|S} - h_{E|I}) + \alpha K_E$$

$$\partial_t h_{I|I} = -\rho\, h_{I|I} - \xi\, h_{I|I} + \sigma\, h_{E|I} + \Lambda(h_{I|S} - h_{I|I}) + \alpha_I K_I$$

---

### 3.5 Flea burden on recovered rats — $h_{f|R}$

Same structure: $\Gamma$ drives $h_{f|R}$ toward $h_{f|I}$ at the recovery rate.
No flea infection on recovered hosts.

$$\partial_t h_{S|R} = -\rho\, h_{S|R} + \Gamma(h_{S|I} - h_{S|R}) + \alpha K_S$$

$$\partial_t h_{E|R} = -\rho\, h_{E|R} - \sigma\, h_{E|R} + \Gamma(h_{E|I} - h_{E|R}) + \alpha K_E$$

$$\partial_t h_{I|R} = -\rho\, h_{I|R} - \xi\, h_{I|R} + \sigma\, h_{E|R} + \Gamma(h_{I|I} - h_{I|R}) + \alpha_I K_I$$

---

### 3.6 Free flea equations

Free fleas are **absolute counts**. They gain from detachment ($\rho$) and from rat-death release
($\delta$, only from the $|I$ pool — only infected rats die from plague). They are lost by
reattachment ($\alpha$) regardless of destination node.

$$\partial_t F_S = \rho\bigl(h_{S|S}R_S + h_{S|I}R_I + h_{S|R}R_R\bigr) + \delta\, h_{S|I}R_I - \alpha F_S$$

$$\partial_t F_E = \rho\bigl(h_{E|S}R_S + h_{E|I}R_I + h_{E|R}R_R\bigr) + \delta\, h_{E|I}R_I - \sigma F_E - \alpha F_E$$

$$\partial_t F_I = \rho\bigl(h_{I|S}R_S + h_{I|I}R_I + h_{I|R}R_R\bigr) + \delta\, h_{I|I}R_I + \sigma F_E - \alpha_I F_I - \xi F_I$$

The $-\alpha F_f$ loss is total departure from the node; the destination is encoded in $K_f$ which
appears as the gain side in the hosted equations.

---

### 3.7 Demographic dynamics

**Carrying capacity:**
$$K_f^n = c \cdot R_L^n \qquad \text{(flea carrying capacity scales with living rats; } c = \texttt{fleas\_per\_rat}\text{)}$$

**Effective detachment rate** (immune / grooming response, DD perturbation):
$$\rho_\text{eff}(x) = \rho + \iota \cdot \bigl(h_{S|x} + h_{E|x} + h_{I|x}\bigr)$$

**Rat demographics** (logistic birth into juvenile pool):

$$\partial_t J = b_r R_L \!\left(1 - \frac{R_L}{K_r}\right) - (m_r + d_r) J - \beta\, h_{I|J}\, J$$

$$\partial_t R_S = -\beta\, h_{I|S}\, R_S - d_r R_S + m_r J$$

$$\partial_t R_I = \beta\, h_{I|S}\, R_S + \beta\, h_{I|J}\, J - (\gamma + \delta + d_r) R_I$$

$$\partial_t R_R = \gamma R_I - d_r R_R \qquad\qquad \partial_t R_D = \delta R_I \text{ (plague deaths only)}$$

**Flea burden on juvenile rats** $h_{f|J}$ (new J rats born with zero burden → birth dilution $\Lambda_b$):

$$\Lambda_b = \frac{b_r R_L (1-R_L/K_r)}{\max(J,\,\varepsilon)}$$

$$\partial_t h_{S|J} = -\rho_\text{eff}(J)\, h_{S|J} - \Lambda_b\, h_{S|J} + \alpha_U K_S$$

$$\partial_t h_{E|J} = -(\rho_\text{eff}(J)+\sigma)\, h_{E|J} - \Lambda_b\, h_{E|J} + \alpha_U K_E$$

$$\partial_t h_{I|J} = -(\rho_\text{eff}(J)+\xi)\, h_{I|J} + \sigma\, h_{E|J} - \Lambda_b\, h_{I|J} + \alpha_I K_I$$

**Maturation dilution** $M$ in $h_{f|S}$ (maturing J rats carry burden $h_{f|J}$ into $R_S$ pool):

$$M = \frac{m_r J}{\max(R_S,\,\varepsilon)}, \qquad \partial_t h_{f|S} \mathrel{+}= M(h_{f|J} - h_{f|S})$$

**Flea larval compartment** (density-dependent larval mortality):

$$H_\text{hosted} = \sum_{x \in \{J,S,I,R\}} \bigl(h_{S|x}+h_{E|x}+h_{I|x}\bigr) R_x$$

$$\partial_t L = b_f H_\text{hosted} - m_L L - d_L L - \frac{c_L L^2}{c\, R_L}$$

**Free flea equation updates:** natural death of any rat releases its hosted fleas to the free pool;
larvae emerge as free susceptible adults; F_S and F_E lose fleas to starvation at rate $d_{ff}$:

$$\partial_t F_S = \rho\, \mathrm{det}_S + \delta\, h_{S|I} R_I + d_r\bigl(h_{S|J}J+h_{S|S}R_S+h_{S|I}R_I+h_{S|R}R_R\bigr) + m_L L - (\alpha_U + d_{ff}) F_S$$

$$\partial_t F_E = \ldots + d_r(\ldots) - (\sigma + \alpha_U + d_{ff}) F_E$$

$$\partial_t F_I = \ldots + d_r(\ldots) + \sigma F_E - (\alpha_I + \xi) F_I \quad\text{(unchanged loss)}$$
