# Rat ODE equations.

A system of equation is need to define how the compartmental model for the rats and fleas should be structured. For a given node $n$, there will be 9 compartments:
  - Susceptible rats $R^n_S$,
  - Infected rats $R^n_I$,
  - Recovered rats (immune, so not yet returned to Susceptible compartment) $R^n_R$,
  - Dead rats $R^n_D$,
  - Susceptible fleas hosted on rats $H^n_S$,
  - Infected fleas hosted on rats $H^n_I$,
  - Free fleas, not attached to rat, that susceptible $F^n_S$,
  - Free fleas that are infected $F^n_I$,
  - Dead fleas $F^n_D$.

For now, trying to make a constant population model - so not yet considering ambient death rates or birth rates. The sum of these compartments should be constant. However, there will be a chance that when a free flea attaches to a rat ($F \rightarrow H$, it attaches to a rat in a neighbouring node $m$. 

The infection spreads between infected fleas hosted on rats and the rats they are hosted on. Thus, the force of infection $\lambda$ on a susceptible rat is proportional to the number of infected fleas host on rats per rat
$$ \lambda_{\text{rat}} =  \frac{\beta H_I}{R_L}, $$
where $R_L$ is the number of living rats in the node ($R_S + R_I + R_R$), and $\beta$ is a proportionality constant with units of inverse time. 

The equations that govern the rate of change of the rat compartments with respect to time $t$ are as follows:
$$
\begin{aligned}
\partial_t R_S &= -\frac{\beta H_I}{R_L}R_S,\\
\partial_t R_I &= +\frac{\beta H_I}{R_L}R_S - \gamma R_I - \delta R_I, \\
\partial_t R_R &= +\gamma R_I, \\
\partial_t R_D &= +\delta R_I, \\
\end{aligned}
$$
where $\gamma$ and $\delta$ are the rates of recovery and death for rats, respectively.

The equations for fleas are slightly more complicated. We assume fleas release themselves from a rat host with a given rate $\rho$. All fleas hosted on a rat that dies will release themselves. Fleas reattach themselves to a rat host at rate $\alpha$. However, they can reattach themselves to a neighbouring node instead of the one they are in with a probability that is proportional to the relative number of rats. Susceptible fleas hosted on a rat $H_S$ have a chance to become infected that is proportional to the chance they are hosted on an infected rat:
$$ \lambda_{\text{flea}} = \omega \frac{R_I}{R_L}.  $$

$$
\begin{aligned}
\partial_t F_S &= \frac{H_S}{R_L} \left(\rho (R_L - \partial_t R_D) + \partial_t R_D) - \alpha F_S, \\
\partial_t F_I &= \frac{H_I}{R_L} \left(\rho (R_L - \partial_t R_D) + \partial_t R_D) - \alpha F_I - \xi F_I, \\
\partial_t H_S &= -\frac{H_S}{R_L} \left(\rho (R_L - \partial_t R_D) - \omega \frac{R_I}{R_L}H_S + \alpha \frac{R_L}{R_{A}}F_S + \alpha \Delta \sum_m F_S^m \frac{R_L}{R_A^m}, \\
\partial_t H_I &= -\frac{H_I}{R_L} \left(\rho (R_L - \partial_t R_D) - \xi H_I + \alpha \frac{R_L^n}{R_{A}^n}F_I + \alpha \Delta \sum_m F_I^m \frac{R_L^n}{R_A^m}, \\
\end{aligned}
$$
where $m$ corresponds to a node neighbouring node $n$, and $R_A^n$ is the sum of living rats in all nodes connected to node $n$, including node $n$. 
This does not take into account that there is likely a strong correlation between if a flea is infected or not, and if the rat a flea is hosted on dies. If most rats die because they are infected, then fleas hosted on those rats are far more likely to be infected than fleas hosted on susceptible rats (that aren't dying). So this equation is wrong. It is possible that new compartments will be needed, or that a different basis for the compartments will be required.

Ambient birth and death rats for fleas and rats could be added. 

We later may introduce compartments to correspond with fleas hosted on humans. 
