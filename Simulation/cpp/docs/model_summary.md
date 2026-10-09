# Modelling rats, fleas, and plague

Bubonic plague is a disease of rats long before it is a disease of people. The bacterium lives in the rat's blood, fleas pick it up when they feed, and a flea that loses its rat goes looking for another meal. Sometimes that meal is a human. This model follows those three players --- rats, fleas, and the humans they bite --- across a map of a medieval town. It tracks how many of each sit in each state, and how fast they move between states, day by day.

## Key principles of the model
The goal of the model is to plausibly mimic how Yersinia pestis can spread through multiple neighbouring rat colonies via fleas. It needs to recreate several aspects on plausible timescales:
- Recovery of the rat and flea populations after a plague wave has passed.
- Movement of plague from one rat/flea area to another.
- Increased movement of fleas onto humans after the death of rats.
- Disease dies out if the number of infected rats/fleas is sufficiently small.
- 


The map is split into many small places, which we call nodes. Each node holds its own population of rats and fleas, roughly 25 to 35 adult rats when nothing is wrong. These nodes represent a single rat colony or family unit living in close proximity. Rats and fleas can then be split into compartments representing rats and fleas with shared characteristics (susceptible, infected, recovering, feeding, free, etc) similar to the well known SEIR compartmental model for infectious disease. It should be noted that all numbers quoted below are estimated numbers based on rat behaviour - they can easily be altered. 

![How rats, fleas, and people are linked](figures/compartments.svg)

## The rats

We sort adult rats into three groups: susceptible rats ($S$) that have never met the disease, infected rats ($I$) that carry it, and recovered rats ($R$) that survived and are immune for a while. Juvenile rats ($J$) sit in their own group until they grow up. The adults change as follows:

$$\begin{aligned}
\frac{dS}{dt} &= \underbrace{m\,J}_{\text{grow up}} - \underbrace{\beta\, h_I\, S}_{\text{bitten}} - \underbrace{\mu\, S}_{\text{old age}} + \underbrace{\omega\, R}_{\text{immunity fades}},\\
\frac{dI}{dt} &= \beta\, h_I\, S - (\gamma + \alpha + \mu)\, I, \qquad \\
\frac{dR}{dt} &= \gamma\, I - (\mu + \omega)\, R .
$$

Here $h_I$ is the average number of infectious fleas riding on one healthy rat, and $\beta = 0.7$ is the chance per day that one such flea passes on the disease. A rat carrying two infectious fleas therefore has roughly a $1 - \exp\left(-2\times 0.7\right)$, or 75%, chance of catching plague within a day. Once ill, the rat's fate is grim. It dies of plague at $\alpha = 0.15$ per day, recovers at $\gamma = 0.015$. All rats die of old age or something else at $\mu = 0.007$. Comparing these rates gives the odds directly: 87% of infected rats die of plague, 9% recover and 4% die of something else before recovery. Survivors keep their immunity for about 136 days ($\omega = 0.0074$), but can still die of something else.

![What happens to 100 sick rats](figures/rat_fate.svg)


### New rats
New rats are born only to healthy adults $S$ or $R$, at a rate that slows as the node fills up towards its 'capacity' $K$:

$$
\text{births} = b\,(S + R)\left(1 - \frac{N}{K}\right),
$$

where $N$ counts every living rat and $K = 35$ is the most rats a node can feed. With $b = 0.088$, a node well below capacity adds close to one pup per eleven adults each day. Pups take about 20 days to mature. This simple logistic model is designed to moderate the population of rats according to some estimated `carrying capacity` $K$.

Growing juvenile rats can be split into several 'stages', known as Erlang stages. With a single stage, some pups would grow up overnight and others would take months. The model can instead pass them through several equal stages in turn, so most mature close to the 20 day mark.

![Time to adulthood with one stage versus four](figures/erlang_stages.svg)

## The fleas

Fleas lead a double life. Some ride on rats, and some wander free somewhere in the rat colony's territory, waiting for the next blood meal. Each flea is also in one of three disease states: clean ($S$), exposed ($E$), meaning it has swallowed bacteria that have not yet multiplied to block its gut and become infectious, or infectious ($I$). We count fleas on rats as an average load per rat, $h$, for each kind of adult rat (susceptible, infected, recovered). Free fleas, $F$, we count as a total per node.

Juvenile rats carry no fleas. They are never bitten, so never infected, and join the susceptible adults flea-free when they grow up, which thins out the average flea load $h$ on susceptible rats. This is a deliberate test of a hypothesis: in an earlier version fleas, including infectious ones, attached to juveniles straight away, and after an outbreak a small tail of infected rats (about 0.3--0.9 rats from day 90 to day 200+) lingered instead of dying out. Removing juvenile flea hosting tests whether that immediate seeding of young rats sustained the tail.

Every number below is a rate per day, so a rate of 0.05 means about 5% of a group changes state each day, or that the average wait is 1/0.05 = 20 days. A clean flea feeding on an infected rat becomes exposed at $\lambda = 0.3$ per day. About four days later ($\sigma = 0.25$) the bacteria block its gut and it becomes infectious. A blocked flea is starving, so it bites more often and seeks new hosts nearly four times faster than a clean one (1.875 against 0.5 per day). It also dies sooner, within about ten days.

Fleas drop off their host at a base rate $\rho = 2$ per day, plus extra when the rat is crowded with them, since a rat grooms harder the more it itches:

$$
\rho_{\text{eff}} = \rho + c\,h_{\text{total}}, \qquad c = 0.02 .
$$

Free fleas climb back onto rats at a rate that depends on how many rats are accessible $A$:

$$
\text{attachment rate to rats} = a\,\frac{A}{A + A_{1/2}},
$$
where $A_{1/2}$ is a constant that determines how quickly the rate of attachement increases from zero - with no rats nearby - towards its maximum value of $a$. In other words the attachment rate goes to zero gracefully when there are no rats around, but is capped when rat numbers are plentiful. If $A_{1/2} = 8$, then with 8 rats nearby, a free flea finds a new rat host at half its top rate. The rest of the time it waits, and off the host a flea can survive for around 70 days.

![How quickly a free flea finds a rat](figures/attachment_curve.svg)

## How the pieces couple together

The heart of the model lies in the links between compartments, and four of them drive an outbreak.

The first link runs from fleas to rats. Infectious fleas on a healthy rat can make it ill, through the term $\beta h_{IS}$. I.e. the rate at which healthy rats turn into infected rats depends on a constant $\beta$ and the proportion of infected fleas hosted on susceptible rats $h_{IS}$. 

The second runs from rats back to fleas. Susceptible fleas riding an infectious rat become exposed, so infection flows back into the flea population. There is a rate at which susceptible fleas hosted on infected rats $h_{SI}$ transform into exposed free fleas $F_E$. 

The third is the dead rat. When an infected rat dies, every flea it carried falls into the free pool at once:

$$
\text{fleas released by plague deaths} = \alpha\, h^{(I)}\, I ,
$$

where $h^{(I)}$ is the flea load on one infected rat.

As plague kills off the rats, the free pool fills with hungry, often infectious fleas while the number of hosts falls. The attachment term above then slows, so fleas pile up in the nests with nowhere to go. All the while, there is a small rate at which free fleas attach to humans. The build up of free infectious flea numbers leads to a large force of infection on humans.

The fourth link is bookkeeping, but it matters. When a rat changes group, e.g. by falling ill or recovering, its fleas move with it. The model tracks this by shifting each flea load towards that of the group the rat came from, in proportion to how many rats crossed over. A juvenile growing up brings no fleas, so it only dilutes the load on susceptible rats. 

The figure below shows this in a single nest of about 31 rats after one sick rat arrives. The sick rat carries 2.5 infectious fleas, about the load on each healthy rat. Within 40 days about four rats in five have gone, and free infectious fleas peak at around 14 on day 35. The small step near day 41 is the model rounding down: once a rat-compartment falls below half a rat, it counts as gone, and its fleas drop off. The run uses the medieval parameters with slower flea detachment (0.5 a day) and a larger larval capacity (35 per rat), which give about 2.5 fleas per rat before plague arrives; with the medieval values the load is about 0.5 per rat and a lone nest cannot sustain plague. This rounding down enables populations of rats/fleas to fully die off, rather than become unrealistically small and reemerge later.

![When the rats die, the fleas go looking](figures/dead_rat_cascade.svg)

## Breeding fleas

Fleas on rats lay eggs at $f = 0.5$ per flea per day. Larvae take about two weeks to become adults, and they too can pass through several erlang stages. They die at a base rate of 0.1 per day plus a crowding term:

$$
d_L = d_0 + c_L\,\frac{L}{k\,N}, \qquad k = 10 .
$$

The nest can support about ten larvae per rat. Beyond that, larvae compete for food and die off. New adult fleas join the free pool, clean.

## Seasons

Rats and fleas breed in summer and die in winter. Seven of the rates above rise and fall over the year:

$$
\text{rate}(t) = \text{rate}_0\left[1 + A\,\sin\!\left(\frac{2\pi\,(t - \phi)}{365}\right)\right],
$$

with $A = 0.3$, a swing of 30% either side of the average. Birth rates peak at midsummer (day 172), and death rates peak at midwinter (day 355).

![Seasonal birth and death multipliers](figures/seasonality.svg)

## Moving between places

Rats and fleas do not live in sealed boxes. Each node is linked to its neighbours, forming a network of rat nodes in space. The simple approximation is that rats do not change nodes, but a flea may leave the rat from one nodes and reattach to a rat from a different node. It can be thought of as the territories of neighbouring rat colonies overlapping, so a flea may detatch from a rat at the border of the territory and reattach on a rat that will return to the neighbouring colony. Free fleas reach rats next door with a small weight, $\epsilon$:

$$
A_n = H_n + \epsilon \sum_{m\,\in\,\text{neighbours}} H_m ,
$$

where $H = S + I + R$ counts the adult rats, the only flea hosts. Juveniles still count towards $N$ for births and larval crowding.

Free fleas from neighbouring nodes also attach to node $n$'s rats with that same weight. With $\epsilon = 0.02$, a rat next door counts as one fiftieth of a rat at home. That is enough for plague to creep slowly from node to node.

![Fleas can reach the rats next door](figures/network.svg)

## Humans

The rat model runs alongside a separate agent-based model of the human population (JUNE). At each step it hands over the number of free infectious fleas at every node, which sets how likely people there are to be bitten and contributes to a force of infection on humans. In return, the human model passes back a pressure $p$ from infectious people, which turns clean free fleas into exposed ones:

$$
F_S \xrightarrow{\;p\,F_S\;} F_E .
$$

In a small town only a handful of people are ill at a time, so this step can be drawn at random each day (a Poisson draw) rather than smoothed out. On a quiet day, then, no flea at all may catch plague from a person, just as in real life.

## Figures

The figures were made before juvenile flea hosting was removed, so their numbers differ slightly from the current model.

All figures are SVG files in `figures/`, built by `figures/src/gen_figures.py` and `figures/src/gen_diagrams.py`; run both with the output folder as the only argument. The outbreak figure is real output from `build/plague_rats_cpp`, run by `figures/src/run_cpp.py` on a single node with no neighbours, people or seasons, and with the same rounding-down rule as the medieval run. Each figure switches to dark colours when the reader's system is in dark mode.
