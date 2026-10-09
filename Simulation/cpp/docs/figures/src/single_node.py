"""Single-node Python port of compute_node_rhs (src/ode.cpp), no neighbours, no humans, no seasons.

Hosted fleas H_{f|x} are class totals; per-rat burden h = H / R is derived, guarded only for 0/0.
"""
import numpy as np
from scipy.integrate import solve_ivp

PARAMS = dict(
    flea_bite_transmission_rate=0.70, flea_exposure_rate=0.30, rat_recovery_rate=0.015,
    rat_waning_immunity_rate=0.00737, rat_death_rate=0.15, rat_birth_rate=0.088,
    rat_natural_death_rate=0.007, rat_carrying_capacity=35.0, rat_maturation_rate=0.05,
    flea_detachment_rate=2.0, flea_attachment_rate=0.5, infectious_flea_attachment_rate=1.875,
    flea_attachment_half_saturation=8.75, flea_progression_rate=0.25,
    infectious_flea_death_rate=0.10, flea_immune_response_rate=0.02, flea_birth_rate=0.5,
    larval_maturation_rate=0.07, larval_death_rate=0.10, larval_competition_rate=0.5,
    fleas_per_rat=10.0, free_flea_death_rate=0.014)
N_JUV, N_LARV = 1, 1
COMPARTMENT_NAMES = ["RS", "RI", "RR", "HSS", "HES", "HIS", "HSI", "HEI", "HII",
                     "HSR", "HER", "HIR", "FS", "FE", "FI"] \
    + [f"J{stage}" for stage in range(N_JUV)] + [f"L{stage}" for stage in range(N_LARV)]
INDEX = {name: position for position, name in enumerate(COMPARTMENT_NAMES)}
JUVENILE_START, LARVAL_START = INDEX["J0"], INDEX["L0"]
FLEA_CLASSES, RAT_CLASSES = "SEI", "SIR"
# Guards 0/0 when deriving per-rat flea burden for an empty class.
EMPTY_CLASS_GUARD = 1e-6


def rhs(time, state, params=PARAMS):
    value = lambda name: state[INDEX[name]]
    juveniles = state[JUVENILE_START:JUVENILE_START + N_JUV]
    larvae = state[LARVAL_START:LARVAL_START + N_LARV]
    rats = {rat: value("R" + rat) for rat in RAT_CLASSES}
    guarded_rats = {rat: max(count, EMPTY_CLASS_GUARD) for rat, count in rats.items()}
    hosted = {(flea, rat): value("H" + flea + rat) for flea in FLEA_CLASSES for rat in RAT_CLASSES}
    hosted_on_class = {rat: sum(hosted[flea, rat] for flea in FLEA_CLASSES) for rat in RAT_CLASSES}
    hosted_of_flea_class = {flea: sum(hosted[flea, rat] for rat in RAT_CLASSES) for flea in FLEA_CLASSES}

    adult_rats = sum(rats.values())   # juveniles carry no fleas
    living_rats = adult_rats + juveniles.sum()
    births = max(params["rat_birth_rate"] * (rats["S"] + rats["R"])
                 * (1 - living_rats / params["rat_carrying_capacity"]), 0.0)
    juvenile_stage_rate = N_JUV * params["rat_maturation_rate"]
    natural_death = params["rat_natural_death_rate"]

    # Per-capita class exit rates shared by rats and their fleas.
    infection_rate = params["flea_bite_transmission_rate"] * hosted["I", "S"] / guarded_rats["S"]
    exit_rate = {"S": infection_rate + natural_death,
                 "I": params["rat_recovery_rate"] + params["rat_death_rate"] + natural_death,
                 "R": params["rat_waning_immunity_rate"] + natural_death}
    # Rats leaving class x for class y carry fleas at rate H_{f|x} * transfer_rate[x].
    transfer_in = {"S": ("R", params["rat_waning_immunity_rate"]),
                   "I": ("S", infection_rate),
                   "R": ("I", params["rat_recovery_rate"])}
    detachment = {rat: params["flea_detachment_rate"] + params["flea_immune_response_rate"]
                  * hosted_on_class[rat] / guarded_rats[rat] for rat in RAT_CLASSES}
    # Flea-class progression out of each hosted flea class, and death of infectious fleas.
    flea_loss = {"S": params["flea_exposure_rate"], "E": params["flea_progression_rate"],
                 "I": params["infectious_flea_death_rate"]}
    flea_gain = {"S": None, "E": "S", "I": "E"}

    saturation_denominator = adult_rats + params["flea_attachment_half_saturation"]
    saturation = adult_rats / saturation_denominator
    attachment_rate = {"S": params["flea_attachment_rate"], "E": params["flea_attachment_rate"],
                       "I": params["infectious_flea_attachment_rate"]}
    attachment_flux = {flea: value("F" + flea) / saturation_denominator for flea in FLEA_CLASSES}

    derivative = np.zeros_like(state)
    derivative[INDEX["RS"]] = (-infection_rate * rats["S"] - natural_death * rats["S"]
                               + juvenile_stage_rate * juveniles[-1]
                               + params["rat_waning_immunity_rate"] * rats["R"])
    derivative[INDEX["RI"]] = infection_rate * rats["S"] - exit_rate["I"] * rats["I"]
    derivative[INDEX["RR"]] = params["rat_recovery_rate"] * rats["I"] - exit_rate["R"] * rats["R"]

    for rat in RAT_CLASSES:
        source_class, transfer_rate = transfer_in[rat]
        for flea in FLEA_CLASSES:
            # Exposure of hosted fleas only occurs on infected rats.
            progression_out = flea_loss[flea] if (flea != "S" or rat == "I") else 0.0
            progression_in = 0.0
            if flea_gain[flea] is not None and (flea_gain[flea] != "S" or rat == "I"):
                progression_in = flea_loss[flea_gain[flea]] * hosted[flea_gain[flea], rat]
            derivative[INDEX["H" + flea + rat]] = (
                -(detachment[rat] + progression_out + exit_rate[rat]) * hosted[flea, rat]
                + progression_in
                + transfer_rate * hosted[flea, source_class]
                + attachment_rate[flea] * attachment_flux[flea] * rats[rat])

    larval_emergence = N_LARV * params["larval_maturation_rate"] * larvae[-1]
    for flea in FLEA_CLASSES:
        derivative[INDEX["F" + flea]] = (
            (params["flea_detachment_rate"] + natural_death) * hosted_of_flea_class[flea]
            + params["rat_death_rate"] * hosted[flea, "I"]
            - attachment_rate[flea] * saturation * value("F" + flea))
    derivative[INDEX["FS"]] += larval_emergence - params["free_flea_death_rate"] * value("FS")
    derivative[INDEX["FE"]] -= (params["flea_progression_rate"] + params["free_flea_death_rate"]) * value("FE")
    derivative[INDEX["FI"]] += (params["flea_progression_rate"] * value("FE")
                                - params["infectious_flea_death_rate"] * value("FI"))

    for stage in range(N_JUV):
        inflow = births if stage == 0 else juvenile_stage_rate * juveniles[stage - 1]
        derivative[JUVENILE_START + stage] = inflow - (juvenile_stage_rate + natural_death) * juveniles[stage]
    larval_stage_rate = N_LARV * params["larval_maturation_rate"]
    larval_capacity = params["fleas_per_rat"] * max(living_rats, 1e-12)
    larval_death = params["larval_death_rate"] + params["larval_competition_rate"] * larvae.sum() / larval_capacity
    for stage in range(N_LARV):
        inflow = (params["flea_birth_rate"] * sum(hosted.values()) if stage == 0
                  else larval_stage_rate * larvae[stage - 1])
        derivative[LARVAL_START + stage] = inflow - (larval_stage_rate + larval_death) * larvae[stage]
    return derivative


def seed_infection(state, infected_rats):
    """Move `infected_rats` from RS to RI, carrying their share of each hosted S-rat flea total."""
    state = state.copy()
    moved_fraction = infected_rats / state[INDEX["RS"]]
    for flea in FLEA_CLASSES:
        moved_fleas = moved_fraction * state[INDEX["H" + flea + "S"]]
        state[INDEX["H" + flea + "S"]] -= moved_fleas
        state[INDEX["H" + flea + "I"]] += moved_fleas
    state[INDEX["RS"]] -= infected_rats
    state[INDEX["RI"]] += infected_rats
    return state


def run(t_end=120):
    state = np.zeros(len(COMPARTMENT_NAMES))
    juvenile_fraction = PARAMS["rat_natural_death_rate"] / (PARAMS["rat_maturation_rate"]
                                                            + PARAMS["rat_natural_death_rate"])
    state[INDEX["RS"]] = 25 * (1 - juvenile_fraction)
    state[JUVENILE_START:JUVENILE_START + N_JUV] = 25 * juvenile_fraction / N_JUV
    state[INDEX["HSS"]] = 4.0 * state[INDEX["RS"]]
    state[LARVAL_START] = 10.0
    # settle to disease-free equilibrium, transmission off so roundoff cannot seed an outbreak
    no_transmission = {**PARAMS, "flea_bite_transmission_rate": 0.0, "flea_exposure_rate": 0.0}
    state = solve_ivp(rhs, (0, 2000), state, method="LSODA", rtol=1e-8, args=(no_transmission,)).y[:, -1]
    state = seed_infection(state, 1.0)
    solution = solve_ivp(rhs, (0, t_end), state, method="LSODA", rtol=1e-8,
                         t_eval=np.linspace(0, t_end, 241))
    return solution, state


if __name__ == "__main__":
    solution, initial_state = run()
    for name in ("RS", "RI", "RR", "FS", "FI", "HSS"):
        print(name, np.round(solution.y[INDEX[name]][::20], 2))
    print("J", np.round(solution.y[JUVENILE_START][::20], 2))
