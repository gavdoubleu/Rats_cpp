#include "plague_rats/ic_generator.h"
#include "plague_rats/compartments.h"
#include <cmath>
#include <cstring>
#include <stdexcept>

namespace plague_rats {

std::vector<float> generate_dfe_initial_state(int              n_nodes,
                                               const OdeParams& p,
                                               const IcConfig&  ic)
{
    std::vector<float> state(static_cast<size_t>(n_nodes) * N_COMPS, 0.0f);

    // ── Juvenile fraction from dR_S/dt = 0 at DFE ─────────────────────────
    //   J* / R_S* = d_nat / m   =>  jfrac = d_nat / (m + d_nat)
    const float jfrac        = p.rat_natural_death_rate
                             / (p.rat_maturation_rate + p.rat_natural_death_rate);
    const float juv_per_node  = ic.rats_per_node * jfrac;
    const float adult_per_node = ic.rats_per_node * (1.0f - jfrac);

    // ── Larval equilibrium L* from dL/dt = 0 (quadratic) ─────────────────
    //   0 = b_f*H - (m_L + d_L)*L - c_L * L^2 / (fleas_per_rat * R_L)
    //   => a*L^2 + b*L - c = 0
    const float H_init = ic.fleas_per_rat_init * ic.rats_per_node;
    const float a_coef = p.larval_competition_rate / (p.fleas_per_rat * ic.rats_per_node);
    const float b_coef = p.larval_maturation_rate + p.larval_death_rate;
    const float c_coef = p.flea_birth_rate * H_init;
    float L_star = 0.0f;
    if (a_coef > 0.0f) {
        const float disc = b_coef * b_coef + 4.0f * a_coef * c_coef;
        L_star = (-b_coef + std::sqrt(disc)) / (2.0f * a_coef);
    }
    if (L_star < 0.0f) L_star = 0.0f;

    for (int n = 0; n < n_nodes; ++n) {
        float* ns = &state[static_cast<size_t>(n) * N_COMPS];

        const float infected = (n == ic.seed_node)
                             ? adult_per_node * ic.seed_infected_frac
                             : 0.0f;

        ns[RS] = adult_per_node - infected;
        ns[RI] = infected;
        ns[RR] = 0.0f;

        // Juveniles distributed uniformly across sub-stages
        const float j_per_stage = juv_per_node / N_JUV;
        for (int i = 0; i < N_JUV;  ++i) ns[J_STAGE_0 + i] = j_per_stage;

        // Flea burdens: only susceptible class loaded initially
        ns[hSS] = ic.fleas_per_rat_init;
        ns[hSI] = ic.fleas_per_rat_init;
        ns[hSR] = ic.fleas_per_rat_init;
        ns[hSJ] = ic.fleas_per_rat_init;

        // Larvae distributed uniformly across sub-stages
        const float l_per_stage = L_star / N_LARV;
        for (int i = 0; i < N_LARV; ++i) ns[L_STAGE_0 + i] = l_per_stage;
    }

    return state;
}

}  // namespace plague_rats
