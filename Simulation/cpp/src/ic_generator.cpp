#include "plague_rats/ic_generator.h"
#include "plague_rats/compartments.h"
#include "plague_rats/state_io.h"
#include <yaml-cpp/yaml.h>
#include <cmath>
#include <stdexcept>

namespace plague_rats {

IcConfig load_ic_config(const std::string& yaml_path) {
    IcConfig ic;
    const YAML::Node root = YAML::LoadFile(yaml_path);
    if (root["rats_per_node"])      ic.rats_per_node      = root["rats_per_node"].as<float>();
    if (root["fleas_per_rat"])      ic.fleas_per_rat_init = root["fleas_per_rat"].as<float>();
    if (root["seed_infected_frac"]) ic.seed_infected_frac = root["seed_infected_frac"].as<float>();
    if (root["seed_compartments"]) {
        for (const auto& kv : root["seed_compartments"])
            ic.seed_overrides[compartment_index_from_name(kv.first.as<std::string>())]
                = kv.second.as<float>();
    }
    return ic;
}

std::vector<float> generate_dfe_initial_state(int              n_nodes,
                                               const OdeParams& p,
                                               const IcConfig&  ic)
{
    std::vector<float> state(static_cast<size_t>(n_nodes) * N_COMPS, 0.0f);

    // ── Juvenile fraction from dR_S/dt = 0 at DFE ─────────────────────────
    //   J* / R_S* = d_nat / m   =>  jfrac = d_nat / (m + d_nat)
    const float jfrac         = p.rat_natural_death_rate
                              / (p.rat_maturation_rate + p.rat_natural_death_rate);
    const float juv_per_node  = ic.rats_per_node * jfrac;
    const float adult_per_node = ic.rats_per_node * (1.0f - jfrac);

    // ── Larval equilibrium L* from dL/dt = 0 (quadratic) ─────────────────
    //   0 = b_f*H - (m_L + d_L)*L - c_L * L^2 / (fleas_per_rat * R_L)
    // Only adults host fleas.
    const float H_init = ic.fleas_per_rat_init * adult_per_node;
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
        for (int i = 0; i < N_JUV; ++i) ns[J_STAGE_0 + i] = j_per_stage;

        // Larvae distributed uniformly across sub-stages
        const float l_per_stage = L_star / N_LARV;
        for (int i = 0; i < N_LARV; ++i) ns[L_STAGE_0 + i] = l_per_stage;

        // Apply seed_overrides. If RI or RR are overridden without RS,
        // adjust RS to conserve total adult count.
        const bool apply_overrides = (n == ic.seed_node && !ic.seed_overrides.empty());
        if (apply_overrides) {
            const bool has_ri = ic.seed_overrides.count(RI);
            const bool has_rr = ic.seed_overrides.count(RR);
            const bool has_rs = ic.seed_overrides.count(RS);
            if ((has_ri || has_rr) && !has_rs) {
                const float ri_new = has_ri ? ic.seed_overrides.at(RI) : ns[RI];
                const float rr_new = has_rr ? ic.seed_overrides.at(RR) : ns[RR];
                ns[RS] = (ns[RS] + ns[RI] + ns[RR]) - ri_new - rr_new;
            }
            for (const auto& [idx, val] : ic.seed_overrides)
                ns[idx] = val;
        }

        // Hosted susceptible fleas: class totals from final rat counts, so
        // rat overrides above carry their fleas. An HXY override is itself a
        // total and wins.
        const auto set_hosted_total = [&](int hosted_idx, int rat_idx) {
            if (apply_overrides && ic.seed_overrides.count(hosted_idx)) return;
            ns[hosted_idx] = ic.fleas_per_rat_init * ns[rat_idx];
        };
        set_hosted_total(HSS, RS);
        set_hosted_total(HSI, RI);
        set_hosted_total(HSR, RR);
    }

    return state;
}

}  // namespace plague_rats
