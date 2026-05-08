#pragma once

namespace plague_rats {

struct OdeParams {
    // ── Transmission ─────────────────────────────────────────────────────────
    float flea_bite_transmission_rate     = 0.70f;
    float flea_exposure_rate              = 0.30f;

    // ── Rat epidemic ─────────────────────────────────────────────────────────
    float rat_recovery_rate               = 0.015f;
    float rat_waning_immunity_rate        = 0.00737f;
    float rat_death_rate                  = 0.15f;
    float rat_birth_rate                  = 0.088f;
    float rat_natural_death_rate          = 0.007f;
    float rat_carrying_capacity           = 35.0f;
    float rat_maturation_rate             = 0.05f;

    // ── Flea on-host dynamics ─────────────────────────────────────────────────
    float flea_detachment_rate            = 2.00f;
    float flea_attachment_rate            = 0.50f;
    float infectious_flea_attachment_rate = 1.875f;
    float flea_attachment_half_saturation = 8.75f;
    float flea_progression_rate           = 0.25f;
    float infectious_flea_death_rate      = 0.10f;
    float flea_immune_response_rate       = 0.02f;

    // ── Free flea and larval dynamics ─────────────────────────────────────────
    float flea_birth_rate                 = 0.50f;
    float larval_maturation_rate          = 0.07f;
    float larval_death_rate               = 0.10f;
    float larval_competition_rate         = 0.50f;
    float fleas_per_rat                   = 10.0f;
    float free_flea_death_rate            = 0.014f;

    // ── Cross-node dispersal ─────────────────────────────────────────────────
    float modifier_cross_node             = 0.02f;

    // ── Human-to-flea coupling ────────────────────────────────────────────────
    // Rate at which bacteraemic human-hours drive FS → FE transitions.
    // Units: (person-hours/day)^-1 day^-1, calibrated externally.
    float human_flea_infection_rate       = 0.0f;

    // ── Seasonality: 1 + A*sin(2π*(t-phase)/365) ────────────────────────────
    float rat_birth_seasonality_amplitude              = 0.3f;
    float rat_birth_seasonality_phase                  = 0.0f;
    float flea_birth_seasonality_amplitude             = 0.3f;
    float flea_birth_seasonality_phase                 = 36.5f;
    float larval_competition_seasonality_amplitude     = 0.3f;
    float larval_competition_seasonality_phase         = 219.0f;
    float rat_natural_death_seasonality_amplitude      = 0.3f;
    float rat_natural_death_seasonality_phase          = 182.5f;
    float free_flea_death_seasonality_amplitude        = 0.3f;
    float free_flea_death_seasonality_phase            = 219.0f;
    float infectious_flea_death_seasonality_amplitude  = 0.0f;
    float infectious_flea_death_seasonality_phase      = 0.0f;
    float larval_death_seasonality_amplitude           = 0.0f;
    float larval_death_seasonality_phase               = 0.0f;
};

}  // namespace plague_rats
