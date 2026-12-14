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

    // ── Seasonality: 1 + A*sin(2π*(t-phase)/365), t = days since the run ────
    // start, not the calendar day-of-year: phases are relative to the run's
    // first day. Under JUNE2 that is the simulation's start date (the plague
    // template's phases are set for 1 June). These defaults assume a run that
    // starts on 1 Jan: birth-driven rates peak at the summer solstice (day
    // 172, phase = 80.75); death-driven rates peak at the winter solstice
    // (day 355, phase = 263.75). peak day = phase + 91.25 (mod 365).
    float rat_birth_seasonality_amplitude              = 0.3f;
    float rat_birth_seasonality_phase                  = 80.75f;
    float flea_birth_seasonality_amplitude             = 0.3f;
    float flea_birth_seasonality_phase                 = 80.75f;
    float larval_competition_seasonality_amplitude     = 0.3f;
    float larval_competition_seasonality_phase         = 80.75f;
    float rat_natural_death_seasonality_amplitude      = 0.3f;
    float rat_natural_death_seasonality_phase          = 263.75f;
    float free_flea_death_seasonality_amplitude        = 0.3f;
    float free_flea_death_seasonality_phase            = 263.75f;
    float infectious_flea_death_seasonality_amplitude  = 0.3f;
    float infectious_flea_death_seasonality_phase      = 263.75f;
    float larval_death_seasonality_amplitude           = 0.3f;
    float larval_death_seasonality_phase               = 263.75f;
};

}  // namespace plague_rats
