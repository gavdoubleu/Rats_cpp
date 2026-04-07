#pragma once
#include "plague_rats/ode_params.h"

namespace plague_rats {

inline OdeParams no_seasonality_params() {
    OdeParams p;
    p.rat_birth_seasonality_amplitude             = 0.0f;
    p.flea_birth_seasonality_amplitude            = 0.0f;
    p.larval_competition_seasonality_amplitude    = 0.0f;
    p.rat_natural_death_seasonality_amplitude     = 0.0f;
    p.free_flea_death_seasonality_amplitude       = 0.0f;
    p.infectious_flea_death_seasonality_amplitude = 0.0f;
    p.larval_death_seasonality_amplitude          = 0.0f;
    return p;
}

}  // namespace plague_rats
