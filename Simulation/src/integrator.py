"""RK4 integrator for the rat-flea plague model."""
import numpy as np
from src.ode import dydt


def rk4_step(state, params, adj, dt, t=0.0):
    slope_1 = dydt(state,                    params, adj, t)
    slope_2 = dydt(state + 0.5*dt * slope_1, params, adj, t + 0.5*dt)
    slope_3 = dydt(state + 0.5*dt * slope_2, params, adj, t + 0.5*dt)
    slope_4 = dydt(state +     dt * slope_3, params, adj, t + dt)
    netslope = (slope_1 + 2*slope_2 + 2*slope_3 + slope_4)
    newstate = state + (dt / 6.0) * netslope
    return newstate
