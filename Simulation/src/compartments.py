"""
Compartment index registry for the rat-flea plague model.

Call setup(n_juvenile_stages, n_larval_stages) once after setting those
values in the notebook.  All index variables (RS, J_stages, etc.) are then
available as module attributes and can be imported into the notebook.
"""

# ── Module-level index globals (None until setup() is called) ─────────────────
RS = RI = RR = None
hSS = hES = hIS = None
hSI = hEI = hII = None
hSR = hER = hIR = None
FS = FE = FI = None
J_stages = None
L_stages = None
N_COMPS = None
N_JUVENILE_STAGES = N_LARVAL_STAGES = None
COMP = None


def setup(n_juvenile_stages, n_larval_stages):
    """
    Build all compartment index variables for the given Erlang stage counts.
    Must be called before importing indices or using any ODE functions.
    """
    global RS, RI, RR
    global hSS, hES, hIS, hSI, hEI, hII, hSR, hER, hIR
    global FS, FE, FI
    global J_stages
    global L_stages, N_COMPS
    global N_JUVENILE_STAGES, N_LARVAL_STAGES
    global COMP

    N_JUVENILE_STAGES = n_juvenile_stages
    N_LARVAL_STAGES   = n_larval_stages

    # Fixed blocks
    RS, RI, RR     = 0, 1, 2
    hSS, hES, hIS  = 3, 4, 5
    hSI, hEI, hII  = 6, 7, 8
    hSR, hER, hIR  = 9, 10, 11
    FS, FE, FI     = 12, 13, 14

    # Dynamic blocks (juveniles carry no fleas, so no juvenile flea-burden block)
    _next = 15
    J_stages          = list(range(_next, _next + n_juvenile_stages)); _next += n_juvenile_stages
    L_stages          = list(range(_next, _next + n_larval_stages));    _next += n_larval_stages
    N_COMPS           = _next

    # Build extractor dict (lambdas close over local copies of the index lists)
    _j = list(J_stages)
    _l = list(L_stages)
    COMP = {
        'R_S':   lambda s: s[RS],
        'R_I':   lambda s: s[RI],
        'R_R':   lambda s: s[RR],
        'H_SS':  lambda s: s[hSS] * s[RS],
        'H_ES':  lambda s: s[hES] * s[RS],
        'H_IS':  lambda s: s[hIS] * s[RS],
        'H_SI':  lambda s: s[hSI] * s[RI],
        'H_EI':  lambda s: s[hEI] * s[RI],
        'H_II':  lambda s: s[hII] * s[RI],
        'H_SR':  lambda s: s[hSR] * s[RR],
        'H_ER':  lambda s: s[hER] * s[RR],
        'H_IR':  lambda s: s[hIR] * s[RR],
        'F_S':   lambda s: s[FS],
        'F_E':   lambda s: s[FE],
        'F_I':   lambda s: s[FI],
        'J':     lambda s: sum(s[j] for j in _j),
        'L':     lambda s: sum(s[l] for l in _l),
    }
