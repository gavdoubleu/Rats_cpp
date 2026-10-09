"""Single-node Python port of compute_node_rhs (src/ode.cpp), no neighbours, no humans."""
import numpy as np
from scipy.integrate import solve_ivp

P = dict(beta=0.70, lam=0.30, gamma=0.015, omega=0.00737, alpha=0.15, b=0.088, mu=0.007,
         K=35.0, m=0.05, rho=2.0, a=0.5, a_i=1.875, A_half=8.75, sigma=0.25, d_fi=0.10,
         c=0.02, f=0.5, m_l=0.07, d_l=0.10, c_l=0.5, k=10.0, d_f=0.014)
N_JUV, N_LARV = 1, 1
names = ["RS", "RI", "RR", "HSS", "HES", "HIS", "HSI", "HEI", "HII", "HSR", "HER", "HIR",
         "FS", "FE", "FI"] + [f"J{i}" for i in range(N_JUV)] + [f"L{i}" for i in range(N_LARV)]
ix = {n: i for i, n in enumerate(names)}
J0, L0 = ix["J0"], ix["L0"]


def rhs(t, y, p=P):
    s = lambda k: y[ix[k]]
    J = y[J0:J0 + N_JUV]; Jt = J.sum()
    L = y[L0:L0 + N_LARV]; Lt = L.sum()
    RS, RI, RR = s("RS"), s("RI"), s("RR")
    N = RS + RI + RR + Jt
    births = max(p["b"] * (RS + RR) * (1 - N / p["K"]), 0.0)
    foi_adult = p["beta"] * s("HIS") * RS
    stage = N_JUV * p["m"]
    inf_dil = 0.0 if RI < 1 else foi_adult / RI
    rec_dil = p["gamma"] * RI / max(RR, 1)
    mat_dil = stage * J[-1] / max(RS, 1)
    wan_dil = p["omega"] * RR / max(RS, 1)
    rho = lambda a, b_, c: p["rho"] + p["c"] * (s(a) + s(b_) + s(c))
    rs, ri, rr = rho("HSS", "HES", "HIS"), rho("HSI", "HEI", "HII"), rho("HSR", "HER", "HIR")
    hosted = (s("HSS") + s("HES") + s("HIS")) * RS + (s("HSI") + s("HEI") + s("HII")) * RI \
        + (s("HSR") + s("HER") + s("HIR")) * RR
    lcap = p["k"] * max(N, 1e-12)
    d_l = p["d_l"] + p["c_l"] * Lt / lcap
    A = RS + RI + RR   # juveniles carry no fleas
    sat = A / (A + p["A_half"])
    att_s, att_i = p["a"] * sat, p["a_i"] * sat
    flux = lambda k: s(k) / (A + p["A_half"])
    aS, aE, aI = flux("FS"), flux("FE"), flux("FI")
    det = lambda x: s("h" + x + "S") * RS + s("h" + x + "I") * RI + s("h" + x + "R") * RR
    emerge = N_LARV * p["m_l"] * L[-1]
    d = np.zeros_like(y)
    d[ix["RS"]] = -foi_adult - p["mu"] * RS + stage * J[-1] + p["omega"] * RR
    d[ix["RI"]] = foi_adult - (p["gamma"] + p["alpha"] + p["mu"]) * RI
    d[ix["RR"]] = p["gamma"] * RI - (p["mu"] + p["omega"]) * RR
    g = lambda k: s(k)
    d[ix["HSS"]] = -rs * g("HSS") - mat_dil * g("HSS") + wan_dil * (g("HSR") - g("HSS")) + p["a"] * aS
    d[ix["HES"]] = -(rs + p["sigma"]) * g("HES") - mat_dil * g("HES") + wan_dil * (g("HER") - g("HES")) + p["a"] * aE
    d[ix["HIS"]] = -(rs + p["d_fi"]) * g("HIS") + p["sigma"] * g("HES") - mat_dil * g("HIS") + wan_dil * (g("HIR") - g("HIS")) + p["a_i"] * aI
    d[ix["HSI"]] = -(ri + p["lam"]) * g("HSI") + inf_dil * (g("HSS") - g("HSI")) + p["a"] * aS
    d[ix["HEI"]] = -(ri + p["sigma"]) * g("HEI") + p["lam"] * g("HSI") + inf_dil * (g("HES") - g("HEI")) + p["a"] * aE
    d[ix["HII"]] = -(ri + p["d_fi"]) * g("HII") + p["sigma"] * g("HEI") + inf_dil * (g("HIS") - g("HII")) + p["a_i"] * aI
    d[ix["HSR"]] = -rr * g("HSR") + rec_dil * (g("HSI") - g("HSR")) + p["a"] * aS
    d[ix["HER"]] = -(rr + p["sigma"]) * g("HER") + rec_dil * (g("HEI") - g("HER")) + p["a"] * aE
    d[ix["HIR"]] = -(rr + p["d_fi"]) * g("HIR") + p["sigma"] * g("HER") + rec_dil * (g("HII") - g("HIR")) + p["a_i"] * aI
    for x, ff in (("S", "FS"), ("E", "FE"), ("I", "FI")):
        base = p["rho"] * det(x) + p["alpha"] * g("h" + x + "I") * RI + p["mu"] * det(x)
        d[ix[ff]] = base
    d[ix["FS"]] += emerge - (att_s + p["d_f"]) * g("FS")
    d[ix["FE"]] += -(p["sigma"] + att_s + p["d_f"]) * g("FE")
    d[ix["FI"]] += p["sigma"] * g("FE") - (att_i + p["d_fi"]) * g("FI")
    for i in range(N_JUV):
        inflow = births if i == 0 else stage * J[i - 1]
        d[J0 + i] = inflow - (stage + p["mu"]) * J[i]
    ls = N_LARV * p["m_l"]
    for i in range(N_LARV):
        inflow = p["f"] * hosted if i == 0 else ls * L[i - 1]
        d[L0 + i] = inflow - (ls + d_l) * L[i]
    return d


def run(t_end=120):
    y = np.zeros(len(names))
    jfrac = P["mu"] / (P["m"] + P["mu"])
    y[ix["RS"]] = 25 * (1 - jfrac); y[J0:J0 + N_JUV] = 25 * jfrac / N_JUV
    y[ix["HSS"]] = 4.0
    y[L0] = 10.0
    # settle to disease-free equilibrium, transmission off so roundoff cannot seed an outbreak
    no_transmission = {**P, "beta": 0.0, "lam": 0.0}
    y = solve_ivp(rhs, (0, 2000), y, method="LSODA", rtol=1e-8, args=(no_transmission,)).y[:, -1]
    y[ix["RS"]] -= 1.0; y[ix["RI"]] = 1.0; y[ix["HSI"]] = y[ix["HSS"]]
    sol = solve_ivp(rhs, (0, t_end), y, method="LSODA", rtol=1e-8, t_eval=np.linspace(0, t_end, 241))
    return sol, y


if __name__ == "__main__":
    sol, y0 = run()
    for k in ("RS", "RI", "RR", "FS", "FI", "HSS"):
        print(k, np.round(sol.y[ix[k]][::20], 2))
    print("J", np.round(sol.y[J0][::20], 2))
