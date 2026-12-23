"""Steady-state back-pressure boiler + CHP, heat-led. All input values are ASSUMED."""
import numpy as np
from iapws import IAPWS97 as W

p = dict(p_boil=2.0, T_boil=573.15, p_exh=0.4,      # MPa, K, MPa (absolute)
         eta_b=0.80, eta_is=0.65, eta_mg=0.92,
         H=12200.0,                                  # kJ/kg, wet biomass LHV
         r=0.70, T_cond=363.15, T_mw=303.15)         # return fraction, K, K

def solve(Q_heat, beta=0.0, **change):
    q = {**p, **change}                              # Q_heat in kW, beta = bypass fraction
    boil = W(P=q["p_boil"], T=q["T_boil"])
    h_is = W(P=q["p_exh"], s=boil.s).h
    h_exh = boil.h - q["eta_is"]*(boil.h - h_is)
    h_s = (1-beta)*h_exh + beta*boil.h               # header
    h_c = W(P=q["p_exh"], x=0).h                     # condensate leaving the load
    m_s = Q_heat/(h_s - h_c)
    m_t = (1-beta)*m_s
    P = q["eta_mg"]*m_t*(boil.h - h_exh)
    h_cr = W(P=0.101325, T=q["T_cond"]).h
    h_w = W(P=0.101325, T=q["T_mw"]).h
    h_fw = q["r"]*h_cr + (1-q["r"])*h_w
    E = m_s*(boil.h - h_fw)/q["eta_b"]
    m_b = E/q["H"]
    L = E + (1-q["r"])*m_s*h_w + q["r"]*m_s*h_cr - P - m_s*h_s
    L_check = (1-q["eta_b"])*E + P*(1/q["eta_mg"]-1)
    assert abs(L-L_check) < 1e-6
    return dict(h_boil=boil.h, h_exh=h_exh, h_s=h_s, h_c=h_c, h_fw=h_fw,
                m_s=m_s, m_b=m_b, E_fuel=E, P_CHP=P, L_CHP=L)

if __name__ == "__main__":
    for beta in (0.0, 0.5):
        print(beta, {k: round(float(v), 3) for k, v in solve(2500, beta).items()})
    rng = np.random.default_rng(1)
    s = [solve(2500, H=rng.normal(12200, 800), eta_b=rng.normal(0.80, 0.02)) for _ in range(1000)]
    print("m_b percentiles", np.percentile([x["m_b"] for x in s], [5, 50, 95]))
