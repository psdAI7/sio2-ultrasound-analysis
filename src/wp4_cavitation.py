"""WP4 - Single-bubble dynamics: Rayleigh-Plesset family (Keller-Miksis form).

Keller-Miksis equation (Rayleigh-Plesset with first-order liquid compressibility):
 (1 - U/c) R U' + 3/2 (1 - U/(3c)) U^2 = (1 + U/c)(p_L - p_inf)/rho + R/(rho c) dp_L/dt
 p_L   = p_B - 2 sigma/R - 4 mu U/R
 p_inf = P0 - Pa sin(2 pi f t)

Bubble content p_B:
 growth phase (until the first large maximum R_max): vapour at its equilibrium
   pressure p_v plus polytropic gas, p_B = p_v + p_g0 (R0/R)^(3 kappa)
 collapse phase: the vapour present at R_max cannot condense during the very fast
   collapse and is compressed with the gas ("vapour trapping", Toegel et al. 2000):
   p_B = p_v (R_max/R)^(3 kappa_v) + p_g0 (R0/R)^(3 kappa)

Assumptions (Online Resource 1): spherical bubble, uniform interior, polytropic
exponents kappa = 1.4 (gas) and kappa_v = 1.3 (vapour), no heat/mass transfer during
collapse, no chemistry. Results are used for TRENDS between cases, not absolute values.
"""
import csv
import numpy as np
from scipy.integrate import solve_ivp
from common import *  # noqa: F401,F403

P0 = 101325.0
KAPPA, KAPPA_V = 1.4, 1.3
R0 = 5e-6          # m, initial nucleus radius (assumed)
F0 = 20e3          # Hz, nominal probe frequency
PA0 = 150e3        # Pa, assumed acoustic pressure amplitude
T0 = 298.15
T_MAX_CYCLES = 3


def load_liquids():
    liq = {}
    with open(DATA / "solvent_properties.csv") as f:
        for line in f:
            if line.startswith("#") or line.startswith("name"):
                continue
            n, rho, mu, sig, pv, c, a = line.strip().split(",")
            liq[n] = dict(rho=float(rho), mu=float(mu), sigma=float(sig), pv=float(pv), c=float(c), assumed=a == "yes")
    return liq


def _rhs(p, f, pa, stage, rmax):
    rho, mu, sig, pv, c = p["rho"], p["mu"], p["sigma"], p["pv"], p["c"]
    pg0 = P0 + 2 * sig / R0 - pv
    w = 2 * np.pi * f

    def rhs(t, y):
        x, U = y
        R = R0 * np.exp(x)
        pg = pg0 * (R0 / R) ** (3 * KAPPA)
        if stage == 1:
            pvap, dpvap = pv, 0.0
        else:
            pvap = pv * (rmax / R) ** (3 * KAPPA_V); dpvap = -3 * KAPPA_V * pvap * U / R
        pL = pvap + pg - 2 * sig / R - 4 * mu * U / R
        pinf = P0 - pa * np.sin(w * t)
        D = dpvap - 3 * KAPPA * pg * U / R + 2 * sig * U / R ** 2 + 4 * mu * U ** 2 / R ** 2
        A = (1 - U / c) * R + 4 * mu / (rho * c)
        B = (1 + U / c) * (pL - pinf) / rho + R / (rho * c) * D - 1.5 * (1 - U / (3 * c)) * U ** 2
        return [U / R, B / A]
    return rhs


def simulate(p, f=F0, pa=PA0, pv=None):
    """Integrate growth until the first maximum above 2 R0, then the trapped-vapour collapse."""
    p = dict(p) if pv is None else {**p, "pv": pv}
    t_end = T_MAX_CYCLES / f

    def peak(t, y):
        return y[1]
    peak.direction = -1; peak.terminal = True

    t_all, R_all, U_all = [], [], []
    y0, t0 = [0.0, 0.0], 0.0
    while True:  # stage 1, restart past small maxima
        s = solve_ivp(_rhs(p, f, pa, 1, None), (t0, t_end), y0, method="LSODA", rtol=1e-8, atol=[1e-9, 1e-6], events=peak)
        t_all.append(s.t); R_all.append(R0 * np.exp(s.y[0])); U_all.append(s.y[1])
        if s.status == 1 and s.t_events[0].size:
            te, ye = s.t_events[0][0], s.y_events[0][0]
            if R0 * np.exp(ye[0]) > 2 * R0:
                break
            t0, y0 = te + 1e-12, [ye[0], -1e-9]
            continue
        return None  # no inertial growth within the simulated window
    rmax = R0 * np.exp(ye[0])

    def rebound(t, y):
        return y[1]
    rebound.direction = 1; rebound.terminal = True
    s2 = solve_ivp(_rhs(p, f, pa, 2, rmax), (te, t_end), [ye[0], -1e-9], method="LSODA", rtol=1e-9, atol=[1e-10, 1e-6], events=rebound)
    R2, U2 = R0 * np.exp(s2.y[0]), s2.y[1]
    t_all.append(s2.t); R_all.append(R2); U_all.append(U2)
    rmin = R2.min()
    vapour_frac = p["pv"] / (p["pv"] + (P0 + 2 * p["sigma"] / R0 - p["pv"]) * (R0 / rmax) ** (3 * KAPPA))
    kmix = vapour_frac * KAPPA_V + (1 - vapour_frac) * KAPPA
    m = dict(R_max_um=rmax * 1e6, R_min_um=rmin * 1e6, collapse_ratio=rmax / rmin,
             U_collapse_max=float(np.max(-U2)), mach=float(np.max(-U2)) / p["c"],
             T_peak_K=T0 * (rmax / rmin) ** (3 * (kmix - 1)), vapour_fraction_at_Rmax=vapour_frac,
             t_collapse_us=(s2.t[-1] - te) * 1e6)
    return np.concatenate(t_all), np.concatenate(R_all), np.concatenate(U_all), m


def main():
    liq = load_liquids()
    rows, traces = [], {}
    for name, p in liq.items():
        t, R, U, m = simulate(p)
        traces[name] = (t, R, U); rows.append(dict(case=name, **p, **m))
        print(f"{name:17s} Rmax {m['R_max_um']:6.1f} um, Rmin {m['R_min_um']:.3f} um, ratio {m['collapse_ratio']:6.1f}, "
              f"U {m['U_collapse_max']:5.0f} m/s (Ma {m['mach']:.2f}), vapour {m['vapour_fraction_at_Rmax']:.2f}, T~{m['T_peak_K']:.0f} K")
    eth = liq["ethanol"]; pv_cases = {}
    for fac in (0.5, 1, 2):
        t, R, U, m = simulate(eth, pv=eth["pv"] * fac)
        pv_cases[fac] = (t, R, U, m); rows.append(dict(case=f"ethanol_pv_x{fac}", **{**eth, "pv": eth["pv"] * fac}, **m))
        print(f"ethanol pv x{fac}: Rmax {m['R_max_um']:.1f} um, ratio {m['collapse_ratio']:.1f}, U {m['U_collapse_max']:.0f} m/s, T~{m['T_peak_K']:.0f} K")
    mix = liq["reaction_mixture"]
    for pv in (6000, 8000):
        *_, m = simulate(mix, pv=pv); rows.append(dict(case=f"mixture_pv_{pv // 1000}kPa", **{**mix, "pv": pv}, **m))
        print(f"mixture pv {pv} Pa: ratio {m['collapse_ratio']:.1f}, T~{m['T_peak_K']:.0f} K")
    pv_sweep = np.linspace(1500, 24000, 16)
    sweep_pv = {n: [simulate(liq[n], pv=pv)[3] for pv in pv_sweep] for n in ("water", "ethanol")}
    freqs = np.array([20, 30, 40, 60, 80, 100]) * 1e3
    pas = np.linspace(120e3, 300e3, 10)
    sweep_f, sweep_pa = {}, {}
    for n in ("water", "ethanol", "reaction_mixture"):
        sweep_f[n] = [(r[3] if (r := simulate(liq[n], f=f)) else None) for f in freqs]
        sweep_pa[n] = [(r[3] if (r := simulate(liq[n], pa=pa)) else None) for pa in pas]
    keys = ["case", "rho", "mu", "sigma", "pv", "c", "assumed", "R_max_um", "R_min_um", "collapse_ratio", "U_collapse_max", "mach", "vapour_fraction_at_Rmax", "T_peak_K", "t_collapse_us"]
    with open(OUT / "wp4_cavitation.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); [w.writerow({k: r[k] for k in keys}) for r in rows]
    figures(liq, traces, pv_cases, pv_sweep, sweep_pv, freqs, sweep_f, pas, sweep_pa)
    return rows


def figures(liq, traces, pv_cases, pv_sweep, sweep_pv, freqs, sweep_f, pas, sweep_pa):
    cols = {"water": C1, "ethanol": C2, "methanol": C4, "isopropanol": C3, "reaction_mixture": "k"}
    names = {"water": "Water", "ethanol": "Ethanol", "methanol": "Methanol", "isopropanol": "Isopropanol", "reaction_mixture": "Reaction mixture (assumed)"}
    fig, axs = plt.subplots(1, 3, figsize=(174 * MM, 58 * MM))
    for n, (t, R, U) in traces.items():
        ls = "--" if n == "reaction_mixture" else "-"
        axs[0].plot(t * 1e6, R * 1e6, color=cols[n], lw=0.9, ls=ls, label=names[n])
    axs[0].set_xlabel("Time (µs)"); axs[0].set_ylabel("Bubble radius (µm)"); axs[0].legend(fontsize=6)
    ns = list(traces)
    m_all = [simulate(liq[n])[3] for n in ns]
    x = np.arange(len(ns))
    axs[1].bar(x, [m["collapse_ratio"] for m in m_all], color=[cols[n] for n in ns])
    axs[1].set_xticks(x, ["Water", "EtOH", "MeOH", "IPA", "Mix"]); axs[1].set_ylabel("Collapse ratio R$_{max}$/R$_{min}$")
    axs[2].bar(x, [m["T_peak_K"] for m in m_all], color=[cols[n] for n in ns])
    axs[2].set_xticks(x, ["Water", "EtOH", "MeOH", "IPA", "Mix"]); axs[2].set_ylabel("Indicative peak temperature (K)")
    for a, l in zip(axs, "abc"): label(a, f"({l})")
    fig.tight_layout(); save(fig, "SI1_Fig1_solvents")

    fig, axs = plt.subplots(1, 2, figsize=(174 * MM, 62 * MM))
    for fac, c in zip((0.5, 1, 2), (C1, "k", C2)):
        t, R, U, m = pv_cases[fac]
        axs[0].plot(t * 1e6, R * 1e6, color=c, lw=0.9, label=f"p$_v$ × {fac} ({liq['ethanol']['pv'] * fac / 1000:.1f} kPa)")
    axs[0].set_xlabel("Time (µs)"); axs[0].set_ylabel("Bubble radius (µm), ethanol"); axs[0].legend(fontsize=7)
    a2 = axs[1]
    for n in ("water", "ethanol"):
        a2.plot(pv_sweep / 1000, [m["T_peak_K"] for m in sweep_pv[n]], "o-", ms=2.5, color=cols[n], label=f"{names[n]} properties")
    a2.set_yscale("log"); a2.set_xlabel("Vapour pressure (kPa)"); a2.set_ylabel("Indicative peak temperature (K)")
    for xv, n in ((3.17, "water"), (7.87, "ethanol"), (16.94, "methanol")):
        a2.axvline(xv, color="0.75", lw=0.6); a2.text(xv + 0.3, a2.get_ylim()[0] * 1.15, n, rotation=90, fontsize=6, va="bottom")
    a2.legend(fontsize=7)
    for a, l in zip(axs, "ab"): label(a, f"({l})")
    fig.tight_layout(); save(fig, "SI1_Fig2_vapour_pressure")

    fig, axs = plt.subplots(1, 2, figsize=(174 * MM, 62 * MM))
    for n in ("water", "ethanol", "reaction_mixture"):
        fx = [(f / 1000, m["R_max_um"]) for f, m in zip(freqs, sweep_f[n]) if m]
        px = [(pa / 1000, m["collapse_ratio"]) for pa, m in zip(pas, sweep_pa[n]) if m]
        if fx: axs[0].plot(*zip(*fx), "o-", ms=3, color=cols[n], label=names[n])
        if px: axs[1].plot(*zip(*px), "o-", ms=3, color=cols[n], label=names[n])
    axs[0].set_xlabel("Frequency (kHz), P$_a$ = 150 kPa"); axs[0].set_ylabel("Maximum bubble radius (µm)")
    axs[1].set_xlabel("Acoustic pressure amplitude (kPa), f = 20 kHz"); axs[1].set_ylabel("Collapse ratio R$_{max}$/R$_{min}$")
    axs[0].legend(fontsize=7)
    for a, l in zip(axs, "ab"): label(a, f"({l})")
    fig.tight_layout(); save(fig, "SI1_Fig3_frequency_pressure")


if __name__ == "__main__":
    main()
