"""WP2 - Number of particles formed per batch, from silica mass and measured size.

N = m_SiO2 / (rho * pi * d^3 / 6)

m_SiO2: theoretical SiO2 mass (TEOS-limited, WP1); d: DLS diameter.
The ratio N(S1)/N(S5) does not depend on the density chosen.
Also writes Fig. 2 of the paper: (a) mass, (b) DLS size and PdI, (c) particle number.
"""
import csv
import numpy as np
from common import *  # noqa: F401,F403
from wp1_mass_balance import batch


def particle_number(mass_g, d_nm, rho=RHO_SILICA_NOMINAL):
    v_cm3 = np.pi / 6 * (d_nm * 1e-7) ** 3
    return mass_g / (rho * v_cm3)


def main():
    rows = []
    for s in SAMPLES:
        b = batch(s)
        z, pdi, peak, sd, zeta = DLS[s]
        n = particle_number(b["sio2_theoretical_g"], z)
        v_l = sum(RECIPES[s].values()) / 1000
        rows.append(dict(sample=s, teos_g_per_mL=b["teos_g_per_mL"], d_z_nm=z,
                         sio2_g=b["sio2_theoretical_g"], N_batch=n, N_per_L=n / v_l,
                         N_low_rho=particle_number(b["sio2_theoretical_g"], z, RHO_SILICA_RANGE[1]),
                         N_high_rho=particle_number(b["sio2_theoretical_g"], z, RHO_SILICA_RANGE[0]),
                         R_h2o_teos=b["R_h2o_teos"]))
    with open(OUT / "wp2_particle_number.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    s1, s5 = rows[0], rows[-1]
    mass_ratio = s5["sio2_g"] / s1["sio2_g"]
    vol_ratio = (s5["d_z_nm"] / s1["d_z_nm"]) ** 3
    d_if_same_N = s1["d_z_nm"] * mass_ratio ** (1 / 3)
    print(f"mass ratio S5/S1 = {mass_ratio:.2f}; particle volume ratio = {vol_ratio:.1f}; "
          f"N(S1)/N(S5) = {s1['N_batch'] / s5['N_batch']:.1f}; per litre {s1['N_per_L'] / s5['N_per_L']:.1f}")
    print(f"diameter expected for S5 if N stayed at S1 value: {d_if_same_N:.0f} nm (measured {s5['d_z_nm']} nm)")
    for r in rows:
        print(f"{r['sample']}: N = {r['N_batch']:.2e} per batch ({r['N_per_L']:.2e} L-1)")
    make_fig2(rows)
    return rows


def make_fig2(rows):
    b = [batch(s) for s in SAMPLES]
    conc = np.array([x["teos_g_per_mL"] for x in b])
    mass = np.array([x["mass_dried_g"] for x in b])
    theo = np.array([x["sio2_theoretical_g"] for x in b])
    z = np.array([DLS[s][0] for s in SAMPLES]); pdi = np.array([DLS[s][1] for s in SAMPLES])
    pk = np.array([DLS[s][2] for s in SAMPLES]); sd = np.array([DLS[s][3] for s in SAMPLES])
    N = np.array([r["N_per_L"] for r in rows])
    fig, (a, c, e) = plt.subplots(1, 3, figsize=(174 * MM, 58 * MM))
    a.plot(conc, mass, "o-", color=C1, lw=1.1, ms=3.5, label="As-dried mass")
    a.plot(conc, theo, "s--", color=C2, lw=1, ms=3.5, label="Theoretical SiO$_2$")
    for x, y, l in zip(conc, mass, SAMPLES):
        a.annotate(l, (x, y), textcoords="offset points", xytext=(4, -9) if l == "S1" else (-11, 4), fontsize=7)
    a.set_xlabel("TEOS (g mL$^{-1}$)"); a.set_ylabel("Mass (g)"); a.legend(loc="lower right", fontsize=7)
    label(a, "(a)")
    c.errorbar(conc, pk, yerr=sd, fmt="o", color=C1, ms=3.5, capsize=2.5, lw=0.9, label="Peak ± width")
    c.plot(conc, z, "D-", color=C1, mfc="white", ms=3.5, lw=1.1, label="Z-average")
    c.set_xlabel("TEOS (g mL$^{-1}$)"); c.set_ylabel("Hydrodynamic diameter (nm)")
    c2 = c.twinx(); c2.bar(conc, pdi, width=0.0011, color=C2, alpha=.45, hatch="///", edgecolor=C2, lw=0.4, label="PdI")
    c2.set_ylim(0, 0.6); c2.set_ylabel("PdI"); c2.spines["top"].set_visible(False)
    c.set_zorder(2); c.patch.set_visible(False)
    h1, l1 = c.get_legend_handles_labels(); h2, l2 = c2.get_legend_handles_labels()
    c.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=7); label(c, "(b)")
    lo = np.array([r["N_low_rho"] for r in rows]) / np.array([sum(RECIPES[s].values()) / 1000 for s in SAMPLES])
    hi = np.array([r["N_high_rho"] for r in rows]) / np.array([sum(RECIPES[s].values()) / 1000 for s in SAMPLES])
    e.fill_between(conc, lo, hi, color=C3, alpha=0.15, lw=0, label="ρ = 1.6–2.2 g cm$^{-3}$")
    e.semilogy(conc, N, "o-", color=C3, lw=1.1, ms=3.5, label="ρ = 1.9 g cm$^{-3}$")
    e.set_xlabel("TEOS (g mL$^{-1}$)"); e.set_ylabel("Particles per litre"); e.legend(loc="lower left", fontsize=7)
    label(e, "(c)")
    fig.tight_layout(w_pad=2.2)
    save(fig, "Fig2")


if __name__ == "__main__":
    main()
