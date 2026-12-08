"""WP1 - Stoichiometry and mass balance for batches S1-S5.

Overall reaction: Si(OC2H5)4 + 2 H2O -> SiO2 + 4 C2H5OH
Full hydrolysis:  Si(OC2H5)4 + 4 H2O -> Si(OH)4 + 4 C2H5OH
"""
import csv
from common import *  # noqa: F401,F403


def batch(sample):
    r = RECIPES[sample]
    n_teos = r["teos"] * RHO_TEOS / M_TEOS
    m_amm = r["ammonia"] * RHO_AMMONIA_SOLN
    n_nh3 = m_amm * W_NH3_AMMONIA / M_NH3
    m_water_amm = m_amm * (1 - W_NH3_AMMONIA)
    m_water = r["water"] * RHO_WATER + m_water_amm
    n_water = m_water / M_H2O
    v_tot_l = sum(r.values()) / 1000.0           # ideal mixing (volume contraction ignored)
    m_sio2_th = n_teos * M_SIO2
    return dict(
        sample=sample,
        teos_mL=r["teos"],
        teos_g_per_mL=r["teos"] * RHO_TEOS / sum(r.values()),
        c_teos=n_teos / v_tot_l, c_water=n_water / v_tot_l, c_nh3=n_nh3 / v_tot_l,
        n_teos=n_teos, n_water=n_water, n_nh3=n_nh3,
        water_from_ammonia_g=m_water_amm,
        R_h2o_teos=n_water / n_teos, R_nh3_teos=n_nh3 / n_teos,
        water_needed_full_hydrolysis_g=4 * n_teos * M_H2O,
        water_needed_overall_g=2 * n_teos * M_H2O,
        water_excess_factor=n_water / (4 * n_teos),
        ammonia_water_covers_hydrolysis=m_water_amm >= 4 * n_teos * M_H2O,
        limiting="TEOS" if n_water > 4 * n_teos else "water",
        sio2_theoretical_g=m_sio2_th,
        mass_dried_g=MASS_DRIED[sample],
        mass_ratio=MASS_DRIED[sample] / m_sio2_th,
        excess_mass_g=MASS_DRIED[sample] - m_sio2_th,
    )


def main():
    rows = [batch(s) for s in SAMPLES]
    with open(OUT / "wp1_mass_balance.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    for r in rows:
        print(f"{r['sample']}: TEOS {r['c_teos']:.3f} M, H2O {r['c_water']:.1f} M, NH3 {r['c_nh3']:.2f} M | "
              f"H2O:TEOS {r['R_h2o_teos']:.0f}, NH3:TEOS {r['R_nh3_teos']:.2f}, water excess x{r['water_excess_factor']:.0f} | "
              f"SiO2 th {r['sio2_theoretical_g']:.2f} g, dried {r['mass_dried_g']} g ({r['mass_ratio']:.2f}) | "
              f"need {r['water_needed_full_hydrolysis_g']:.2f} g water, ammonia soln gives {r['water_from_ammonia_g']:.2f} g")
    return rows


if __name__ == "__main__":
    main()
