"""WP5 - Energy input per batch and per kg of SiO2.

Measured: probe sonicator electrical input (panel meters, 188 V x 0.927 A, 60 min).
Not measured: magnetic stirrer and muffle-furnace power. These are shown only as an
assumption-based range (clearly labelled) and are NOT used in the main-text claim.
Electrical input is not acoustic power delivered to the liquid (calorimetry would be
needed for that).
"""
import csv
from common import *  # noqa: F401,F403
from wp1_mass_balance import batch

STIRRER_W = (10, 40)          # assumed, magnetic stirring without heating
FURNACE_AVG_W = (300, 1500)   # assumed average draw while holding ~80 C for 24 h
T_DRY_H = 24.0


def main():
    p_sonic = SONIC_VOLT * SONIC_AMP
    e_sonic = p_sonic * T_SONIC_MIN / 60 / 1000          # kWh
    rows = []
    for s in SAMPLES:
        m = batch(s)["sio2_theoretical_g"] / 1000         # kg
        rows.append(dict(sample=s, sio2_kg=m, P_sonic_W=p_sonic, E_sonic_kWh=e_sonic,
                         SEC_sonic_kWh_per_kg=e_sonic / m,
                         E_stir_kWh_lo=STIRRER_W[0] * T_STIR_MIN / 60 / 1000, E_stir_kWh_hi=STIRRER_W[1] * T_STIR_MIN / 60 / 1000,
                         E_dry_kWh_lo=FURNACE_AVG_W[0] * T_DRY_H / 1000, E_dry_kWh_hi=FURNACE_AVG_W[1] * T_DRY_H / 1000))
    with open(OUT / "wp5_energy.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f"Sonicator input {p_sonic:.1f} W -> {e_sonic:.3f} kWh per batch")
    for r in rows:
        print(f"{r['sample']}: sonication {r['SEC_sonic_kWh_per_kg']:.0f} kWh/kg SiO2 (measured input); "
              f"stirring {r['E_stir_kWh_lo']:.3f}-{r['E_stir_kWh_hi']:.3f} kWh, drying {r['E_dry_kWh_lo']:.1f}-{r['E_dry_kWh_hi']:.1f} kWh (assumed)")
    return rows


if __name__ == "__main__":
    main()
