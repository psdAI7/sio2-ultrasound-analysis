"""Shared inputs, constants and plotting style.

Every number here is either an experimental record from this study or a
published constant; the source is given next to it.
"""
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "outputs"
OUT.mkdir(exist_ok=True)

# ---- physical constants ---------------------------------------------------
R_GAS = 8.314            # J mol-1 K-1
M_TEOS = 208.33          # g mol-1
M_SIO2 = 60.08           # g mol-1
M_H2O = 18.015           # g mol-1
M_NH3 = 17.031           # g mol-1
RHO_TEOS = 0.933         # g mL-1 (supplier data sheet value, 25 C)
RHO_ETOH = 0.789         # g mL-1
RHO_WATER = 0.997        # g mL-1
RHO_AMMONIA_SOLN = 0.91  # g mL-1, specific gravity printed on the Qualigens bottle
W_NH3_AMMONIA = 0.25     # mass fraction NH3, "about 25 % NH3" on the bottle

# As-synthesised Stober silica is microporous; Giesche (1994) measured < 2.0 g cm-3
# (He / water pycnometry) and van Helden et al. report values down to 1.61 g cm-3.
RHO_SILICA_NOMINAL = 1.9   # g cm-3, used for absolute particle numbers
RHO_SILICA_RANGE = (1.6, 2.2)

T_REACTION = 298.15      # K, recorded 24-25 C
T_STIR_MIN = 90.0        # min, magnetic stirring before sonication
T_SONIC_MIN = 60.0       # min, probe sonication (75 % duty cycle)

# Electrical input of the probe sonicator read from its panel meters (photo record)
SONIC_VOLT = 188.0       # V
SONIC_AMP = 0.927        # A

# ---- batch recipes (experimental records) -----------------------------------
SAMPLES = ["S1", "S2", "S3", "S4", "S5"]
RECIPES = {  # mL of each liquid
    "S1": dict(etoh=150, water=75, ammonia=10, teos=6.0),
    "S2": dict(etoh=120, water=60, ammonia=10, teos=8.0),
    "S3": dict(etoh=120, water=60, ammonia=10, teos=9.0),
    "S4": dict(etoh=120, water=60, ammonia=10, teos=9.5),
    "S5": dict(etoh=120, water=60, ammonia=10, teos=10.0),
}
MASS_DRIED = {"S1": 2.09, "S2": 2.38, "S3": 2.58, "S4": 2.66, "S5": 2.95}  # g, weighed

# Malvern Zetasizer reports (15 Feb 2024)
DLS = {  # Z-average nm, PdI, intensity peak nm, peak width (SD) nm, zeta mV
    "S1": (217.2, 0.072, 220.3, 38.39, -37.7),
    "S2": (295.7, 0.059, 311.1, 58.00, -39.7),
    "S3": (294.8, 0.227, 290.7, 48.26, -38.3),
    "S4": (481.9, 0.081, 493.4, 82.30, -42.4),
    "S5": (487.7, 0.047, 510.5, 102.9, -45.5),
}

# ---- plotting style (Springer: Arial, 8-9 pt at final size) -----------------
MM = 1 / 25.4
C1, C2, C3, C4 = "#1f4e79", "#c55a11", "#2e7d4f", "#7b3fa0"
plt.rcParams.update({
    "font.family": "Arial", "font.size": 8, "axes.spines.top": False,
    "axes.spines.right": False, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
    "ytick.major.width": 0.6, "legend.frameon": False, "savefig.bbox": "tight",
})


def save(fig, name, dpi=600):
    """Save a figure as TIFF (journal upload) and PNG (preview)."""
    fig.savefig(OUT / f"{name}.tif", dpi=dpi, pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(OUT / f"{name}.png", dpi=200)
    plt.close(fig)


def label(ax, text):
    ax.text(-0.18, 1.04, text, transform=ax.transAxes, fontsize=9, fontweight="bold")
