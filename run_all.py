"""Reproduce every number and figure of the computational analysis.

Usage:  python run_all.py      (outputs are written to ./outputs)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent / "src"))

import wp1_mass_balance, wp2_particle_number, wp3_kinetics, wp4_cavitation, wp5_energy  # noqa: E402

for mod in (wp1_mass_balance, wp2_particle_number, wp3_kinetics, wp4_cavitation, wp5_energy):
    print(f"\n===== {mod.__name__} =====")
    mod.main()
