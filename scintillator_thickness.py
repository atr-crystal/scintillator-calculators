"""Narrow-beam gamma-ray attenuation and scintillator thickness calculator.

Compares four core scintillator materials from 20 keV to 3 MeV:
  - NaI(Tl) (density 3.67 g/cm^3)
  - LYSO(Ce) (density 7.10 g/cm^3)
  - GAGG(Ce) (density 6.60 g/cm^3)
  - PVT Plastic Scintillator (density 1.023 g/cm^3)

Model:
  Narrow-beam interaction probability: P(x) = 1 - exp(-mu * x)
  Required thickness for target probability P: x = -ln(1 - P) / mu

Interactive web version:
  https://atrscintillator.com/scintillator-thickness-calculator/
"""

from __future__ import annotations

import argparse
import math
from typing import Dict, List, Tuple

from nai_efficiency import nai_linear_attenuation_cm1

# Representative total mass attenuation coefficients (cm^2/g, without coherent
# scattering) compiled from NIST XCOM weight-fraction mixtures.
# Absorption edges are represented explicitly for log-log interpolation.
MATERIAL_DATA: Dict[str, Dict] = {
    "LYSO(Ce)": {
        "density": 7.10,
        "k_edge_kev": 63.31,  # Lutetium K-edge
        "below": [
            (20.0, 44.2),
            (30.0, 14.9),
            (50.0, 3.85),
            (63.30, 2.08),
        ],
        "above": [
            (63.32, 9.65),
            (80.0, 5.25),
            (100.0, 2.94),
            (122.06, 1.78),
            (150.0, 1.05),
            (200.0, 0.515),
            (300.0, 0.220),
            (400.0, 0.141),
            (511.0, 0.117),
            (600.0, 0.0975),
            (661.66, 0.0890),
            (800.0, 0.0725),
            (1000.0, 0.0605),
            (1332.49, 0.0490),
            (2000.0, 0.0415),
            (3000.0, 0.0385),
        ],
    },
    "GAGG(Ce)": {
        "density": 6.60,
        "k_edge_kev": 50.24,  # Gadolinium K-edge
        "below": [
            (20.0, 36.4),
            (30.0, 12.1),
            (50.23, 3.05),
        ],
        "above": [
            (50.25, 11.4),
            (60.0, 7.15),
            (80.0, 3.45),
            (100.0, 1.92),
            (122.06, 1.15),
            (150.0, 0.695),
            (200.0, 0.365),
            (300.0, 0.175),
            (400.0, 0.123),
            (511.0, 0.102),
            (600.0, 0.0865),
            (661.66, 0.0790),
            (800.0, 0.0680),
            (1000.0, 0.0585),
            (1332.49, 0.0480),
            (2000.0, 0.0405),
            (3000.0, 0.0365),
        ],
    },
    "PVT Plastic": {
        "density": 1.023,
        "k_edge_kev": None,
        "above": [
            (20.0, 0.380),
            (30.0, 0.241),
            (40.0, 0.207),
            (50.0, 0.191),
            (60.0, 0.181),
            (80.0, 0.168),
            (100.0, 0.158),
            (122.06, 0.149),
            (150.0, 0.140),
            (200.0, 0.129),
            (300.0, 0.113),
            (400.0, 0.101),
            (511.0, 0.0920),
            (600.0, 0.0858),
            (661.66, 0.0820),
            (800.0, 0.0752),
            (1000.0, 0.0680),
            (1332.49, 0.0592),
            (2000.0, 0.0475),
            (3000.0, 0.0382),
        ],
    },
}


def _interp_log_log(energy_kev: float, table: List[Tuple[float, float]]) -> float:
    if energy_kev < table[0][0] or energy_kev > table[-1][0]:
        raise ValueError(f"Energy {energy_kev} keV out of range (20-3000 keV).")
    for i in range(len(table) - 1):
        e0, m0 = table[i]
        e1, m1 = table[i + 1]
        if e0 <= energy_kev <= e1:
            if energy_kev == e0:
                return m0
            if energy_kev == e1:
                return m1
            t = (math.log(energy_kev) - math.log(e0)) / (math.log(e1) - math.log(e0))
            return math.exp(math.log(m0) + t * (math.log(m1) - math.log(m0)))
    return table[-1][1]


def linear_attenuation_cm1(material: str, energy_kev: float) -> float:
    if material == "NaI(Tl)":
        return nai_linear_attenuation_cm1(energy_kev)
    info = MATERIAL_DATA[material]
    k_edge = info["k_edge_kev"]
    table = info["below"] if (k_edge is not None and energy_kev < k_edge) else info["above"]
    return _interp_log_log(energy_kev, table) * info["density"]


def compare_materials(energy_kev: float, thickness_mm: float, target_prob: float) -> List[Dict[str, float]]:
    if not (0.0 < target_prob < 1.0):
        raise ValueError("target_prob must be between 0 and 1 (exclusive).")
    if thickness_mm <= 0:
        raise ValueError("thickness_mm must be > 0.")

    rows = []
    thickness_cm = thickness_mm / 10.0
    for mat in ["NaI(Tl)", "LYSO(Ce)", "GAGG(Ce)", "PVT Plastic"]:
        mu = linear_attenuation_cm1(mat, energy_kev)
        prob = 1.0 - math.exp(-mu * thickness_cm)
        t50_mm = -math.log(0.5) / mu * 10.0
        t90_mm = -math.log(0.1) / mu * 10.0
        t_target_mm = -math.log(1.0 - target_prob) / mu * 10.0
        rows.append(
            {
                "material": mat,
                "mu_cm1": mu,
                "attenuation_length_mm": 10.0 / mu,
                "interaction_prob": prob,
                "t50_mm": t50_mm,
                "t90_mm": t90_mm,
                "t_target_mm": t_target_mm,
            }
        )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compare narrow-beam gamma-ray attenuation across core scintillator materials."
    )
    parser.add_argument("--energy-kev", type=float, default=661.66, help="Gamma energy in keV (20-3000, default: 661.66)")
    parser.add_argument("--thickness-mm", type=float, default=25.4, help="Scintillator thickness in mm (default: 25.4 / 1 in)")
    parser.add_argument("--target", type=float, default=0.90, help="Target interaction probability (0-1, default: 0.90)")
    args = parser.parse_args()

    rows = compare_materials(args.energy_kev, args.thickness_mm, args.target)
    print(f"Narrow-beam comparison at {args.energy_kev:.2f} keV, thickness = {args.thickness_mm:.2f} mm")
    print(f"{'Material':<14} {'mu(cm^-1)':>10} {'1/mu(mm)':>10} {'P(inter.)':>11} {'t50%(mm)':>10} {'t90%(mm)':>10} {f't{int(args.target*100)}%(mm)':>10}")
    print("-" * 80)
    for r in rows:
        print(
            f"{r['material']:<14} {r['mu_cm1']:>10.4f} {r['attenuation_length_mm']:>10.2f} "
            f"{r['interaction_prob']*100:>10.1f}% {r['t50_mm']:>10.1f} {r['t90_mm']:>10.1f} {r['t_target_mm']:>10.1f}"
        )
    print("\nNote: Narrow-beam interaction probability only (not full-energy peak efficiency).")


if __name__ == "__main__":
    main()
