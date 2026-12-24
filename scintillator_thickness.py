"""Narrow-beam gamma-ray attenuation and scintillator thickness calculator.

Compares four core scintillator materials from 20 keV to 3 MeV using exact
NIST XCOM mass attenuation coefficients (v1.0.1):
  - NaI(Tl) (NaI, density 3.67 g/cm^3)
  - LYSO(Ce) (Lu1.8Y0.2SiO5 / Lu9YSi5O25, density 7.20 g/cm^3)
  - GAGG(Ce) (Gd3Al2Ga3O12, density 6.63 g/cm^3)
  - PVT Plastic Scintillator (C9H10, density 1.023 g/cm^3)

Model:
  Narrow-beam interaction probability: P(x) = 1 - exp(-mu * x)
  Required thickness for target probability P: x = -ln(1 - P) / mu

Mode:
  Default uses NIST XCOM total attenuation WITHOUT coherent (Rayleigh)
  scattering, which reflects energy-depositing photon interactions in a
  detector. Pass --with-coherent to use NIST XCOM total attenuation WITH
  coherent scattering (matching narrow-beam transmission tables).

Interactive web version:
  https://atrscintillator.com/scintillator-thickness-calculator/
"""

from __future__ import annotations

import argparse
import math
from typing import Dict, List, Tuple

from nai_efficiency import nai_linear_attenuation_cm1

# Exact NIST XCOM mass attenuation coefficients (cm^2/g) queried directly from
# https://physics.nist.gov/PhysRefData/Xcom/html/xcom1.html
MATERIAL_DATA: Dict[str, Dict] = {
    "LYSO(Ce)": {
        "density": 7.20,
        "k_edge_kev": 63.31,  # Lutetium K-edge
        "wo_below": [
            (20.0, 43.79),
            (30.0, 14.70),
            (40.0, 6.731),
            (50.0, 3.677),
            (60.0, 2.256),
            (63.309, 1.957),
        ],
        "wo_above": [
            (63.310, 9.230),
            (80.0, 5.041),
            (100.0, 2.831),
            (122.1, 1.695),
            (140.0, 1.200),
            (150.0, 1.011),
            (200.0, 0.5120),
            (300.0, 0.2271),
            (400.0, 0.1460),
            (500.0, 0.1115),
            (511.0, 0.1090),
            (600.0, 0.09302),
            (661.7, 0.08532),
            (800.0, 0.07331),
            (1000.0, 0.06253),
            (1022.0, 0.06163),
            (1250.0, 0.05421),
            (1332.5, 0.05226),
            (1500.0, 0.04915),
            (2000.0, 0.04351),
            (2044.0, 0.04317),
            (3000.0, 0.03892),
        ],
        "with_below": [
            (20.0, 45.24),
            (30.0, 15.56),
            (40.0, 7.289),
            (50.0, 4.071),
            (60.0, 2.551),
            (63.309, 2.227),
        ],
        "with_above": [
            (63.310, 9.500),
            (80.0, 5.226),
            (100.0, 2.957),
            (122.1, 1.784),
            (140.0, 1.270),
            (150.0, 1.073),
            (200.0, 0.5487),
            (300.0, 0.2445),
            (400.0, 0.1561),
            (500.0, 0.1181),
            (511.0, 0.1153),
            (600.0, 0.09764),
            (661.7, 0.08914),
            (800.0, 0.07595),
            (1000.0, 0.06424),
            (1022.0, 0.06326),
            (1250.0, 0.05530),
            (1332.5, 0.05323),
            (1500.0, 0.04991),
            (2000.0, 0.04395),
            (2044.0, 0.04358),
            (3000.0, 0.03911),
        ],
    },
    "GAGG(Ce)": {
        "density": 6.63,
        "k_edge_kev": 50.24,  # Gadolinium K-edge
        "wo_below": [
            (20.0, 30.43),
            (30.0, 9.997),
            (40.0, 4.518),
            (50.0, 2.454),
            (50.239, 2.423),
        ],
        "wo_above": [
            (50.240, 9.968),
            (60.0, 6.257),
            (80.0, 2.957),
            (100.0, 1.657),
            (122.1, 0.9990),
            (140.0, 0.7158),
            (150.0, 0.6085),
            (200.0, 0.3265),
            (300.0, 0.1647),
            (400.0, 0.1168),
            (500.0, 0.09525),
            (511.0, 0.09357),
            (600.0, 0.08281),
            (661.7, 0.07735),
            (800.0, 0.06844),
            (1000.0, 0.05983),
            (1022.0, 0.05904),
            (1250.0, 0.05266),
            (1332.5, 0.05091),
            (1500.0, 0.04797),
            (2000.0, 0.04228),
            (2044.0, 0.04192),
            (3000.0, 0.03704),
        ],
        "with_below": [
            (20.0, 31.44),
            (30.0, 10.59),
            (40.0, 4.901),
            (50.0, 2.724),
            (50.239, 2.691),
        ],
        "with_above": [
            (50.240, 10.24),
            (60.0, 6.459),
            (80.0, 3.082),
            (100.0, 1.742),
            (122.1, 1.059),
            (140.0, 0.7628),
            (150.0, 0.6500),
            (200.0, 0.3510),
            (300.0, 0.1762),
            (400.0, 0.1235),
            (500.0, 0.09957),
            (511.0, 0.09771),
            (600.0, 0.08585),
            (661.7, 0.07986),
            (800.0, 0.07017),
            (1000.0, 0.06094),
            (1022.0, 0.06011),
            (1250.0, 0.05338),
            (1332.5, 0.05154),
            (1500.0, 0.04846),
            (2000.0, 0.04256),
            (2044.0, 0.04219),
            (3000.0, 0.03717),
        ],
    },
    "PVT Plastic": {
        "density": 1.023,
        "k_edge_kev": None,
        "wo_above": [
            (20.0, 0.3760),
            (30.0, 0.2337),
            (40.0, 0.2006),
            (50.0, 0.1871),
            (60.0, 0.1791),
            (80.0, 0.1684),
            (100.0, 0.1601),
            (122.1, 0.1525),
            (140.0, 0.1470),
            (150.0, 0.1442),
            (200.0, 0.1323),
            (300.0, 0.1152),
            (400.0, 0.1032),
            (500.0, 0.09432),
            (511.0, 0.09346),
            (600.0, 0.08725),
            (661.7, 0.08357),
            (800.0, 0.07665),
            (1000.0, 0.06893),
            (1022.0, 0.06822),
            (1250.0, 0.06165),
            (1332.5, 0.05966),
            (1500.0, 0.05611),
            (2000.0, 0.04811),
            (2044.0, 0.04754),
            (3000.0, 0.03849),
        ],
        "with_above": [
            (20.0, 0.4358),
            (30.0, 0.2648),
            (40.0, 0.2194),
            (50.0, 0.1997),
            (60.0, 0.1882),
            (80.0, 0.1736),
            (100.0, 0.1636),
            (122.1, 0.1548),
            (140.0, 0.1488),
            (150.0, 0.1458),
            (200.0, 0.1332),
            (300.0, 0.1156),
            (400.0, 0.1035),
            (500.0, 0.09446),
            (511.0, 0.09360),
            (600.0, 0.08735),
            (661.7, 0.08365),
            (800.0, 0.07670),
            (1000.0, 0.06896),
            (1022.0, 0.06825),
            (1250.0, 0.06168),
            (1332.5, 0.05968),
            (1500.0, 0.05613),
            (2000.0, 0.04812),
            (2044.0, 0.04755),
            (3000.0, 0.03849),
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


def linear_attenuation_cm1(material: str, energy_kev: float, with_coherent: bool = False) -> float:
    if material == "NaI(Tl)":
        return nai_linear_attenuation_cm1(energy_kev, with_coherent=with_coherent)
    info = MATERIAL_DATA[material]
    prefix = "with" if with_coherent else "wo"
    k_edge = info["k_edge_kev"]
    table = info[f"{prefix}_below"] if (k_edge is not None and energy_kev < k_edge) else info[f"{prefix}_above"]
    return _interp_log_log(energy_kev, table) * info["density"]


def compare_materials(
    energy_kev: float,
    thickness_mm: float,
    target_prob: float,
    with_coherent: bool = False,
) -> List[Dict[str, float]]:
    if not (0.0 < target_prob < 1.0):
        raise ValueError("target_prob must be between 0 and 1 (exclusive).")
    if thickness_mm <= 0:
        raise ValueError("thickness_mm must be > 0.")

    rows = []
    thickness_cm = thickness_mm / 10.0
    for mat in ["NaI(Tl)", "LYSO(Ce)", "GAGG(Ce)", "PVT Plastic"]:
        mu = linear_attenuation_cm1(mat, energy_kev, with_coherent=with_coherent)
        prob = 1.0 - math.exp(-mu * thickness_cm)
        t50_mm = -math.log(0.5) / mu * 10.0
        t90_mm = -math.log(0.1) / mu * 10.0
        t_target_mm = -math.log(1.0 - target_prob) / mu * 10.0
        rows.append({
            "material": mat,
            "mu_cm1": mu,
            "atten_len_mm": 10.0 / mu,
            "prob_at_thickness": prob,
            "t50_mm": t50_mm,
            "t90_mm": t90_mm,
            "t_target_mm": t_target_mm,
        })
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Narrow-beam gamma-ray attenuation and scintillator thickness calculator."
    )
    parser.add_argument("--energy-kev", type=float, default=661.66, help="Gamma energy in keV (20-3000, default: 661.66)")
    parser.add_argument("--thickness-mm", type=float, default=25.4, help="Scintillator thickness in mm (default: 25.4 / 1 in)")
    parser.add_argument("--target", type=float, default=0.90, help="Target interaction probability (0-1, default: 0.90)")
    parser.add_argument(
        "--with-coherent",
        action="store_true",
        help="Use NIST XCOM total attenuation WITH coherent scattering (default: without coherent scattering)",
    )
    args = parser.parse_args()

    mode_label = "with coherent scattering" if args.with_coherent else "without coherent scattering"
    rows = compare_materials(args.energy_kev, args.thickness_mm, args.target, with_coherent=args.with_coherent)
    print(f"Gamma energy: {args.energy_kev:.2f} keV | Thickness: {args.thickness_mm:.2f} mm | Target P: {args.target*100:.1f}%")
    print(f"NIST XCOM mode: total attenuation ({mode_label})")
    print("-" * 88)
    print(f"{'Material':<14} {'mu (cm^-1)':>10} {'1/mu (mm)':>11} {'P(x)':>10} {'50% (mm)':>11} {'90% (mm)':>11} {'Target (mm)':>13}")
    print("-" * 88)
    for r in rows:
        print(
            f"{r['material']:<14} {r['mu_cm1']:>10.4f} {r['atten_len_mm']:>11.2f} "
            f"{r['prob_at_thickness']*100:>9.2f}% {r['t50_mm']:>11.2f} {r['t90_mm']:>11.2f} {r['t_target_mm']:>13.2f}"
        )
    print("-" * 88)
    print("Note: Narrow-beam interaction probability, not full-energy photopeak efficiency.")


if __name__ == "__main__":
    main()
