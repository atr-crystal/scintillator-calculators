"""Bare cylindrical NaI(Tl) axial point-source total efficiency calculator.

Model:
  Isotropic point source on the symmetry axis of a bare NaI(Tl) cylinder
  (density = 3.67 g/cm^3). Total interaction efficiency is computed by
  Simpson numerical integration:
      eps_total = 0.5 * integral_{0}^{theta_max} [1 - exp(-mu * x(theta))] sin(theta) d(theta)
  where x(theta) is the chord length through the back face (L / cos(theta))
  or side wall (R / sin(theta) - d / cos(theta)).

Data (v1.0.2):
  Exact NIST XCOM total mass attenuation coefficients (without coherent
  scattering, cm^2/g) for NaI (Z=11: 0.153373, Z=53: 0.846627) across the
  full 20 keV - 3 MeV grid, split cleanly across the Iodine K-edge (33.17 keV)
  for gap-free log-log interpolation.

Interactive web version:
  https://atrscintillator.com/nai-detector-efficiency-calculator/
"""

from __future__ import annotations

import argparse
import math
from typing import Dict, List, Tuple

NAI_DENSITY_G_CM3 = 3.67
IODINE_K_EDGE_KEV = 33.17

# Exact NIST XCOM total attenuation WITHOUT coherent scattering (cm^2/g) for NaI
NAI_MU_RHO_BELOW_K: List[Tuple[float, float]] = [
    (20.0, 20.71),
    (30.0, 6.714),
    (33.17, 5.081),
]

NAI_MU_RHO_ABOVE_K: List[Tuple[float, float]] = [
    (33.17, 29.87),
    (40.0, 18.35),
    (50.0, 10.18),
    (60.0, 6.228),
    (80.0, 2.863),
    (100.0, 1.576),
    (122.1, 0.9387),
    (140.0, 0.6681),
    (150.0, 0.5663),
    (200.0, 0.3020),
    (300.0, 0.1534),
    (400.0, 0.1100),
    (500.0, 0.09035),
    (511.0, 0.08883),
    (600.0, 0.07901),
    (661.7, 0.07397),
    (800.0, 0.06571),
    (1000.0, 0.05762),
    (1022.0, 0.05687),
    (1250.0, 0.05086),
    (1332.5, 0.04921),
    (1500.0, 0.04644),
    (2000.0, 0.04119),
    (2044.0, 0.04087),
    (3000.0, 0.03668),
]

# Exact NIST XCOM total attenuation WITH coherent scattering (cm^2/g) for NaI
NAI_MU_RHO_WITH_COH_BELOW_K: List[Tuple[float, float]] = [
    (20.0, 21.85),
    (30.0, 7.358),
    (33.17, 5.636),
]

NAI_MU_RHO_WITH_COH_ABOVE_K: List[Tuple[float, float]] = [
    (33.17, 30.42),
    (40.0, 18.77),
    (50.0, 10.48),
    (60.0, 6.450),
    (80.0, 2.999),
    (100.0, 1.669),
    (122.1, 1.004),
    (140.0, 0.7189),
    (150.0, 0.6112),
    (200.0, 0.3285),
    (300.0, 0.1658),
    (400.0, 0.1171),
    (500.0, 0.09497),
    (511.0, 0.09326),
    (600.0, 0.08225),
    (661.7, 0.07664),
    (800.0, 0.06755),
    (1000.0, 0.05881),
    (1022.0, 0.05801),
    (1250.0, 0.05162),
    (1332.5, 0.04988),
    (1500.0, 0.04697),
    (2000.0, 0.04149),
    (2044.0, 0.04115),
    (3000.0, 0.03681),
]

NUCLIDE_PRESETS: Dict[str, Tuple[float, float]] = {
    "Am-241": (59.54, 0.3592),
    "Co-57": (122.06, 0.8560),
    "Ba-133": (356.01, 0.6205),
    "Na-22": (511.0, 1.8070),
    "Cs-137": (661.66, 0.8510),
    "Co-60-1": (1173.23, 0.9985),
    "Co-60-2": (1332.49, 0.9998),
    "K-40": (1460.82, 0.1066),
}


def log_log_interp(energy_kev: float, table: List[Tuple[float, float]]) -> float:
    if energy_kev < table[0][0] or energy_kev > table[-1][0]:
        raise ValueError(f"Energy {energy_kev} keV is out of supported range (20-3000 keV).")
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


def nai_linear_attenuation_cm1(energy_kev: float, with_coherent: bool = False) -> float:
    """Return NaI(Tl) linear attenuation coefficient mu in cm^-1."""
    if with_coherent:
        table = NAI_MU_RHO_WITH_COH_BELOW_K if energy_kev < IODINE_K_EDGE_KEV else NAI_MU_RHO_WITH_COH_ABOVE_K
    else:
        table = NAI_MU_RHO_BELOW_K if energy_kev < IODINE_K_EDGE_KEV else NAI_MU_RHO_ABOVE_K
    mu_over_rho = log_log_interp(energy_kev, table)
    return mu_over_rho * NAI_DENSITY_G_CM3


def _simpson(a: float, b: float, func, steps: int = 2000) -> float:
    if b <= a:
        return 0.0
    if steps % 2 != 0:
        steps += 1
    h = (b - a) / steps
    total = func(a) + func(b)
    for i in range(1, steps):
        x = a + i * h
        total += (2.0 if i % 2 == 0 else 4.0) * func(x)
    return total * h / 3.0


def compute_nai_efficiency(
    diameter_mm: float,
    length_mm: float,
    distance_mm: float,
    energy_kev: float,
    steps: int = 2000,
) -> Dict[str, float]:
    """Compute geometric, intrinsic, and total interaction efficiency."""
    if diameter_mm <= 0 or length_mm <= 0 or distance_mm < 0:
        raise ValueError("Diameter and length must be > 0; distance must be >= 0.")

    r_cm = (diameter_mm / 10.0) / 2.0
    l_cm = length_mm / 10.0
    d_cm = distance_mm / 10.0
    mu = nai_linear_attenuation_cm1(energy_kev, with_coherent=False)

    theta_1 = math.atan2(r_cm, d_cm + l_cm)
    theta_2 = math.pi / 2.0 if d_cm == 0.0 else math.atan2(r_cm, d_cm)

    def f_back(theta: float) -> float:
        path = l_cm / math.cos(theta)
        return (1.0 - math.exp(-mu * path)) * math.sin(theta)

    def f_side(theta: float) -> float:
        path = r_cm / math.sin(theta) - d_cm / math.cos(theta)
        return (1.0 - math.exp(-mu * max(path, 0.0))) * math.sin(theta)

    eps_total = 0.5 * (_simpson(0.0, theta_1, f_back, steps) + _simpson(theta_1, theta_2, f_side, steps))
    eps_geom = 0.5 * (1.0 - math.cos(theta_2))
    eps_intrinsic = eps_total / eps_geom if eps_geom > 0 else 0.0
    eps_far_field = 1.0 - math.exp(-mu * l_cm)

    return {
        "energy_kev": energy_kev,
        "mu_cm1": mu,
        "attenuation_length_mm": 10.0 / mu,
        "geometric_efficiency": eps_geom,
        "intrinsic_efficiency": eps_intrinsic,
        "total_efficiency": eps_total,
        "far_field_intrinsic_efficiency": eps_far_field,
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Bare cylindrical NaI(Tl) axial point-source total efficiency calculator."
    )
    parser.add_argument("--diameter-mm", type=float, default=76.2, help="Crystal diameter in mm (default: 76.2 / 3 in)")
    parser.add_argument("--length-mm", type=float, default=76.2, help="Crystal length in mm (default: 76.2 / 3 in)")
    parser.add_argument("--distance-mm", type=float, default=100.0, help="Source-to-front-face distance in mm (default: 100)")
    parser.add_argument("--energy-kev", type=float, default=661.66, help="Gamma energy in keV (20-3000, default: 661.66)")
    parser.add_argument("--nuclide", choices=sorted(NUCLIDE_PRESETS.keys()), help="Optional nuclide preset")
    parser.add_argument("--activity-bq", type=float, default=None, help="Optional source activity in Bq")
    args = parser.parse_args()

    emission_prob = 1.0
    energy_kev = args.energy_kev
    if args.nuclide:
        energy_kev, emission_prob = NUCLIDE_PRESETS[args.nuclide]

    res = compute_nai_efficiency(args.diameter_mm, args.length_mm, args.distance_mm, energy_kev)
    print(f"NaI(Tl) Cylinder: diameter={args.diameter_mm:.2f} mm, length={args.length_mm:.2f} mm, distance={args.distance_mm:.2f} mm")
    print(f"Photon energy:    {res['energy_kev']:.2f} keV (mu = {res['mu_cm1']:.4f} cm^-1, 1/mu = {res['attenuation_length_mm']:.2f} mm)")
    print(f"Geometric eff.:   {res['geometric_efficiency']:.5f} ({res['geometric_efficiency']*100:.3f}%)")
    print(f"Intrinsic eff.:   {res['intrinsic_efficiency']:.5f} ({res['intrinsic_efficiency']*100:.2f}%)")
    print(f"Total eff.:       {res['total_efficiency']:.5f} ({res['total_efficiency']*100:.3f}%)")
    print(f"Parallel-beam:    {res['far_field_intrinsic_efficiency']:.5f} ({res['far_field_intrinsic_efficiency']*100:.2f}%)")
    if args.activity_bq is not None:
        cps = args.activity_bq * emission_prob * res["total_efficiency"]
        print(f"Est. interactions/s (activity={args.activity_bq:g} Bq, I_gamma={emission_prob:.4f}): {cps:.2f} cps")
    print("Note: Total interaction efficiency of bare crystal using NIST XCOM without coherent scattering (not photopeak efficiency).")


if __name__ == "__main__":
    main()
