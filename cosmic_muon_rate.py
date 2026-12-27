"""Sea-level cosmic-ray muon rate estimator for plastic scintillator paddles.

Model:
  Standard sea-level angular muon intensity (per unit area perpendicular to
  the trajectory):
      I(theta) = I_0 * cos^2(theta)
  with default I_0 = 70 m^-2 s^-1 sr^-1 (= 0.0070 cm^-2 s^-1 sr^-1), giving an
  integrated horizontal planar flux of:
      J_h = integral I_0 cos^2(theta) cos(theta) dOmega = (pi / 2) * I_0
          ~ 110 m^-2 s^-1 ~ 0.66 cm^-2 min^-1
  (The commonly quoted ~1 cm^-2 min^-1 horizontal rule of thumb corresponds to
  I_0 ~ 106 m^-2 s^-1 sr^-1 under this cos^2(theta) model; users can scale
  via --i0.)

  For a single horizontal rectangular paddle (L x W x H), every downward
  straight ray intersecting the convex box enters through either the top face
  or one of the four vertical side walls (zero double counting):
      R_top  = (pi / 2) * I_0 * (L * W)
      R_side = (pi / 4) * I_0 * (L + W) * H
               (exact integral: 4 * integral_0^(pi/2) cos^2(theta) sin^2(theta) dtheta = pi / 4;
                one sin(theta) from vertical-wall projection, one sin(theta) from dOmega)

  For two identical aligned horizontal paddles separated vertically by gap D,
  the coincidence rate is estimated by 2D numerical integration over zenith
  and azimuth angles using the exact overlapping footprint.

Interactive web version:
  https://atrscintillator.com/cosmic-muon-rate-calculator/
"""

from __future__ import annotations

import argparse
import math
from typing import Dict

# PDG sea-level vertical muon intensity (~70 m^-2 s^-1 sr^-1 = 0.0070 cm^-2 s^-1 sr^-1)
DEFAULT_I0_CM2_S_SR = 0.0070


def single_paddle_muon_rate(
    length_cm: float,
    width_cm: float,
    thickness_cm: float = 0.0,
    i0_cm2_s_sr: float = DEFAULT_I0_CM2_S_SR,
) -> Dict[str, float]:
    """Return sea-level muon crossing rate (Hz and counts/min) for one horizontal paddle."""
    if length_cm <= 0 or width_cm <= 0 or thickness_cm < 0:
        raise ValueError("length_cm and width_cm must be > 0; thickness_cm must be >= 0.")

    area_top = length_cm * width_cm
    rate_top_hz = (math.pi / 2.0) * i0_cm2_s_sr * area_top
    rate_side_hz = (math.pi / 4.0) * i0_cm2_s_sr * (length_cm + width_cm) * thickness_cm
    total_hz = rate_top_hz + rate_side_hz
    return {
        "area_cm2": area_top,
        "rate_top_hz": rate_top_hz,
        "rate_side_hz": rate_side_hz,
        "total_hz": total_hz,
        "total_cpm": total_hz * 60.0,
        "mean_energy_deposit_mev": 2.0 * thickness_cm,  # ~2 MeV/cm MIP in PVT
    }


def two_paddle_coincidence_rate(
    length_cm: float,
    width_cm: float,
    separation_cm: float,
    i0_cm2_s_sr: float = DEFAULT_I0_CM2_S_SR,
    n_theta: int = 120,
    n_phi: int = 90,
) -> float:
    """Estimate vertical two-paddle coincidence rate (Hz) for aligned thin paddles."""
    if separation_cm <= 0:
        return single_paddle_muon_rate(length_cm, width_cm, 0.0, i0_cm2_s_sr)["rate_top_hz"]

    theta_max = math.atan2(math.hypot(length_cm, width_cm), separation_cm)
    d_theta = theta_max / n_theta
    d_phi = (math.pi / 2.0) / n_phi  # 1 quadrant x 4 by symmetry

    integral = 0.0
    for i in range(n_theta):
        theta = (i + 0.5) * d_theta
        tan_t = math.tan(theta)
        weight_t = (math.cos(theta) ** 3) * math.sin(theta) * d_theta
        for j in range(n_phi):
            phi = (j + 0.5) * d_phi
            dx = separation_cm * tan_t * math.cos(phi)
            dy = separation_cm * tan_t * math.sin(phi)
            overlap_x = max(0.0, length_cm - dx)
            overlap_y = max(0.0, width_cm - dy)
            if overlap_x > 0.0 and overlap_y > 0.0:
                integral += overlap_x * overlap_y * weight_t * d_phi

    return 4.0 * i0_cm2_s_sr * integral


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Sea-level cosmic-ray muon rate estimator for plastic scintillator paddles."
    )
    parser.add_argument("--length-cm", type=float, default=100.0, help="Paddle length in cm (default: 100)")
    parser.add_argument("--width-cm", type=float, default=25.0, help="Paddle width in cm (default: 25)")
    parser.add_argument("--thickness-cm", type=float, default=2.0, help="Paddle thickness in cm (default: 2)")
    parser.add_argument("--separation-cm", type=float, default=None, help="Optional vertical gap between 2 aligned paddles (cm)")
    parser.add_argument("--i0", type=float, default=DEFAULT_I0_CM2_S_SR, help="Vertical muon intensity in cm^-2 s^-1 sr^-1 (default: 0.0070)")
    args = parser.parse_args()

    res = single_paddle_muon_rate(args.length_cm, args.width_cm, args.thickness_cm, args.i0)
    print(f"Horizontal paddle: {args.length_cm:.1f} x {args.width_cm:.1f} x {args.thickness_cm:.1f} cm (top area = {res['area_cm2']:.1f} cm^2)")
    print(f"Top-face rate:     {res['rate_top_hz']:.3f} Hz ({res['rate_top_hz']*60:.1f} cpm)")
    print(f"Side-wall rate:    {res['rate_side_hz']:.3f} Hz ({res['rate_side_hz']*60:.1f} cpm)")
    print(f"Total single rate: {res['total_hz']:.3f} Hz ({res['total_cpm']:.1f} cpm)")
    if args.thickness_cm > 0:
        print(f"Approx. vertical MIP energy deposit (~2 MeV/cm): {res['mean_energy_deposit_mev']:.1f} MeV")
    if args.separation_cm is not None:
        coinc_hz = two_paddle_coincidence_rate(args.length_cm, args.width_cm, args.separation_cm, args.i0)
        print(f"Two-paddle coincidence (gap = {args.separation_cm:.1f} cm): {coinc_hz:.3f} Hz ({coinc_hz*60:.1f} cpm)")
    print("Note: Unshielded sea-level estimate neglecting altitude, overburden, and trigger threshold.")


if __name__ == "__main__":
    main()
