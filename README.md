# Scintillator Calculators

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25586618.svg)](https://doi.org/10.5281/zenodo.25586618)

Lightweight, zero-dependency Python 3 scripts for quick first-order radiation detector and scintillator sizing estimates:

1. **Gamma-Ray Narrow-Beam Attenuation & Thickness (`scintillator_thickness.py`)** — Compares narrow-beam interaction probability, linear attenuation coefficient, attenuation length, and required thickness (50%, 90%, or custom target) across **NaI(Tl)**, **LYSO(Ce)**, **GAGG(Ce)**, and **PVT plastic scintillator** from 20 keV to 3 MeV using exact NIST XCOM mass attenuation coefficients (with optional `--with-coherent` mode).
2. **NaI(Tl) Axial Point-Source Total Efficiency (`nai_efficiency.py`)** — Computes total interaction efficiency, geometric efficiency, and intrinsic efficiency for an isotropic axial point source facing a bare cylindrical NaI(Tl) crystal using Simpson numerical integration and exact NIST XCOM data (without coherent scattering).
3. **Sea-Level Cosmic-Ray Muon Rate (`cosmic_muon_rate.py`)** — Estimates single-paddle sea-level cosmic muon count rates and basic two-paddle vertical coincidence geometry factors using the standard zenith distribution $I(\theta) = I_0 \cos^2\theta$.

These open-source scripts accompany the free browser-based calculators and reference dataset maintained by **ATR Crystal** (*Anterui (Hangzhou) Optoelectronic Technology Co., Ltd.*, a radiation scintillation crystal and plastic scintillator supplier — distinct from FTIR attenuated total reflectance optics):

- Interactive Scintillator Thickness Calculator: https://atrscintillator.com/scintillator-thickness-calculator/
- Interactive NaI(Tl) Point-Source Efficiency Calculator: https://atrscintillator.com/nai-detector-efficiency-calculator/
- Interactive Cosmic Muon Rate Calculator: https://atrscintillator.com/cosmic-muon-rate-calculator/
- Scintillator Material Properties Reference Table: https://atrscintillator.com/scintillator-properties-table/
- Companion Open Dataset (18 scintillators + NIST XCOM tables): https://github.com/atr-crystal/scintillator-properties-dataset

---

## Requirements

- Python 3.8+ (uses only the Python standard library; no third-party dependencies required).

## Quick Start

### 1. Narrow-Beam Scintillator Thickness Comparison

```bash
python scintillator_thickness.py --energy-kev 661.66 --thickness-mm 25.4 --target 0.90
```

Add `--with-coherent` to evaluate NIST XCOM total attenuation **with** coherent (Rayleigh) scattering instead of the default **without** coherent scattering mode.

### 2. Bare Cylindrical NaI(Tl) Point-Source Efficiency

```bash
python nai_efficiency.py --diameter-mm 76.2 --length-mm 76.2 --distance-mm 100 --energy-kev 661.66
```

Includes common gamma-ray presets (`Am-241`, `Co-57`, `Ba-133`, `Na-22`, `Cs-137`, `Co-60-1`, `Co-60-2`, `K-40`) and optional source activity (Bq) to estimate total interactions per second.

### 3. Sea-Level Cosmic-Ray Muon Rate Estimator

```bash
python cosmic_muon_rate.py --length-cm 100 --width-cm 25 --thickness-cm 2
```

Estimates sea-level cosmic muon rate on a horizontal plastic scintillator paddle (and optional two-paddle telescope separation with `--separation-cm`).

---

## Physics Benchmarks & Limitations

### NaI(Tl) Point-Source Benchmark (3" x 3" bare cylinder, 76.2 x 76.2 mm, density 3.67 g/cm^3)

Using exact NIST XCOM total mass attenuation coefficients (without coherent scattering) and Simpson integration over the polar angle:

| Geometry & Energy | `nai_efficiency.py` (`v1.0.1`) | Literature Reference |
|---|---:|---|
| Contact (d = 0 cm), 661.66 keV | `0.365` | Vegors et al. (IDO-16370, 1958): `0.362` |
| Contact (d = 0 cm), 1332.49 keV | `0.294` | Vegors et al. (IDO-16370, 1958): `0.293` |
| d = 10 cm, 661.66 keV | `0.0201` | Heath (IDO-16880-1, 1964): `0.0198` (literature range `0.0183-0.0207`) |
| d = 10 cm, 1332.49 keV | `0.0164` | Heath (IDO-16880-1, 1964): `0.0162` (literature range `0.0162-0.0169`) |

### Changelog (`v1.0.1`)

- Replaced approximate attenuation-grid entries in `scintillator_thickness.py` and `nai_efficiency.py` with exact NIST XCOM tables across the full `20 keV - 3 MeV` grid (`NaI`, `Lu9YSi5O25`, `Gd3Al2Ga3O12`, `C9H10`).
- Unified reference densities with the ATR reference dataset (`LYSO(Ce) = 7.20 g/cm^3`, `GAGG(Ce) = 6.63 g/cm^3`, `NaI(Tl) = 3.67 g/cm^3`, `PVT = 1.023 g/cm^3`).
- Added `--with-coherent` CLI option to `scintillator_thickness.py` so users can switch explicitly between energy-depositing attenuation (without coherent scattering, default) and narrow-beam total attenuation (with coherent scattering).

### Important Scope & Limitations

- **Total interaction vs. full-energy peak (photopeak) efficiency**: Both `scintillator_thickness.py` and `nai_efficiency.py` compute **interaction probability / total efficiency**, not full-energy peak efficiency (which is lower because Compton-scattered photons can escape the crystal).
- **Bare crystal assumption**: Housing walls, optical windows, and reflectors are excluded. For low-energy gamma rays (e.g., 60 keV), a 0.5 mm aluminum housing can attenuate roughly 4% of incident photons.
- **No off-axis, extended-source, well-type, coincidence-summing, or dead-time corrections**: Use Monte Carlo transport codes (Geant4, MCNP, FLUKA) for final detector calibration.
- **Cosmic muon rate**: Uses standard sea-level vertical intensity ($I_0 \approx 70\text{ m}^{-2}\text{s}^{-1}\text{sr}^{-1}$, integrated horizontal flux $\approx 1\text{ cm}^{-2}\text{min}^{-1}$) and neglects altitude, geomagnetic latitude, overburden shielding, and electronic trigger thresholds.

---

## Related Technical Resources

- [Plastic Scintillator Cross-Reference Guide](https://atrscintillator.com/plastic-scintillator-cross-reference/)
- [Encapsulated NaI(Tl) Scintillation Crystals](https://atrscintillator.com/products/general-encapsulated-naitl-scintillator/)
- [GAGG(Ce) Scintillation Crystals](https://atrscintillator.com/products/gaggce/)
- [LYSO(Ce) Scintillation Crystals](https://atrscintillator.com/products/lysoce-crystal/)

## Citation & License

If you use these scripts in teaching, lab notes, or preliminary detector sizing, please cite using `CITATION.cff` or Zenodo Concept DOI [`10.5281/zenodo.25586618`](https://doi.org/10.5281/zenodo.25586618). Released under the [MIT License](LICENSE).
