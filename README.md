# Gaia DR3 2469926638416055296 — Intermediate-Mass Black Hole Candidate

[![arXiv](https://img.shields.io/badge/arXiv-TBD-b31b1b.svg)](https://arxiv.org/abs/TBD)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

## Overview

Publication-ready analysis of **Gaia DR3 2469926638416055296**, an intermediate-mass
black-hole (IMBH) candidate identified via the Gaia DR3 non-single-star (NSS) catalogue.

| Property | Value |
|---|---|
| Gaia DR3 Source ID | 2469926638416055296 |
| RA, Dec (J2016.0) | 17.3663°, −10.5797° |
| *l*, *b* | 138.18°, −72.92° |
| *G* magnitude | 15.449 |
| Parallax | 0.477 ± 0.121 mas (d ≈ 2098 pc) |
| Orbital period | 582.1 ± 4.1 d |
| Eccentricity | 0.743 ± 0.065 |
| Primary mass (M₁) | ~1.0 M☉ (G8–K0 IV subgiant) |
| Companion mass (M₂) | 52.1 M☉ (true mass; Orbital solution) |
| NSS solution type | Orbital (astrometric) |
| Astrometric significance | 18.2σ |
| Population | Galactic halo (|z| ≈ 2.0 kpc) |

The companion mass of ~52 M☉ places this firmly in the intermediate-mass
black-hole regime, exceeding Gaia BH3 (33 M☉) by ~60%. A key result is
that M₂ is **nearly independent of M₁**: because M₂ >> M₁, varying M₁
from 0.5 to 2.0 M☉ shifts M₂ by only ~3 M☉. Five of seven non-BH
scenarios are firmly excluded (MS companion, WD, NS, hierarchical triple,
stripped He star). The source lies at high Galactic latitude (b = −72.9°)
in the Galactic halo, with no SIMBAD match — a novel discovery candidate.

## Repository Structure

```
dr3-2469926-black-hole-candidate/
├── scripts/
│   ├── 01_build_target_dataset.py   # Gaia TAP + VizieR + SIMBAD queries
│   ├── 02_fit_sed_extinction.py     # SED fitting, extinction analysis
│   ├── 03_compute_mass_posterior.py  # Mass posterior & IMBH analysis
│   ├── 04_companion_exclusion.py    # Luminous-companion exclusion (SED test)
│   ├── 05_alternative_scenarios.py  # WD / NS / MS / stripped-He scenarios
│   ├── 06_make_figures.py           # Publication figures
│   ├── 07_sensitivity_analysis.py   # M₁ sweep (demonstrates M₂ insensitivity)
│   └── 08_archival_checks.py        # Variability, neighbours, X-ray, kinematics
├── paper/
│   ├── manuscript.tex               # MNRAS-format LaTeX manuscript
│   ├── references.bib               # BibTeX bibliography
│   ├── figures/                     # Generated figures (PDF)
│   └── tables/                      # Generated tables
├── results/                         # JSON output from each script
├── data/
│   └── metadata_notes.md            # Source parameter reference
├── .gitignore
└── README.md
```

## Quick Start

### Prerequisites

- Python ≥ 3.10
- LaTeX distribution with BibTeX (e.g. MiKTeX, TeX Live)

### Installation

```bash
git clone https://github.com/jayalabaez/dr3-2469926-black-hole-candidate.git
cd dr3-2469926-black-hole-candidate
pip install -r requirements.txt
```

### Run the Analysis

Execute the scripts in order:

```bash
cd scripts
python 01_build_target_dataset.py
python 02_fit_sed_extinction.py
python 03_compute_mass_posterior.py
python 04_companion_exclusion.py
python 05_alternative_scenarios.py
python 06_make_figures.py
python 07_sensitivity_analysis.py
python 08_archival_checks.py
```

### Compile the Manuscript

```bash
cd ../paper
pdflatex manuscript
bibtex manuscript
pdflatex manuscript
pdflatex manuscript
```

## Key Results

- **Companion mass**: M₂ = 52.1 ± 5.2 M☉ (68% CI: [46.9, 57.3] M☉).
- **P(M₂ > 30 M☉) = 100%**: Firmly in the IMBH regime.
- **M₂ insensitive to M₁**: Varying M₁ from 0.5 to 2.0 M☉ shifts M₂ by only ~3 M☉.
- **Five scenarios excluded**: MS companion (60,000× brighter than primary), WD
  (36× Chandrasekhar), NS (23× TOV), triple (luminosity + stability), stripped He
  star (500,000 L☉).
- **Halo population**: |z| ≈ 2.0 kpc, consistent with old/metal-poor formation channel.
- **High eccentricity** (e = 0.743) consistent with natal kick or dynamical origin.
- **No SIMBAD match**: Novel discovery candidate.

## Citation

If you use this analysis, please cite:

```bibtex
@ARTICLE{AyalaJoel2025_DR3_2469926,
  author  = {{Ayala}, Joel},
  title   = {{A ~52 M_sun Intermediate-Mass Black Hole Candidate in the
              Galactic Halo from Astrometric Orbital Solution
              (Gaia DR3 2469926638416055296)}},
  year    = {2025},
  note    = {GitHub repository},
  url     = {https://github.com/jayalabaez/dr3-2469926-black-hole-candidate}
}
```

## License

This project is licensed under the MIT License — see [LICENSE](LICENSE).

## Acknowledgements

This work has made use of data from the European Space Agency (ESA) mission
*Gaia* (https://www.cosmos.esa.int/gaia), processed by the Gaia Data
Processing and Analysis Consortium (DPAC).
