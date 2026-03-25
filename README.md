# Gaia DR3 692538600029976064 — Dormant Black Hole Candidate

Multi-wavelength analysis of the dormant black-hole candidate
**Gaia DR3 692538600029976064**, an F-type subgiant + dark companion
binary from the Gaia DR3 Non-Single-Star (NSS) catalogue.

| Property | Value |
|---|---|
| Source ID | Gaia DR3 692538600029976064 |
| Solution type | AstroSpectroSB1 |
| Primary | F-subgiant (Teff = 6364 K, log g = 3.80) |
| M₁ | 1.16 ± 0.35 M☉ |
| M₂ (true mass) | 9.08 +1.42/-1.24 M☉ |
| Period | 587.64 ± 1.19 d |
| Eccentricity | 0.176 ± 0.012 |
| Distance | ~894 pc |
| NSS significance | 191.3σ |
| Verdict | **STRONG BH CANDIDATE** (pending RV) |

## Repository structure

```
dr3-692538-black-hole-candidate/
├── scripts/
│   ├── 01_build_target_dataset.py   # Gaia TAP + VizieR + SIMBAD queries
│   ├── 02_fit_sed_extinction.py     # SED analysis & extinction
│   ├── 03_compute_mass_posterior.py # MC mass posterior (500K draws)
│   ├── 04_companion_exclusion.py    # Luminous companion exclusion
│   ├── 05_alternative_scenarios.py  # 7 non-BH scenario tests
│   ├── 06_make_figures.py           # Publication figures
│   ├── 07_sensitivity_analysis.py   # M1/parallax/threshold sweeps
│   └── 08_archival_checks.py        # Variability, X-ray, literature
├── paper/
│   ├── manuscript.tex               # MNRAS-format paper
│   ├── references.bib               # Bibliography
│   ├── figures/                     # Generated figures (PDF)
│   └── tables/                      # Generated tables
├── results/                         # JSON output from each script
├── data/
│   └── metadata_notes.md            # Source parameter reference
└── docs/
```

## Quick start

```bash
# Install dependencies
pip install -r requirements.txt

# Run the full pipeline (scripts 02–08; 01 requires internet)
cd scripts
python 02_fit_sed_extinction.py
python 03_compute_mass_posterior.py
python 04_companion_exclusion.py
python 05_alternative_scenarios.py
python 06_make_figures.py
python 07_sensitivity_analysis.py
python 08_archival_checks.py

# Compile the paper
cd ../paper
pdflatex manuscript
bibtex manuscript
pdflatex manuscript
pdflatex manuscript
```

## Key results

- **M₂ = 9.08 M☉** (true mass from AstroSpectroSB1 combined orbit)
- **P(BH > 5 M☉) > 99%** from Monte Carlo posterior
- 4/7 non-BH scenarios excluded, 2 strongly disfavoured, 1 pending UV
- No X-ray detection (ROSAT) — consistent with dormant system
- Predicted K₁ ≈ 47 km/s — easily confirmable with ground-based RV

## Citation

If you use this work, please cite:

> Ayala-Baez, J. (2026). Gaia DR3 692538600029976064: A Strong Dormant
> Black Hole Candidate from Combined Astrometric–Spectroscopic Orbital
> Solution with an F-type Subgiant Primary. MNRAS (submitted).

## License

MIT License — see [LICENSE](LICENSE).
