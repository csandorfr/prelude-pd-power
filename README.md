# PRELUDE-PD Power Calculations

[![Python](https://img.shields.io/badge/python-%3E%3D3.9-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Reproducible power calculations for the **PRELUDE-PD** grant proposal:
*Decoding the Immune Trajectory of Parkinson's Disease: From Prodromal RBD to Established Motor Disease*.

This repository accompanies the consortium application to the Michael J. Fox Foundation Immune Profiling Insights RFA 2026 (deadline 15 May 2026), and provides the code that generates every power and minimum-detectable-effect value reported in the *Sample Size, Power, and Statistical Methods* section of the proposal.

## Why this is here

Reviewers should be able to verify, replicate, and probe every number in the power section. Rather than asserting power values in prose alone, this repository:

1. Documents the exact statistical assumptions used for each aim.
2. Cites the published literature each effect-size assumption is anchored to.
3. Provides standalone Python code so any reviewer or collaborator can re-run the calculations and adjust assumptions.

## Aims and methods covered

| Aim | Test | Reference |
|-----|------|-----------|
| 1.1 — Cross-sectional CyTOF (PD vs HC) | Two-sample t-test, Bonferroni-corrected | Williams-Gray 2018; Kouli 2021; Saunders 2012 |
| 1.1b — Longitudinal paired CyTOF | Paired t-test | exploratory |
| 1.2 — RBD pre/post phenoconversion | Paired t-test | Postuma 2019; Lindestam Arlehamn 2020 |
| 1.3 — Fast vs slow converters | Two-sample t-test | Di Francesco 2024 |
| 2 — Body-first vs brain-first | Two-sample t-test, Bonferroni-corrected | Horsager 2020; Borghammer 2025 |
| 3a — Inflammation–SAA correlation | Spearman correlation, Fisher z | Bellomo 2025 |
| 3b — Treg suppression vs SAA | Two-sample t-test + correlation | Thome 2021 |
| 4 — Paired blood–CSF single-cell | Fisher's exact (Monte Carlo) | Schafflick 2020; Wang 2021 |

## Quick start

```bash
# clone
git clone https://github.com/<your-username>/prelude-pd-power.git
cd prelude-pd-power

# install dependencies
pip install -r requirements.txt

# run all power calculations
python power_calculations.py
```

## Repository layout

```
prelude-pd-power/
├── README.md                    # this file
├── LICENSE                      # MIT
├── requirements.txt             # Python dependencies
├── power_calculations.py        # main script — reproduces all reported values
├── notebooks/
│   └── power_walkthrough.ipynb  # annotated walkthrough (optional reading)
├── docs/
│   ├── assumptions.md           # detailed effect-size justification
│   └── citations.md             # full bibliography of effect-size sources
└── tests/
    └── test_power_functions.py  # unit tests against published power tables
```

## Statistical methods

### Two-sample and paired t-tests
Power is computed under the non-central t-distribution (`scipy.stats.nct`):

power = P(|T| > t<sub>crit</sub> | H<sub>1</sub>) = 1 - F<sub>nct</sub>(t<sub>crit</sub>; df, λ) + F<sub>nct</sub>(-t<sub>crit</sub>; df, λ)

where the non-centrality parameter λ = d × √n<sub>eff</sub> for two-sample tests (n<sub>eff</sub> = n<sub>1</sub>n<sub>2</sub>/(n<sub>1</sub>+n<sub>2</sub>)) and λ = d<sub>paired</sub> × √n for paired tests.

### Correlation tests
Power for tests of Spearman or Pearson correlation uses the Fisher z-transformation:

z = ½ ln((1+ρ)/(1−ρ)),  SE = 1/√(n−3)

with significance assessed under the standard normal.

### Single-cell clonotype enrichment (Aim 4)
Because Aim 4 tests for compartment-specific clonotype enrichment rather than a parametric mean difference, power is estimated by Monte Carlo simulation of a 2×2 contingency table (Fisher's exact test) under specified blood-baseline frequency and CSF fold-enrichment.

## Effect-size assumptions

Each aim's effect-size assumption is anchored to specific published values. See [`docs/assumptions.md`](docs/assumptions.md) for full justification. In summary:

- **Aim 1.1** assumes d = 0.4–0.7 based on Williams-Gray 2018 (CD8+ TEMRA reduction in PD), Kouli 2021 (replicated reduction in newly-diagnosed PD), and Saunders 2012 (Treg suppressive deficit).
- **Aim 3a** assumes ρ = 0.25–0.35 based on Bellomo 2025 reporting ρ ≈ 0.30–0.40 for SAA kinetic parameters versus clinical scores.
- **Aim 3b** assumes d ≈ 1.0 based on Thome 2021 (d ≈ 1.2 for ex vivo Treg suppressive deficit in PD vs HC).
- **Aim 4** is anchored to the published precedent of Schafflick 2020 (n=12 paired blood-CSF in MS) and Wang 2021 (n=8 PD blood + 6 CSF) — our n=30 represents a ~3-fold increase over the largest published PD precedent.

## Citing this repository

If you use this code, please cite:

> PRELUDE-PD consortium (2026). *Power calculations for the PRELUDE-PD grant proposal.* GitHub repository, https://github.com/<your-username>/prelude-pd-power.

## License

MIT — see [LICENSE](LICENSE).

## Contact

Principal Investigator: Prof. Charalampos (Harris) Tzoulis, University of Bergen / Neuro-SysMed Centre.
Analytical lead: Dr. Cynthia Sandor, Imperial College London.

For questions about this repository specifically, please open an issue.
