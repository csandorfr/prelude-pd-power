# Effect-size assumptions and justification

This document describes the literature anchoring for each effect-size assumption used in `power_calculations.py`. Every assumption is conservative relative to published values to avoid over-stating expected power.

## Aim 1.1 — Cross-sectional CyTOF (PD vs HC)

**Test**: two-sample t-test, Bonferroni-corrected for 12 primary T-cell subsets (α = 0.0042).

**Sample size**: 300 PD baseline samples + 60 age-matched controls (STRAT-PARK).

**Assumption**: Cohen's d between 0.4 and 0.7 for PD vs HC differences in T-cell subset proportions.

**Justification**:

- **Williams-Gray et al., J Neuroinflammation 2018** reported reduced CD8+ TEMRA cells (d ≈ 0.5–0.7) and reduced CD28<sup>lo</sup>CD57<sup>hi</sup> CD8+ T cells in mid-stage PD (n=41 vs 41 controls). The original paper's effect sizes computed from reported means and SDs fall in the 0.5–0.7 range.

- **Kouli et al., J Neuroinflammation 2021** replicated the CD8+ TEMRA reduction in newly-diagnosed PD (n=61 vs 63), with smaller effect sizes (d ≈ 0.45–0.55) consistent with earlier-stage disease.

- **Saunders et al., J Neuroimmune Pharmacol 2012** reported impaired Treg suppressive function with effect sizes of d ≈ 0.6–0.8 between PD patients and controls.

**Conservative choice**: We compute power across d = 0.4–0.7. The minimum detectable effect at 80% power with our sample sizes is d = 0.53, which sits comfortably below the literature range.

## Aim 1.1b — Longitudinal paired CyTOF

**Test**: paired t-test, α = 0.05 (uncorrected, exploratory).

**Sample size**: 20 paired pre/post-baseline PBMC samples in STRAT-PARK.

**Assumption**: standardised within-subject change d_paired between 0.5 and 1.0.

**Justification**: This is positioned as exploratory and hypothesis-generating in the proposal. There is limited published longitudinal CyTOF data in PD; we therefore frame the analysis around its minimum detectable effect (d_paired = 0.66 at 80% power), making clear that subtle longitudinal drift will be underpowered while strong shifts will be detectable.

## Aim 1.2 — RBD pre/post phenoconversion

**Test**: paired t-test, α = 0.05.

**Sample size**: ~20 paired pre/post-conversion samples expected from Oxford RBD Discovery Cohort (51 PBMCs already cryopreserved at UK DRI, plus ongoing accrual).

**Assumption**: d_paired ≥ 0.8 at phenoconversion based on the magnitude of α-synuclein-reactive T cell signal change reported in:

- **Lindestam Arlehamn et al., Nat Commun 2020**, where one individual with banked pre- and post-conversion PBMCs showed a striking increase in α-synuclein-reactive T cells across phenoconversion.

- **Johansson et al., NPJ Parkinsons Dis 2025** showed prodromal vs PD differences with effect sizes consistent with d ≈ 0.7–1.0 for cytokine-producing T cell readouts.

**Conservative choice**: 92% power at d_paired = 0.8.

## Aim 1.3 — Fast vs slow converters

**Test**: two-sample t-test, α = 0.05 (uncorrected, exploratory).

**Sample size**: n = 15 + 15.

**Assumption**: large effect sizes (d ≥ 1.0) consistent with the resilience framework.

**Justification**: The resilience hypothesis predicts that preserved Treg function and attenuated effector activation in slow converters versus fast converters should produce large group-level differences. The minimum detectable effect at 80% power is d = 1.06; the analysis is explicitly framed as hypothesis-generating in the proposal.

## Aim 2 — Body-first vs brain-first

**Test**: two-sample t-test, Bonferroni-corrected for 12 subsets (α = 0.0042).

**Sample size**: ~80 body-first (RBD-positive) + ~60 brain-first (hyposmia-only) participants in STRAT-PARK.

**Assumption**: d = 0.6–0.7 for compositional differences between subtypes.

**Justification**:

- **Horsager et al., Brain 2020** showed multi-modal imaging differences between RBD+ and RBD− de novo PD with very large effect sizes (Cohen's d > 1.0) in autonomic and brainstem markers.

- **Borghammer et al., Nat Neurosci 2025** confirmed substantial pathological differences between subtypes in postmortem tissue.

**Conservative choice**: We expect peripheral immune differences to be smaller than imaging differences but biologically plausible at d = 0.6–0.7. Minimum detectable effect at 80% power (Bonferroni) is d = 0.64.

## Aim 3a — Inflammation-SAA correlation

**Test**: Spearman correlation, Fisher z-transformation, α = 0.05.

**Sample size**: n ≈ 120 paired NULISA + SAA samples (STRAT-PARK + NOR-RBD + Oxford OPDC).

**Assumption**: ρ = 0.25–0.35.

**Justification**:

- **Bellomo et al., J Parkinsons Dis 2025** reported ρ ≈ 0.30–0.40 for α-synuclein SAA kinetic parameters (TTT, AUC) versus motor and cognitive clinical scores in PD.

- We assume the inflammation–SAA relationship will be of similar order, supported by the known association between systemic inflammation and PD progression (Williams-Gray ICICLE-PD 2016, Mov Disord).

**Power**: 79% power at ρ = 0.25; 92% at ρ = 0.30.

## Aim 3b — Treg suppressive function vs SAA

**Test**: between-quartile t-test + Spearman correlation, α = 0.05.

**Sample size**: n = 40 (top vs bottom inflammatory-score quartile, 20 each).

**Assumption**: d ≈ 1.0 for between-quartile difference; ρ ≈ 0.40 for continuous correlation.

**Justification**:

- **Thome et al., NPJ Parkinsons Dis 2021** reported large effects (d ≈ 1.2) for Treg suppressive function deficit in PD versus controls.

**Power**: 87% power at d = 1.0; 73% power at ρ = 0.40.

## Aim 4 — Paired blood-CSF single-cell

**Test**: Fisher's exact test of clonotype frequency in CSF vs blood, with simulation-based power estimation.

**Sample size**: n = 30 paired blood-CSF samples (15 fast + 15 slow/non-converters).

**Assumption**: A clonotype with 0.1% baseline frequency in blood that is 5-fold enriched in CSF is detectable per sample.

**Justification**:

- **Schafflick et al., Nat Commun 2020** identified clonally expanded CSF-enriched populations in MS at n=12 paired samples — half our sample size.

- **Wang et al., Cell Discov 2021** identified shared TCR clones between blood and CSF in n=8 PD blood + 6 CSF.

**Power**: 86% to detect 5-fold CSF enrichment, ~100% to detect 10-fold enrichment. Per-cell counts assume ~5,000 PBMC and ~2,000 CSF cells profiled per sample, well within the 10x Genomics 5' multi-omic platform's typical yield.
