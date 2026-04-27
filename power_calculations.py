"""
PRELUDE-PD power calculations.

Decoding the Immune Trajectory of Parkinson's Disease:
From Prodromal RBD to Established Motor Disease.

This script reproduces all power calculations reported in the
"Sample Size, Power, and Statistical Methods" section of the PRELUDE-PD
proposal to the Michael J. Fox Foundation Immune Profiling Insights RFA 2026.

All calculations use the non-central t-distribution for two-sample and
paired t-tests, and Fisher z-transformation for correlation tests.
Effect-size assumptions are anchored to the published PD immune-phenotyping
literature (citations in the README).

Usage:
    python power_calculations.py

Requirements:
    Python >= 3.9
    scipy >= 1.10
    numpy >= 1.24

Author: PRELUDE-PD consortium
License: MIT
"""
from __future__ import annotations

from math import sqrt, ceil

import numpy as np
from scipy import stats


# ---------------------------------------------------------------------------
# Core power functions
# ---------------------------------------------------------------------------

def power_two_sample_ttest(n1: int, n2: int, d: float, alpha: float) -> float:
    """Power for a two-sided two-sample t-test under the non-central
    t-distribution.

    Parameters
    ----------
    n1, n2 : int
        Group sample sizes.
    d : float
        Cohen's d effect size (standardised mean difference).
    alpha : float
        Significance threshold (two-sided).

    Returns
    -------
    power : float
        Probability of rejecting the null when the alternative is true.
    """
    n_eff = (n1 * n2) / (n1 + n2)
    ncp = d * sqrt(n_eff)
    df = n1 + n2 - 2
    t_crit = stats.t.ppf(1 - alpha / 2, df)
    power = 1 - stats.nct.cdf(t_crit, df, ncp) + stats.nct.cdf(-t_crit, df, ncp)
    return power


def power_paired_ttest(n_pairs: int, d_paired: float, alpha: float = 0.05) -> float:
    """Power for a two-sided paired t-test.

    Parameters
    ----------
    n_pairs : int
        Number of paired observations.
    d_paired : float
        Within-subject standardised change (mean change / SD of change).
    alpha : float
        Two-sided significance threshold. Default 0.05.

    Returns
    -------
    power : float
        Probability of rejecting the null.
    """
    df = n_pairs - 1
    ncp = d_paired * sqrt(n_pairs)
    t_crit = stats.t.ppf(1 - alpha / 2, df)
    return 1 - stats.nct.cdf(t_crit, df, ncp) + stats.nct.cdf(-t_crit, df, ncp)


def power_correlation(n: int, rho: float, alpha: float = 0.05) -> float:
    """Power for a two-sided test of Pearson/Spearman correlation
    using Fisher z-transformation.

    Parameters
    ----------
    n : int
        Sample size.
    rho : float
        Hypothesised correlation under the alternative.
    alpha : float
        Two-sided significance threshold. Default 0.05.

    Returns
    -------
    power : float
    """
    z_alpha = stats.norm.ppf(1 - alpha / 2)
    fisher_z = 0.5 * np.log((1 + rho) / (1 - rho))
    se = 1 / sqrt(n - 3)
    ncp = fisher_z / se
    return 1 - stats.norm.cdf(z_alpha - ncp) + stats.norm.cdf(-z_alpha - ncp)


def min_detectable_d(n1: int, n2: int, alpha: float, power_target: float = 0.80) -> float:
    """Minimum Cohen's d detectable at a target power for a two-sample t-test,
    found by bisection.
    """
    lo, hi = 0.05, 2.0
    for _ in range(50):
        mid = (lo + hi) / 2
        if power_two_sample_ttest(n1, n2, mid, alpha) < power_target:
            lo = mid
        else:
            hi = mid
    return mid


def n_for_correlation(rho_target: float, power_target: float = 0.80,
                      alpha: float = 0.05) -> int:
    """Required sample size for detecting a correlation of magnitude rho_target
    at a target power, using Fisher z-transformation.
    """
    z_alpha = stats.norm.ppf(1 - alpha / 2)
    z_beta = stats.norm.ppf(power_target)
    fisher_z = 0.5 * np.log((1 + rho_target) / (1 - rho_target))
    n_required = ((z_alpha + z_beta) / fisher_z) ** 2 + 3
    return ceil(n_required)


def fisher_power_simulation(n_blood_cells: int, n_csf_cells: int,
                            blood_freq: float, fold_enrichment: float,
                            n_sim: int = 2000, seed: int = 42) -> float:
    """Estimate power for Fisher's exact test of clonotype enrichment
    in cerebrospinal fluid versus blood, by Monte Carlo simulation.

    Parameters
    ----------
    n_blood_cells, n_csf_cells : int
        Number of cells profiled per compartment per sample.
    blood_freq : float
        Baseline frequency of the clonotype in blood (per cell).
    fold_enrichment : float
        Enrichment factor in CSF relative to blood.
    n_sim : int
        Number of Monte Carlo replicates.
    seed : int
        Random seed for reproducibility.

    Returns
    -------
    power : float
        Estimated probability of significance at alpha = 0.05.
    """
    rng = np.random.default_rng(seed)
    csf_freq = blood_freq * fold_enrichment
    significant = 0
    for _ in range(n_sim):
        k_blood = rng.binomial(n_blood_cells, blood_freq)
        k_csf = rng.binomial(n_csf_cells, csf_freq)
        table = [[k_blood, n_blood_cells - k_blood],
                 [k_csf, n_csf_cells - k_csf]]
        try:
            _, p = stats.fisher_exact(table)
            if p < 0.05:
                significant += 1
        except ValueError:
            pass
    return significant / n_sim


# ---------------------------------------------------------------------------
# Main reporting routine
# ---------------------------------------------------------------------------

def header(text: str) -> None:
    print()
    print("=" * 80)
    print(text)
    print("=" * 80)


def main() -> None:

    header("PRELUDE-PD POWER CALCULATIONS")

    # --------------------------------------------------------------- Aim 1.1
    header("AIM 1.1: cross-sectional CyTOF (STRAT-PARK PD vs HC)")
    n_pd, n_hc = 300, 60
    n_subsets = 12
    alpha_bonf = 0.05 / n_subsets
    print(f"PD = {n_pd}, HC = {n_hc}")
    print(f"Bonferroni-adjusted alpha = {alpha_bonf:.4f} ({n_subsets} primary subsets)")
    print(f"Reference effect sizes from Williams-Gray 2018, Kouli 2021, Saunders 2012: d = 0.4-0.8")
    print()
    print("Power (Bonferroni-adjusted):")
    for d in (0.4, 0.5, 0.6, 0.7):
        p = power_two_sample_ttest(n_pd, n_hc, d, alpha_bonf)
        print(f"  d = {d}: power = {p:.3f}")
    mde = min_detectable_d(n_pd, n_hc, alpha_bonf)
    print(f"\nMinimum detectable effect at 80% power: d = {mde:.3f}")

    # -------------------------------------------------------------- Aim 1.1b
    header("AIM 1.1b: longitudinal paired CyTOF (STRAT-PARK n=20 pairs)")
    n_pairs = 20
    print(f"Paired samples = {n_pairs}")
    print()
    print("Power (paired t-test, alpha = 0.05):")
    for d in (0.5, 0.7, 0.9, 1.0):
        p = power_paired_ttest(n_pairs, d)
        print(f"  d_paired = {d}: power = {p:.3f}")
    mde_pair = next(d for d in np.arange(0.05, 2.0, 0.001)
                    if power_paired_ttest(n_pairs, d) >= 0.80)
    print(f"\nMinimum detectable d_paired at 80% power: {mde_pair:.3f}")

    # ---------------------------------------------------------- Aim 1.2/1.3
    header("AIM 1.2/1.3: RBD pre/post conversion + fast vs slow")
    n_pairs_rbd = 20
    print(f"Aim 1.2 paired pre/post conversion: n = {n_pairs_rbd}")
    print("Power (paired t-test, alpha = 0.05):")
    for d in (0.6, 0.8, 1.0, 1.2):
        p = power_paired_ttest(n_pairs_rbd, d)
        print(f"  d_paired = {d}: power = {p:.3f}")

    print(f"\nAim 1.3 fast vs slow converters: n = 15 + 15")
    print("Power (two-sample t-test, alpha = 0.05):")
    for d in (0.6, 0.8, 1.0, 1.2):
        p = power_two_sample_ttest(15, 15, d, 0.05)
        print(f"  d = {d}: power = {p:.3f}")
    mde_15 = min_detectable_d(15, 15, 0.05)
    print(f"\nMinimum detectable d at 80% power: {mde_15:.3f}")

    # ----------------------------------------------------------------- Aim 2
    header("AIM 2: body-first vs brain-first")
    n_body, n_brain = 80, 60
    print(f"Body-first n = {n_body}, Brain-first n = {n_brain}")
    print("Power (Bonferroni for 12 subsets):")
    for d in (0.4, 0.5, 0.6, 0.7):
        p = power_two_sample_ttest(n_body, n_brain, d, alpha_bonf)
        print(f"  d = {d}: power = {p:.3f}")
    mde_aim2 = min_detectable_d(n_body, n_brain, alpha_bonf)
    print(f"\nMinimum detectable d at 80% power (Bonferroni): {mde_aim2:.3f}")

    # ---------------------------------------------------------------- Aim 3a
    header("AIM 3a: inflammation-SAA correlation")
    n_corr = 120
    print(f"Sample size = {n_corr}")
    print("Reference: Bellomo et al. 2025 reported rho = 0.30-0.40 for SAA kinetics vs clinical scores")
    print()
    print("Power (alpha = 0.05):")
    for rho in (0.20, 0.25, 0.30, 0.35):
        p = power_correlation(n_corr, rho)
        print(f"  rho = {rho}: power = {p:.3f}")
    print()
    print("Required n for 80% power:")
    for rho in (0.20, 0.25, 0.30):
        print(f"  rho = {rho}: n = {n_for_correlation(rho)}")

    # ---------------------------------------------------------------- Aim 3b
    header("AIM 3b: Treg suppressive function vs SAA (subset)")
    n_treg = 40
    print(f"Sample size = {n_treg} (top vs bottom inflammatory quartile, n=20 each)")
    print("Reference: Thome 2021 reported large effect (d ~ 1.2) for Treg suppressive deficit in PD")
    print()
    print("Power for between-quartile difference (alpha = 0.05):")
    for d in (0.6, 0.8, 1.0):
        p = power_two_sample_ttest(20, 20, d, 0.05)
        print(f"  d = {d}: power = {p:.3f}")
    print()
    print("Power for Spearman correlation (alpha = 0.05):")
    for rho in (0.30, 0.40, 0.50):
        p = power_correlation(n_treg, rho)
        print(f"  rho = {rho}: power = {p:.3f}")

    # ----------------------------------------------------------------- Aim 4
    header("AIM 4: paired blood-CSF single-cell")
    n_aim4 = 30
    print(f"Paired blood-CSF samples = {n_aim4} (15 fast + 15 slow/non-converters)")
    print("Cells profiled per sample: ~5,000-10,000 PBMC + ~1,000-3,000 CSF")
    print()
    print("Power to detect CSF clonotype enrichment vs blood (Fisher's exact, alpha = 0.05):")
    print("(Monte Carlo simulation: 1000 replicates)")
    print(f"  Blood freq 0.1%, 5x CSF enrichment:  {fisher_power_simulation(5000, 2000, 0.001, 5, 1000):.3f}")
    print(f"  Blood freq 0.1%, 10x CSF enrichment: {fisher_power_simulation(5000, 2000, 0.001, 10, 1000):.3f}")
    print(f"  Blood freq 0.5%, 5x CSF enrichment:  {fisher_power_simulation(5000, 2000, 0.005, 5, 1000):.3f}")
    print()
    print("Fast vs slow converters within Aim 4 (n = 15 + 15):")
    for d in (0.7, 0.9, 1.1):
        p = power_two_sample_ttest(15, 15, d, 0.05)
        print(f"  d = {d}: power = {p:.3f}")

    print()
    print("=" * 80)
    print("END OF POWER CALCULATIONS")
    print("=" * 80)


if __name__ == "__main__":
    main()
