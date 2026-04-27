"""
Unit tests for the PRELUDE-PD power calculations.

Tests verify our implementations against:
1. Cohen's published power tables (1988, 2nd ed.)
2. G*Power 3.1 reference values
3. Symmetry, monotonicity, and limit behaviour of the functions

Run with:
    pytest tests/
or:
    python -m unittest tests.test_power_functions
"""
import math
import unittest

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent))

from power_calculations import (
    power_two_sample_ttest,
    power_paired_ttest,
    power_correlation,
    min_detectable_d,
    n_for_correlation,
    fisher_power_simulation,
)


class TestTwoSampleTTest(unittest.TestCase):
    """Compared against Cohen 1988 Table 2.3.5 and G*Power 3.1."""

    def test_cohen_medium_effect(self):
        # Cohen 1988: d=0.5, n=64 per group, alpha=0.05 two-sided gives power ~0.80
        # G*Power confirms power = 0.80 at n=64 per group
        p = power_two_sample_ttest(64, 64, 0.5, 0.05)
        self.assertAlmostEqual(p, 0.80, delta=0.02)

    def test_cohen_large_effect(self):
        # Cohen 1988: d=0.8, n=26 per group gives ~0.80 power
        p = power_two_sample_ttest(26, 26, 0.8, 0.05)
        self.assertAlmostEqual(p, 0.80, delta=0.03)

    def test_null_effect_equals_alpha(self):
        # Power at d=0 equals the type-I error rate
        p = power_two_sample_ttest(50, 50, 0.0, 0.05)
        self.assertAlmostEqual(p, 0.05, delta=0.005)

    def test_monotonic_in_n(self):
        # Power should increase with sample size
        p_small = power_two_sample_ttest(20, 20, 0.5, 0.05)
        p_large = power_two_sample_ttest(100, 100, 0.5, 0.05)
        self.assertLess(p_small, p_large)

    def test_monotonic_in_d(self):
        # Power should increase with effect size
        p_small = power_two_sample_ttest(50, 50, 0.3, 0.05)
        p_large = power_two_sample_ttest(50, 50, 0.8, 0.05)
        self.assertLess(p_small, p_large)

    def test_symmetric_in_groups(self):
        # Swapping group sizes should not change power
        p1 = power_two_sample_ttest(30, 60, 0.5, 0.05)
        p2 = power_two_sample_ttest(60, 30, 0.5, 0.05)
        self.assertAlmostEqual(p1, p2, places=6)


class TestPairedTTest(unittest.TestCase):

    def test_g_power_reference(self):
        # G*Power 3.1: paired t-test, d=0.5, n=34 gives power ~0.80
        # (Cohen 1988 Table 2.4.1 also confirms ~34 needed)
        p = power_paired_ttest(34, 0.5)
        self.assertAlmostEqual(p, 0.80, delta=0.02)

    def test_null_effect_equals_alpha(self):
        p = power_paired_ttest(50, 0.0)
        self.assertAlmostEqual(p, 0.05, delta=0.005)

    def test_monotonic_in_pairs(self):
        p_small = power_paired_ttest(10, 0.5)
        p_large = power_paired_ttest(50, 0.5)
        self.assertLess(p_small, p_large)


class TestCorrelation(unittest.TestCase):
    """Fisher z-transformation power."""

    def test_n_for_rho_03(self):
        # Standard reference: ~84 needed for rho=0.3 at 80% power, alpha=0.05
        n = n_for_correlation(0.30, power_target=0.80, alpha=0.05)
        self.assertIn(n, range(82, 90))

    def test_n_for_rho_05(self):
        # ~29 needed for rho=0.5 at 80% power
        n = n_for_correlation(0.50, power_target=0.80, alpha=0.05)
        self.assertIn(n, range(27, 32))

    def test_power_increases_with_n(self):
        p_small = power_correlation(20, 0.3)
        p_large = power_correlation(100, 0.3)
        self.assertLess(p_small, p_large)


class TestMinDetectableD(unittest.TestCase):

    def test_detected_d_gives_target_power(self):
        # If we find d_min, then power(d_min) ~ target
        d_min = min_detectable_d(50, 50, 0.05, power_target=0.80)
        p = power_two_sample_ttest(50, 50, d_min, 0.05)
        self.assertAlmostEqual(p, 0.80, delta=0.005)

    def test_smaller_alpha_needs_larger_d(self):
        d_uncorrected = min_detectable_d(100, 100, 0.05)
        d_bonferroni = min_detectable_d(100, 100, 0.0042)
        self.assertLess(d_uncorrected, d_bonferroni)


class TestFisherSimulation(unittest.TestCase):

    def test_no_enrichment_gives_low_power(self):
        # Fold enrichment of 1 should give power close to alpha = 0.05
        p = fisher_power_simulation(5000, 2000, 0.001, 1, n_sim=500, seed=42)
        self.assertLess(p, 0.10)

    def test_strong_enrichment_gives_high_power(self):
        # 20-fold enrichment should give very high power
        p = fisher_power_simulation(5000, 2000, 0.001, 20, n_sim=500, seed=42)
        self.assertGreater(p, 0.95)

    def test_reproducibility(self):
        # Same seed gives same result
        p1 = fisher_power_simulation(5000, 2000, 0.001, 5, n_sim=500, seed=123)
        p2 = fisher_power_simulation(5000, 2000, 0.001, 5, n_sim=500, seed=123)
        self.assertEqual(p1, p2)


# ---------------------------------------------------------------------------
# Reproducibility tests: verify the proposal's reported numbers
# ---------------------------------------------------------------------------

class TestProposalReportedValues(unittest.TestCase):
    """These tests directly verify the values reported in the proposal text."""

    def test_aim_1_1_power(self):
        # Aim 1.1: PD=300, HC=60, Bonferroni alpha=0.0042
        # Reported: 74% power at d=0.5; 91% at d=0.6
        alpha_bonf = 0.05 / 12
        self.assertAlmostEqual(power_two_sample_ttest(300, 60, 0.5, alpha_bonf),
                               0.74, delta=0.02)
        self.assertAlmostEqual(power_two_sample_ttest(300, 60, 0.6, alpha_bonf),
                               0.91, delta=0.02)

    def test_aim_1_1_mde(self):
        # Reported: minimum detectable effect at 80% power = 0.53
        alpha_bonf = 0.05 / 12
        mde = min_detectable_d(300, 60, alpha_bonf)
        self.assertAlmostEqual(mde, 0.53, delta=0.02)

    def test_aim_1_2_power(self):
        # Aim 1.2: paired n=20, reported 92% power at d_paired=0.8
        self.assertAlmostEqual(power_paired_ttest(20, 0.8), 0.92, delta=0.02)

    def test_aim_3a_power(self):
        # Aim 3a: n=120, rho=0.25 reported 79%; rho=0.30 reported 92%
        self.assertAlmostEqual(power_correlation(120, 0.25), 0.79, delta=0.02)
        self.assertAlmostEqual(power_correlation(120, 0.30), 0.92, delta=0.02)

    def test_aim_2_mde(self):
        # Aim 2: n_body=80, n_brain=60, Bonferroni; reported MDE = 0.64
        alpha_bonf = 0.05 / 12
        mde = min_detectable_d(80, 60, alpha_bonf)
        self.assertAlmostEqual(mde, 0.64, delta=0.02)


if __name__ == "__main__":
    unittest.main()
