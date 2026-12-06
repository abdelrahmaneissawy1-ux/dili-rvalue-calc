"""Unit and CLI integration tests for dili-rvalue-calc."""

from __future__ import annotations

import csv
import json
import tempfile
import unittest
from pathlib import Path

from dili_rvalue_calc import (
    assess_regimen_burden,
    calculate_renal_function,
    evaluate_diki,
    evaluate_dili,
)
from dili_rvalue_calc.cli import main as cli_main


class TestHepatotoxicity(unittest.TestCase):
    def test_hepatocellular_and_hys_law(self) -> None:
        res = evaluate_dili(
            alt=560,
            alt_uln=40,
            alp=144,
            alp_uln=120,
            ast=440,
            ast_uln=40,
            tbl=3.6,
            tbl_uln=1.2,
        )
        self.assertAlmostEqual(res.r_value, 11.667, places=3)
        self.assertEqual(res.pattern, "Hepatocellular")
        self.assertTrue(res.meets_easl_dili_threshold)
        self.assertTrue(res.fda_hys_law_biochemical)
        self.assertTrue(res.robles_diaz_nr_hys_law)

    def test_exact_r_cutoffs(self) -> None:
        r5 = evaluate_dili(alt=200, alt_uln=40, alp=120, alp_uln=120)
        self.assertEqual(r5.r_value, 5.0)
        self.assertEqual(r5.pattern, "Hepatocellular")

        r2 = evaluate_dili(alt=80, alt_uln=40, alp=120, alp_uln=120)
        self.assertEqual(r2.r_value, 2.0)
        self.assertEqual(r2.pattern, "Cholestatic")

        rmix = evaluate_dili(alt=140, alt_uln=40, alp=120, alp_uln=120)
        self.assertEqual(rmix.r_value, 3.5)
        self.assertEqual(rmix.pattern, "Mixed")

    def test_fda_vs_robles_diaz_nr_divergence(self) -> None:
        # AST-predominant injury (12x ULN) with ALP at 2.1x ULN:
        # Standard R = 4.0 / 2.1 = 1.905 (Cholestatic) and FDA Hy's Law = False (ALP >= 2x ULN),
        # whereas Robles-Diaz nR = 12.0 / 2.1 = 5.714 (Hepatocellular) and nR Hy's Law = True.
        res = evaluate_dili(
            alt=160,
            alt_uln=40,
            alp=252,
            alp_uln=120,
            ast=480,
            ast_uln=40,
            tbl=3.0,
            tbl_uln=1.2,
        )
        self.assertAlmostEqual(res.r_value, 1.905, places=3)
        self.assertEqual(res.pattern, "Cholestatic")
        self.assertAlmostEqual(res.nr_value or 0.0, 5.714, places=3)
        self.assertEqual(res.nr_pattern, "Hepatocellular")
        self.assertFalse(res.fda_hys_law_biochemical)
        self.assertTrue(res.robles_diaz_nr_hys_law)

    def test_invalid_inputs_raise_value_error(self) -> None:
        with self.assertRaises(ValueError):
            evaluate_dili(alt=100, alt_uln=0, alp=100, alp_uln=120)
        with self.assertRaises(ValueError):
            evaluate_dili(alt=100, alt_uln=40, alp=100, alp_uln=120, ast=80)


class TestNephrotoxicityAndRenalFunction(unittest.TestCase):
    def test_kdigo_stages(self) -> None:
        # Stage 0
        s0 = evaluate_diki(scr_current=0.95, scr_baseline=0.90, within_48h=True)
        self.assertEqual(s0.kdigo_aki_stage, 0)
        self.assertFalse(s0.aki_detected)

        # Stage 1 via +0.3 mg/dL within 48h even when ratio < 1.5
        s1_acute = evaluate_diki(scr_current=1.40, scr_baseline=1.10, within_48h=True)
        self.assertEqual(s1_acute.kdigo_aki_stage, 1)

        # Same +0.3 mg/dL over >48h (ratio 1.27 < 1.5) does not meet KDIGO Stage 1
        s0_slow = evaluate_diki(scr_current=1.40, scr_baseline=1.10, within_48h=False)
        self.assertEqual(s0_slow.kdigo_aki_stage, 0)

        # Stage 2 (2.0x to <3.0x)
        s2 = evaluate_diki(scr_current=2.05, scr_baseline=0.85, within_48h=True)
        self.assertEqual(s2.kdigo_aki_stage, 2)

        # Stage 3 via SCr >= 4.0 mg/dL with acute +0.3 increase
        s3 = evaluate_diki(scr_current=4.10, scr_baseline=3.70, within_48h=True)
        self.assertEqual(s3.kdigo_aki_stage, 3)

        # Stage 3 via RRT
        s3_rrt = evaluate_diki(scr_current=1.80, scr_baseline=1.50, on_rrt=True)
        self.assertEqual(s3_rrt.kdigo_aki_stage, 3)

    def test_ckd_epi_2021_and_cockcroft_gault(self) -> None:
        # Reference point (Inker et al., NEJM 2021): Male, age 50, SCr 0.9 mg/dL => 142 * 0.9938^50 = 104.05
        male_ref = calculate_renal_function(scr_mg_dl=0.9, age_years=50, sex="M", weight_kg=72, height_cm=175)
        self.assertAlmostEqual(male_ref.ckd_epi_2021_egfr, 104.05, places=2)
        # Cockcroft-Gault: ((140 - 50) * 72) / (72 * 0.9) = 90 / 0.9 = 100.0 mL/min
        self.assertAlmostEqual(male_ref.cockcroft_gault_crcl_ml_min or 0.0, 100.0, places=2)
        self.assertIsNotNone(male_ref.deindexed_ckd_epi_ml_min)

        # Reference point: Female, age 50, SCr 0.7 mg/dL => 142 * 0.9938^50 * 1.012 = 105.30
        female_ref = calculate_renal_function(scr_mg_dl=0.7, age_years=50, sex="female", weight_kg=60)
        self.assertAlmostEqual(female_ref.ckd_epi_2021_egfr, 105.30, places=2)

        with self.assertRaises(ValueError):
            calculate_renal_function(scr_mg_dl=0.8, age_years=16, sex="M")


class TestRegimenBurdenAndCLI(unittest.TestCase):
    def test_triple_whammy_and_synonyms(self) -> None:
        res = assess_regimen_burden(["Ibuprofen", "Lisinopril", "HCTZ", "Augmentin"])
        self.assertIn("amoxicillin-clavulanate", res.livertox_cat_a_agents)
        self.assertIn("hydrochlorothiazide", res.nephrotoxic_agents)
        self.assertTrue(any("TRIPLE_WHAMMY" in f for f in res.interaction_flags))

    def test_vancomycin_piptazo_flag(self) -> None:
        res = assess_regimen_burden(["vancomycin", "Tazocin"])
        self.assertTrue(any("VANCOMYCIN_PIPTAZO" in f for f in res.interaction_flags))

    def test_cohort_cli_end_to_end(self) -> None:
        repo_root = Path(__file__).resolve().parents[1]
        sample_csv = repo_root / "examples" / "sample_inpatient_cohort.csv"

        with tempfile.TemporaryDirectory() as tmpdir:
            out_csv = Path(tmpdir) / "annotated.csv"
            summary_json = Path(tmpdir) / "summary.json"
            rc = cli_main(["cohort", str(sample_csv), "-o", str(out_csv), "--summary", str(summary_json)])
            self.assertEqual(rc, 0)
            self.assertTrue(out_csv.exists())
            self.assertTrue(summary_json.exists())

            summary = json.loads(summary_json.read_text(encoding="utf-8"))
            self.assertEqual(summary["total_patients"], 6)
            self.assertEqual(summary["fda_hys_law_cases"], 1)
            self.assertEqual(summary["robles_diaz_nr_hys_law_cases"], 2)
            self.assertEqual(summary["kdigo_aki_any"], 2)
            self.assertEqual(summary["combined_dili_and_diki_cases"], 1)
            self.assertEqual(summary["triple_whammy_regimens"], 1)

            with out_csv.open("r", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh))
                self.assertEqual(len(rows), 6)
                self.assertEqual(rows[0]["dili_pattern"], "Hepatocellular")
                self.assertEqual(rows[3]["kdigo_aki_stage"], "2")


if __name__ == "__main__":
    unittest.main()
