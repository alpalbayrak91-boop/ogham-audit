"""Unit, offline-fixture, snapshot-integrity, and cross-process determinism tests for ogham_audit."""

from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from ogham_audit.analyzer import render_markdown, run_full_audit
from ogham_audit.cli import main as cli_main
from ogham_audit.codec import (
    AICME_LETTERS,
    LETTER_TO_AICME,
    LETTER_TO_WEIGHT,
    optimal_matrix_cost,
    parse_reading,
    strict_legible_runs,
)
from ogham_audit.corpus import CANONICAL_SHA256_PREFIXES, load_corpus
from ogham_audit.stats import (
    cohens_kappa_binary,
    exact_aicme_permutation_test,
    exact_sign_test_two_sided,
    fisher_exact_two_sided,
    paired_sign_flip_permutation_p,
    stone_cluster_bootstrap_or_ci,
)

ROOT_DIR = Path(__file__).resolve().parent.parent
FIXTURE_DIR = ROOT_DIR / "tests" / "fixtures"
DATA_DIR = ROOT_DIR / "data"
SNAPSHOT_PATH = DATA_DIR / "ogham_datav1_audit_snapshot.json"


class TestOghamCodecAndStats(unittest.TestCase):
    def test_01_matrix_invariants(self) -> None:
        self.assertEqual(len(LETTER_TO_AICME), 20)
        self.assertEqual(len(LETTER_TO_WEIGHT), 20)
        for a in (1, 2, 3, 4):
            self.assertEqual(len(AICME_LETTERS[a]), 5)
            self.assertEqual([LETTER_TO_WEIGHT[c] for c in AICME_LETTERS[a]], [1, 2, 3, 4, 5])

    def test_02_parser_single_vs_multi_brackets_and_formula(self) -> None:
        toks = parse_reading("L[E]GG [MAQ]I D[O]V[A]TUC[I]")
        self.assertEqual((toks[0].symbol, toks[0].in_bracket, toks[0].single_bracket), ("L", False, False))
        self.assertEqual((toks[1].symbol, toks[1].in_bracket, toks[1].single_bracket), ("E", True, True))
        maq = [t for t in toks if t.word_index == 1]
        self.assertTrue(all(t.is_formula_word for t in maq))
        self.assertEqual([t.single_bracket for t in maq], [False, False, False, False])
        self.assertTrue(toks[-1].is_final_char)
        self.assertFalse(toks[-2].is_final_char)

    def test_03_strict_legible_runs_breaks_on_lacuna_and_merges_spaces(self) -> None:
        runs = strict_legible_runs("AB [E] CD[...]EF ŋ")
        self.assertEqual(runs, [["A", "B"], ["C", "D"], ["E", "F", "NG"]])

    def test_04_optimal_matrix_cost_exact(self) -> None:
        self.assertAlmostEqual(optimal_matrix_cost({"A": 10, "B": 10, "C": 10, "D": 10}), 1.0, places=9)
        counts = {ch: 5 for ch in ("A", "O", "U", "E", "I", "B", "L", "S")}
        self.assertAlmostEqual(optimal_matrix_cost(counts), 1.5, places=9)

    def test_05_fisher_exact_matches_analytic_table(self) -> None:
        or_val, p_val = fisher_exact_two_sided(4, 0, 0, 4)
        self.assertEqual(or_val, float("inf"))
        self.assertAlmostEqual(p_val, 2.0 / 70.0, places=12)
        or2, p2 = fisher_exact_two_sided(5, 5, 5, 5)
        self.assertAlmostEqual(or2, 1.0, places=12)
        self.assertAlmostEqual(p2, 1.0, places=12)

    def test_06_exact_aicme_120_permutation_extremes(self) -> None:
        res_worst = exact_aicme_permutation_test(("H", "D", "T", "C", "Q"), {"H": 1, "D": 2, "T": 3, "C": 4, "Q": 5})
        self.assertEqual(res_worst["rank_worst"], 1)
        self.assertAlmostEqual(res_worst["p_worse_or_equal"], 1.0 / 120.0, places=4)
        self.assertAlmostEqual(res_worst["efficiency_eta"], -1.0, places=4)

        res_best = exact_aicme_permutation_test(("H", "D", "T", "C", "Q"), {"H": 5, "D": 4, "T": 3, "C": 2, "Q": 1})
        self.assertEqual(res_best["rank_worst"], 120)
        self.assertAlmostEqual(res_best["efficiency_eta"], 1.0, places=4)

    def test_07_cohens_kappa_bounds(self) -> None:
        self.assertAlmostEqual(cohens_kappa_binary(10, 0, 0, 10), 1.0, places=9)
        self.assertAlmostEqual(cohens_kappa_binary(5, 5, 5, 5), 0.0, places=9)

    def test_08_stone_clustered_sign_and_flip_tests(self) -> None:
        self.assertAlmostEqual(exact_sign_test_two_sided(6, 0), 2.0 / 64.0, places=12)
        self.assertAlmostEqual(exact_sign_test_two_sided(5, 5), 1.0, places=12)
        self.assertEqual(exact_sign_test_two_sided(0, 0), 1.0)
        p_strong = paired_sign_flip_permutation_p([0.2] * 12, n_perms=500, seed=42)
        self.assertLess(p_strong, 0.01)
        p_zero = paired_sign_flip_permutation_p([0.1, -0.1, 0.2, -0.2], n_perms=500, seed=42)
        self.assertEqual(p_zero, 1.0)

    def test_09_stone_cluster_bootstrap_or_ci(self) -> None:
        # 20 identical stones with OR = (2*8)/(8*1) = 2.0
        tables = [(2, 8, 1, 8)] * 20
        lo, hi = stone_cluster_bootstrap_or_ci(tables, n_boot=300, seed=42)
        self.assertAlmostEqual(lo, 2.0, places=2)
        self.assertAlmostEqual(hi, 2.0, places=2)
        self.assertEqual(stone_cluster_bootstrap_or_ci([], n_boot=100, seed=42), (None, None))

    def test_10_fail_closed_on_missing_column(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            (p / "og_readings.csv").write_text("id,label\n1,AB\n", encoding="utf-8")
            (p / "ct_insc_read.csv").write_text("id_insc,id_read\n", encoding="utf-8")
            (p / "ct_stone_insc.csv").write_text("id_stone,id_insc\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                load_corpus(p)


class TestOghamOfflineFixtureAndCLI(unittest.TestCase):
    def test_11_fixture_corpus_filtering_and_pairing(self) -> None:
        bundle = load_corpus(FIXTURE_DIR)
        # Scholastic row (oghms) excluded by default
        self.assertEqual(len(bundle.ciic), 3)
        self.assertEqual(len(bundle.ogham3d), 2)
        self.assertEqual(len(bundle.cisp_dedup), 5)
        self.assertEqual(len(bundle.paired_macalister), 3)
        self.assertEqual(len(bundle.paired_non_macalister), 3)

    def test_12_fixture_full_audit_stone_clustered_and_overlap(self) -> None:
        bundle = load_corpus(FIXTURE_DIR)
        rep = run_full_audit(bundle, n_perms=200, seed=42)
        self.assertEqual(rep["version"], "0.1.2")
        self.assertFalse(rep["provenance_overlap_warning"]["independent_corpora_claim_valid"])
        h3 = rep["h3_editorial_vs_arris"]
        self.assertEqual(h3["paired_stones"], 3)
        self.assertIn("stone_clustered", h3["paired_macalister_strict"])
        self.assertIn("pooled_char_fisher_p_unclustered_descriptive", h3["paired_macalister_strict"])
        self.assertIn("paired_between_editor_stone_tests_strict", h3)
        md = render_markdown(rep)
        self.assertIn("H1: Chisel Stroke Cost", md)
        self.assertIn("H2: Unspaced Self-Synchronization", md)
        self.assertIn("Stone Sign p", md)
        self.assertIn("Paired same-stone editor shift", md)

    def test_13_cli_end_to_end_json_and_markdown(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            out_json = Path(td) / "audit.json"
            out_md = Path(td) / "audit.md"
            rc1 = cli_main(["--data-dir", str(FIXTURE_DIR), "--format", "json", "--perms", "100", "--seed", "7", "--out", str(out_json)])
            rc2 = cli_main(["--data-dir", str(FIXTURE_DIR), "--format", "markdown", "--perms", "100", "--seed", "7", "--out", str(out_md)])
            self.assertEqual(rc1, 0)
            self.assertEqual(rc2, 0)
            parsed = json.loads(out_json.read_text(encoding="utf-8"))
            self.assertEqual(parsed["tool"], "ogham-audit")
            self.assertEqual(parsed["version"], "0.1.2")
            self.assertIn("Stone Sign-Flip p", out_md.read_text(encoding="utf-8"))

    def test_14_verified_full_corpus_snapshot_integrity(self) -> None:
        self.assertTrue(SNAPSHOT_PATH.is_file(), "Full-corpus audit snapshot missing")
        snap = json.loads(SNAPSHOT_PATH.read_text(encoding="utf-8"))
        self.assertEqual(snap["version"], "0.1.2")
        for fname, prefix in CANONICAL_SHA256_PREFIXES.items():
            self.assertTrue(snap["file_sha256"][fname].startswith(prefix))
        self.assertEqual(snap["h1_chisel_cost"]["CIIC"]["stones"], 305)
        self.assertEqual(snap["h1_chisel_cost"]["OGHAM3D"]["stones"], 162)
        h3 = snap["h3_editorial_vs_arris"]
        self.assertEqual(h3["paired_stones"], 96)
        self.assertEqual(h3["paired_macalister_strict"]["stone_clustered"]["evaluable_stones"], 96)
        self.assertEqual(h3["paired_non_macalister_strict"]["stone_clustered"]["evaluable_stones"], 95)
        self.assertGreater(h3["paired_non_macalister_strict"]["stone_clustered"]["exact_sign_test_p"], 0.20)
        self.assertLess(
            h3["paired_between_editor_stone_tests_strict"]["consonant_rate_non_mac_minus_mac"]["exact_sign_test_p"],
            0.002,
        )
        self.assertFalse(snap["provenance_overlap_warning"]["independent_corpora_claim_valid"])

    def test_15_cross_process_determinism_under_pythonhashseed(self) -> None:
        outputs = []
        for hseed in ("0", "1"):
            env = dict(os.environ)
            env["PYTHONHASHSEED"] = hseed
            env["PYTHONPATH"] = str(ROOT_DIR / "src")
            proc = subprocess.run(
                [
                    sys.executable,
                    "-O",
                    "-W",
                    "error",
                    "-m",
                    "ogham_audit",
                    "--data-dir",
                    str(FIXTURE_DIR),
                    "--format",
                    "json",
                    "--perms",
                    "250",
                    "--seed",
                    "42",
                ],
                env=env,
                capture_output=True,
                text=True,
                check=True,
            )
            outputs.append(proc.stdout)
        self.assertEqual(outputs[0], outputs[1])


if __name__ == "__main__":
    unittest.main()
