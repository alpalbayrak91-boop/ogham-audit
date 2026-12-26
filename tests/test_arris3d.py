"""Unit, synthetic-control, and DIAS 3D snapshot integrity tests for ogham_audit.arris3d."""

from __future__ import annotations

import importlib.util
import json
import math
from pathlib import Path
import random
import struct
import unittest

from ogham_audit.arris3d import (
    StoneMeshMetrics,
    classify_rock_group,
    measure_arris_roughness,
    measure_arris_roughness_lowdof,
    parse_ply_header,
    read_ply_vertices,
    summarize_arris3d_cohort,
    two_sample_median_permutation_p,
)

ROOT_DIR = Path(__file__).resolve().parent.parent
DIAS_SNAPSHOT_PATH = ROOT_DIR / "data" / "dias_3d_arris_audit.json"
DIAS_LOWDOF_COMP_PATH = ROOT_DIR / "data" / "dias_3d_arris_lowdof_comparison.json"
RUNNER_SCRIPT_PATH = ROOT_DIR / "scripts" / "run_dias_3d_audit.py"


def _load_runner_module():
    spec = importlib.util.spec_from_file_location("run_dias_3d_audit", RUNNER_SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _make_synthetic_prism(
    arris_noise_mult: float = 1.0,
    base_sigma: float = 0.35,
    taper: float = 0.0,
    twist_half_deg: float = 0.0,
    hx0: float = 120.0,
    hy0: float = 70.0,
    unit_scale: float = 1.0,
    n_points: int = 36000,
    seed: int = 42,
):
    rng = random.Random(seed)
    pts = []
    hz = 500.0
    for _ in range(n_points):
        z = rng.uniform(-hz, hz)
        tscale = 1.0 + taper * (z / hz)
        hx, hy = hx0 * tscale, hy0 * tscale
        face = rng.randrange(4)
        if face == 0:
            x, y = rng.uniform(-hx, hx), hy
            cd = min(hx - abs(x), hy)
        elif face == 1:
            x, y = rng.uniform(-hx, hx), -hy
            cd = min(hx - abs(x), hy)
        elif face == 2:
            x, y = hx, rng.uniform(-hy, hy)
            cd = min(hy - abs(y), hx)
        else:
            x, y = -hx, rng.uniform(-hy, hy)
            cd = min(hy - abs(y), hx)
        mult = arris_noise_mult if cd < 25.0 else 1.0
        z_bin = int((z + hz) / 10.0)
        r_ang = int((math.atan2(y, x) + math.pi) / (2.0 * math.pi) * 72) % 72
        h = math.sin(z_bin * 12.9898 + r_ang * 78.233 + seed) * 43758.5453
        u = (h - math.floor(h)) * 2.0 - 1.0
        disp = u * base_sigma * mult + rng.gauss(0.0, 0.04)
        r = math.hypot(x, y)
        sc = (r + disp) / r
        xw, yw = x * sc, y * sc
        if twist_half_deg != 0.0:
            phi = math.radians(twist_half_deg) * (z / hz)
            cp, sp = math.cos(phi), math.sin(phi)
            xw, yw = xw * cp - yw * sp, xw * sp + yw * cp
        pts.append((xw * unit_scale, yw * unit_scale, z * unit_scale))
    return pts


def _make_binless_iid_prism(
    taper: float = 0.15,
    sigma_iid: float = 0.35,
    n_points: int = 36000,
    seed: int = 42,
):
    rng = random.Random(seed)
    pts = []
    hx0, hy0, hz = 120.0, 70.0, 500.0
    for _ in range(n_points):
        z = rng.uniform(-hz, hz)
        tscale = 1.0 + taper * (z / hz)
        hx, hy = hx0 * tscale, hy0 * tscale
        face = rng.randrange(4)
        if face == 0:
            x, y = rng.uniform(-hx, hx), hy
        elif face == 1:
            x, y = rng.uniform(-hx, hx), -hy
        elif face == 2:
            x, y = hx, rng.uniform(-hy, hy)
        else:
            x, y = -hx, rng.uniform(-hy, hy)
        disp = rng.gauss(0.0, sigma_iid)
        r = math.hypot(x, y)
        sc = (r + disp) / r
        pts.append((x * sc, y * sc, z))
    return pts


class TestArris3DModule(unittest.TestCase):
    def test_01_binary_and_ascii_ply_roundtrip(self) -> None:
        pts = [(1.0, 2.0, 3.0), (4.5, -1.5, 2.25), (0.0, 0.0, 10.0)]
        bin_hdr = (
            "ply\nformat binary_little_endian 1.0\n"
            "element vertex 3\nproperty float x\nproperty float y\nproperty float z\n"
            "end_header\n"
        ).encode("ascii")
        bin_body = b"".join(struct.pack("<3f", *p) for p in pts)
        v_bin, h_bin, sha_bin = read_ply_vertices(bin_hdr + bin_body, max_vertices=100)
        self.assertEqual(h_bin.vertex_count, 3)
        self.assertEqual(len(sha_bin), 16)
        for a, b in zip(v_bin, pts):
            for ca, cb in zip(a, b):
                self.assertAlmostEqual(ca, cb, places=5)

        asc = (
            "ply\nformat ascii 1.0\nelement vertex 3\n"
            "property float x\nproperty float y\nproperty float z\nend_header\n"
            "1.0 2.0 3.0\n4.5 -1.5 2.25\n0.0 0.0 10.0\n"
        ).encode("ascii")
        v_asc, h_asc, _ = read_ply_vertices(asc, max_vertices=100)
        self.assertEqual(h_asc.fmt, "ascii")
        self.assertEqual(len(v_asc), 3)

    def test_02_fail_closed_on_truncated_or_malformed_ply(self) -> None:
        bin_hdr = (
            "ply\nformat binary_little_endian 1.0\n"
            "element vertex 10\nproperty float x\nproperty float y\nproperty float z\n"
            "end_header\n"
        ).encode("ascii")
        with self.assertRaises(ValueError):
            read_ply_vertices(bin_hdr + b"\x00" * 24)
        with self.assertRaises(ValueError):
            parse_ply_header(b"ply\nformat binary_little_endian 1.0\n")

    def test_03_negative_control_uniform_prism_zero_curvature_leakage(self) -> None:
        pts = _make_synthetic_prism(arris_noise_mult=1.0, taper=0.0, seed=42)
        m = measure_arris_roughness(pts, "SYNTH-NEG-UNIF", "Sandstone", "Pillar")
        self.assertGreaterEqual(m.roughness_ratio_mad, 0.85)
        self.assertLessEqual(m.roughness_ratio_mad, 1.15)
        self.assertAlmostEqual(m.roughness_ratio_mad, 0.999, places=3)
        self.assertAlmostEqual(m.roughness_ratio_p90, 0.954, places=3)

    def test_04_negative_control_tapered_prism_invariance(self) -> None:
        pts = _make_synthetic_prism(arris_noise_mult=1.0, taper=0.15, seed=42)
        m = measure_arris_roughness(pts, "SYNTH-NEG-TAPER", "Granite", "Pillar")
        self.assertGreaterEqual(m.roughness_ratio_mad, 0.85)
        self.assertLessEqual(m.roughness_ratio_mad, 1.15)
        self.assertAlmostEqual(m.roughness_ratio_mad, 0.908, places=3)
        self.assertAlmostEqual(m.roughness_ratio_p90, 0.965, places=3)

    def test_05_positive_control_worn_arris_and_scale_invariance(self) -> None:
        pts_mm = _make_synthetic_prism(arris_noise_mult=2.5, unit_scale=1.0, seed=42)
        pts_m = _make_synthetic_prism(arris_noise_mult=2.5, unit_scale=0.001, seed=42)
        m_mm = measure_arris_roughness(pts_mm, "SYNTH-POS-MM", "Sandstone", "Pillar")
        m_m = measure_arris_roughness(pts_m, "SYNTH-POS-M", "Sandstone", "Pillar")
        self.assertGreater(m_mm.roughness_ratio_mad, 1.8)
        self.assertEqual(m_m.unit_inferred, "m->mm")
        self.assertAlmostEqual(m_mm.roughness_ratio_mad, 2.303, places=3)
        self.assertAlmostEqual(m_mm.roughness_ratio_p90, 2.329, places=3)
        self.assertAlmostEqual(m_mm.roughness_ratio_mad, m_m.roughness_ratio_mad, places=3)

    def test_06_rock_classification_and_cohort_summary(self) -> None:
        self.assertEqual(classify_rock_group("Old red sandstone"), "Sandstone")
        self.assertEqual(classify_rock_group("Clay slate"), "Slate")
        self.assertEqual(classify_rock_group("Micaceous grit"), "Grit")
        self.assertEqual(classify_rock_group("Stone type unknown"), "Unknown")

        fake = [
            StoneMeshMetrics(
                stone_id=f"S{i}", material="Sandstone" if i < 4 else "Granite",
                rock_group="Sandstone" if i < 4 else "Granite", object_type="Pillar",
                vertex_count_total=1000, vertex_count_sampled=1000, unit_inferred="mm",
                length_mm=1000.0, width_mm=200.0, thickness_mm=120.0, aspect_ratio_xy=1.67,
                n_slices=60, n_valid_sectors=72, n_arris_sectors=14, n_face_sectors=36,
                arris_mad_mm=1.5, face_mad_mm=1.0, roughness_ratio_mad=1.5 + 0.05 * i,
                arris_p90_mm=2.0, face_p90_mm=1.0, roughness_ratio_p90=2.0,
            )
            for i in range(8)
        ]
        summary = summarize_arris3d_cohort(fake, n_perms=500, seed=42)
        self.assertEqual(summary["n_stones"], 8)
        self.assertEqual(summary["mad_ratio"]["n_arris_gt_face"], 8)
        self.assertLess(summary["mad_ratio"]["exact_sign_test_p"], 0.01)
        self.assertIsNotNone(two_sample_median_permutation_p([1.0, 1.1, 1.2], [2.0, 2.1, 2.2], n_perms=200))

    def test_07_real_dias_3d_snapshot_integrity(self) -> None:
        self.assertTrue(DIAS_SNAPSHOT_PATH.is_file(), "Real DIAS 3D audit snapshot missing")
        snap = json.loads(DIAS_SNAPSHOT_PATH.read_text(encoding="utf-8"))
        summary = snap["summary"]
        self.assertGreaterEqual(summary["n_stones"], 15)
        self.assertEqual(len(summary["stones"]), summary["n_stones"])
        self.assertGreater(summary["mad_ratio"]["median"], 1.0)
        self.assertIsNotNone(summary["mad_ratio"]["iqr"])
        self.assertLess(summary["mad_ratio"]["exact_sign_test_p"], 0.01)
        self.assertIn("Sandstone", summary["by_rock_group"])
        self.assertIn("Granite", summary["by_rock_group"])
        self.assertIn("Slate", summary["by_rock_group"])

    def test_08_epidoc_dimensions_and_scale_sensitivity_integrity(self) -> None:
        runner = _load_runner_module()
        xml_m = (
            '<TEI xmlns="http://www.tei-c.org/ns/1.0"><dimensions unit="m">'
            "<height>1.10</height><width>0.40</width><depth>0.65</depth>"
            "</dimensions></TEI>"
        )
        d_m = runner.parse_epidoc_dimensions(xml_m)
        self.assertAlmostEqual(d_m["dias_height_m"], 1.10, places=4)
        self.assertAlmostEqual(d_m["dias_width_m"], 0.40, places=4)
        self.assertAlmostEqual(d_m["dias_depth_m"], 0.65, places=4)

        xml_mm = (
            '<TEI xmlns="http://www.tei-c.org/ns/1.0"><dimensions unit="mm">'
            "<height>110</height><width>38</width><depth>19</depth>"
            "</dimensions></TEI>"
        )
        d_mm = runner.parse_epidoc_dimensions(xml_mm)
        self.assertAlmostEqual(d_mm["dias_height_m"], 0.11, places=4)

        xml_empty = '<TEI xmlns="http://www.tei-c.org/ns/1.0"><dimensions/></TEI>'
        d_empty = runner.parse_epidoc_dimensions(xml_empty)
        self.assertIsNone(d_empty["dias_height_m"])

        snap = json.loads(DIAS_SNAPSHOT_PATH.read_text(encoding="utf-8"))
        dim_audit = snap["dimension_audit"]
        self.assertEqual(dim_audit["n_total"], 24)
        self.assertEqual(dim_audit["n_verified"], 18)
        self.assertEqual(dim_audit["n_flagged_gt_2x"], 5)
        self.assertEqual(dim_audit["n_missing_dias_dimensions"], 1)
        self.assertEqual(dim_audit["n_gt_10m_mesh"], 3)

        stones = [StoneMeshMetrics(**row) for row in snap["summary"]["stones"]]
        recomputed_n21 = summarize_arris3d_cohort(
            [s for s in stones if s.stone_id not in set(dim_audit["flagged_gt_10m_ids"])],
            n_perms=5000,
            seed=42,
        )
        recomputed_n18 = summarize_arris3d_cohort(
            [s for s in stones if s.stone_id in set(dim_audit["verified_ids"])],
            n_perms=5000,
            seed=42,
        )

        sens = snap["sensitivity"]
        self.assertEqual(sens["excluding_gt_10m_n21"]["n_stones"], 21)
        self.assertEqual(
            sens["excluding_gt_10m_n21"]["mad_ratio"], recomputed_n21["mad_ratio"]
        )
        self.assertEqual(sens["dimension_verified_n18"]["n_stones"], 18)
        self.assertEqual(
            sens["dimension_verified_n18"]["mad_ratio"], recomputed_n18["mad_ratio"]
        )
        self.assertEqual(
            sens["dimension_verified_n18"]["p90_ratio"], recomputed_n18["p90_ratio"]
        )
        self.assertEqual(sens["dimension_verified_n18"]["mad_ratio"]["n_arris_gt_face"], 16)
        self.assertEqual(sens["dimension_verified_n18"]["p90_ratio"]["n_arris_gt_face"], 18)

    def test_09_dias_budget_80k_calibration_and_scale_invariance(self) -> None:
        m_unif = measure_arris_roughness(
            _make_synthetic_prism(n_points=80000, arris_noise_mult=1.0, taper=0.0, seed=42),
            "SYNTH-80K-UNIF",
            "Sandstone",
            "Pillar",
        )
        self.assertAlmostEqual(m_unif.roughness_ratio_mad, 0.920, places=3)
        self.assertAlmostEqual(m_unif.roughness_ratio_p90, 0.935, places=3)

        m_taper = measure_arris_roughness(
            _make_synthetic_prism(n_points=80000, arris_noise_mult=1.0, taper=0.15, seed=42),
            "SYNTH-80K-TAPER",
            "Granite",
            "Pillar",
        )
        self.assertAlmostEqual(m_taper.roughness_ratio_mad, 0.928, places=3)
        self.assertAlmostEqual(m_taper.roughness_ratio_p90, 0.898, places=3)

        m_mm = measure_arris_roughness(
            _make_synthetic_prism(n_points=80000, arris_noise_mult=2.5, unit_scale=1.0, seed=42),
            "SYNTH-80K-POS-MM",
            "Sandstone",
            "Pillar",
        )
        m_m = measure_arris_roughness(
            _make_synthetic_prism(n_points=80000, arris_noise_mult=2.5, unit_scale=0.001, seed=42),
            "SYNTH-80K-POS-M",
            "Sandstone",
            "Pillar",
        )
        self.assertAlmostEqual(m_mm.roughness_ratio_mad, 2.264, places=3)
        self.assertAlmostEqual(m_mm.roughness_ratio_p90, 2.374, places=3)
        self.assertAlmostEqual(m_mm.roughness_ratio_mad, m_m.roughness_ratio_mad, places=3)
        self.assertAlmostEqual(m_mm.roughness_ratio_p90, m_m.roughness_ratio_p90, places=3)

    def test_10_lowdof_twist_null_and_mirror_reflection_invariance(self) -> None:
        pts_tw = _make_synthetic_prism(
            n_points=60000, arris_noise_mult=1.0, taper=0.0, twist_half_deg=8.0, seed=42
        )
        m_disc = measure_arris_roughness(pts_tw, "SYNTH-TW8-DISC", method="discrete")
        self.assertGreater(m_disc.roughness_ratio_mad, 2.20)

        d_low = measure_arris_roughness_lowdof(pts_tw, equalize_cells=False)
        self.assertGreaterEqual(d_low["ratio_mad"], 0.85)
        self.assertLessEqual(d_low["ratio_mad"], 1.15)
        self.assertAlmostEqual(d_low["twist_full_deg"], 16.0, delta=0.25)

        m_low = measure_arris_roughness(pts_tw, "SYNTH-TW8-LOW", method="lowdof_twist")
        self.assertEqual(m_low.roughness_ratio_mad, d_low["ratio_mad"])

        pts_mirror = [(-x, y, z) for x, y, z in pts_tw]
        d_mirror = measure_arris_roughness_lowdof(pts_mirror, equalize_cells=False)
        self.assertAlmostEqual(d_low["ratio_mad"], d_mirror["ratio_mad"], places=3)
        self.assertAlmostEqual(abs(d_low["twist_full_deg"]), abs(d_mirror["twist_full_deg"]), delta=0.10)

    def test_11_lowdof_positive_wear_scale_permutation_and_edge_geometries(self) -> None:
        pts_mm = _make_synthetic_prism(
            n_points=36000, arris_noise_mult=2.5, taper=0.15, twist_half_deg=8.0, unit_scale=1.0, seed=42
        )
        pts_m = _make_synthetic_prism(
            n_points=36000, arris_noise_mult=2.5, taper=0.15, twist_half_deg=8.0, unit_scale=0.001, seed=42
        )
        m_mm = measure_arris_roughness(pts_mm, "SYNTH-W25-MM", method="lowdof_twist")
        m_m = measure_arris_roughness(pts_m, "SYNTH-W25-M", method="lowdof_twist")
        self.assertGreaterEqual(m_mm.roughness_ratio_mad, 2.00)
        self.assertGreaterEqual(m_mm.roughness_ratio_p90, 2.00)
        self.assertEqual(m_mm.roughness_ratio_mad, m_m.roughness_ratio_mad)
        self.assertEqual(m_mm.roughness_ratio_p90, m_m.roughness_ratio_p90)

        rng = random.Random(99)
        pts_perm = pts_mm[:]
        rng.shuffle(pts_perm)
        m_perm = measure_arris_roughness(pts_perm, "SYNTH-W25-PERM", method="lowdof_twist")
        self.assertEqual(m_mm.roughness_ratio_mad, m_perm.roughness_ratio_mad)
        self.assertEqual(m_mm.roughness_ratio_p90, m_perm.roughness_ratio_p90)

        pts_sq = _make_synthetic_prism(
            n_points=36000, arris_noise_mult=1.0, taper=0.15, twist_half_deg=8.0, hx0=95.0, hy0=95.0, seed=7
        )
        d_sq = measure_arris_roughness_lowdof(pts_sq, equalize_cells=False)
        self.assertLessEqual(d_sq["ratio_mad"], 1.15)
        self.assertAlmostEqual(abs(d_sq["twist_full_deg"]), 16.0, delta=0.40)

        with self.assertRaises(ValueError):
            measure_arris_roughness(pts_mm[:300], "SYNTH-BAD", method="unknown_method")

    def test_12_celleq_binless_bias_reduction_and_paired_dias_comparison_integrity(self) -> None:
        pts_binless = _make_binless_iid_prism(taper=0.15, n_points=36000, seed=42)
        d_no_eq = measure_arris_roughness_lowdof(pts_binless, equalize_cells=False)
        d_eq = measure_arris_roughness_lowdof(pts_binless, equalize_cells=True)
        self.assertLess(abs(d_eq["ratio_mad"] - 1.0), abs(d_no_eq["ratio_mad"] - 1.0))
        self.assertGreaterEqual(d_eq["ratio_mad"], 0.90)
        self.assertLessEqual(d_eq["ratio_mad"], 1.10)

        self.assertTrue(DIAS_LOWDOF_COMP_PATH.is_file(), "Paired DIAS low-DOF comparison JSON missing")
        comp = json.loads(DIAS_LOWDOF_COMP_PATH.read_text(encoding="utf-8"))
        base = json.loads(DIAS_SNAPSHOT_PATH.read_text(encoding="utf-8"))
        self.assertEqual(comp["protocol"]["n_stones_matched_sha256"], 24)
        self.assertEqual(comp["protocol"]["ram_only_ply_files_on_disk"], 0)
        self.assertEqual(comp["two_tier_decision_gate"]["tier1_candidate_pr_gate"]["status"], "PASS")
        self.assertEqual(comp["two_tier_decision_gate"]["tier2_external_zenodo_release_gate"]["status"], "HOLD")

        base_shas = {r["stone_id"]: r["payload_sha256_prefix"] for r in base["summary"]["stones"]}
        comp_shas = {r["stone_id"]: r["payload_sha256_prefix"] for r in comp["per_stone"]}
        self.assertEqual(base_shas, comp_shas)

        c_n24 = comp["cohort_tables"]["s60_a20"]["N24_all"]["lowdof_twist"]
        c_n18 = comp["cohort_tables"]["s60_a20"]["N18_dimension_verified"]["lowdof_twist"]
        self.assertGreater(c_n24["mad_ratio"]["median"], 1.20)
        self.assertLess(c_n24["mad_ratio"]["exact_sign_test_p"], 0.01)
        self.assertGreater(c_n18["mad_ratio"]["median"], 1.15)
        self.assertLess(c_n18["mad_ratio"]["exact_sign_test_p"], 0.01)


if __name__ == "__main__":
    unittest.main()
