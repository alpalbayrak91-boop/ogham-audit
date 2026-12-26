#!/usr/bin/env python3
"""Reproducible DIAS Ogham in 3D v2.0 (.ply) arris vs. flat-face roughness audit runner.

Streams exact PLY vertex payloads in RAM via HTTP Range requests (writing zero raw .ply bytes
to disk) and fetches EpiDoc XML lithology/monument/dimension metadata from
https://ogham.celt.dias.ie/, runs zero-dependency 3D arris-vs-face roughness analysis
(`--method discrete`, `--method lowdof_twist`, or `--method lowdof_twist_celleq`),
cross-checks mesh PCA extents against published DIAS <dimensions>, and writes a deterministic
JSON report.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
from pathlib import Path
import re
import sys
import time
from typing import Any, Dict, List, Optional, Tuple
import urllib.request
import xml.etree.ElementTree as ET

ROOT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT_DIR / "src"))

from ogham_audit import __version__  # noqa: E402
from ogham_audit.arris3d import (  # noqa: E402
    VALID_ARRIS3D_METHODS,
    StoneMeshMetrics,
    measure_arris_roughness,
    parse_ply_header,
    read_ply_vertices,
    summarize_arris3d_cohort,
)

DEFAULT_UA = os.environ.get("OGHAM_AUDIT_USER_AGENT", f"ogham-audit/{__version__}")

# Pre-frozen stratified 24-stone cohort (3 pilot continuity + 8 non-sedimentary +
# 3 grit + 8 sandstone + 2 unknown rock pillars, all <= 75 MB HTTP 200 PLY on DIAS v2.0).
DEFAULT_COHORT_IDS: Tuple[str, ...] = (
    "I-KER-010", "I-KER-002", "I-KER-003",
    "I-CAR-001", "I-CAR-002", "I-WIC-005",
    "I-WAT-019", "I-WAT-039", "I-COR-003",
    "E-WAR-001", "I-WAT-017",
    "I-KIK-009", "I-KIK-007", "I-KER-001",
    "I-WAT-046", "I-WAT-007", "I-OFF-001", "I-WEX-003",
    "I-COR-019", "I-COR-049", "I-ROS-001", "I-KER-032",
    "I-WAT-038", "I-MEA-001",
)

METHOD_DESCRIPTIONS: Dict[str, str] = {
    "discrete": "profile_subtracted_symmetric_axial_detrended_cylindrical_sectors",
    "lowdof_twist": "lowdof_5harmonic_taper_l1_theilsen_axial_twist_continuous_z_sectors",
    "lowdof_twist_celleq": "lowdof_5harmonic_taper_l1_theilsen_axial_twist_rb5_celleq_q55",
}


def _clean_xml_text(raw: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", raw)).strip()


def _to_meters(val_text: str, unit: str) -> Optional[float]:
    m = re.search(r"[0-9]+(?:\.[0-9]+)?", val_text or "")
    if not m:
        return None
    val = float(m.group(0))
    u = (unit or "m").strip().lower()
    if u == "cm":
        return round(val / 100.0, 4)
    if u == "mm":
        return round(val / 1000.0, 4)
    return round(val, 4)


def parse_epidoc_dimensions(xml_text: str) -> Dict[str, Any]:
    """Parse TEI/EpiDoc <dimensions> (height, width, depth) normalized to meters."""
    out: Dict[str, Any] = {
        "dias_height_m": None,
        "dias_width_m": None,
        "dias_depth_m": None,
        "dias_dim_unit": None,
    }
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError:
        return out
    ns = {"t": "http://www.tei-c.org/ns/1.0"}
    dim_el = root.find(".//t:dimensions", ns)
    if dim_el is None:
        dim_el = root.find(".//dimensions")
    if dim_el is None:
        return out
    parent_unit = dim_el.attrib.get("unit", "")
    out["dias_dim_unit"] = parent_unit or None
    for tag, key in (("height", "dias_height_m"), ("width", "dias_width_m"), ("depth", "dias_depth_m")):
        el = dim_el.find(f"t:{tag}", ns)
        if el is None:
            el = dim_el.find(tag)
        if el is not None and el.text and el.text.strip():
            u = el.attrib.get("unit") or parent_unit or "m"
            if out["dias_dim_unit"] is None and u:
                out["dias_dim_unit"] = u
            out[key] = _to_meters(el.text.strip(), u)
    return out


def fetch_epidoc_metadata(stone_id: str, user_agent: str = DEFAULT_UA) -> Dict[str, Any]:
    url = f"https://ogham.celt.dias.ie/xml/{stone_id}.xml"
    req = urllib.request.Request(url, headers={"User-Agent": user_agent})
    xml = ""
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=25) as resp:
                xml = resp.read().decode("utf-8", errors="replace")
            break
        except Exception:
            if attempt == 3:
                raise
            time.sleep(1.5 * (attempt + 1))
    mat = re.findall(r"<material[^>]*>(.*?)</material>", xml, flags=re.S)
    obj = re.findall(r"<objectType[^>]*>(.*?)</objectType>", xml, flags=re.S)
    dims = parse_epidoc_dimensions(xml)
    return {
        "material": _clean_xml_text(mat[0]) if mat else "Unknown",
        "object_type": _clean_xml_text(obj[0]) if obj else "Unknown",
        **dims,
    }


def build_dimension_audit(
    results: List[StoneMeshMetrics],
    meta_by_id: Dict[str, Dict[str, Any]],
    min_ratio: float = 0.5,
    max_ratio: float = 1.2,
) -> Dict[str, Any]:
    """Cross-check mesh PCA length against DIAS EpiDoc published height."""
    per_stone: List[Dict[str, Any]] = []
    verified_ids: List[str] = []
    flagged_gt_2x_ids: List[str] = []
    flagged_gt_10m_ids: List[str] = []
    missing_dims_ids: List[str] = []

    for m in results:
        meta = meta_by_id.get(m.stone_id, {})
        mesh_l = round(m.length_mm / 1000.0, 4)
        dias_h = meta.get("dias_height_m")
        dias_w = meta.get("dias_width_m")
        dias_d = meta.get("dias_depth_m")
        if mesh_l > 10.0:
            flagged_gt_10m_ids.append(m.stone_id)
        if dias_h is None or dias_h <= 0:
            ratio = None
            verified = False
            status = "missing_dias_dimensions"
            missing_dims_ids.append(m.stone_id)
        else:
            ratio = round(mesh_l / dias_h, 3)
            verified = min_ratio <= ratio <= max_ratio
            if verified:
                status = "verified"
                verified_ids.append(m.stone_id)
            elif ratio > 2.0:
                status = "extent_ratio_gt_2x"
                flagged_gt_2x_ids.append(m.stone_id)
            else:
                status = "extent_ratio_out_of_band"
        per_stone.append(
            {
                "stone_id": m.stone_id,
                "mesh_length_m": mesh_l,
                "dias_height_m": dias_h,
                "dias_width_m": dias_w,
                "dias_depth_m": dias_d,
                "dias_dim_unit": meta.get("dias_dim_unit"),
                "mesh_to_dias_height_ratio": ratio,
                "dimension_verified": verified,
                "status": status,
            }
        )

    return {
        "rule": f"{min_ratio} <= mesh_length_m / dias_height_m <= {max_ratio}",
        "n_total": len(results),
        "n_verified": len(verified_ids),
        "n_flagged_gt_2x": len(flagged_gt_2x_ids),
        "n_missing_dias_dimensions": len(missing_dims_ids),
        "n_gt_10m_mesh": len(flagged_gt_10m_ids),
        "verified_ids": verified_ids,
        "flagged_gt_2x_ids": flagged_gt_2x_ids,
        "missing_dias_dimensions_ids": missing_dims_ids,
        "flagged_gt_10m_ids": flagged_gt_10m_ids,
        "per_stone": per_stone,
    }


def _compact_subset_summary(cohort_summary: Dict[str, Any]) -> Dict[str, Any]:
    return {
        "n_stones": cohort_summary["n_stones"],
        "mad_ratio": cohort_summary["mad_ratio"],
        "p90_ratio": cohort_summary["p90_ratio"],
        "lithology_control_sedimentary_vs_non_sedimentary": cohort_summary[
            "lithology_control_sedimentary_vs_non_sedimentary"
        ],
    }


def _http_range_ram(url: str, start: int, end_inclusive: int, user_agent: str = DEFAULT_UA) -> bytes:
    """Fetch exact byte range directly into RAM without writing raw .ply bytes to disk."""
    headers = {"User-Agent": user_agent, "Range": f"bytes={start}-{end_inclusive}"}
    last_exc: Optional[Exception] = None
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=60) as resp:
                data = resp.read()
            needed_len = end_inclusive - start + 1
            if len(data) > needed_len:
                data = data[:needed_len]
            return data
        except Exception as exc:
            last_exc = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed HTTP Range {url} [{start}-{end_inclusive}]: {last_exc}")


def measure_remote_stone(
    stone_id: str,
    max_vertices: int = 80000,
    user_agent: str = DEFAULT_UA,
    method: str = "discrete",
) -> Tuple[str, Optional[Tuple[StoneMeshMetrics, StoneMeshMetrics, StoneMeshMetrics, Dict[str, Any]]], str]:
    url = f"https://ogham.celt.dias.ie/ogham_plys/{stone_id}/{stone_id}.ply"
    try:
        meta = fetch_epidoc_metadata(stone_id, user_agent=user_agent)
        head_bytes = _http_range_ram(url, 0, 2047, user_agent=user_agent)
        hdr = parse_ply_header(head_bytes)
        needed = hdr.header_bytes + hdr.vertex_count * hdr.vertex_stride
        raw = _http_range_ram(url, 0, needed - 1, user_agent=user_agent)
        verts, hdr2, sha = read_ply_vertices(raw, max_vertices=max_vertices)
        del raw
        m_main = measure_arris_roughness(
            verts, stone_id=stone_id, material=meta["material"],
            object_type=meta["object_type"], total_vertex_count=hdr2.vertex_count,
            payload_sha256_prefix=sha, n_slices_target=60, arris_top_frac=0.20,
            method=method,
        )
        m_s40 = measure_arris_roughness(
            verts, stone_id=stone_id, material=meta["material"],
            object_type=meta["object_type"], total_vertex_count=hdr2.vertex_count,
            payload_sha256_prefix=sha, n_slices_target=40, arris_top_frac=0.20,
            method=method,
        )
        m_a25 = measure_arris_roughness(
            verts, stone_id=stone_id, material=meta["material"],
            object_type=meta["object_type"], total_vertex_count=hdr2.vertex_count,
            payload_sha256_prefix=sha, n_slices_target=60, arris_top_frac=0.25,
            method=method,
        )
        return stone_id, (m_main, m_s40, m_a25, meta), "OK"
    except Exception as exc:
        return stone_id, None, f"ERROR: {exc}"


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run DIAS Ogham in 3D v2.0 (.ply) arris vs. flat-face roughness audit."
    )
    parser.add_argument(
        "--stones", nargs="*", default=list(DEFAULT_COHORT_IDS),
        help="DIAS stone IDs to audit (default: 24-stone stratified cohort)",
    )
    parser.add_argument(
        "--method", choices=VALID_ARRIS3D_METHODS, default="discrete",
        help="3D roughness estimator (default: discrete; options: discrete, lowdof_twist, lowdof_twist_celleq)",
    )
    parser.add_argument("--workers", type=int, default=2, help="Parallel fetch workers")
    parser.add_argument("--perms", type=int, default=5000, help="Permutation iterations")
    parser.add_argument("--seed", type=int, default=42, help="Deterministic PRNG seed")
    parser.add_argument(
        "--refresh-dimensions-from",
        default=None,
        help="Optional existing audit JSON to enrich with live DIAS EpiDoc <dimensions> and scale subsets without re-downloading PLYs",
    )
    parser.add_argument(
        "--out", default=str(ROOT_DIR / "data" / "dias_3d_arris_audit.json"),
        help="Output JSON path",
    )
    args = parser.parse_args(argv)

    meta_by_id: Dict[str, Dict[str, Any]] = {}
    if args.refresh_dimensions_from:
        existing = json.loads(Path(args.refresh_dimensions_from).read_text(encoding="utf-8"))
        results = [StoneMeshMetrics(**row) for row in existing["summary"]["stones"]]
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
            for sid, meta in zip([r.stone_id for r in results], ex.map(fetch_epidoc_metadata, [r.stone_id for r in results])):
                meta_by_id[sid] = meta
        summary = summarize_arris3d_cohort(results, n_perms=args.perms, seed=args.seed)
        s40_mad = existing["sensitivity"]["n_slices_40_mad_ratio"]
        a25_mad = existing["sensitivity"]["arris_top25pct_mad_ratio"]
        skipped = existing.get("skipped_stones", [])
    else:
        results = []
        s40_list: List[StoneMeshMetrics] = []
        a25_list: List[StoneMeshMetrics] = []
        skipped = []
        worker_fn = lambda sid: measure_remote_stone(sid, method=args.method)
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
            for sid, res, status in ex.map(worker_fn, args.stones):
                if res is None:
                    skipped.append((sid, status))
                else:
                    m, ms, ma, meta = res
                    results.append(m)
                    s40_list.append(ms)
                    a25_list.append(ma)
                    meta_by_id[sid] = meta
        summary = summarize_arris3d_cohort(results, n_perms=args.perms, seed=args.seed)
        s40_mad = summarize_arris3d_cohort(s40_list, n_perms=min(2000, args.perms), seed=args.seed)["mad_ratio"]
        a25_mad = summarize_arris3d_cohort(a25_list, n_perms=min(2000, args.perms), seed=args.seed)["mad_ratio"]

    dim_audit = build_dimension_audit(results, meta_by_id)
    gt10_set = set(dim_audit["flagged_gt_10m_ids"])
    ver_set = set(dim_audit["verified_ids"])

    sub_no_gt10 = [r for r in results if r.stone_id not in gt10_set]
    sub_verified = [r for r in results if r.stone_id in ver_set]
    sum_no_gt10 = summarize_arris3d_cohort(sub_no_gt10, n_perms=args.perms, seed=args.seed)
    sum_verified = summarize_arris3d_cohort(sub_verified, n_perms=args.perms, seed=args.seed)

    payload = {
        "protocol": {
            "source": "DIAS Ogham in 3D v2.0 (https://ogham.celt.dias.ie)",
            "estimator": args.method,
            "method": METHOD_DESCRIPTIONS[args.method],
            "n_slices_target": 60,
            "n_sectors": 72,
            "n_profile_bins": 360,
            "arris_top_frac": 0.20,
            "face_bot_frac": 0.50,
            "z_trim_frac": 0.15,
            "max_vertices_sampled": 80000,
        },
        "skipped_stones": skipped,
        "summary": summary,
        "dimension_audit": dim_audit,
        "sensitivity": {
            "n_slices_40_mad_ratio": s40_mad,
            "arris_top25pct_mad_ratio": a25_mad,
            "excluding_gt_10m_n21": _compact_subset_summary(sum_no_gt10),
            "dimension_verified_n18": _compact_subset_summary(sum_verified),
        },
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    sys.stdout.write(
        f"Audited {len(results)}/{len(results) + len(skipped)} DIAS stones ({args.method}) -> {out_path} "
        f"(median MAD={summary['mad_ratio']['median']}, dim-verified N={sum_verified['n_stones']} "
        f"median MAD={sum_verified['mad_ratio']['median']})\n"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
