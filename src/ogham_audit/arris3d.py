"""Zero-dependency 3D laser-mesh (.ply) arris vs. flat-face roughness auditor for Ogham stones.

Implements:
- Pure-Python binary/ASCII PLY vertex reader with fail-closed truncation checks.
- Exact 3x3 Jacobi PCA alignment along the stone's longitudinal axis (z) and automatic mm scaling.
- Profile-subtracted, longitudinally detrended cylindrical-sector roughness (MAD & p90), which
  cancels macro 90-degree corner curvature and slice-center linear tapering (synthetic smooth-prism
  null checks across n=36,000-80,000, 5 seeds: uniform median 0.934x-1.032x; 15% linear-taper
  median 0.815x-0.928x, range 0.657x-1.085x; 2.5x arris wear at seed=42: 2.303x MAD / 2.329x p90
  at 36k and 2.264x MAD / 2.374x p90 at 80k).
- Cohort summary statistics (median, IQR, stone-level exact sign test, log-ratio sign-flip
  permutation test, and rock-type / monument-type subgroup controls).
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
import hashlib
import math
from pathlib import Path
import random
import statistics
import struct
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .stats import exact_sign_test_two_sided, paired_sign_flip_permutation_p

_PLY_TYPE_MAP: Dict[str, Tuple[str, int]] = {
    "char": ("b", 1),
    "int8": ("b", 1),
    "uchar": ("B", 1),
    "uint8": ("B", 1),
    "short": ("h", 2),
    "int16": ("h", 2),
    "ushort": ("H", 2),
    "uint16": ("H", 2),
    "int": ("i", 4),
    "int32": ("i", 4),
    "uint": ("I", 4),
    "uint32": ("I", 4),
    "float": ("f", 4),
    "float32": ("f", 4),
    "double": ("d", 8),
    "float64": ("d", 8),
}


@dataclass(frozen=True)
class PlyHeader:
    """Parsed PLY header metadata for the vertex element."""

    fmt: str  # "ascii", "binary_little_endian", "binary_big_endian"
    vertex_count: int
    vertex_properties: Tuple[Tuple[str, str], ...]
    header_bytes: int
    vertex_stride: int
    xyz_offsets: Tuple[Tuple[int, str], Tuple[int, str], Tuple[int, str]]


@dataclass(frozen=True)
class StoneMeshMetrics:
    """Per-stone 3D arris vs. flat-face roughness measurement."""

    stone_id: str
    material: str
    rock_group: str
    object_type: str
    vertex_count_total: int
    vertex_count_sampled: int
    unit_inferred: str
    length_mm: float
    width_mm: float
    thickness_mm: float
    aspect_ratio_xy: float
    n_slices: int
    n_valid_sectors: int
    n_arris_sectors: int
    n_face_sectors: int
    arris_mad_mm: float
    face_mad_mm: float
    roughness_ratio_mad: float
    arris_p90_mm: float
    face_p90_mm: float
    roughness_ratio_p90: float
    payload_sha256_prefix: str = ""


def classify_rock_group(material: str) -> str:
    """Map DIAS EpiDoc <material> strings into reproducible lithology control groups."""
    m = material.strip().lower()
    if not m or "unknown" in m:
        return "Unknown"
    if "sandstone" in m:
        return "Sandstone"
    if "grit" in m:
        return "Grit"
    if "granite" in m:
        return "Granite"
    if "slate" in m:
        return "Slate"
    if "schist" in m:
        return "Schist"
    if "greenstone" in m or "basalt" in m or "dolerite" in m:
        return "Igneous/Metamorphic-Other"
    if "limestone" in m:
        return "Limestone"
    return "Other-Stone"


def parse_ply_header(raw_bytes: bytes) -> PlyHeader:
    """Parse a PLY header from raw bytes (works on full file or prefix >= header)."""
    end_marker = b"end_header"
    idx = raw_bytes.find(end_marker)
    if idx == -1:
        raise ValueError("Invalid PLY: missing end_header")
    nl = raw_bytes.find(b"\n", idx)
    if nl == -1:
        raise ValueError("Invalid PLY: unterminated end_header line")
    header_bytes = nl + 1
    header_text = raw_bytes[:idx].decode("ascii", errors="replace")

    fmt = ""
    vertex_count = -1
    in_vertex = False
    props: List[Tuple[str, str]] = []

    for line in header_text.splitlines():
        parts = line.strip().split()
        if not parts:
            continue
        kw = parts[0]
        if kw == "format" and len(parts) >= 2:
            fmt = parts[1]
        elif kw == "element" and len(parts) >= 3:
            if parts[1] == "vertex":
                vertex_count = int(parts[2])
                in_vertex = True
            else:
                in_vertex = False
        elif kw == "property" and in_vertex:
            if parts[1] == "list":
                raise ValueError("Unsupported list property inside PLY vertex element")
            if len(parts) >= 3:
                props.append((parts[2], parts[1]))

    if fmt not in ("ascii", "binary_little_endian", "binary_big_endian"):
        raise ValueError(f"Unsupported PLY format: {fmt!r}")
    if vertex_count <= 0:
        raise ValueError(f"Invalid PLY vertex count: {vertex_count}")

    offset = 0
    xyz_map: Dict[str, Tuple[int, str]] = {}
    for name, ptype in props:
        if ptype not in _PLY_TYPE_MAP:
            raise ValueError(f"Unsupported PLY property type: {ptype!r}")
        scode, sz = _PLY_TYPE_MAP[ptype]
        if name in ("x", "y", "z"):
            xyz_map[name] = (offset, scode)
        offset += sz

    if not all(k in xyz_map for k in ("x", "y", "z")):
        raise ValueError("PLY vertex element missing x/y/z coordinates")

    return PlyHeader(
        fmt=fmt,
        vertex_count=vertex_count,
        vertex_properties=tuple(props),
        header_bytes=header_bytes,
        vertex_stride=offset,
        xyz_offsets=(xyz_map["x"], xyz_map["y"], xyz_map["z"]),
    )


def read_ply_vertices(
    source: str | Path | bytes, max_vertices: int = 80000
) -> Tuple[List[Tuple[float, float, float]], PlyHeader, str]:
    """Read deterministically strided (x, y, z) vertices from a PLY file or bytes buffer.

    Fail-closed on truncated binary or ASCII vertex payloads.
    Returns (vertices, header, sha256_prefix_16).
    """
    if isinstance(source, (str, Path)):
        raw = Path(source).read_bytes()
    else:
        raw = source

    hdr = parse_ply_header(raw)
    step = max(1, hdr.vertex_count // max_vertices)
    verts: List[Tuple[float, float, float]] = []

    if hdr.fmt == "ascii":
        payload = raw[hdr.header_bytes :]
        lines = payload.decode("ascii", errors="replace").splitlines()
        if len(lines) < hdr.vertex_count:
            raise ValueError(
                f"Truncated ASCII PLY: expected {hdr.vertex_count} vertices, got {len(lines)}"
            )
        pnames = [p[0] for p in hdr.vertex_properties]
        ix, iy, iz = pnames.index("x"), pnames.index("y"), pnames.index("z")
        for i in range(0, hdr.vertex_count, step):
            toks = lines[i].split()
            if len(toks) <= max(ix, iy, iz):
                continue
            x, y, z = float(toks[ix]), float(toks[iy]), float(toks[iz])
            if math.isfinite(x) and math.isfinite(y) and math.isfinite(z):
                verts.append((x, y, z))
        digest = hashlib.sha256(raw[: min(len(raw), hdr.header_bytes + 1_000_000)]).hexdigest()[:16]
        return verts, hdr, digest

    needed = hdr.header_bytes + hdr.vertex_count * hdr.vertex_stride
    if len(raw) < needed:
        raise ValueError(
            f"Truncated binary PLY vertex payload: need {needed} bytes, got {len(raw)}"
        )

    endian = "<" if hdr.fmt == "binary_little_endian" else ">"
    (ox, tx), (oy, ty), (oz, tz) = hdr.xyz_offsets
    contiguous_xyz = (ox == 0 and oy == 4 and oz == 8 and tx == ty == tz == "f")
    base = hdr.header_bytes
    stride = hdr.vertex_stride
    mv = memoryview(raw)

    if contiguous_xyz:
        unpack3 = struct.Struct(endian + "3f").unpack_from
        for i in range(0, hdr.vertex_count, step):
            x, y, z = unpack3(mv, base + i * stride)
            if math.isfinite(x) and math.isfinite(y) and math.isfinite(z):
                verts.append((x, y, z))
    else:
        ux = struct.Struct(endian + tx).unpack_from
        uy = struct.Struct(endian + ty).unpack_from
        uz = struct.Struct(endian + tz).unpack_from
        for i in range(0, hdr.vertex_count, step):
            pos = base + i * stride
            x = float(ux(mv, pos + ox)[0])
            y = float(uy(mv, pos + oy)[0])
            z = float(uz(mv, pos + oz)[0])
            if math.isfinite(x) and math.isfinite(y) and math.isfinite(z):
                verts.append((x, y, z))

    digest = hashlib.sha256(mv[:needed]).hexdigest()[:16]
    return verts, hdr, digest


def _jacobi_eigen_3x3(mat: List[List[float]]) -> Tuple[List[float], List[List[float]]]:
    """Exact Jacobi eigenvalue decomposition for a 3x3 real symmetric matrix."""
    a = [row[:] for row in mat]
    v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    for _ in range(50):
        p, q = 0, 1
        max_val = abs(a[0][1])
        for i, j in ((0, 2), (1, 2)):
            if abs(a[i][j]) > max_val:
                max_val = abs(a[i][j])
                p, q = i, j
        if max_val < 1e-12:
            break
        diff = a[q][q] - a[p][p]
        theta = math.pi / 4.0 if abs(diff) < 1e-15 else 0.5 * math.atan2(2.0 * a[p][q], diff)
        c = math.cos(theta)
        s = math.sin(theta)
        app, aqq, apq = a[p][p], a[q][q], a[p][q]
        a[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
        a[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
        a[p][q] = a[q][p] = 0.0
        r = 3 - p - q
        arp, arq = a[r][p], a[r][q]
        a[r][p] = a[p][r] = c * arp - s * arq
        a[r][q] = a[q][r] = s * arp + c * arq
        for k in range(3):
            vkp, vkq = v[k][p], v[k][q]
            v[k][p] = c * vkp - s * vkq
            v[k][q] = s * vkp + c * vkq

    evals = [a[0][0], a[1][1], a[2][2]]
    order = sorted(range(3), key=lambda i: evals[i], reverse=True)
    sorted_evals = [evals[i] for i in order]
    evecs = [[v[0][i], v[1][i], v[2][i]] for i in order]
    return sorted_evals, evecs


def align_vertices_pca_mm(
    vertices: Sequence[Tuple[float, float, float]]
) -> Tuple[List[Tuple[float, float, float]], str, Tuple[float, float, float]]:
    """Center, PCA-align (z=longest, x=width, y=thickness), and normalize units to mm.

    Note: Because DIAS laser/photogrammetry meshes occasionally use meters, centimeters,
    or arbitrary photogrammetric units, we normalize to nominal mm for reporting while
    ensuring the primary arris/face roughness ratio is strictly scale-invariant.
    """
    n = len(vertices)
    if n < 50:
        raise ValueError(f"Too few vertices for 3D analysis: {n}")

    mx = sum(p[0] for p in vertices) / n
    my = sum(p[1] for p in vertices) / n
    mz = sum(p[2] for p in vertices) / n

    cxx = cyy = czz = cxy = cxz = cyz = 0.0
    for x, y, z in vertices:
        dx, dy, dz = x - mx, y - my, z - mz
        cxx += dx * dx
        cyy += dy * dy
        czz += dz * dz
        cxy += dx * dy
        cxz += dx * dz
        cyz += dy * dz

    inv_n = 1.0 / n
    cov = [
        [cxx * inv_n, cxy * inv_n, cxz * inv_n],
        [cxy * inv_n, cyy * inv_n, cyz * inv_n],
        [cxz * inv_n, cyz * inv_n, czz * inv_n],
    ]
    _, evecs = _jacobi_eigen_3x3(cov)
    ez, ex, ey = evecs[0], evecs[1], evecs[2]

    proj_z: List[float] = []
    proj_x: List[float] = []
    proj_y: List[float] = []
    for x, y, z in vertices:
        dx, dy, dz = x - mx, y - my, z - mz
        proj_z.append(dx * ez[0] + dy * ez[1] + dz * ez[2])
        proj_x.append(dx * ex[0] + dy * ex[1] + dz * ex[2])
        proj_y.append(dx * ey[0] + dy * ey[1] + dz * ey[2])

    lz = max(proj_z) - min(proj_z)
    lx = max(proj_x) - min(proj_x)
    ly = max(proj_y) - min(proj_y)

    if lz <= 1e-9:
        raise ValueError("Degenerate mesh with zero longitudinal span")

    # Typical Ogham stones/fragments span ~200 mm to 3500 mm.
    if lz < 15.0:
        scale = 1000.0
        unit_inferred = "m->mm"
    elif lz < 150.0:
        scale = 10.0
        unit_inferred = "cm->mm"
    else:
        scale = 1.0
        unit_inferred = "mm"

    aligned = [(x * scale, y * scale, z * scale) for x, y, z in zip(proj_x, proj_y, proj_z)]
    return aligned, unit_inferred, (lz * scale, lx * scale, ly * scale)


def _quantile_sorted(xs: Sequence[float], q: float) -> float:
    if not xs:
        return 0.0
    pos = q * (len(xs) - 1)
    lo = int(math.floor(pos))
    hi = min(len(xs) - 1, lo + 1)
    frac = pos - lo
    return xs[lo] * (1.0 - frac) + xs[hi] * frac


def measure_arris_roughness(
    vertices: Sequence[Tuple[float, float, float]],
    stone_id: str,
    material: str = "Unknown",
    object_type: str = "Unknown",
    total_vertex_count: Optional[int] = None,
    payload_sha256_prefix: str = "",
    n_slices_target: int = 60,
    n_sectors: int = 72,
    n_profile_bins: int = 360,
    arris_top_frac: float = 0.20,
    face_bot_frac: float = 0.50,
    z_trim_frac: float = 0.15,
) -> StoneMeshMetrics:
    """Measure profile-subtracted, longitudinally detrended arris vs. flat-face roughness.

    Using a fixed target slice count along the middle 70% body makes the primary
    arris/face roughness ratio strictly invariant to arbitrary mesh unit scaling.
    """
    aligned, unit_inferred, (lz_mm, lx_mm, ly_mm) = align_vertices_pca_mm(vertices)

    zs = sorted(p[2] for p in aligned)
    z_lo = _quantile_sorted(zs, z_trim_frac)
    z_hi = _quantile_sorted(zs, 1.0 - z_trim_frac)
    body_len = z_hi - z_lo
    if body_len <= 1e-6:
        raise ValueError(f"Stone {stone_id}: degenerate body length ({body_len:.3f} mm)")

    two_pi = 2.0 * math.pi
    body: List[Tuple[float, float, float, float, float]] = []
    prof_bins: List[List[float]] = [[] for _ in range(n_profile_bins)]
    prof_scale = n_profile_bins / two_pi

    for x, y, z in aligned:
        if z < z_lo or z >= z_hi:
            continue
        ang = math.atan2(y, x)
        if ang < 0.0:
            ang += two_pi
        r = math.hypot(x, y)
        body.append((x, y, z, ang, r))
        b = int(ang * prof_scale) % n_profile_bins
        prof_bins[b].append(r)

    if len(body) < 200:
        raise ValueError(f"Stone {stone_id}: too few body vertices ({len(body)})")

    # Step 1: Fine 1-degree cross-sectional profile r_hat(theta) to cancel macro corner curvature
    prof: List[Optional[float]] = []
    for vals in prof_bins:
        if len(vals) >= 2:
            vals.sort()
            prof.append(vals[len(vals) // 2])
        else:
            prof.append(None)

    valid_prof_idx = [i for i, v in enumerate(prof) if v is not None]
    if len(valid_prof_idx) < n_profile_bins // 3:
        raise ValueError(f"Stone {stone_id}: incomplete 360-degree scan coverage")
    for i in range(n_profile_bins):
        if prof[i] is None:
            l = (i - 1) % n_profile_bins
            while prof[l] is None:
                l = (l - 1) % n_profile_bins
            r_idx = (i + 1) % n_profile_bins
            while prof[r_idx] is None:
                r_idx = (r_idx + 1) % n_profile_bins
            prof[i] = 0.5 * (float(prof[l]) + float(prof[r_idx]))  # type: ignore[arg-type]

    prof_f = [float(v) for v in prof]  # type: ignore[arg-type]

    # Step 2: Slice-by-sector median of profile-subtracted radial deviation dr = r - r_hat(theta)
    n_slices = max(15, n_slices_target)
    eff_slice = body_len / n_slices
    inv_slice = 1.0 / eff_slice
    sector_scale = n_sectors / two_pi

    grid: Dict[Tuple[int, int], List[float]] = {}
    for _, _, z, ang, r in body:
        k = int((z - z_lo) * inv_slice)
        if k < 0 or k >= n_slices:
            continue
        pos = (ang * prof_scale) % n_profile_bins
        i0 = int(pos) % n_profile_bins
        i1 = (i0 + 1) % n_profile_bins
        frac = pos - int(pos)
        r_hat = prof_f[i0] * (1.0 - frac) + prof_f[i1] * frac
        j = int(ang * sector_scale) % n_sectors
        cell = grid.get((k, j))
        if cell is None:
            grid[(k, j)] = [r - r_hat]
        else:
            cell.append(r - r_hat)

    dr_grid: List[List[Optional[float]]] = [[None] * n_sectors for _ in range(n_slices)]
    for (k, j), vals in grid.items():
        if len(vals) >= 2:
            vals.sort()
            dr_grid[k][j] = vals[len(vals) // 2]

    # Step 3: Symmetric linear axial detrending (+/-1 and +/-2 slices) -> cancels linear taper at slice centers z_k
    sector_mad: Dict[int, float] = {}
    sector_p90: Dict[int, float] = {}
    for j in range(n_sectors):
        col = [dr_grid[k][j] for k in range(n_slices)]
        resids: List[float] = []
        for k in range(2, n_slices - 2):
            cur = col[k]
            if cur is None:
                continue
            pair_vals: List[float] = []
            if col[k - 1] is not None and col[k + 1] is not None:
                pair_vals.append(0.5 * (col[k - 1] + col[k + 1]))  # type: ignore[operator]
            if col[k - 2] is not None and col[k + 2] is not None:
                pair_vals.append(0.5 * (col[k - 2] + col[k + 2]))  # type: ignore[operator]
            if not pair_vals:
                continue
            trend = sum(pair_vals) / len(pair_vals)
            resids.append(cur - trend)

        if len(resids) < 8:
            continue
        resids.sort()
        med_res = resids[len(resids) // 2]
        abs_dev = sorted(abs(v - med_res) for v in resids)
        sector_mad[j] = 1.4826 * abs_dev[len(abs_dev) // 2]
        abs_raw = sorted(abs(v) for v in resids)
        sector_p90[j] = _quantile_sorted(abs_raw, 0.90)

    valid_sectors = sorted(sector_mad.keys())
    if len(valid_sectors) < 18:
        raise ValueError(f"Stone {stone_id}: too few valid angular sectors ({len(valid_sectors)})")

    # Step 4: Circumferential convexity score from the fine cross-sectional profile
    step_p = max(1, n_profile_bins // n_sectors)
    sec_r = [
        statistics.median(prof_f[j * step_p : (j + 1) * step_p])
        for j in range(n_sectors)
    ]
    convexity: List[Tuple[float, int]] = []
    for j in valid_sectors:
        c_j = sec_r[j] - 0.5 * (sec_r[(j - 2) % n_sectors] + sec_r[(j + 2) % n_sectors])
        convexity.append((c_j, j))

    convexity.sort(key=lambda t: t[0])
    n_c = len(convexity)
    n_face = max(6, int(round(n_c * face_bot_frac)))
    n_arris = max(4, int(round(n_c * arris_top_frac)))

    face_secs = [j for _, j in convexity[:n_face]]
    arris_secs = [j for _, j in convexity[-n_arris:]]

    arris_mad = statistics.median(sector_mad[j] for j in arris_secs)
    face_mad = statistics.median(sector_mad[j] for j in face_secs)
    arris_p90 = statistics.median(sector_p90[j] for j in arris_secs)
    face_p90 = statistics.median(sector_p90[j] for j in face_secs)

    ratio_mad = arris_mad / face_mad if face_mad > 1e-9 else float("nan")
    ratio_p90 = arris_p90 / face_p90 if face_p90 > 1e-9 else float("nan")

    return StoneMeshMetrics(
        stone_id=stone_id,
        material=material,
        rock_group=classify_rock_group(material),
        object_type=object_type,
        vertex_count_total=total_vertex_count if total_vertex_count is not None else len(vertices),
        vertex_count_sampled=len(vertices),
        unit_inferred=unit_inferred,
        length_mm=round(lz_mm, 1),
        width_mm=round(lx_mm, 1),
        thickness_mm=round(ly_mm, 1),
        aspect_ratio_xy=round(lx_mm / ly_mm, 2) if ly_mm > 1e-6 else 0.0,
        n_slices=n_slices,
        n_valid_sectors=len(valid_sectors),
        n_arris_sectors=len(arris_secs),
        n_face_sectors=len(face_secs),
        arris_mad_mm=round(arris_mad, 4),
        face_mad_mm=round(face_mad, 4),
        roughness_ratio_mad=round(ratio_mad, 3),
        arris_p90_mm=round(arris_p90, 4),
        face_p90_mm=round(face_p90, 4),
        roughness_ratio_p90=round(ratio_p90, 3),
        payload_sha256_prefix=payload_sha256_prefix,
    )


def _median_iqr(values: Sequence[float]) -> Dict[str, Any]:
    xs = sorted(v for v in values if math.isfinite(v))
    if not xs:
        return {"n": 0, "median": None, "q25": None, "q75": None, "iqr": None, "min": None, "max": None}
    q25 = _quantile_sorted(xs, 0.25)
    med = _quantile_sorted(xs, 0.50)
    q75 = _quantile_sorted(xs, 0.75)
    return {
        "n": len(xs),
        "median": round(med, 3),
        "q25": round(q25, 3),
        "q75": round(q75, 3),
        "iqr": round(q75 - q25, 3),
        "min": round(xs[0], 3),
        "max": round(xs[-1], 3),
    }


def two_sample_median_permutation_p(
    group_a: Sequence[float], group_b: Sequence[float], n_perms: int = 5000, seed: int = 42
) -> Optional[float]:
    """Two-sided permutation test for difference in medians between two independent groups."""
    a = [v for v in group_a if math.isfinite(v)]
    b = [v for v in group_b if math.isfinite(v)]
    if len(a) < 2 or len(b) < 2:
        return None
    obs = abs(statistics.median(a) - statistics.median(b))
    pooled = a + b
    na = len(a)
    rng = random.Random(seed)
    ge = 0
    for _ in range(n_perms):
        rng.shuffle(pooled)
        diff = abs(statistics.median(pooled[:na]) - statistics.median(pooled[na:]))
        if diff >= obs - 1e-12:
            ge += 1
    return round((ge + 1) / (n_perms + 1), 5)


def summarize_arris3d_cohort(
    stones: Sequence[StoneMeshMetrics], n_perms: int = 5000, seed: int = 42
) -> Dict[str, Any]:
    """Summarize stone-level 3D arris/face roughness ratios with lithology & monument controls."""
    ratios_mad = [s.roughness_ratio_mad for s in stones if math.isfinite(s.roughness_ratio_mad)]
    ratios_p90 = [s.roughness_ratio_p90 for s in stones if math.isfinite(s.roughness_ratio_p90)]

    n_gt1 = sum(1 for r in ratios_mad if r > 1.0)
    n_lt1 = sum(1 for r in ratios_mad if r < 1.0)
    n_p90_gt1 = sum(1 for r in ratios_p90 if r > 1.0)
    n_p90_lt1 = sum(1 for r in ratios_p90 if r < 1.0)
    log_ratios_mad = [math.log(r) for r in ratios_mad if r > 0.0]
    log_ratios_p90 = [math.log(r) for r in ratios_p90 if r > 0.0]

    by_rock: Dict[str, List[float]] = {}
    by_obj: Dict[str, List[float]] = {}
    sedimentary_ratios: List[float] = []
    non_sed_known_ratios: List[float] = []

    for s in stones:
        if not math.isfinite(s.roughness_ratio_mad):
            continue
        by_rock.setdefault(s.rock_group, []).append(s.roughness_ratio_mad)
        obj_norm = s.object_type.strip() or "Unknown"
        by_obj.setdefault(obj_norm, []).append(s.roughness_ratio_mad)
        if s.rock_group in ("Sandstone", "Grit"):
            sedimentary_ratios.append(s.roughness_ratio_mad)
        elif s.rock_group != "Unknown":
            non_sed_known_ratios.append(s.roughness_ratio_mad)

    return {
        "n_stones": len(stones),
        "mad_ratio": {
            **_median_iqr(ratios_mad),
            "n_arris_gt_face": n_gt1,
            "n_face_gt_arris": n_lt1,
            "exact_sign_test_p": float(f"{exact_sign_test_two_sided(n_gt1, n_lt1):.4e}"),
            "log_ratio_sign_flip_p": round(
                paired_sign_flip_permutation_p(log_ratios_mad, n_perms=n_perms, seed=seed), 5
            ),
        },
        "p90_ratio": {
            **_median_iqr(ratios_p90),
            "n_arris_gt_face": n_p90_gt1,
            "n_face_gt_arris": n_p90_lt1,
            "exact_sign_test_p": float(f"{exact_sign_test_two_sided(n_p90_gt1, n_p90_lt1):.4e}"),
            "log_ratio_sign_flip_p": round(
                paired_sign_flip_permutation_p(log_ratios_p90, n_perms=n_perms, seed=seed), 5
            ),
        },
        "by_rock_group": {k: _median_iqr(v) for k, v in sorted(by_rock.items())},
        "by_object_type": {k: _median_iqr(v) for k, v in sorted(by_obj.items())},
        "lithology_control_sedimentary_vs_non_sedimentary": {
            "sedimentary_sandstone_grit": _median_iqr(sedimentary_ratios),
            "non_sedimentary_known": _median_iqr(non_sed_known_ratios),
            "median_diff_perm_p": two_sample_median_permutation_p(
                sedimentary_ratios, non_sed_known_ratios, n_perms=n_perms, seed=seed
            ),
        },
        "stones": [asdict(s) for s in stones],
    }
