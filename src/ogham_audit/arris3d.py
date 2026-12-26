"""Zero-dependency 3D laser-mesh (.ply) arris vs. flat-face roughness auditor for Ogham stones.

Implements:
- Pure-Python binary/ASCII PLY vertex reader with fail-closed truncation checks.
- Exact 3x3 Jacobi PCA alignment along the stone's longitudinal axis (z) and automatic mm scaling,
  with optional right-handed basis canonicalization (`(e_x x e_y) . e_z > 0`) for mirror-invariant
  axial twist estimation.
- Baseline discrete profile-subtracted, longitudinally detrended cylindrical-sector roughness
  (`method="discrete"`, preserving exact v0.1.2 snapshot reproducibility).
- Low-DOF continuous-angle harmonic taper and 2-pass Template-L1 + Theil-Sen axial helical twist
  correction (`measure_arris_roughness_lowdof`, `method="lowdof_twist"`), eliminating the 1.92x-2.44x
  false positive induced by 8-degree helical shaft twist on zero-wear prisms while preserving >=2.00x
  positive wear sensitivity and exact scale/permutation invariance.
- Optional 5-pass cyclic z-stratified Rao-Blackwell cell-size equalization
  (`method="lowdof_twist_celleq"`, `equalize_cells=True`) mitigating the 1.55x corner-vs-face
  polar cell-density asymmetry on binless continuous-roughness surfaces.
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

VALID_ARRIS3D_METHODS: Tuple[str, ...] = (
    "discrete",
    "lowdof_twist",
    "lowdof_twist_celleq",
)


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


def _canonicalize_evec_sign(vec: List[float]) -> List[float]:
    idx = max(range(3), key=lambda i: abs(vec[i]))
    if vec[idx] < 0.0:
        return [-c for c in vec]
    return vec


def align_vertices_pca_mm(
    vertices: Sequence[Tuple[float, float, float]],
    right_handed: bool = False,
) -> Tuple[List[Tuple[float, float, float]], str, Tuple[float, float, float]]:
    """Center, PCA-align (z=longest, x=width, y=thickness), and normalize units to mm.

    When `right_handed=True`, canonicalizes `e_z` and `e_x` signs and enforces
    `(e_x x e_y) . e_z > 0` so coordinate reflections cannot invert helical twist sign.
    """
    n = len(vertices)
    if n < 50:
        raise ValueError(f"Too few vertices for 3D analysis: {n}")

    if right_handed:
        mx = math.fsum(p[0] for p in vertices) / n
        my = math.fsum(p[1] for p in vertices) / n
        mz = math.fsum(p[2] for p in vertices) / n
    else:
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
    if right_handed:
        ez = _canonicalize_evec_sign(ez)
        ex = _canonicalize_evec_sign(ex)
        cx = ex[1] * ey[2] - ex[2] * ey[1]
        cy = ex[2] * ey[0] - ex[0] * ey[2]
        cz = ex[0] * ey[1] - ex[1] * ey[0]
        if cx * ez[0] + cy * ez[1] + cz * ez[2] < 0.0:
            ey = [-c for c in ey]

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


def _build_profile_360(
    body_r_norm: Sequence[Tuple[float, float]],
    n_profile_bins: int = 360,
) -> List[float]:
    prof_scale = n_profile_bins / (2.0 * math.pi)
    prof_bins: List[List[float]] = [[] for _ in range(n_profile_bins)]
    for ang, rn in body_r_norm:
        prof_bins[int(ang * prof_scale) % n_profile_bins].append(rn)
    prof: List[Optional[float]] = []
    for vals in prof_bins:
        if len(vals) >= 2:
            vals.sort()
            prof.append(statistics.median(vals))
        else:
            prof.append(None)
    if sum(1 for v in prof if v is not None) < n_profile_bins // 3:
        raise ValueError("Incomplete 360-degree scan coverage")
    for i in range(n_profile_bins):
        if prof[i] is None:
            l = (i - 1) % n_profile_bins
            while prof[l] is None:
                l = (l - 1) % n_profile_bins
            r_idx = (i + 1) % n_profile_bins
            while prof[r_idx] is None:
                r_idx = (r_idx + 1) % n_profile_bins
            prof[i] = 0.5 * (float(prof[l]) + float(prof[r_idx]))  # type: ignore[arg-type]
    return [float(v) for v in prof]  # type: ignore[arg-type]


def _interp_profile_centered(prof_f: Sequence[float], ang: float, n_profile_bins: int) -> float:
    """Circular linear interpolation with bin i centered at (i + 0.5) * (2*pi / n_profile_bins)."""
    pos = (ang * (n_profile_bins / (2.0 * math.pi)) - 0.5) % n_profile_bins
    i0 = int(math.floor(pos)) % n_profile_bins
    i1 = (i0 + 1) % n_profile_bins
    frac = pos - math.floor(pos)
    return prof_f[i0] * (1.0 - frac) + prof_f[i1] * frac


def _theil_sen_slope(points: Sequence[Tuple[int, float, float]], min_dk: int) -> float:
    slopes: List[float] = []
    m = len(points)
    for a in range(m):
        ka, za, ya = points[a]
        for b in range(a + 1, m):
            kb, zb, yb = points[b]
            if kb - ka >= min_dk and abs(zb - za) > 1e-9:
                slopes.append((yb - ya) / (zb - za))
    if not slopes:
        for a in range(m):
            _, za, ya = points[a]
            for b in range(a + 1, m):
                _, zb, yb = points[b]
                if abs(zb - za) > 1e-9:
                    slopes.append((yb - ya) / (zb - za))
    if not slopes:
        return 0.0
    slopes.sort()
    return statistics.median(slopes)


def _solve_linear(a_mat: List[List[float]], rhs: List[float]) -> List[float]:
    n = len(rhs)
    m = [a_mat[i][:] + [rhs[i]] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(m[r][col]))
        if abs(m[piv][col]) < 1e-18:
            return [0.0] * n
        if piv != col:
            m[col], m[piv] = m[piv], m[col]
        diag = m[col][col]
        for r in range(col + 1, n):
            factor = m[r][col] / diag
            if factor != 0.0:
                for c in range(col, n + 1):
                    m[r][c] -= factor * m[col][c]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        s = m[r][n] - math.fsum(m[r][c] * x[c] for c in range(r + 1, n))
        x[r] = s / m[r][r] if abs(m[r][r]) > 1e-18 else 0.0
    return x


def _fit_harmonic_taper_irls(
    angles_rad: Sequence[float],
    slopes: Sequence[float],
    dof: int = 5,
    n_iter: int = 8,
    ridge: float = 0.20,
) -> List[float]:
    n = len(angles_rad)
    if n < dof + 2:
        coeffs = [0.0] * dof
        coeffs[0] = statistics.median(slopes) if slopes else 0.0
        return coeffs
    if dof == 3:
        x_mat = [[1.0, math.cos(2.0 * t), math.sin(2.0 * t)] for t in angles_rad]
    elif dof == 5:
        x_mat = [
            [1.0, math.cos(t), math.sin(t), math.cos(2.0 * t), math.sin(2.0 * t)]
            for t in angles_rad
        ]
    else:
        raise ValueError(f"Unsupported taper_dof={dof}")
    med_s = statistics.median(slopes)
    mad_s = 1.4826 * statistics.median(abs(s - med_s) for s in slopes)
    scale = max(mad_s, 1e-8)
    w = [1.0] * n
    coeffs = [0.0] * dof
    coeffs[0] = med_s
    for _ in range(n_iter):
        xtwx = [[0.0] * dof for _ in range(dof)]
        xtwy = [0.0] * dof
        w_sum = 0.0
        for i in range(n):
            wi, xi, yi = w[i], x_mat[i], slopes[i]
            w_sum += wi
            for r in range(dof):
                wxi = wi * xi[r]
                xtwy[r] += wxi * yi
                for c in range(r, dof):
                    xtwx[r][c] += wxi * xi[c]
        for r in range(dof):
            for c in range(r):
                xtwx[r][c] = xtwx[c][r]
        reg = max(ridge * w_sum, 1e-12)
        for r in range(1, dof):
            xtwx[r][r] += reg
        coeffs = _solve_linear(xtwx, xtwy)
        res = [slopes[i] - math.fsum(x_mat[i][c] * coeffs[c] for c in range(dof)) for i in range(n)]
        mad_r = 1.4826 * statistics.median(abs(rv) for rv in res)
        delta = 1.345 * max(mad_r, 0.25 * scale, 1e-9)
        w = [1.0 if abs(rv) <= delta else delta / abs(rv) for rv in res]
    return coeffs


def _eval_harmonic_taper(coeffs: Sequence[float], ang_rad: float) -> float:
    if len(coeffs) == 3:
        return coeffs[0] + coeffs[1] * math.cos(2.0 * ang_rad) + coeffs[2] * math.sin(2.0 * ang_rad)
    return (
        coeffs[0]
        + coeffs[1] * math.cos(ang_rad)
        + coeffs[2] * math.sin(ang_rad)
        + coeffs[3] * math.cos(2.0 * ang_rad)
        + coeffs[4] * math.sin(2.0 * ang_rad)
    )


def _match_shift_bins_l1(
    s_prof: Sequence[Optional[float]],
    ref_prof: Sequence[Optional[float]],
    n_bins: int = 180,
    max_shift_bins: int = 15,
    min_overlap: int = 16,
) -> Optional[float]:
    s_valid = [(i, v) for i, v in enumerate(s_prof) if v is not None]
    if len(s_valid) < min_overlap:
        return None

    def cost_int(shift: int) -> Optional[float]:
        total = 0.0
        cnt = 0
        for i, sv in s_valid:
            rv = ref_prof[(i - shift) % n_bins]
            if rv is not None and rv > 1e-9:
                total += abs(sv - rv) / rv
                cnt += 1
        return (total / cnt) if cnt >= min_overlap else None

    int_costs: Dict[int, Optional[float]] = {}
    best_c: Optional[float] = None
    best_s = 0
    for s in range(-max_shift_bins, max_shift_bins + 1):
        c = cost_int(s)
        int_costs[s] = c
        if c is not None and (best_c is None or c < best_c):
            best_c, best_s = c, s
    if best_c is None:
        return None

    def cost_frac(shift: float) -> Optional[float]:
        fi = int(math.floor(shift))
        frac = shift - fi
        if abs(frac) < 1e-12:
            return int_costs.get(fi, cost_int(fi))
        omf = 1.0 - frac
        total = 0.0
        cnt = 0
        for i, sv in s_valid:
            r0 = ref_prof[(i - fi) % n_bins]
            r1 = ref_prof[(i - fi - 1) % n_bins]
            if r0 is not None and r1 is not None:
                rv = r0 * omf + r1 * frac
                if rv > 1e-9:
                    total += abs(sv - rv) / rv
                    cnt += 1
        return (total / cnt) if cnt >= min_overlap else None

    step = 0.25
    fine_costs: Dict[int, Optional[float]] = {}
    best_fk = 0
    best_fc = best_c
    for k in range(-4, 5):
        c = cost_frac(best_s + k * step)
        fine_costs[k] = c
        if c is not None and c < best_fc:
            best_fc, best_fk = c, k
    best_fs = best_s + best_fk * step
    if (best_fk - 1) in fine_costs and (best_fk + 1) in fine_costs:
        cl, cc, cr = fine_costs[best_fk - 1], fine_costs[best_fk], fine_costs[best_fk + 1]
        if cl is not None and cc is not None and cr is not None:
            denom = cl - 2.0 * cc + cr
            if denom > 1e-15:
                return best_fs + max(-1.0, min(1.0, 0.5 * (cl - cr) / denom)) * step
    return best_fs


def _estimate_twist_rate_l1(
    body_z_ang_rn: Sequence[Tuple[float, float, float]],
    z_lo: float,
    z_hi: float,
    n_super: int = 16,
    n_bins: int = 180,
    max_shift_deg: float = 30.0,
) -> float:
    body_len = z_hi - z_lo
    z_mid = 0.5 * (z_lo + z_hi)
    if body_len <= 1e-9:
        return 0.0
    two_pi = 2.0 * math.pi
    bin_scale = n_bins / two_pi
    rad_per_bin = two_pi / n_bins
    max_sb0 = max(4, int(round(max_shift_deg / (360.0 / n_bins))))
    omega = 0.0
    c_lo = z_lo + 0.35 * body_len
    c_hi = z_lo + 0.65 * body_len
    inv_super = n_super / body_len

    for pass_idx in range(2):
        ref_bins: List[List[float]] = [[] for _ in range(n_bins)]
        super_bins: List[List[List[float]]] = [[[] for _ in range(n_bins)] for _ in range(n_super)]
        super_zs: List[List[float]] = [[] for _ in range(n_super)]
        for z, ang, rn in body_z_ang_rn:
            ang_u = (ang - omega * (z - z_mid)) % two_pi
            b = int(ang_u * bin_scale) % n_bins
            if pass_idx == 0:
                if c_lo <= z <= c_hi:
                    ref_bins[b].append(rn)
            else:
                ref_bins[b].append(rn)
            sk = int((z - z_lo) * inv_super)
            if 0 <= sk < n_super:
                super_bins[sk][b].append(rn)
                super_zs[sk].append(z)

        ref_prof: List[Optional[float]] = [
            statistics.median(v) if len(v) >= 2 else None for v in ref_bins
        ]
        if sum(1 for v in ref_prof if v is not None) < 20:
            break

        pts: List[Tuple[int, float, float]] = []
        max_sb = max_sb0 if pass_idx == 0 else max(3, max_sb0 // 3)
        for sk in range(n_super):
            if len(super_zs[sk]) < 20:
                continue
            s_prof: List[Optional[float]] = [
                statistics.median(v) if v else None for v in super_bins[sk]
            ]
            sh = _match_shift_bins_l1(
                s_prof, ref_prof, n_bins=n_bins, max_shift_bins=max_sb, min_overlap=16
            )
            if sh is not None:
                pts.append((sk, statistics.median(super_zs[sk]), sh * rad_per_bin))

        if len(pts) >= 6:
            omega += _theil_sen_slope(pts, min_dk=max(2, n_super // 5))
        else:
            break
    return omega


def measure_arris_roughness_lowdof(
    vertices: Sequence[Tuple[float, float, float]],
    n_slices_target: int = 60,
    n_sectors: int = 72,
    n_profile_bins: int = 360,
    arris_top_frac: float = 0.20,
    face_bot_frac: float = 0.50,
    z_trim_frac: float = 0.15,
    taper_dof: int = 5,
    taper_ridge: float = 0.20,
    enable_twist: bool = True,
    equalize_cells: bool = False,
    face_cap_quantile: float = 0.55,
    rb_passes: int = 5,
) -> Dict[str, Any]:
    """Measure low-DOF continuous-taper & twist-corrected 3D arris vs. face roughness."""
    aligned, unit_inferred, (lz_mm, lx_mm, ly_mm) = align_vertices_pca_mm(
        vertices, right_handed=True
    )
    zs = sorted(p[2] for p in aligned)
    z_lo = _quantile_sorted(zs, z_trim_frac)
    z_hi = _quantile_sorted(zs, 1.0 - z_trim_frac)
    body_len = z_hi - z_lo
    z_mid = 0.5 * (z_lo + z_hi)
    if body_len <= 1e-6:
        raise ValueError("Degenerate body length")

    two_pi = 2.0 * math.pi
    n_slices = max(15, n_slices_target)
    inv_slice = n_slices / body_len
    sector_scale = n_sectors / two_pi

    raw_body: List[Tuple[float, float, float, int]] = []
    slice_r: List[List[float]] = [[] for _ in range(n_slices)]
    slice_z: List[List[float]] = [[] for _ in range(n_slices)]
    for x, y, z in aligned:
        if z < z_lo or z >= z_hi:
            continue
        k = int((z - z_lo) * inv_slice)
        if k < 0 or k >= n_slices:
            continue
        ang = math.atan2(y, x)
        if ang < 0.0:
            ang += two_pi
        r = math.hypot(x, y)
        raw_body.append((z, ang, r, k))
        slice_r[k].append(r)
        slice_z[k].append(z)

    if len(raw_body) < 200:
        raise ValueError(f"Too few body vertices ({len(raw_body)})")

    min_dk = max(3, n_slices // 12)
    g_pts: List[Tuple[int, float, float]] = []
    for k in range(n_slices):
        if len(slice_r[k]) >= 10:
            g_pts.append((k, statistics.median(slice_z[k]), statistics.median(slice_r[k])))
    r_mid_global = statistics.median(p[2] for p in g_pts) if g_pts else 1.0
    alpha_global = _theil_sen_slope(
        [(k, zm, rm / max(r_mid_global, 1e-9)) for k, zm, rm in g_pts],
        min_dk=min_dk,
    )

    def _safe_scale(alpha: float, z: float) -> float:
        return max(0.25, 1.0 + alpha * (z - z_mid))

    omega_hat = (
        _estimate_twist_rate_l1(
            [(z, ang, r / _safe_scale(alpha_global, z)) for z, ang, r, _ in raw_body],
            z_lo=z_lo,
            z_hi=z_hi,
        )
        if enable_twist
        else 0.0
    )

    body: List[Tuple[float, float, float, int, int]] = []
    for z, ang, r, k in raw_body:
        ang_u = (ang - omega_hat * (z - z_mid)) % two_pi
        j = int(ang_u * sector_scale) % n_sectors
        body.append((z, ang_u, r, k, j))

    prof_init = _build_profile_360(
        [(ang_u, r / _safe_scale(alpha_global, z)) for z, ang_u, r, _, _ in body],
        n_profile_bins=n_profile_bins,
    )

    sec_cell_z: Dict[Tuple[int, int], List[float]] = {}
    sec_cell_u: Dict[Tuple[int, int], List[float]] = {}
    for z, ang_u, r, k, j in body:
        r0 = _interp_profile_centered(prof_init, ang_u, n_profile_bins)
        if r0 > 1e-6:
            sec_cell_z.setdefault((k, j), []).append(z)
            sec_cell_u.setdefault((k, j), []).append((r - r0) / r0)

    valid_slope_angs: List[float] = []
    valid_slopes: List[float] = []
    for j in range(n_sectors):
        pts_j: List[Tuple[int, float, float]] = []
        for k in range(n_slices):
            zs_kj = sec_cell_z.get((k, j))
            us_kj = sec_cell_u.get((k, j))
            if zs_kj and us_kj and len(zs_kj) >= 2:
                pts_j.append((k, statistics.median(zs_kj), statistics.median(us_kj)))
        if len(pts_j) >= 8:
            valid_slope_angs.append((j + 0.5) * (two_pi / n_sectors))
            valid_slopes.append(_theil_sen_slope(pts_j, min_dk=min_dk))

    taper_coeffs = _fit_harmonic_taper_irls(
        valid_slope_angs, valid_slopes, dof=taper_dof, ridge=taper_ridge
    )

    prof_f = _build_profile_360(
        [
            (ang_u, r / _safe_scale(_eval_harmonic_taper(taper_coeffs, ang_u), z))
            for z, ang_u, r, _, _ in body
        ],
        n_profile_bins=n_profile_bins,
    )

    cell_pts: Dict[Tuple[int, int], List[Tuple[float, float, float, float]]] = {}
    for z, ang_u, r, k, j in body:
        r0 = _interp_profile_centered(prof_f, ang_u, n_profile_bins)
        alpha_i = _eval_harmonic_taper(taper_coeffs, ang_u)
        dr = r - r0 * _safe_scale(alpha_i, z)
        cell_pts.setdefault((k, j), []).append(((z - z_lo) / body_len, ang_u, dr, z))

    cpts_sorted = {
        kj: sorted(tr, key=lambda t: (t[0], t[1]))
        for kj, tr in cell_pts.items()
        if len(tr) >= 2
    }

    step_p = max(1, n_profile_bins // n_sectors)
    sec_r = [statistics.median(prof_f[j * step_p : (j + 1) * step_p]) for j in range(n_sectors)]
    prelim_valid = sorted({j for (_, j) in cpts_sorted})
    prelim_cv = sorted(
        (sec_r[j] - 0.5 * (sec_r[(j - 2) % n_sectors] + sec_r[(j + 2) % n_sectors]), j)
        for j in prelim_valid
    )
    prelim_face = {j for _, j in prelim_cv[: max(6, int(round(len(prelim_cv) * face_bot_frac)))]}
    face_counts = sorted(len(v) for (_, j), v in cpts_sorted.items() if j in prelim_face)

    m_cap: Optional[int] = None
    n_rb = 1
    if equalize_cells and face_counts:
        m_cap = max(2, int(round(_quantile_sorted(face_counts, face_cap_quantile))))
        n_rb = max(1, rb_passes)

    sm_acc: Dict[int, List[float]] = {j: [] for j in range(n_sectors)}
    sp_acc: Dict[int, List[float]] = {j: [] for j in range(n_sectors)}

    for rp in range(n_rb):
        dr_grid: List[List[Optional[float]]] = [[None] * n_sectors for _ in range(n_slices)]
        z_grid: List[List[Optional[float]]] = [[None] * n_sectors for _ in range(n_slices)]
        for (k, j), str_ in cpts_sorted.items():
            nk = len(str_)
            if m_cap is not None and nk > m_cap:
                sub = [
                    str_[min(nk - 1, int((t + (rp + 0.5) / n_rb) * nk / m_cap))]
                    for t in range(m_cap)
                ]
            else:
                sub = str_
            dr_grid[k][j] = statistics.median(t[2] for t in sub)
            z_grid[k][j] = statistics.median(t[3] for t in sub)

        for j in range(n_sectors):
            col_dr = [dr_grid[k][j] for k in range(n_slices)]
            col_z = [z_grid[k][j] for k in range(n_slices)]
            resids: List[float] = []
            for k in range(2, n_slices - 2):
                cur, zk = col_dr[k], col_z[k]
                if cur is None or zk is None:
                    continue
                pair_vals: List[float] = []
                for d in (1, 2):
                    lo_v, hi_v = col_dr[k - d], col_dr[k + d]
                    lo_z, hi_z = col_z[k - d], col_z[k + d]
                    if (
                        lo_v is not None
                        and hi_v is not None
                        and lo_z is not None
                        and hi_z is not None
                    ):
                        dz = hi_z - lo_z
                        if dz > 1e-9:
                            w = (zk - lo_z) / dz
                            pair_vals.append(lo_v + w * (hi_v - lo_v))
                if pair_vals:
                    resids.append(cur - math.fsum(pair_vals) / len(pair_vals))
            if len(resids) < 8:
                continue
            med_res = statistics.median(resids)
            abs_dev = sorted(abs(v - med_res) for v in resids)
            sm_acc[j].append(1.4826 * statistics.median(abs_dev))
            sp_acc[j].append(_quantile_sorted(sorted(abs(v) for v in resids), 0.90))

    sector_mad = {j: math.fsum(v) / len(v) for j, v in sm_acc.items() if len(v) == n_rb}
    sector_p90 = {j: math.fsum(v) / len(v) for j, v in sp_acc.items() if len(v) == n_rb}

    valid_sectors = sorted(sector_mad.keys())
    if len(valid_sectors) < 18:
        raise ValueError(f"Too few valid angular sectors ({len(valid_sectors)})")

    valid_set = set(valid_sectors)
    interior_valid = [
        j
        for j in valid_sectors
        if ((j - 2) % n_sectors) in valid_set and ((j + 2) % n_sectors) in valid_set
    ]
    rank_pool = interior_valid if len(interior_valid) >= 18 else valid_sectors
    convexity = sorted(
        (sec_r[j] - 0.5 * (sec_r[(j - 2) % n_sectors] + sec_r[(j + 2) % n_sectors]), j)
        for j in rank_pool
    )
    n_c = len(convexity)
    n_face = max(6, int(round(n_c * face_bot_frac)))
    n_arris = max(4, int(round(n_c * arris_top_frac)))
    face_secs = [j for _, j in convexity[:n_face]]
    arris_secs = [j for _, j in convexity[-n_arris:]]

    arris_mad = statistics.median(sector_mad[j] for j in arris_secs)
    face_mad = statistics.median(sector_mad[j] for j in face_secs)
    arris_p90 = statistics.median(sector_p90[j] for j in arris_secs)
    face_p90 = statistics.median(sector_p90[j] for j in face_secs)

    arris_sorted_vals = sorted(sector_mad[j] for j in arris_secs)
    arris_q75_mad = _quantile_sorted(arris_sorted_vals, 0.75)

    return {
        "unit_inferred": unit_inferred,
        "length_mm": round(lz_mm, 1),
        "width_mm": round(lx_mm, 1),
        "thickness_mm": round(ly_mm, 1),
        "n_valid_sectors": len(valid_sectors),
        "n_arris_sectors": len(arris_secs),
        "n_face_sectors": len(face_secs),
        "arris_mad_mm": round(arris_mad, 4),
        "face_mad_mm": round(face_mad, 4),
        "ratio_mad": round(arris_mad / face_mad, 3) if face_mad > 1e-9 else float("nan"),
        "arris_q75_ratio_mad": round(arris_q75_mad / face_mad, 3) if face_mad > 1e-9 else float("nan"),
        "arris_p90_mm": round(arris_p90, 4),
        "face_p90_mm": round(face_p90, 4),
        "ratio_p90": round(arris_p90 / face_p90, 3) if face_p90 > 1e-9 else float("nan"),
        "twist_rate_rad_per_mm": round(omega_hat, 8),
        "twist_body_deg": round(math.degrees(omega_hat * body_len), 3),
        "twist_full_deg": round(math.degrees(omega_hat * lz_mm), 3),
        "taper_coeffs": [round(c, 8) for c in taper_coeffs],
        "m_cap": m_cap,
        "arris_secs": arris_secs,
        "face_secs": face_secs,
    }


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
    method: str = "discrete",
) -> StoneMeshMetrics:
    """Measure profile-subtracted, longitudinally detrended arris vs. flat-face roughness.

    `method` options:
      - `"discrete"` (default): Baseline v0.1.2 1-degree discrete radial profile and symmetric
        slice-index neighbor detrending (exact snapshot reproduction).
      - `"lowdof_twist"`: Right-handed PCA + 2-pass Template-L1/Theil-Sen axial twist correction
        + 5-DOF continuous Huber-IRLS harmonic taper + continuous-z neighbor detrending.
      - `"lowdof_twist_celleq"`: `"lowdof_twist"` + 5-pass cyclic z-stratified Rao-Blackwell
        cell-size equalization at q55 of face-sector cell counts.
    """
    if method not in VALID_ARRIS3D_METHODS:
        raise ValueError(f"Unsupported arris3d method {method!r}; expected one of {VALID_ARRIS3D_METHODS}")

    if method in ("lowdof_twist", "lowdof_twist_celleq"):
        d = measure_arris_roughness_lowdof(
            vertices,
            n_slices_target=n_slices_target,
            n_sectors=n_sectors,
            n_profile_bins=n_profile_bins,
            arris_top_frac=arris_top_frac,
            face_bot_frac=face_bot_frac,
            z_trim_frac=z_trim_frac,
            equalize_cells=(method == "lowdof_twist_celleq"),
        )
        w_mm = d["width_mm"]
        t_mm = d["thickness_mm"]
        return StoneMeshMetrics(
            stone_id=stone_id,
            material=material,
            rock_group=classify_rock_group(material),
            object_type=object_type,
            vertex_count_total=total_vertex_count if total_vertex_count is not None else len(vertices),
            vertex_count_sampled=len(vertices),
            unit_inferred=d["unit_inferred"],
            length_mm=d["length_mm"],
            width_mm=w_mm,
            thickness_mm=t_mm,
            aspect_ratio_xy=round(w_mm / t_mm, 2) if t_mm > 1e-6 else 0.0,
            n_slices=max(15, n_slices_target),
            n_valid_sectors=d["n_valid_sectors"],
            n_arris_sectors=d["n_arris_sectors"],
            n_face_sectors=d["n_face_sectors"],
            arris_mad_mm=d["arris_mad_mm"],
            face_mad_mm=d["face_mad_mm"],
            roughness_ratio_mad=d["ratio_mad"],
            arris_p90_mm=d["arris_p90_mm"],
            face_p90_mm=d["face_p90_mm"],
            roughness_ratio_p90=d["ratio_p90"],
            payload_sha256_prefix=payload_sha256_prefix,
        )

    aligned, unit_inferred, (lz_mm, lx_mm, ly_mm) = align_vertices_pca_mm(vertices, right_handed=False)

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
