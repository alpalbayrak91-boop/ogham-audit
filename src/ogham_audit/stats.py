"""Zero-dependency exact statistical tests for Ogham coding & epigraphic audits."""

from __future__ import annotations

import itertools
import math
import random
from typing import Dict, Optional, Sequence, Tuple


def _hypergeom_prob(a: int, b: int, c: int, d: int) -> float:
    r1 = a + b
    r2 = c + d
    c1 = a + c
    n = r1 + r2
    log_p = (
        math.lgamma(r1 + 1)
        + math.lgamma(r2 + 1)
        + math.lgamma(c1 + 1)
        + math.lgamma(n - c1 + 1)
        - math.lgamma(n + 1)
        - math.lgamma(a + 1)
        - math.lgamma(b + 1)
        - math.lgamma(c + 1)
        - math.lgamma(d + 1)
    )
    return math.exp(log_p)


def fisher_exact_two_sided(a: int, b: int, c: int, d: int) -> Tuple[float, float]:
    """Exact two-sided Fisher's exact test for 2x2 table [[a, b], [c, d]]."""
    if min(a, b, c, d) < 0:
        raise ValueError("Contingency table cells must be non-negative")
    r1 = a + b
    r2 = c + d
    c1 = a + c
    n = r1 + r2
    if n == 0:
        return float("nan"), 1.0

    if b == 0 or c == 0:
        odds_ratio = float("inf") if (a > 0 and d > 0) else 0.0
    else:
        odds_ratio = (a * d) / (b * c)

    p_obs = _hypergeom_prob(a, b, c, d)
    lo = max(0, c1 - r2)
    hi = min(r1, c1)
    eps = 1e-12 * max(p_obs, 1e-300)
    p_val = 0.0
    for x in range(lo, hi + 1):
        y = r1 - x
        z = c1 - x
        w = r2 - z
        p = _hypergeom_prob(x, y, z, w)
        if p <= p_obs + eps:
            p_val += p
    return odds_ratio, min(1.0, p_val)


def exact_sign_test_two_sided(n_pos: int, n_neg: int) -> float:
    """Exact two-sided binomial sign test P(|B - n/2| >= |n_pos - n/2|) for p=0.5."""
    if n_pos < 0 or n_neg < 0:
        raise ValueError("Sign counts must be non-negative")
    n = n_pos + n_neg
    if n == 0:
        return 1.0
    k = min(n_pos, n_neg)
    tail = sum(math.comb(n, i) for i in range(0, k + 1)) / (2**n)
    return min(1.0, 2.0 * tail)


def paired_sign_flip_permutation_p(
    diffs: Sequence[float], n_perms: int = 5000, seed: int = 42
) -> float:
    """Two-sided cluster/paired sign-flip permutation test on stone-level differences."""
    n = len(diffs)
    if n == 0:
        return 1.0
    obs_sum = abs(sum(diffs))
    if obs_sum <= 1e-12:
        return 1.0
    rng = random.Random(seed)
    ge = 0
    for _ in range(n_perms):
        s = sum(d if rng.getrandbits(1) else -d for d in diffs)
        if abs(s) >= obs_sum - 1e-12:
            ge += 1
    return (ge + 1) / (n_perms + 1)


def stone_cluster_bootstrap_or_ci(
    stone_tables: Sequence[Tuple[int, int, int, int]],
    n_boot: int = 2000,
    seed: int = 42,
) -> Tuple[Optional[float], Optional[float]]:
    """Stone-level cluster bootstrap 95% CI for pooled odds ratio."""
    n = len(stone_tables)
    if n == 0:
        return None, None
    rng = random.Random(seed)
    ors = []
    for _ in range(n_boot):
        svb = svn = scb = scn = 0
        for _ in range(n):
            a, b, c, d = stone_tables[rng.randrange(n)]
            svb += a
            svn += b
            scb += c
            scn += d
        if svn > 0 and scb > 0:
            ors.append((svb * scn) / (svn * scb))
    if len(ors) < 40:
        return None, None
    ors.sort()
    lo = ors[int(0.025 * len(ors))]
    hi = ors[int(0.975 * len(ors))]
    return round(lo, 2), round(hi, 2)


def exact_aicme_permutation_test(
    letters: Sequence[str], letter_counts: Dict[str, int]
) -> Dict[str, float]:
    """Exact 5! = 120 permutation test of stroke assignment within a 5-letter aicme."""
    if len(letters) != 5:
        raise ValueError("An Ogham aicme must contain exactly 5 letters")
    counts = [letter_counts.get(ch, 0) for ch in letters]
    total = sum(counts)
    if total == 0:
        return {
            "total": 0,
            "mean_strokes": 0.0,
            "optimal_strokes": 0.0,
            "worst_strokes": 0.0,
            "efficiency_eta": 0.0,
            "rank_worst": 0,
            "p_worse_or_equal": 1.0,
        }

    obs_sum = sum(c * (i + 1) for i, c in enumerate(counts))
    obs_mean = obs_sum / total

    all_sums = [
        sum(c * w for c, w in zip(counts, perm))
        for perm in itertools.permutations((1, 2, 3, 4, 5))
    ]
    min_sum = min(all_sums)
    max_sum = max(all_sums)
    worse_or_eq = sum(1 for s in all_sums if s >= obs_sum)

    neutral = 3.0 * total
    if obs_sum <= neutral:
        denom = neutral - min_sum
        eta = (neutral - obs_sum) / denom if denom > 0 else 0.0
    else:
        denom = max_sum - neutral
        eta = -(obs_sum - neutral) / denom if denom > 0 else 0.0

    return {
        "total": total,
        "mean_strokes": round(obs_mean, 4),
        "optimal_strokes": round(min_sum / total, 4),
        "worst_strokes": round(max_sum / total, 4),
        "efficiency_eta": round(eta, 4),
        "rank_worst": worse_or_eq,
        "p_worse_or_equal": round(worse_or_eq / 120.0, 4),
    }


def cohens_kappa_binary(both_yes: int, a_only: int, b_only: int, both_no: int) -> float:
    n = both_yes + a_only + b_only + both_no
    if n == 0:
        return 0.0
    po = (both_yes + both_no) / n
    p_a_yes = (both_yes + a_only) / n
    p_b_yes = (both_yes + b_only) / n
    pe = p_a_yes * p_b_yes + (1.0 - p_a_yes) * (1.0 - p_b_yes)
    if abs(1.0 - pe) < 1e-12:
        return 1.0 if abs(po - 1.0) < 1e-12 else 0.0
    return (po - pe) / (1.0 - pe)


def global_cost_permutation_p(
    letter_counts: Dict[str, int],
    all_letters: Sequence[str],
    obs_mean: float,
    n_perms: int = 10000,
    seed: int = 42,
) -> float:
    counts = [letter_counts.get(ch, 0) for ch in all_letters]
    total = sum(counts)
    if total == 0:
        return 1.0
    weights = [w for w in (1, 2, 3, 4, 5) for _ in range(4)]
    rng = random.Random(seed)
    obs_sum = obs_mean * total
    ge = 0
    for _ in range(n_perms):
        rng.shuffle(weights)
        s = sum(c * w for c, w in zip(counts, weights))
        if s >= obs_sum - 1e-9:
            ge += 1
    return (ge + 1) / (n_perms + 1)
