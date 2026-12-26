"""H1 (chisel cost), H2 (self-synchronization), and H3 (editorial vs arris wear) audit engines."""

from __future__ import annotations

from collections import Counter, defaultdict
import random
from typing import Any, Dict, List, Optional, Sequence, Tuple

from ._version import __version__
from .codec import (
    AICME_LETTERS,
    ALL_LETTERS,
    CONSONANTS,
    FORFEDA_DIGRAPHS,
    LETTER_TO_AICME,
    LETTER_TO_WEIGHT,
    VOWELS,
    optimal_matrix_cost,
    parse_reading,
    strict_legible_runs,
    worst_matrix_cost,
)
from .corpus import CorpusBundle, Reading
from .stats import (
    cohens_kappa_binary,
    exact_aicme_permutation_test,
    exact_sign_test_two_sided,
    fisher_exact_two_sided,
    global_cost_permutation_p,
    paired_sign_flip_permutation_p,
    stone_cluster_bootstrap_or_ci,
)


def audit_h1_chisel_cost(
    readings: Sequence[Reading], n_perms: int = 5000, seed: int = 42
) -> Dict[str, Any]:
    counts: Counter[str] = Counter()
    for r in readings:
        for run in strict_legible_runs(r.label):
            counts.update(run)

    total = sum(counts.values())
    if total == 0:
        return {"stones": len(readings), "letters": 0}

    obs_mean = sum(counts[ch] * LETTER_TO_WEIGHT[ch] for ch in counts) / total
    opt_mean = optimal_matrix_cost(counts)
    worst_mean = worst_matrix_cost(counts)
    excess_pct = ((obs_mean - opt_mean) / opt_mean * 100.0) if opt_mean > 0 else 0.0
    if obs_mean <= 3.0:
        eta = (3.0 - obs_mean) / (3.0 - opt_mean) if opt_mean < 3.0 else 0.0
    else:
        eta = -(obs_mean - 3.0) / (worst_mean - 3.0) if worst_mean > 3.0 else 0.0

    p_global = global_cost_permutation_p(counts, ALL_LETTERS, obs_mean, n_perms=n_perms, seed=seed)
    aicme_exact = {
        f"aicme_{a}": exact_aicme_permutation_test(AICME_LETTERS[a], counts)
        for a in (1, 2, 3, 4)
    }

    return {
        "stones": len(readings),
        "letters": total,
        "mean_strokes": round(obs_mean, 4),
        "optimal_strokes": round(opt_mean, 4),
        "worst_strokes": round(worst_mean, 4),
        "excess_over_optimal_pct": round(excess_pct, 2),
        "efficiency_eta": round(eta, 4),
        "p_global_ge_obs": round(p_global, 4),
        "aicme_exact_120perm": aicme_exact,
    }


def _bigram_metrics(
    bigram_counts: Counter[Tuple[str, str]],
    aicme_map: Dict[str, int],
    weight_map: Dict[str, int],
) -> Tuple[float, float]:
    total_ng = 0
    same_aicme = 0
    hard_fusion = 0
    for (c1, c2), cnt in bigram_counts.items():
        if c1 == c2:
            continue
        total_ng += cnt
        if aicme_map[c1] == aicme_map[c2]:
            same_aicme += cnt
            if weight_map[c1] + weight_map[c2] <= 5:
                hard_fusion += cnt
    if total_ng == 0:
        return 0.0, 0.0
    return same_aicme / total_ng, hard_fusion / total_ng


def audit_h2_self_sync(
    readings: Sequence[Reading], n_perms: int = 2000, seed: int = 42
) -> Dict[str, Any]:
    bigrams: Counter[Tuple[str, str]] = Counter()
    vowel_fusion_pairs: Counter[str] = Counter()

    for r in readings:
        for run in strict_legible_runs(r.label):
            for c1, c2 in zip(run, run[1:]):
                bigrams[(c1, c2)] += 1
                if c1 != c2 and c1 in VOWELS and c2 in VOWELS:
                    if LETTER_TO_WEIGHT[c1] + LETTER_TO_WEIGHT[c2] <= 5:
                        vowel_fusion_pairs[c1 + c2] += 1

    total_ng = sum(cnt for (c1, c2), cnt in bigrams.items() if c1 != c2)
    obs_same, obs_hard = _bigram_metrics(bigrams, LETTER_TO_AICME, LETTER_TO_WEIGHT)

    rng = random.Random(seed)
    slots = [(LETTER_TO_AICME[ch], LETTER_TO_WEIGHT[ch]) for ch in ALL_LETTERS]
    cons_list = [ch for ch in ALL_LETTERS if ch in CONSONANTS]
    cons_slots = [(LETTER_TO_AICME[ch], LETTER_TO_WEIGHT[ch]) for ch in cons_list]

    null_a_same_sum = 0.0
    null_a_hard_sum = 0.0
    null_a_same_le = 0
    null_a_hard_le = 0

    null_b_same_sum = 0.0
    null_b_hard_sum = 0.0
    null_b_same_le = 0
    null_b_hard_le = 0

    for _ in range(n_perms):
        perm_slots = slots[:]
        rng.shuffle(perm_slots)
        amap = {ch: s[0] for ch, s in zip(ALL_LETTERS, perm_slots)}
        wmap = {ch: s[1] for ch, s in zip(ALL_LETTERS, perm_slots)}
        s_rate, h_rate = _bigram_metrics(bigrams, amap, wmap)
        null_a_same_sum += s_rate
        null_a_hard_sum += h_rate
        if s_rate <= obs_same + 1e-12:
            null_a_same_le += 1
        if h_rate <= obs_hard + 1e-12:
            null_a_hard_le += 1

        c_perm = cons_slots[:]
        rng.shuffle(c_perm)
        amap_b = dict(LETTER_TO_AICME)
        wmap_b = dict(LETTER_TO_WEIGHT)
        for ch, s in zip(cons_list, c_perm):
            amap_b[ch] = s[0]
            wmap_b[ch] = s[1]
        sb, hb = _bigram_metrics(bigrams, amap_b, wmap_b)
        null_b_same_sum += sb
        null_b_hard_sum += hb
        if sb <= obs_same + 1e-12:
            null_b_same_le += 1
        if hb <= obs_hard + 1e-12:
            null_b_hard_le += 1

    top_vv = [
        {"pair": pair, "count": cnt, "is_forfeda": pair in FORFEDA_DIGRAPHS}
        for pair, cnt in vowel_fusion_pairs.most_common(6)
    ]

    return {
        "non_geminate_bigrams": total_ng,
        "obs_same_aicme_pct": round(obs_same * 100.0, 2),
        "obs_hard_fusion_pct": round(obs_hard * 100.0, 2),
        "null_a_global": {
            "mean_same_aicme_pct": round((null_a_same_sum / n_perms) * 100.0, 2),
            "mean_hard_fusion_pct": round((null_a_hard_sum / n_perms) * 100.0, 2),
            "p_same_le_obs": round((null_a_same_le + 1) / (n_perms + 1), 5),
            "p_hard_le_obs": round((null_a_hard_le + 1) / (n_perms + 1), 5),
        },
        "null_b_vowel_fixed": {
            "mean_same_aicme_pct": round((null_b_same_sum / n_perms) * 100.0, 2),
            "mean_hard_fusion_pct": round((null_b_hard_sum / n_perms) * 100.0, 2),
            "p_same_le_obs": round((null_b_same_le + 1) / (n_perms + 1), 5),
            "p_hard_le_obs": round((null_b_hard_le + 1) / (n_perms + 1), 5),
        },
        "top_vowel_fusion_pairs": top_vv,
    }


def _stone_bracket_counts(
    reading: Reading, exclude_formula_and_final: bool = False
) -> Tuple[int, int, int, int]:
    vb = vnb = cb = cnb = 0
    for tok in parse_reading(reading.label):
        if exclude_formula_and_final and (tok.is_formula_word or tok.is_final_char):
            continue
        if tok.is_vowel:
            if tok.single_bracket:
                vb += 1
            else:
                vnb += 1
        else:
            if tok.single_bracket:
                cb += 1
            else:
                cnb += 1
    return vb, vnb, cb, cnb


def _bracket_rate_stats(
    readings: Sequence[Reading],
    exclude_formula_and_final: bool = False,
    n_perms: int = 2000,
    seed: int = 42,
) -> Dict[str, Any]:
    v_b = v_nb = c_b = c_nb = 0
    stone_tables: List[Tuple[int, int, int, int]] = []
    stone_diffs: List[float] = []

    for r in readings:
        svb, svnb, scb, scnb = _stone_bracket_counts(r, exclude_formula_and_final)
        stone_tables.append((svb, svnb, scb, scnb))
        v_b += svb
        v_nb += svnb
        c_b += scb
        c_nb += scnb
        svt, sct = svb + svnb, scb + scnb
        if svt > 0 and sct > 0:
            stone_diffs.append((svb / svt) - (scb / sct))

    v_tot = v_b + v_nb
    c_tot = c_b + c_nb
    odds_ratio, p_val = fisher_exact_two_sided(v_b, v_nb, c_b, c_nb)

    n_pos = sum(1 for d in stone_diffs if d > 1e-12)
    n_neg = sum(1 for d in stone_diffs if d < -1e-12)
    n_ties = len(stone_diffs) - n_pos - n_neg
    mean_diff = (sum(stone_diffs) / len(stone_diffs) * 100.0) if stone_diffs else 0.0
    sign_p = exact_sign_test_two_sided(n_pos, n_neg)
    perm_p = paired_sign_flip_permutation_p(stone_diffs, n_perms=n_perms, seed=seed)
    ci_lo, ci_hi = stone_cluster_bootstrap_or_ci(stone_tables, n_boot=min(2000, max(200, n_perms)), seed=seed)

    return {
        "stones": len(readings),
        "vowel_bracket": v_b,
        "vowel_total": v_tot,
        "vowel_pct": round((v_b / v_tot * 100.0) if v_tot else 0.0, 2),
        "consonant_bracket": c_b,
        "consonant_total": c_tot,
        "consonant_pct": round((c_b / c_tot * 100.0) if c_tot else 0.0, 2),
        "odds_ratio": round(odds_ratio, 2) if odds_ratio != float("inf") else None,
        "pooled_char_fisher_p_unclustered_descriptive": float(f"{p_val:.3e}"),
        "stone_clustered": {
            "evaluable_stones": len(stone_diffs),
            "n_pos_vowel_gt_cons": n_pos,
            "n_neg_cons_gt_vowel": n_neg,
            "n_ties": n_ties,
            "mean_stone_diff_pct_pts": round(mean_diff, 2),
            "exact_sign_test_p": float(f"{sign_p:.4e}"),
            "sign_flip_perm_p": round(perm_p, 5),
            "cluster_boot_or_95ci": [ci_lo, ci_hi],
        },
    }


def _editor_key(scientist: str) -> str:
    s = scientist.lower()
    if "macalister" in s:
        return "Macalister"
    if "mcmanus" in s:
        return "McManus"
    if "gippert" in s:
        return "Gippert"
    if "cuppage" in s:
        return "Cuppage"
    return "Other"


def _paired_between_editor_test(
    paired_mac: Sequence[Reading],
    paired_non: Sequence[Reading],
    exclude_formula_and_final: bool = True,
    n_perms: int = 2000,
    seed: int = 42,
) -> Dict[str, Any]:
    """Paired same-stone test of Non-Macalister minus Macalister bracket rates."""
    cons_diffs: List[float] = []
    vow_diffs: List[float] = []
    for rm, rn in zip(paired_mac, paired_non):
        mvb, mvnb, mcb, mcnb = _stone_bracket_counts(rm, exclude_formula_and_final)
        nvb, nvnb, ncb, ncnb = _stone_bracket_counts(rn, exclude_formula_and_final)
        mct, nct = mcb + mcnb, ncb + ncnb
        mvt, nvt = mvb + mvnb, nvb + nvnb
        if mct > 0 and nct > 0:
            cons_diffs.append((ncb / nct) - (mcb / mct))
        if mvt > 0 and nvt > 0:
            vow_diffs.append((nvb / nvt) - (mvb / mvt))

    def _summarize(diffs: List[float]) -> Dict[str, Any]:
        npos = sum(1 for d in diffs if d > 1e-12)
        nneg = sum(1 for d in diffs if d < -1e-12)
        return {
            "evaluable_paired_stones": len(diffs),
            "n_non_mac_higher": npos,
            "n_mac_higher": nneg,
            "n_ties": len(diffs) - npos - nneg,
            "mean_diff_pct_pts": round((sum(diffs) / len(diffs) * 100.0) if diffs else 0.0, 2),
            "exact_sign_test_p": float(f"{exact_sign_test_two_sided(npos, nneg):.4e}"),
            "sign_flip_perm_p": round(paired_sign_flip_permutation_p(diffs, n_perms=n_perms, seed=seed), 5),
        }

    return {
        "consonant_rate_non_mac_minus_mac": _summarize(cons_diffs),
        "vowel_rate_non_mac_minus_mac": _summarize(vow_diffs),
    }


def audit_h3_editorial_vs_arris(
    bundle: CorpusBundle, n_perms: int = 2000, seed: int = 42
) -> Dict[str, Any]:
    v_both = v_mac_only = v_non_only = v_neither = 0
    c_both = c_mac_only = c_non_only = c_neither = 0

    for rm, rn in zip(bundle.paired_macalister, bundle.paired_non_macalister):
        tm = parse_reading(rm.label)
        tn = parse_reading(rn.label)
        mv = any(t.is_vowel and t.single_bracket for t in tm)
        nv = any(t.is_vowel and t.single_bracket for t in tn)
        mc = any((not t.is_vowel) and t.single_bracket for t in tm)
        nc = any((not t.is_vowel) and t.single_bracket for t in tn)

        if mv and nv:
            v_both += 1
        elif mv:
            v_mac_only += 1
        elif nv:
            v_non_only += 1
        else:
            v_neither += 1

        if mc and nc:
            c_both += 1
        elif mc:
            c_mac_only += 1
        elif nc:
            c_non_only += 1
        else:
            c_neither += 1

    by_editor: Dict[str, List[Reading]] = defaultdict(list)
    for r in bundle.cisp_all_raw:
        by_editor[_editor_key(r.scientist)].append(r)

    editor_breakdown = {
        ed: _bracket_rate_stats(rs, exclude_formula_and_final=True, n_perms=n_perms, seed=seed)
        for ed, rs in sorted(by_editor.items())
        if ed != "Other"
    }

    return {
        "inference_note": (
            "Pooled character-level Fisher p-values ignore within-stone clustering and are "
            "reported as descriptive only; primary inference uses stone_clustered tests "
            "(exact stone-level sign test, paired sign-flip permutation, and stone-cluster "
            "bootstrap 95% CI) and paired_between_editor_stone_tests."
        ),
        "paired_stones": len(bundle.paired_macalister),
        "paired_macalister_all": _bracket_rate_stats(bundle.paired_macalister, False, n_perms, seed),
        "paired_macalister_strict": _bracket_rate_stats(bundle.paired_macalister, True, n_perms, seed),
        "paired_non_macalister_all": _bracket_rate_stats(bundle.paired_non_macalister, False, n_perms, seed),
        "paired_non_macalister_strict": _bracket_rate_stats(bundle.paired_non_macalister, True, n_perms, seed),
        "cisp_non_macalister_all": _bracket_rate_stats(bundle.cisp_non_macalister, False, n_perms, seed),
        "cisp_non_macalister_strict": _bracket_rate_stats(bundle.cisp_non_macalister, True, n_perms, seed),
        "paired_between_editor_stone_tests_strict": _paired_between_editor_test(
            bundle.paired_macalister, bundle.paired_non_macalister, True, n_perms, seed
        ),
        "editor_breakdown_strict": editor_breakdown,
        "paired_stone_agreement": {
            "vowel_both": v_both,
            "vowel_macalister_only": v_mac_only,
            "vowel_non_macalister_only": v_non_only,
            "vowel_neither": v_neither,
            "vowel_kappa": round(
                cohens_kappa_binary(v_both, v_mac_only, v_non_only, v_neither), 3
            ),
            "consonant_both": c_both,
            "consonant_macalister_only": c_mac_only,
            "consonant_non_macalister_only": c_non_only,
            "consonant_neither": c_neither,
            "consonant_kappa": round(
                cohens_kappa_binary(c_both, c_mac_only, c_non_only, c_neither), 3
            ),
        },
    }


def run_full_audit(
    bundle: CorpusBundle, n_perms: int = 2000, seed: int = 42
) -> Dict[str, Any]:
    mac_cnt, cisp_tot = bundle.macalister_overlap_in_cisp_dedup
    overlap_pct = round((mac_cnt / cisp_tot * 100.0) if cisp_tot else 0.0, 1)

    return {
        "tool": "ogham-audit",
        "version": __version__,
        "seed": seed,
        "permutations": n_perms,
        "file_sha256": bundle.file_hashes,
        "provenance_overlap_warning": {
            "cisp_dedup_stones": cisp_tot,
            "macalister_selected_in_cisp_dedup": mac_cnt,
            "macalister_share_pct": overlap_pct,
            "independent_corpora_claim_valid": overlap_pct < 5.0,
        },
        "h1_chisel_cost": {
            "CIIC": audit_h1_chisel_cost(bundle.ciic, n_perms=n_perms, seed=seed),
            "OGHAM3D": audit_h1_chisel_cost(bundle.ogham3d, n_perms=n_perms, seed=seed),
            "CISP_dedup": audit_h1_chisel_cost(bundle.cisp_dedup, n_perms=n_perms, seed=seed),
            "CISP_non_macalister": audit_h1_chisel_cost(
                bundle.cisp_non_macalister, n_perms=n_perms, seed=seed
            ),
        },
        "h2_self_sync": {
            "CIIC": audit_h2_self_sync(bundle.ciic, n_perms=n_perms, seed=seed),
            "OGHAM3D": audit_h2_self_sync(bundle.ogham3d, n_perms=n_perms, seed=seed),
            "CISP_dedup": audit_h2_self_sync(bundle.cisp_dedup, n_perms=n_perms, seed=seed),
        },
        "h3_editorial_vs_arris": audit_h3_editorial_vs_arris(bundle, n_perms=n_perms, seed=seed),
    }


def render_markdown(report: Dict[str, Any]) -> str:
    ov = report["provenance_overlap_warning"]
    lines = [
        f"# Ogham Audit Report (`{report['tool']} v{report['version']}`)",
        "",
        f"- **Seed / Permutations:** `{report['seed']}` / `{report['permutations']}`",
        f"- **Macalister overlap in CISP dedup:** `{ov['macalister_selected_in_cisp_dedup']}/{ov['cisp_dedup_stones']}` (`{ov['macalister_share_pct']}%`) — independent corpora valid: `{ov['independent_corpora_claim_valid']}`",
        "",
        "## H1: Chisel Stroke Cost",
        "",
        "| Corpus | Stones | Letters | Mean | Optimal | Excess (%) | Aicme 2 Exact p |",
        "| :--- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for name, h1 in report["h1_chisel_cost"].items():
        if h1.get("letters", 0) == 0:
            continue
        a2p = h1["aicme_exact_120perm"]["aicme_2"]["p_worse_or_equal"]
        lines.append(
            f"| {name} | {h1['stones']} | {h1['letters']} | {h1['mean_strokes']} | "
            f"{h1['optimal_strokes']} | +{h1['excess_over_optimal_pct']}% | {a2p} |"
        )

    lines += [
        "",
        "## H2: Unspaced Self-Synchronization",
        "",
        "| Corpus | Bigrams | Same-Aicme (%) | Hard Fusion (%) | Null A Hard (%) | Null A p | Null B Hard p |",
        "| :--- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for name, h2 in report["h2_self_sync"].items():
        na = h2["null_a_global"]
        nb = h2["null_b_vowel_fixed"]
        lines.append(
            f"| {name} | {h2['non_geminate_bigrams']} | {h2['obs_same_aicme_pct']}% | "
            f"{h2['obs_hard_fusion_pct']}% | {na['mean_hard_fusion_pct']}% | "
            f"{na['p_hard_le_obs']} | {nb['p_hard_le_obs']} |"
        )

    h3 = report["h3_editorial_vs_arris"]
    ag = h3["paired_stone_agreement"]
    bt = h3["paired_between_editor_stone_tests_strict"]
    lines += [
        "",
        f"## H3: Editorial vs. Arris Wear Decomposition (Paired Stones: {h3['paired_stones']})",
        "",
        "*Note: Primary inference uses stone-clustered tests (exact sign test, sign-flip permutation, and stone-cluster bootstrap 95% CI). Pooled character-level ORs are descriptive only.*",
        "",
        "| Subset | Vowel `[X]` | Consonant `[X]` | Descriptive OR (Cluster 95% CI) | Stone Sign p | Stone Sign-Flip p |",
        "| :--- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for key, label in (
        ("paired_macalister_all", "Paired Macalister (All)"),
        ("paired_macalister_strict", "Paired Macalister (No-Formula/No-Final)"),
        ("paired_non_macalister_all", "Paired Non-Macalister (All)"),
        ("paired_non_macalister_strict", "Paired Non-Macalister (No-Formula/No-Final)"),
        ("cisp_non_macalister_strict", "All Non-Macalister CISP (Strict)"),
    ):
        s = h3[key]
        sc = s["stone_clustered"]
        or_str = "inf" if s["odds_ratio"] is None else f"{s['odds_ratio']}x"
        ci = sc["cluster_boot_or_95ci"]
        ci_str = f"[{ci[0]}, {ci[1]}]" if ci[0] is not None else "n/a"
        lines.append(
            f"| {label} | {s['vowel_pct']}% ({s['vowel_bracket']}/{s['vowel_total']}) | "
            f"{s['consonant_pct']}% ({s['consonant_bracket']}/{s['consonant_total']}) | "
            f"{or_str} ({ci_str}) | {sc['exact_sign_test_p']} | {sc['sign_flip_perm_p']} |"
        )
    bc = bt["consonant_rate_non_mac_minus_mac"]
    bv = bt["vowel_rate_non_mac_minus_mac"]
    lines.append("")
    lines.append(
        f"Paired same-stone editor shift (Non-Macalister minus Macalister, strict): "
        f"consonants `{bc['n_non_mac_higher']}` vs `{bc['n_mac_higher']}` stones (sign p=`{bc['exact_sign_test_p']}`, flip p=`{bc['sign_flip_perm_p']}`); "
        f"vowels `{bv['n_non_mac_higher']}` vs `{bv['n_mac_higher']}` stones (sign p=`{bv['exact_sign_test_p']}`, flip p=`{bv['sign_flip_perm_p']}`)."
    )
    lines.append(
        f"Paired stone agreement (kappa): vowel `{ag['vowel_kappa']}` "
        f"(both={ag['vowel_both']}, mac_only={ag['vowel_macalister_only']}, "
        f"non_only={ag['vowel_non_macalister_only']}); "
        f"consonant `{ag['consonant_kappa']}` (both={ag['consonant_both']})."
    )
    return "\n".join(lines) + "\n"
