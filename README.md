# ogham-audit (`v0.1.2`)

Zero-dependency Python CLI and library for reproducible coding-theory, epigraphic wear, and 3D `.ply` arris roughness auditing of Early Medieval Irish and British Ogham stone inscriptions (4th–7th c. CE).

## What It Audits

1. **H1 — Chisel Stroke Cost:** Compares observed 4×5 notch-matrix stroke cost against the exact global optimal bijection and runs an exact $5! = 120$ intra-aicme permutation test.
2. **H2 — Unspaced Self-Synchronization:** Measures non-geminate same-aicme adjacency and hard fusion ambiguity ($w_1 + w_2 \le 5$) under both Null A (global 4×5 permutation) and Null B (vowels fixed in Aicme 4, deterministic across `PYTHONHASHSEED`), plus classical *forfeda* overlap.
3. **H3 — Editorial vs. Physical Arris Wear Decomposition (Stone-Clustered):** Pairs readings of the exact same physical stones across Macalister vs. non-Macalister modern editors. **Primary statistical inference is performed at the stone level** (exact stone-level sign test, paired sign-flip permutation test on stone rate differences, stone-cluster bootstrap 95% CI for pooled OR, paired same-stone between-editor sign test, and stone-level Cohen's $\kappa$). Pooled character-level Fisher $p$-values are explicitly labeled `unclustered_descriptive` because letters within the same stone are not independent.
4. **3D Arris Roughness (`arris3d.py`):** Zero-dependency binary/ASCII `.ply` parser and scale-invariant arris-vs-face roughness ratio engine (`scripts/run_dias_3d_audit.py`, `data/dias_3d_arris_audit.json`, `docs/zenodo_methods_note_draft.md`), including DIAS EpiDoc `<dimensions>` scale-verification (`dimension_audit`, $N=18$ verified subset and $N=21$ excluding $>10\text{ m}$ meshes).

## Quickstart

```bash
python3 scripts/fetch_ogham_datav1.py data
PYTHONPATH=src python3 -O -W error -m ogham_audit --data-dir data --format markdown --perms 5000 --seed 42
PYTHONPATH=src python3 -O -W error -m unittest discover -s tests -v
```

*(For an offline smoke run without downloading the full corpus, replace `--data-dir data` with `--data-dir tests/fixtures`.)*

## Data Attribution & Licenses

- Software & methods note: **MIT License** (see `LICENSE`).
- Text corpus CSVs (`og_readings.csv`, `ct_insc_read.csv`, `ct_stone_insc.csv`) come unmodified from **Ogham Data - Version 1.1** (`ogi-ogham/ogham-datav1`, creator: Florian Thiery, **CC BY 4.0**, DOI `10.5281/zenodo.4849646`).
- 3D laser/photogrammetry cohort snapshot (`data/dias_3d_arris_audit.json`, $N=24$ stones; $N=18$ DIAS EpiDoc `<dimensions>`-verified subset) derives from **DIAS Ogham in 3D v2.0** (`https://ogham.celt.dias.ie`, **CC BY-NC-SA 4.0**). Raw `.ply` meshes are not redistributed here and are referenced by URL and `payload_sha256_prefix`.

## Scope & Methodological Guardrails

- **Single Canonical Source of Truth:** All text-corpus figures derive solely from `src/ogham_audit/` and `data/ogham_datav1_audit_snapshot.json` (`perms=5000, seed=42`), and all 3D figures derive solely from `src/ogham_audit/arris3d.py`, `scripts/run_dias_3d_audit.py`, and `data/dias_3d_arris_audit.json`. Earlier unarchived exploratory drafts are superseded in full and must not be mixed with these figures.
- **Do not cite pooled character-level Fisher $p$-values as confirmatory evidence:** Within-stone clustering inflates character-level significance by ~2–3 orders of magnitude (e.g., on `paired_non_macalister_strict`, pooled char Fisher $p=0.00323$ vs. stone-level sign test $p=0.2221$ and sign-flip permutation $p=0.0414$, cluster 95% CI `[1.05, 3.85]`).
- **Paired between-editor effect is robust at the stone level:** On the exact same 96 stones, modern non-Macalister editors bracket consonants at a higher rate than Macalister on `21` vs. `4` stones (exact paired sign test $p=9.11 \times 10^{-4}$, sign-flip permutation $p=0.0108$).
- **3D `.ply` Evidence & Sensitivity Status:** Both the full $N=24$ cohort (MAD median `1.393×`, IQR `1.014`, `22/24`, sign $p=3.59 \times 10^{-5}$; p90 median `1.556×`, IQR `1.050`, `24/24`, sign $p=1.19 \times 10^{-7}$) and the DIAS EpiDoc `<dimensions>`-verified $N=18$ subset (MAD median `1.315×`, IQR `0.920`, `16/18`, sign $p=0.00131$; p90 median `1.558×`, `18/18`, sign $p=7.63 \times 10^{-6}$) are archived in `data/dias_3d_arris_audit.json` and covered by the `23/23` unit test suite (`python3 -O -W error`, including cross-process `PYTHONHASHSEED` determinism).
