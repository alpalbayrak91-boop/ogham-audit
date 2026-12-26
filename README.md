# ogham-audit (`v0.1.3` candidate)

Zero-dependency Python CLI and library for reproducible coding-theory, epigraphic wear, and 3D `.ply` arris roughness auditing of Early Medieval Irish and British Ogham stone inscriptions (4th–7th c. CE).

- **Published `v0.1.2` Archive (Zenodo):** DOI [`10.5281/zenodo.25640929`](https://doi.org/10.5281/zenodo.25640929) (Concept DOI [`10.5281/zenodo.25640928`](https://doi.org/10.5281/zenodo.25640928))
- **Source Repository:** [`https://github.com/alpalbayrak91-boop/ogham-audit`](https://github.com/alpalbayrak91-boop/ogham-audit)

## What It Audits

1. **H1 — Chisel Stroke Cost:** Compares observed 4×5 notch-matrix stroke cost against the exact global optimal bijection and runs an exact \(5! = 120\) intra-aicme permutation test.
2. **H2 — Unspaced Self-Synchronization:** Measures non-geminate same-aicme adjacency and hard fusion ambiguity (\(w_1 + w_2 \le 5\)) under both Null A (global 4×5 permutation) and Null B (vowels fixed in Aicme 4, deterministic across `PYTHONHASHSEED`), plus classical *forfeda* overlap.
3. **H3 — Editorial vs. Physical Arris Wear Decomposition (Stone-Clustered):** Pairs readings of the exact same physical stones across Macalister vs. non-Macalister modern editors. **Primary statistical inference is performed at the stone level** (exact stone-level sign test, paired sign-flip permutation test on stone rate differences, stone-cluster bootstrap 95% CI for pooled OR, paired same-stone between-editor sign test, and stone-level Cohen's \(\kappa\)). Pooled character-level Fisher \(p\)-values are explicitly labeled `unclustered_descriptive` because letters within the same stone are not independent.
4. **3D Arris Roughness (`arris3d.py`):** Zero-dependency binary/ASCII `.ply` parser and scale-invariant arris-vs-face roughness ratio engine (`scripts/run_dias_3d_audit.py`, `data/dias_3d_arris_audit.json`, `data/dias_3d_arris_lowdof_comparison.json`, `docs/zenodo_methods_note_draft.md`), supporting:
   - `--method discrete` *(default, preserving exact `v0.1.2` snapshot reproducibility)*: 1-degree discrete radial profile subtraction + symmetric slice-index axial detrending.
   - `--method lowdof_twist`: right-handed PCA + 2-pass Template-L1 / Theil-Sen axial helical twist correction + 5-DOF continuous Huber-IRLS harmonic taper + continuous-\(z\) neighbor linear detrending (eliminates the `2.27×–2.41×` helical-twist false positive on zero-wear `8°`-twisted prisms down to `0.959×–1.001×`).
   - `--method lowdof_twist_celleq`: `lowdof_twist` + 5-pass cyclic \(z\)-stratified Rao-Blackwell cell-size equalization (`q55` face-cell cap) to mitigate the `1.55×` corner-vs-face polar cell-count asymmetry on binless continuous-roughness surfaces.

## Quickstart

```bash
python3 scripts/fetch_ogham_datav1.py data
PYTHONPATH=src python3 -O -W error -m ogham_audit --data-dir data --format markdown --perms 5000 --seed 42
PYTHONPATH=src python3 -O -W error -m unittest discover -s tests -v
python3 scripts/run_dias_3d_audit.py --method lowdof_twist --out /tmp/dias_lowdof.json
```

*(For an offline smoke run without downloading the full corpus, replace `--data-dir data` with `--data-dir tests/fixtures`.)*

## Data Attribution & Licenses

- Software & methods note: **MIT License** (see `LICENSE`).
- Text corpus CSVs (`og_readings.csv`, `ct_insc_read.csv`, `ct_stone_insc.csv`) come unmodified from **Ogham Data - Version 1.1** (`ogi-ogham/ogham-datav1`, creator: Florian Thiery, **CC BY 4.0**, DOI `10.5281/zenodo.4849646`).
- 3D laser/photogrammetry cohort snapshots (`data/dias_3d_arris_audit.json` and `data/dias_3d_arris_lowdof_comparison.json`, \(N=24\) stones; \(N=18\) DIAS EpiDoc `<dimensions>`-verified subset) derive from **DIAS Ogham in 3D v2.0** (`https://ogham.celt.dias.ie`, **CC BY-NC-SA 4.0**). Raw `.ply` meshes are streamed strictly in RAM and are never redistributed here; only derived scalar metrics and `payload_sha256_prefix` hashes are archived.

## Scope & Methodological Guardrails

- **Single Canonical Source of Truth:** All text-corpus figures derive solely from `src/ogham_audit/` and `data/ogham_datav1_audit_snapshot.json` (`perms=5000, seed=42`), and all 3D figures derive solely from `src/ogham_audit/arris3d.py`, `scripts/run_dias_3d_audit.py`, `data/dias_3d_arris_audit.json`, and `data/dias_3d_arris_lowdof_comparison.json`.
- **Do not cite pooled character-level Fisher \(p\)-values as confirmatory evidence:** Within-stone clustering inflates character-level significance by ~2–3 orders of magnitude (e.g., on `paired_non_macalister_strict`, pooled char Fisher \(p=0.00323\) vs. stone-level sign test \(p=0.2221\) and sign-flip permutation \(p=0.0414\), cluster 95% CI `[1.05, 3.85]`).
- **Paired between-editor effect is robust at the stone level:** On the exact same 96 stones, modern non-Macalister editors bracket consonants at a higher rate than Macalister on `21` vs. `4` stones (exact paired sign test \(p=9.11 \times 10^{-4}\), sign-flip permutation \(p=0.0108\)).
- **3D `.ply` Evidence, Axial Twist Sensitivity & Release Gate Status:**
  - Baseline `discrete` (`v0.1.2`): \(N=24\) MAD median `1.393×` (`22/24 > 1.0`, sign \(p=3.59 \times 10^{-5}\)), p90 median `1.556×` (`24/24`, \(p=1.19 \times 10^{-7}\)); dimension-verified \(N=18\) MAD median `1.315×` (`16/18`, \(p=0.00131\)), p90 median `1.558×` (`18/18`, \(p=7.63 \times 10^{-6}\)).
  - Opt-in `lowdof_twist` / `lowdof_twist_celleq` (paired on identical 24 payload hashes in `data/dias_3d_arris_lowdof_comparison.json`): \(N=24\) MAD median `1.361×` (`23/24 > 1.0`, `0/24 < 1.0`, sign \(p=2.38 \times 10^{-7}\)) and `1.439×` (`24/24 > 1.0`, sign \(p=1.19 \times 10^{-7}\)); dimension-verified \(N=18\) MAD median `1.344×` (`17/18 > 1.0`, `0/18 < 1.0`, sign \(p=1.53 \times 10^{-5}\)) and `1.420×` (`18/18 > 1.0`, sign \(p=7.63 \times 10^{-6}\)).
  - **Methodological boundary (`HOLD` on Zenodo `v0.1.3` release promotion):** While `lowdof_twist_celleq` closes both helical-twist false positives (`<=1.048×`) and binless cell-density medians (`0.928×–1.044×`), three pre-frozen synthetic dispersion bounds remain above target (`0.302` on `uniform_null` [S2] and `0.295` on `taper15_null` [S1] vs. `<=0.25` 15-run boxed span; `0.071` vs. `<=0.06` binless i.i.d. cross-budget drift [S2b]), and fixed global PCA polar origin without per-slice centroid detrending aliases lateral shaft bowing or unsegmented plinth tilt into `~39°–45°` apparent twist on 4 meshes (`I-CAR-002`, `I-WAT-046`, `I-KER-001`, `I-WAT-019`). All claims and snapshots are covered by `27/27` passing stdlib unit tests (`python3 -O -W error`, including cross-process `PYTHONHASHSEED` determinism).
