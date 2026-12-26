# Coding-Theory Efficiency, Editorial Bracketing Bias, and 3D Arris Roughness in Early Medieval Ogham Stone Inscriptions: A Reproducible Methods Note

**Status:** Zenodo Methods Note & Reproducible Software Companion (`ogham-audit` v0.1.3 candidate; published v0.1.2 archive: DOI `10.5281/zenodo.25640929`, Concept DOI `10.5281/zenodo.25640928`)  
**Software & Data Package:** `ogham-audit` (`https://github.com/alpalbayrak91-boop/ogham-audit`, zero external Python dependencies, MIT license)  
**Corpus Data:** `ogi-ogham/ogham-datav1` v1.1 (CC BY 4.0, DOI `10.5281/zenodo.4849646`) and DIAS *Ogham in 3D* v2.0 (`https://ogham.celt.dias.ie`, CC BY-NC-SA 4.0, EpiDoc XML + `.ply` 3D laser/photogrammetry meshes; raw `.ply` meshes are not redistributed)

---

## Abstract

Early Medieval Irish and British Ogham inscriptions (4th–7th c. CE) encode a 20-letter alphabet as a \(4 \times 5\) matrix of 1–5 linear scores carved across or adjacent to the vertical corner (arris) of standing stones. Using a zero-dependency, deterministically tested Python package (`ogham-audit`), we audit three hypotheses across the full `ogham-datav1` v1.1 corpus (CIIC: 305 stones; Ogham in 3D CSV: 162 stones; CISP deduplicated: 326 stones, with 96 stones paired across Macalister vs. modern non-Macalister editors) and scale physical 3D surface metrology from a 3-stone pilot to 24 real DIAS *Ogham in 3D* v2.0 `.ply` laser/photogrammetry meshes spanning multiple lithologies (sandstone, grit, granite, slate, schist, greenstone).

1. **H1 (Chisel Stroke Cost — Anti-Optimal):** Observed stroke cost is **3.06–3.10 strokes/letter** (+48.7% to +53.5% above the exact optimal \(4 \times 5\) bijection; efficiency \(\eta = -0.062\) to \(-0.104\)). Within Aicme 2 (`H, D, T, C, Q`), an exact \(5! = 120\) permutation test confirms strongly anti-optimal ordering (\(p_{\text{worse}} = 0.0250\text{–}0.0333\) across all three corpora).
2. **H2 (Unspaced Self-Synchronization — Vowel-Channel Driven):** Non-geminate hard fusion ambiguity (\(w_1 + w_2 \le 5\) within the same aicme) drops from **8.43%** under global random permutations (Null A) to **0.72%–1.20%** (\(p \le 0.001\)). Fixing vowels in Aicme 4 (Null B) explains ~90% of this gain (\(p = 0.051\text{–}0.211\), Monte Carlo SE \(\approx 0.003\) at 5,000 permutations), and the most frequent surviving vowel–vowel collisions (`EA`, `AE`) match classical *forfeda* digraphs.
3. **H3 (Editorial Bracketing Bias vs. Physical 3D Arris Roughness — Strictly Separated):** Corpus-level provenance auditing reveals that 75.8% (247/326) of deduplicated CISP readings derive from Macalister, precluding any claim of independent corpora. On the exact same 96 physical stones, stone-level inter-editor agreement on single-character bracketing is very low (vowel Cohen's \(\kappa = 0.157\); consonant \(\kappa = 0.031\)), and modern non-Macalister editors bracket consonants at a significantly higher rate than Macalister (`21` vs. `4` stones, exact paired sign test \(p = 9.11 \times 10^{-4}\)). Once editorial identity is held fixed, the residual single-vowel bracketing excess shrinks from Macalister's 5.80× to 2.01× in modern editors (cluster-bootstrap 95% CI `[1.05, 3.85]`, sign-flip \(p = 0.0414\), but stone-level exact sign test \(p = 0.2221\) non-significant). Independently, our profile-subtracted, axially detrended 3D roughness audit across **24 DIAS `.ply` stones** (synthetic smooth-prism null checks at \(n = 36\text{k–}80\text{k}\), 5 seeds: uniform median 0.934×–1.032×; 15% linear-taper median 0.815×–0.928×, individual-run range 0.657×–1.085×) finds a consistent, moderate physical arris roughness excess: **median MAD ratio = 1.393× (IQR = 1.014; 22/24 stones > 1.0, exact sign test \(p = 3.59 \times 10^{-5}\))** and **median p90 ratio = 1.556× (IQR = 1.050; 24/24 stones > 1.0, \(p = 1.19 \times 10^{-7}\))**, observed in both sedimentary sandstone/grit (\(N=13\), median `1.416×`) and sampled non-sedimentary granite/slate/schist/greenstone (\(N=8\), median `1.200×`, `8/8 > 1.0`; no statistically significant between-group difference detected, two-sample median permutation \(p = 0.657\)). Restricting to the **18 stones** whose `.ply` principal extent matches published DIAS EpiDoc heights (`0.54×–1.10×`, excluding 6 meshes with uncalibrated scale or possible plinth/ground extent) preserves the result (**median MAD = 1.315×**, IQR `0.920`, `16/18 > 1.0`, \(p = 0.00131\); **median p90 = 1.558×**, `18/18 > 1.0`, \(p = 7.63 \times 10^{-6}\)). We emphasize that 3D arris roughness is a real physical signal across both sampled rock groups, but it cannot retrospectively partition how much of the weak residual editorial vowel excess (~2.0×) reflects physical notch erosion versus phonotactic vowel reconstruction.

---

## 1. Introduction & Epigraphic Motivation

Ogham inscriptions present a rare natural experiment in script engineering and physical channel noise. Each of the 20 core characters belongs to one of four groups (*aicmi*) of 1–5 strokes positioned relative to a stone's arris (vertical corner): right of the arris (Aicme 1: `B, L, F, S, N`), left (Aicme 2: `H, D, T, C, Q`), diagonal across (Aicme 3: `M, G, NG, Z, R`), and short notches directly on the arris (Aicme 4: vowels `A, O, U, E, I`). Because early inscriptions are typically unspaced (*scriptio continua*) and exposed to centuries of weathering, three quantitative questions arise:

- **H1 (Motor/Chisel Economy):** Was stroke count assigned inversely to letter frequency to minimize carving effort?
- **H2 (Self-Synchronization):** Does the 4-channel layout suppress adjacent stroke-fusion ambiguities in unspaced text?
- **H3 (Physical Arris Fragility vs. Editorial Convention):** Are arris-carved vowel notches disproportionately bracketed (`[X]`) because stone corners physically weather faster than flat faces, or because epigraphic editors follow asymmetric restoration habits?

---

## 2. Data Sources & Provenance Audit

1. **Epigraphic Corpus (`ogi-ogham/ogham-datav1` v1.1, CC BY 4.0, DOI `10.5281/zenodo.4849646`):** Unmodified CSVs (`og_readings.csv` SHA-256 `df994aa1473b6062...`, `ct_insc_read.csv` `977019b258744537...`, `ct_stone_insc.csv` `dab7244b4d9dee17...`). Scholastic manuscript ogham (`script=oghms`) is excluded by default.
   - **Provenance Warning:** In deduplicated CISP (`326` unique stones), **247/326 (75.8%)** selected readings derive from R.A.S. Macalister (1945), which is also the primary source of CIIC. Treating CIIC and CISP as independent corpora is therefore invalid. All editorial inference relies on the **96 physical stones** read by both Macalister and at least one non-Macalister modern editor (McManus, Gippert, Cuppage).
2. **3D Laser/Photogrammetry Meshes (DIAS *Ogham in 3D* v2.0, `https://ogham.celt.dias.ie`, CC BY-NC-SA 4.0):** A pre-frozen stratified cohort of **24 real stone monuments** (excluding portable bone, antler, bronze, and silver artifacts present in the DIAS catalog) with verified HTTP 200 `.ply` vertex payloads (\(\le 75\) MB) and EpiDoc XML lithology/monument/dimension metadata. The cohort includes the 3 continuity stones (`I-KER-010`, `I-KER-002`, `I-KER-003`), all 8 accessible non-sedimentary stones (`Granite` \(n=3\), `Slate`/`Clay slate` \(n=3\), `Schist` \(n=1\), `Greenstone` \(n=1\)), `Grit` (\(n=3\)), `Sandstone`/`Old red sandstone` (\(n=8\) additional across diverse counties and monument types), and `Unknown` rock pillars (\(n=2\) additional). Raw `.ply` meshes are not redistributed; only derived scalar metrics and `payload_sha256_prefix` hashes are archived.

---

## 3. Methods

### 3.1. Coding-Theory and Stone-Clustered Epigraphic Inference (`ogham_audit`)
- **H1:** Mean strokes/letter on strict legible runs (`strict_legible_runs`) compared against the exact optimal \(4 \times 5\) bijection, global \(4 \times 5\) Monte Carlo permutations (\(5,000\) runs, seed `42`), and exact \(5! = 120\) intra-aicme permutations.
- **H2:** Non-geminate same-aicme adjacency and hard fusion (\(w_1 + w_2 \le 5\)) compared against Null A (global 20-letter permutation) and Null B (vowels fixed in Aicme 4, 15 consonants permuted in canonical Ogham order for `PYTHONHASHSEED`-invariant determinism; Monte Carlo SE \(\approx 0.003\) near \(p=0.05\) at \(5,000\) permutations).
- **H3 (Stone-Clustered Inference):** Because letters within the same stone are statistically dependent, pooled character-level Fisher \(p\)-values are strictly labeled `unclustered_descriptive`. Primary inference uses stone-level exact two-sided sign tests, paired sign-flip permutation tests (\(5,000\) permutations) on per-stone vowel-minus-consonant bracketing rate differences, stone-cluster bootstrap 95% confidence intervals for pooled OR, paired same-stone between-editor sign tests, and binary stone-level Cohen's \(\kappa\).

### 3.2. Zero-Dependency 3D Arris vs. Flat-Face Roughness (`ogham_audit.arris3d`)
Naive plane-fitting on a 3D stone corner confounds macro 90° corner curvature with surface roughness. To eliminate both **macro corner curvature** and **linear stone tapering**, `arris3d.py` implements a four-step, scale-invariant pipeline using only the Python standard library:
1. **Fail-Closed PLY Parsing & PCA Alignment:** Deterministic strided sampling (up to 80,000 vertices/stone; SHA-256 recorded over the exact binary vertex payload) followed by exact \(3 \times 3\) Jacobi PCA alignment (\(z\) = longitudinal axis, \(x\) = width, \(y\) = thickness) and trimming to the middle 70% body (\(z \in [q_{15}, q_{85}]\)) to exclude soil-buried bases and broken apices.
2. **Fine Cross-Sectional Profile Subtraction:** A \(1^\circ\) (\(360\)-bin) median cross-sectional radius profile \(\hat{r}(\theta)\) is linearly interpolated and subtracted from every vertex (\(\Delta r_i = r_i - \hat{r}(\theta_i)\)), canceling static cross-sectional corner geometry.
3. **Symmetric Linear Axial Detrending:** The body is partitioned into \(N_z = 60\) longitudinal slices and \(N_\theta = 72\) (\(5^\circ\)) angular sectors. Within each sector \(j\), the cell median \(\Delta r_{k,j}\) is detrended against symmetric neighbors \(\pm 1, \pm 2\) slices, which cancels linear taper at exact slice centers \(z_k\); on discretely sampled point clouds, residual intra-slice \(z\)-spread within \((\Delta z, 5^\circ)\) cells introduces sample-size-dependent dispersion with a predominantly downward (conservative) median shift on strongly tapered smooth prisms. Sector roughness is summarized by robust scale \(\sigma_{\text{MAD}}(j) = 1.4826 \cdot \operatorname{MAD}(\delta r_{\cdot,j})\) and tail flaking amplitude \(p_{90}(j) = Q_{90}(|\delta r_{\cdot,j}|)\).
4. **Convexity-Based Arris vs. Face Classification & Synthetic Calibration:** Sectors are ranked by circumferential convexity \(c_j = \bar{r}_j - \frac{1}{2}(\bar{r}_{j-2} + \bar{r}_{j+2})\); top 20% form the **arris band** and bottom 50% form the **flat-face band**. In the bundled synthetic prism benchmark (`tests/test_arris3d.py`, `seed=42`), the measured MAD ratio at `n_points=36,000` is **0.999×** (p90 **0.954×**) on the uniform smooth prism, **0.908×** (p90 **0.965×**) under 15% linear taper, and **2.303×** (p90 **2.329×**) under 2.5× longitudinal arris wear; at the 80,000-vertex DIAS sampling budget (`seed=42`), the corresponding ratios are **0.920×** (p90 **0.935×**), **0.928×** (p90 **0.898×**), and **2.264×** (p90 **2.374×**, identical to 3 decimal places under meter-vs-millimeter scaling). Across 5 seeds (`{1, 7, 13, 29, 42}`) and `n_points` \(\in \{36\text{k}, 60\text{k}, 80\text{k}\}\), the 15%-taper smooth-prism null spans **0.657×–1.085×** (medians **0.815×** at 36k, **0.825×** at 60k [`seed=42`: `0.657×`], and **0.928×** at 80k), remaining below the empirical DIAS stone medians (1.315×–1.393×) while motivating continuous-\(z\) intra-slice normalization in future versions.

#### 3.2.1. Opt-In Low-DOF Harmonic Taper, Axial Helical Twist Correction, and Cell-Size Equalization (`lowdof_twist`, `lowdof_twist_celleq`)

Adversarial synthetic stress testing identified two geometric confounders in discrete slice-and-sector estimators: (i) **axial helical shaft twist** (`8°` half-span / `16°` end-to-end twist on a zero-wear smooth prism inflates the baseline discrete MAD ratio to `2.269×–2.414×`, and a 72-sector unregularized piecewise-constant continuous-`z` prototype still yields `1.630×–1.926×`), and (ii) **polar cell-count asymmetry** (`5°` sectors intercept `~1.55×` more vertices on high-radius corners than on flat faces, depressing corner cell-median variance on binless continuous-roughness surfaces to `~0.858×–0.869×`).

To address both without overfitting localized corner wear, `arris3d.py` exposes two pre-frozen opt-in estimators (`measure_arris_roughness_lowdof` and `measure_arris_roughness(..., method=...)`):
- **`lowdof_twist` (`equalize_cells=False`):** Enforces a right-handed PCA basis (`(e_x × e_y) · e_z > 0`), estimates global axial twist rate `omega_hat` via 2-pass Template-L1 cross-correlation across `16` axial super-slices (`180` bins, `0.25`-bin L1 + parabolic refinement) and Theil-Sen regression, un-twists vertices into material coordinates `theta_i' = (theta_i - omega_hat * (z_i - z_mid)) mod 2*pi`, fits a 5-DOF angularly continuous harmonic taper `alpha(theta') = a_0 + a_1c cos(theta') + a_1s sin(theta') + a_2c cos(2*theta') + a_2s sin(2*theta')` via 8-iteration Huber-IRLS (`ridge = 0.20`), applies half-bin-centered (`-0.5`) 360-bin profile interpolation and continuous-`z` neighbor linear detrending, and guards convexity ranking at open scan boundaries. Across `{36k, 60k, 80k} × 5` seeds, `lowdof_twist` reduces `8°`-twist smooth-prism null ratios to **`0.959× / 0.980× / 1.001×`** (15-run range `0.863×–1.136×`; `15%` taper + `8°` twist: **`0.989× / 1.009× / 1.015×`**, recovering `16.00°` within `0.005°`) and remains `<= 1.030×` up to `50°` full-span twist while preserving `2.410×–2.516×` sensitivity on `2.5×` worn tapered/twisted prisms and exact `0.0` `mm`-vs-`m` scale and permutation differences.
- **`lowdof_twist_celleq` (`equalize_cells=True`):** Adds 5-pass cyclic `z`-stratified Rao-Blackwell cell-size equalization at `m_cap = Q_55` of flat-face cell counts, bringing binless i.i.d. tapered-null medians from `0.858×–0.869×` up to **`0.990× / 0.999× / 0.928×`** (15-run span `0.245`) and binless 25 mm correlated-roughness medians to **`1.028× / 1.044× / 1.043×`** (cross-budget drift `0.016`, 15-run span `0.164`), with boxed `15%`-taper medians at **`1.005× / 0.967× / 1.000×`** (drift `0.038`).

---

## 4. Results

### 4.1. H1 & H2 Summary (`ogham-datav1` v1.1, Seed 42, 5,000 Permutations)

| Corpus | Stones | Letters | Mean Strokes | Excess vs. Opt. | Aicme 2 Exact \(p\) | Hard Fusion (%) | Null A \(p\) | Null B \(p\) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **CIIC** | 305 | 5,070 | 3.0866 | +50.43% | 0.0333 | 1.20% | 0.0010 | 0.2108 |
| **OGHAM3D** | 162 | 2,962 | 3.1020 | +53.47% | 0.0333 | 0.72% | 0.0006 | 0.0512 |
| **CISP (dedup)** | 326 | 4,672 | 3.0582 | +48.69% | 0.0250 | 0.88% | 0.0008 | 0.0918 |
| **CISP (non-Mac.)** | 131 | 1,705 | 3.0293 | +46.48% | 0.0500 | — | — | — |

### 4.2. H3 Stone-Clustered Editorial Decomposition (96 Paired Stones)

| Subset (No-Formula / No-Final unless noted) | Vowel `[X]` | Consonant `[X]` | Descriptive OR (Cluster 95% CI) | Stone Sign \(p\) | Sign-Flip \(p\) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Paired Macalister (All) | 4.62% (35/757) | 0.80% (8/994) | 5.97× (`[2.60, 21.19]`) | \(3.25 \times 10^{-4}\) | 0.0038 |
| Paired Macalister (Strict) | 4.14% (29/701) | 0.74% (7/947) | 5.80× (`[2.55, 20.33]`) | 0.0041 | 0.0134 |
| Paired Non-Macalister (All) | 9.48% (60/633) | 4.45% (39/876) | 2.25× (`[1.27, 4.11]`) | 0.0489 | 0.0152 |
| **Paired Non-Macalister (Strict)** | **7.90% (46/582)** | **4.09% (34/831)** | **2.01× (`[1.05, 3.85]`)** | **0.2221 (NS)** | **0.0414** |
| All Non-Macalister CISP (Strict, \(N=131\)) | 9.07% (68/750) | 3.82% (41/1,072) | 2.51× (`[1.35, 4.76]`) | 0.0704 | 0.0058 |

- **Inter-Editor Agreement (96 paired stones):** Vowel \(\kappa = 0.157\) (both `13`, Macalister-only `12`, non-Macalister-only `24`, neither `47`); consonant \(\kappa = 0.031\) (both `2`, Macalister-only `4`, non-Macalister-only `23`, neither `67`).
- **Paired Same-Stone Editor Shift (Strict):** Non-Macalister editors bracket consonants more often than Macalister on `21` vs. `4` stones (exact sign test \(p = 9.11 \times 10^{-4}\), sign-flip \(p = 0.0108\)).

### 4.3. 3D Arris vs. Flat-Face Roughness Across 24 DIAS `.ply` Stones

- **Overall Cohort (\(N = 24\), 0 skipped):**
  - **MAD Ratio:** Median **1.393×**, IQR **1.014** (`Q25 = 1.076`, `Q75 = 2.089`, range `0.973–3.997`); **22/24** stones have arris > face (exact sign test \(p = 3.59 \times 10^{-5}\); log-ratio sign-flip \(p = 0.0002\)).
  - **p90 Ratio (tail chipping/flaking):** Median **1.556×**, IQR **1.050** (`Q25 = 1.123`, `Q75 = 2.174`, range `1.062–6.813`); **24/24** stones have arris > face (exact sign test \(p = 1.19 \times 10^{-7}\); log-ratio sign-flip \(p = 0.0002\)).
- **Parameter & Mesh-Scale Sensitivity:**
  - `n_slices = 40` (\(N = 24\)): median **1.351×** (IQR `0.623`, `21/24`, \(p = 2.77 \times 10^{-4}\)).
  - `arris_top_frac = 0.25` (\(N = 24\)): median **1.424×** (IQR `0.956`, `23/24`, \(p = 2.98 \times 10^{-6}\)).
  - **DIAS EpiDoc Dimension Audit (\(L_{\text{mesh}}\) vs. published \(H_{\text{DIAS}}\)):** Cross-checking all 24 `.ply` PCA extents against DIAS EpiDoc `<dimensions>` confirms that **18/24 meshes** agree with published monument heights (`0.54×–1.10×`, e.g., `I-KER-002` 0.91 m vs. 0.86 m; `I-WIC-005` 2.41 m vs. 2.37 m; `E-WAR-001` 0.11 m vs. 110 mm). Five meshes have `L_mesh / H_DIAS > 2.0×` (`I-CAR-002` 10.20 m vs. 1.10 m = `9.27×`; `I-WAT-046` 13.27 m vs. 2.00 m = `6.64×`; `I-WAT-038` 7.90 m vs. 1.20 m = `6.58×`; `I-WAT-039` 4.34 m vs. 1.02 m = `4.26×`; `I-OFF-001` 0.97 m vs. 0.30 m = `3.25×`), and one (`I-KER-032`, 10.90 m) lacks `<dimensions>` in DIAS XML. Because raw coordinate spans of `4–13` trigger the heuristic `m->mm` display label and unsegmented meshes may contain uncalibrated photogrammetry scale or attached plinth/ground geometry (which can shift PCA alignment and the 15%–85% shaft crop), we verified both exclusion subsets:
    - **Excluding `>10 m` meshes (`I-CAR-002`, `I-WAT-046`, `I-KER-032`; \(N = 21\)):** MAD median **1.637×** (IQR `1.136`, `19/21 > 1.0`, sign \(p = 2.21 \times 10^{-4}\), log-flip \(p = 0.0002\)); p90 median **1.570×** (IQR `1.043`, `21/21 > 1.0`, \(p = 9.54 \times 10^{-7}\)).
    - **Strictly DIAS-dimension-verified subset (\(0.5 \le L_{\text{mesh}}/H_{\text{DIAS}} \le 1.2\), \(N = 18\)):** MAD median **1.315×** (IQR `0.920`, `Q25 = 1.091`, `Q75 = 2.010`, `16/18 > 1.0`, exact sign \(p = 0.00131\), log-flip \(p = 0.0002\)); p90 median **1.558×** (IQR `0.965`, `18/18 > 1.0`, exact sign \(p = 7.63 \times 10^{-6}\)); sedimentary (\(n=10\), median `1.514×`) vs. sampled non-sedimentary (\(n=6\), `6/6 > 1.0`, median `1.200×`) permutation \(p = 0.6151\).
- **Lithology & Monument-Type Controls (MAD Ratio, \(N = 24\)):**
  - **Sedimentary (Sandstone + Grit, \(N=13\)):** Median **1.416×**, IQR `1.170` (`Sandstone` \(n=10\): `1.393×`, IQR `0.593`; `Grit` \(n=3\): `2.252×`, IQR `0.598`).
  - **Non-Sedimentary Known (\(N=8\)):** Median **1.200×**, IQR `0.859`, **8/8 > 1.0** (`Granite` \(n=3\): `1.260×`; `Slate` \(n=3\): `1.139×`; `Schist` \(n=1\): `1.935×`; `Greenstone` \(n=1\): `1.116×`). Two-sample median permutation test (sedimentary vs. non-sedimentary): \(p = 0.6569\). The arris roughness excess is present in both sedimentary and sampled non-sedimentary stones, and no statistically significant difference between rock groups was detected; given the modest group sizes (\(N=13\) vs. \(N=8\)), this non-significant \(p\)-value should be read as absence of detected group difference rather than proof of lithology independence.
  - **Monument Type:** `Pillar` (\(n=17\)): median **1.416×** (IQR `1.138`, `17/17 > 1.0`); `Slab` (\(n=2\)): `1.325×` (`0.992×`, `1.658×`); `Cross-slab` (\(n=1\)): `1.680×`; `Fragment` (\(n=1\), `I-KER-010`): `0.973×` (p90 `1.066×`).

| Stone ID | Material (EpiDoc) | Rock Group | Object Type | Mesh \(L\) / DIAS \(H\) | Vertices | MAD Ratio | p90 Ratio | Payload SHA-256 (16) |
| :--- | :--- | :--- | :--- | :--- | ---: | ---: | ---: | :--- |
| `I-KER-010` | Sandstone | Sandstone | Fragment | 0.16 m / 0.30 m (0.54×) | 605,394 | 0.973× | 1.066× | `3b3769d3e56f6e80` |
| `I-KER-002` | Unknown | Unknown | Pillar | 0.91 m / 0.86 m (1.06×) | 1,008,533 | 1.637× | 2.580× | `37b48f63a2f00db1` |
| `I-KER-003` | Sandstone | Sandstone | Slab | 0.78 m / 1.12 m (0.69×) | 562,078 | 1.658× | 2.068× | `6c4ed7b431b146c9` |
| `I-CAR-001` | Granite | Granite | Pillar | 0.79 m / 0.78 m (1.01×) | 340,905 | 1.260× | 1.378× | `d37bc9529e5ef611` |
| `I-CAR-002`* | Granite | Granite | Stone | 10.20 m / 1.10 m (9.27×) | 633,852 | 1.037× | 1.095× | `ae427d19f5ff9c38` |
| `I-WIC-005` | Granite | Granite | Pillar | 2.41 m / 2.37 m (1.02×) | 1,936,725 | 2.035× | 2.171× | `be8034a253f5e424` |
| `I-WAT-019` | Slate | Slate | Pillar | 0.79 m / 1.12 m (0.70×) | 753,457 | 1.139× | 1.547× | `73752790f9a90cae` |
| `I-WAT-039`* | Slate | Slate | Pillar | 4.34 m / 1.02 m (4.26×) | 965,027 | 2.506× | 2.562× | `9b6127717f9fc385` |
| `I-COR-003` | Clay slate | Slate | Pillar | 2.75 m / 2.50 m (1.10×) | 1,704,384 | 1.056× | 1.081× | `d1f1498745101175` |
| `E-WAR-001` | Schist | Schist | Unknown | 0.11 m / 0.11 m (0.99×) | 342,068 | 1.935× | 1.679× | `224edc83aece939b` |
| `I-WAT-017` | Greenstone | Igneous/Metamorphic-Other | Pillar | 0.73 m / 1.24 m (0.59×) | 482,588 | 1.116× | 1.099× | `a47c3ce35bf17a2d` |
| `I-KIK-009` | Grit | Grit | Pillar | 0.70 m / 0.70 m (1.00×) | 333,069 | 2.252× | 1.908× | `9ed976ea4c26b54a` |
| `I-KIK-007` | Grit | Grit | Pillar | 1.57 m / 1.50 m (1.05×) | 854,062 | 2.277× | 2.808× | `724d35b8cfcb7262` |
| `I-KER-001` | Micaceous grit | Grit | Pillar | 1.26 m / 1.22 m (1.03×) | 2,052,608 | 1.082× | 1.062× | `fb374f66f89d1499` |
| `I-WAT-046`* | Old red sandstone | Sandstone | Pillar | 13.27 m / 2.00 m (6.64×) | 643,980 | 1.416× | 1.565× | `6e3ee31c37c030ea` |
| `I-WAT-007` | Sandstone | Sandstone | Pillar | 1.48 m / 1.42 m (1.04×) | 451,208 | 1.370× | 1.570× | `9aa43b2dba3b3add` |
| `I-OFF-001`* | Sandstone | Sandstone | Cross-slab | 0.97 m / 0.30 m (3.25×) | 800,498 | 1.680× | 1.110× | `7432565fe34e94c1` |
| `I-WEX-003` | Sandstone | Sandstone | Pillar | 1.17 m / 1.18 m (0.99×) | 1,113,901 | 3.731× | 5.294× | `a45b675bf78d66e8` |
| `I-COR-019` | Sandstone | Sandstone | Pillar | 1.03 m / 0.97 m (1.06×) | 1,082,074 | 1.214× | 1.300× | `a0d03c906550bb93` |
| `I-COR-049` | Sandstone | Sandstone | Slab | 1.33 m / 1.30 m (1.02×) | 1,142,852 | 0.992× | 1.446× | `52b32ca20b4064f9` |
| `I-ROS-001` | Sandstone | Sandstone | Pillar | 1.05 m / 1.09 m (0.97×) | 1,713,818 | 2.569× | 2.183× | `21d41250c064b770` |
| `I-KER-032`* | Sandstone | Sandstone | Cross-carved pillar | 10.90 m / — (no XML dim) | 267,759 | 1.038× | 1.128× | `a7070b74b536fcd4` |
| `I-WAT-038`* | Stone type unknown | Unknown | Pillar | 7.90 m / 1.20 m (6.58×) | 533,004 | 3.997× | 6.813× | `66741263f3c6d030` |
| `I-MEA-001` | Stone type unknown | Unknown | Pillar | 2.27 m / 2.24 m (1.01×) | 458,629 | 1.024× | 1.140× | `8ed18c83728dc91c` |

*\*Mesh PCA extent exceeds 2.0× published DIAS EpiDoc height (`I-CAR-002`, `I-WAT-039`, `I-WAT-046`, `I-OFF-001`, `I-WAT-038`) or lacks published DIAS `<dimensions>` (`I-KER-032`), indicating uncalibrated coordinate scale and/or attached plinth/ground geometry. Excluding all 6 yields the strictly dimension-verified \(N=18\) subset (MAD median `1.315×`, IQR `0.920`, `16/18 > 1.0`, \(p = 0.00131\); p90 median `1.558×`, `18/18 > 1.0`, \(p = 7.63 \times 10^{-6}\)).*

#### 4.3.1. Paired 24-Stone Sensitivity Under Low-DOF Continuous Taper & Axial Twist (`data/dias_3d_arris_lowdof_comparison.json`)

Evaluating the pre-frozen estimators on the exact same 24 RAM-streamed DIAS vertex payloads (`24/24` `payload_sha256_prefix` match, zero raw `.ply` bytes written to disk) confirms that the empirical arris roughness signal survives helical-twist and continuous-taper correction across all `2 × 2` grid settings (`n_slices in {60, 40} × arris_top_frac in {0.20, 0.25}`):
- **Primary grid (`n_slices=60, arris_top_frac=0.20`):**
  - `lowdof_twist`: **N = 24 MAD median `1.361×`** (IQR `0.809`, **`23/24 > 1.0`, `0/24 < 1.0`**, `1` exact tie `1.000` on `I-WAT-017`, exact sign `p = 2.38 × 10^{-7}`, log-flip `p = 0.0002`; p90 median `1.373×`, `23/24 > 1.0`, `p = 2.98 × 10^{-6}`); **N = 18 dimension-verified MAD median `1.344×`** (IQR `0.957`, **`17/18 > 1.0`, `0/18 < 1.0`**, sign `p = 1.53 × 10^{-5}`; p90 median `1.353×`, `17/18 > 1.0`, `p = 1.45 × 10^{-4}`).
  - `lowdof_twist_celleq`: **N = 24 MAD median `1.439×`** (IQR `0.835`, **`24/24 > 1.0`**, sign `p = 1.19 × 10^{-7}`; p90 median `1.486×`); **N = 18 MAD median `1.420×`** (IQR `0.917`, **`18/18 > 1.0`**, sign `p = 7.63 × 10^{-6}`; p90 median `1.462×`).
- **Stone-level diagnostic separation:** Un-twisting separates genuine corner roughness from helical twist / taper leakage: e.g., `E-WAR-001` (`-12.93°` body twist) drops from `1.935×` (`discrete`) to `1.237×` (`lowdof_twist`), and `I-ROS-001` (`+6.64°` body twist, strong oblique taper) drops from `2.569×` to `1.614×`, whereas untwisted `I-WEX-003` (`-0.15°` body twist) retains `3.308×` (`lowdof_twist`) and `3.639×` (`lowdof_twist_celleq`), and twisted slab `I-COR-049` (`+11.73°` body twist) moves from `0.992×` to `1.082×` (`1.248×` with cell equalization).
- **Remaining methodological boundaries (why `discrete` stays default and external Zenodo `v0.1.3` release promotion is held):** (1) On `lowdof_twist_celleq`, three pre-frozen synthetic dispersion metrics remain above strict targets (`0.302` on `uniform_null` [S2] and `0.295` on `taper15_null` [S1] vs. `<= 0.25` 15-run boxed span — driven by hard 5-degree non-overlapping sector boundaries straddling the boxed generator's 5-degree angular cells, which also makes the uncanonicalized 72-sector prototype span `0.306` under `(x, -y, z)` reflection — plus `0.071` vs. `<= 0.06` `binless_iid_t15` cross-budget median drift between `60k` and `80k` [S2b]); (2) computing polar angles around the fixed global PCA axis without per-slice centroid detrending `(x_c(z), y_c(z))` aliases lateral shaft bowing or unsegmented plinth tilt into `~39°–45°` apparent body twist on 4 meshes (`I-CAR-002`, `I-WAT-046`, `I-KER-001`, `I-WAT-019`).

---

## 5. Separating Editorial Bracketing Bias from Physical Arris Wear (Scope & Limitations)

Combining the stone-clustered epigraphic audit with 24-stone 3D metrology enforces four strict interpretive boundaries:

1. **Editorial convention dominates the raw corpus odds ratios:** The dramatic 5.8×–14.5× vowel-bracketing odds ratios in Macalister and McManus primarily reflect asymmetric editorial thresholds for bracketing consonants (<0.9% vs. 4.1%–5.5% in Gippert/modern editors; \(\kappa = 0.157\)). Raw character-level Fisher \(p\)-values must not be cited as confirmatory evidence of physical wear.
2. **Physical arris roughness is real and moderate across both sampled rock groups:** Across 24 stones, corners exhibit ~1.39× higher typical longitudinal roughness (MAD) and ~1.56× higher tail roughness (p90) than flat faces, observed in both sedimentary (`1.416×`) and sampled non-sedimentary (`1.200×`, `8/8 > 1.0`) stones with no statistically significant between-group difference detected (\(p = 0.657\); note that non-significance at \(N=13\) vs. \(N=8\) does not prove lithology independence).
3. **Mesh scale & unsegmented-context boundary:** Although the roughness ratio itself is invariant to uniform coordinate scaling, 6 of the 24 DIAS `.ply` meshes have PCA extents that exceed published DIAS EpiDoc heights by `3.25×–9.27×` or lack published XML dimensions (`I-CAR-002`, `I-WAT-046`, `I-KER-032`, `I-WAT-038`, `I-WAT-039`, `I-OFF-001`). Without manual mesh segmentation, uncalibrated photogrammetry scale cannot be distinguished from attached plinth/ground volume that could perturb PCA orientation and the 15%–85% shaft crop; restricting to the 18 dimension-verified stones (`0.54×–1.10×` DIAS height) preserves the direction and significance (`1.315×` MAD, `1.558×` p90).
4. **Unresolved causal partition:** Automated 360° arris detection pools all convex corners of each stone (inscribed and uninscribed) and therefore captures both natural corner spalling and carved vowel-notch relief together. Consequently, while 3D metrology validates physical arris roughness as a plausible contributing mechanism to the weak residual ~2.0× modern-editor vowel excess (which itself does not reach significance on a stone-level sign test, \(p = 0.222\)), it cannot quantify what fraction of residual `[V]` bracketing is physical erosion versus phonotactic vowel restoration by editors. Direct stone-by-stone separation requires manual registration of inscribed vs. uninscribed arrises on the 3D meshes.

---

## 6. Reproducibility & Software Availability

All corpus and 3D analyses run with zero external Python dependencies (`Python >= 3.10`):

```bash
python3 scripts/fetch_ogham_datav1.py data
PYTHONPATH=src python3 -O -W error -m unittest discover -s tests -v
PYTHONPATH=src python3 -O -W error -m ogham_audit --data-dir data --format markdown --perms 5000 --seed 42
python3 scripts/run_dias_3d_audit.py --method discrete --out data/dias_3d_arris_audit.json
python3 scripts/run_dias_3d_audit.py --method lowdof_twist --out /tmp/dias_lowdof.json
```

- **Published `v0.1.2` Archive (Zenodo):** `https://doi.org/10.5281/zenodo.25640929` (Concept DOI: `https://doi.org/10.5281/zenodo.25640928`)
- **Public GitHub Repository:** `https://github.com/alpalbayrak91-boop/ogham-audit`

---

## References

- Forsyth, K., Guariento, L., Hayden, D., Kasten, M., O'Connor, P., Stifter, D., & White, N. (2025). *Ogham in 3D* (Version 2.0). Dublin Institute for Advanced Studies. `https://ogham.celt.dias.ie` (CC BY-NC-SA 4.0).
- Macalister, R. A. S. (1945). *Corpus Inscriptionum Insularum Celticarum* (Vol. 1). Dublin: Stationery Office.
- McManus, D. (1991). *A Guide to Ogam*. Maynooth Monographs 4. Maynooth: An Sagart.
- Thiery, F. (2021). *Ogham Data - Version 1.1* (`ogi-ogham/ogham-datav1`). Zenodo. `https://doi.org/10.5281/zenodo.4849646` (CC BY 4.0).
