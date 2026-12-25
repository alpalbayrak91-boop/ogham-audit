# Dataset Attribution (`data/`)

## 1. Epigraphic Text Corpus (`og_readings.csv`, `ct_insc_read.csv`, `ct_stone_insc.csv`)

- **Source:** Ogham Data - Version 1.1 (`ogi-ogham/ogham-datav1`)
- **Creator:** Florian Thiery (2021)
- **DOI:** `10.5281/zenodo.4849646`
- **License:** CC BY 4.0
- **Fetch & Verify:** `python3 scripts/fetch_ogham_datav1.py data`
- **Canonical SHA-256:**
  - `og_readings.csv` (`80,943 B`): `df994aa1473b60624b4f29dde63707b44ee22f36a4ea2e25684c9048bc0eeed6`
  - `ct_insc_read.csv` (`17,984 B`): `977019b258744537c3ba064be37b42f5cbeb93d04b1901a4138e6dd024ebe604`
  - `ct_stone_insc.csv` (`18,687 B`): `dab7244b4d9dee173766ea2b00cf275926b9101ba754750539e724e2361a6c45`

## 2. Derived 3D Surface Metrology Snapshot (`dias_3d_arris_audit.json`)

- **Source:** *Ogham in 3D* (Version 2.0), Dublin Institute for Advanced Studies (DIAS)
- **Creators:** Katherine Forsyth, Luca Guariento, Deborah Hayden, Megan Kasten, Patricia O'Connor, David Stifter, and Nora White (2025)
- **URL:** `https://ogham.celt.dias.ie`
- **License:** CC BY-NC-SA 4.0
- **Redistribution Boundary:** Raw `.ply` 3D laser/photogrammetry meshes are **not** redistributed in this package. `data/dias_3d_arris_audit.json` archives only derived scalar roughness metrics, EpiDoc `<dimensions>` scale-audit fields, and 16-hex `payload_sha256_prefix` hashes reproducible via `python3 scripts/run_dias_3d_audit.py`.
