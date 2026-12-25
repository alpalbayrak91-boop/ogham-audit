"""Corpus loader and Macalister-overlap-aware deduplicator for ogi-ogham/ogham-datav1."""

from __future__ import annotations

from collections import defaultdict
import csv
from dataclasses import dataclass
import hashlib
from pathlib import Path
from typing import Dict, List, Tuple

REQUIRED_FILES = ("og_readings.csv", "ct_insc_read.csv", "ct_stone_insc.csv")
REQUIRED_COLUMNS = {
    "og_readings.csv": ("id", "label", "script", "scientist", "scientist_year"),
    "ct_insc_read.csv": ("id_insc", "id_read"),
    "ct_stone_insc.csv": ("id_stone", "id_insc"),
}

CANONICAL_SHA256_PREFIXES = {
    "og_readings.csv": "df994aa1473b6062",
    "ct_insc_read.csv": "977019b258744537",
    "ct_stone_insc.csv": "dab7244b4d9dee17",
}


@dataclass(frozen=True)
class Reading:
    reading_id: str
    stone_id: str
    label: str
    script: str
    scientist: str
    scientist_year: str

    @property
    def is_macalister(self) -> bool:
        return "macalister" in self.scientist.lower()

    @property
    def corpus_group(self) -> str:
        s = self.scientist.strip()
        if s == "Thiery, F. & Schmidt S.C.":
            return "CIIC"
        if s == "Ogham in 3D Project":
            return "OGHAM3D"
        return "CISP"


@dataclass
class CorpusBundle:
    file_hashes: Dict[str, str]
    ciic: List[Reading]
    ogham3d: List[Reading]
    cisp_all_raw: List[Reading]
    cisp_dedup: List[Reading]
    cisp_non_macalister: List[Reading]
    paired_macalister: List[Reading]
    paired_non_macalister: List[Reading]
    macalister_overlap_in_cisp_dedup: Tuple[int, int]


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _read_csv_checked(path: Path, required_cols: Tuple[str, ...]) -> List[Dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing required corpus file: {path}")
    with path.open("r", encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh)
        if reader.fieldnames is None:
            raise ValueError(f"Empty CSV file: {path}")
        missing = [c for c in required_cols if c not in reader.fieldnames]
        if missing:
            raise ValueError(f"CSV {path.name} missing required columns: {missing}")
        return list(reader)


def _select_preferred(readings: List[Reading], prefer_non_macalister: bool = False) -> Reading:
    def key(r: Reading) -> Tuple[int, int, str]:
        mac_penalty = 1 if (prefer_non_macalister and r.is_macalister) else 0
        return (mac_penalty, -len(r.label.strip()), r.reading_id)

    return sorted(readings, key=key)[0]


def load_corpus(data_dir: str | Path, include_scholastic: bool = False) -> CorpusBundle:
    base = Path(data_dir)
    file_hashes: Dict[str, str] = {}
    tables: Dict[str, List[Dict[str, str]]] = {}

    for fname in REQUIRED_FILES:
        fpath = base / fname
        tables[fname] = _read_csv_checked(fpath, REQUIRED_COLUMNS[fname])
        file_hashes[fname] = _sha256_file(fpath)

    read_to_insc: Dict[str, List[str]] = defaultdict(list)
    for row in tables["ct_insc_read.csv"]:
        read_to_insc[row["id_read"]].append(row["id_insc"])

    insc_to_stone: Dict[str, List[str]] = defaultdict(list)
    for row in tables["ct_stone_insc.csv"]:
        insc_to_stone[row["id_insc"]].append(row["id_stone"])

    ciic: List[Reading] = []
    ogham3d: List[Reading] = []
    cisp_all_raw: List[Reading] = []
    cisp_by_stone: Dict[str, List[Reading]] = defaultdict(list)

    for row in tables["og_readings.csv"]:
        script = row["script"].strip().lower()
        if not include_scholastic and script != "ogham":
            continue
        label = row["label"].strip()
        if not label or label.upper() == "NULL":
            continue
        rid = row["id"].strip()
        stones = sorted(
            {st for iid in read_to_insc.get(rid, ()) for st in insc_to_stone.get(iid, ())}
        )
        stone_id = stones[0] if stones else f"UNLINKED:{rid}"
        rec = Reading(
            reading_id=rid,
            stone_id=stone_id,
            label=label,
            script=script,
            scientist=row["scientist"].strip(),
            scientist_year=row["scientist_year"].strip(),
        )
        grp = rec.corpus_group
        if grp == "CIIC":
            ciic.append(rec)
        elif grp == "OGHAM3D":
            ogham3d.append(rec)
        else:
            cisp_all_raw.append(rec)
            cisp_by_stone[stone_id].append(rec)

    cisp_dedup: List[Reading] = []
    cisp_non_mac: List[Reading] = []
    paired_mac: List[Reading] = []
    paired_non: List[Reading] = []

    for stone_id in sorted(cisp_by_stone):
        rs = cisp_by_stone[stone_id]
        rep = _select_preferred(rs, prefer_non_macalister=False)
        cisp_dedup.append(rep)

        mac_rs = [r for r in rs if r.is_macalister]
        non_rs = [r for r in rs if not r.is_macalister]
        if non_rs:
            cisp_non_mac.append(_select_preferred(non_rs, prefer_non_macalister=True))
        if mac_rs and non_rs:
            paired_mac.append(_select_preferred(mac_rs, prefer_non_macalister=False))
            paired_non.append(_select_preferred(non_rs, prefer_non_macalister=True))

    mac_in_dedup = sum(1 for r in cisp_dedup if r.is_macalister)
    return CorpusBundle(
        file_hashes=file_hashes,
        ciic=ciic,
        ogham3d=ogham3d,
        cisp_all_raw=cisp_all_raw,
        cisp_dedup=cisp_dedup,
        cisp_non_macalister=cisp_non_mac,
        paired_macalister=paired_mac,
        paired_non_macalister=paired_non,
        macalister_overlap_in_cisp_dedup=(mac_in_dedup, len(cisp_dedup)),
    )
