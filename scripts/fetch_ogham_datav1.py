"""Download and SHA-256 verify ogi-ogham/ogham-datav1 v1.1 (CC BY 4.0) from Zenodo."""

from __future__ import annotations

import hashlib
import io
import json
import os
from pathlib import Path
import sys
import urllib.request
import zipfile

ROOT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT_DIR / "src"))

from ogham_audit import __version__  # noqa: E402

DEFAULT_UA = os.environ.get("OGHAM_AUDIT_USER_AGENT", f"ogham-audit/{__version__}")
ZENODO_API = "https://zenodo.org/api/records/4849646"
REQUIRED_FILES = {
    "og_readings.csv": "df994aa1473b6062",
    "ct_insc_read.csv": "977019b258744537",
    "ct_stone_insc.csv": "dab7244b4d9dee17",
}


def main() -> int:
    out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("data")
    out_dir.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(ZENODO_API, headers={"User-Agent": DEFAULT_UA})
    with urllib.request.urlopen(req, timeout=30) as resp:
        meta = json.loads(resp.read().decode("utf-8"))

    zip_url = meta["files"][0]["links"]["self"]
    req2 = urllib.request.Request(zip_url, headers={"User-Agent": DEFAULT_UA})
    with urllib.request.urlopen(req2, timeout=90) as resp2:
        zf = zipfile.ZipFile(io.BytesIO(resp2.read()))

    found = {}
    for name in zf.namelist():
        base = Path(name).name
        if base in REQUIRED_FILES:
            raw = zf.read(name)
            digest = hashlib.sha256(raw).hexdigest()
            expected = REQUIRED_FILES[base]
            if not digest.startswith(expected):
                raise RuntimeError(f"SHA-256 mismatch for {base}: got {digest}, expected prefix {expected}")
            (out_dir / base).write_bytes(raw)
            found[base] = digest
            print(f"OK {base} ({len(raw)} B) sha256={digest}")

    if set(found) != set(REQUIRED_FILES):
        raise RuntimeError(f"Missing files: {set(REQUIRED_FILES) - set(found)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
