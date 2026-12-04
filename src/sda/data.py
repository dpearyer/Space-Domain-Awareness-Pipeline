"""Step 1: download and parse orbit data (GP element sets) from CelesTrak."""
import json
from pathlib import Path

import requests
from sgp4 import omm
from sgp4.api import Satrec

CELESTRAK_URL = "https://celestrak.org/NORAD/elements/gp.php"
DATA_DIR = Path(__file__).resolve().parents[2] / "data"


def fetch_gp(group: str, force: bool = False) -> list[dict]:
    """Download one CelesTrak group as OMM JSON records, cached in data/<group>.json."""
    DATA_DIR.mkdir(exist_ok=True)
    path = DATA_DIR / f"{group}.json"
    if path.exists() and not force:
        return json.loads(path.read_text())
    resp = requests.get(CELESTRAK_URL, params={"GROUP": group, "FORMAT": "json"}, timeout=60)
    resp.raise_for_status()
    path.write_text(resp.text)
    return resp.json()


def load_omm(records: list[dict]) -> list[tuple[str, Satrec]]:
    """Turn OMM records into (name, Satrec) pairs, skipping bad records."""
    sats = []
    for rec in records:
        try:
            sat = Satrec()
            omm.initialize(sat, rec)
            sats.append((rec.get("OBJECT_NAME", str(rec["NORAD_CAT_ID"])), sat))
        except Exception as exc:
            print(f"skipping {rec.get('OBJECT_NAME')}: {exc}")
    return sats


def parse_tle(text: str) -> list[tuple[str, str, str]]:
    """Parse 2- or 3-line TLE text into (name, line1, line2). Used for test fixtures."""
    lines = [ln.rstrip() for ln in text.splitlines() if ln.strip()]
    out, i = [], 0
    while i < len(lines) - 1:
        if lines[i].startswith("1 ") and lines[i + 1].startswith("2 "):
            out.append(("UNKNOWN", lines[i], lines[i + 1])); i += 2
        elif i + 2 < len(lines) and lines[i + 1].startswith("1 ") and lines[i + 2].startswith("2 "):
            out.append((lines[i].strip(), lines[i + 1], lines[i + 2])); i += 3
        else:
            i += 1
    return out


def load_tle(text: str) -> list[tuple[str, Satrec]]:
    sats = []
    for name, l1, l2 in parse_tle(text):
        try:
            sats.append((name, Satrec.twoline2rv(l1, l2)))
        except Exception as exc:
            print(f"skipping {name}: {exc}")
    return sats