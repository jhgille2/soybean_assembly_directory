"""Shared helpers for the soybean assembly directory pipeline."""
from __future__ import annotations

import csv
import json
import logging
import os
import re
import sys
import time
from pathlib import Path
from typing import Iterable

import requests
import yaml

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
CONFIG = ROOT / "config"
SCHEMA = ROOT / "schema"

USER_AGENT = "soybean_assembly_directory/1.0 (+https://github.com/jhgille2/soybean_assembly_directory)"

log = logging.getLogger("sbdir")
if not log.handlers:
    h = logging.StreamHandler(sys.stderr)
    h.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s"))
    log.addHandler(h)
    log.setLevel(logging.INFO)

csv.field_size_limit(min(sys.maxsize, 2**31 - 1))


def load_yaml(path: Path) -> dict:
    with open(path, encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def session() -> requests.Session:
    s = requests.Session()
    s.headers["User-Agent"] = USER_AGENT
    return s


def http(sess: requests.Session, method: str, url: str, *, tries: int = 6, timeout: int = 300, **kw) -> requests.Response:
    """HTTP with exponential backoff on network errors, 429 and 5xx."""
    delay = 2.0
    for attempt in range(1, tries + 1):
        try:
            r = sess.request(method, url, timeout=timeout, **kw)
            if r.status_code == 429 or r.status_code >= 500:
                raise requests.HTTPError(f"HTTP {r.status_code}: {r.text[:200]}", response=r)
            r.raise_for_status()
            return r
        except (requests.ConnectionError, requests.Timeout, requests.HTTPError) as e:
            resp = getattr(e, "response", None)
            if resp is not None and 400 <= resp.status_code < 500 and resp.status_code != 429:
                raise
            if attempt == tries:
                raise
            log.warning("request failed (%s), retry %d/%d in %.0fs: %s", e, attempt, tries, delay, url[:150])
            time.sleep(delay)
            delay = min(delay * 2, 120)
    raise RuntimeError("unreachable")


def clean(v) -> str:
    """Make a value safe for a single TSV cell."""
    if v is None:
        return ""
    if isinstance(v, (list, tuple)):
        v = ";".join(clean(x) for x in v if x not in (None, ""))
    elif isinstance(v, dict):
        v = json.dumps(v, ensure_ascii=False, sort_keys=True)
    s = str(v)
    return re.sub(r"[\t\r\n]+", " ", s).strip()


def write_tsv(path: Path, rows: list[dict], columns: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_MINIMAL)
        w.writerow(columns)
        for r in rows:
            w.writerow([clean(r.get(c)) for c in columns])
    os.replace(tmp, path)
    log.info("wrote %s (%d rows)", path.relative_to(ROOT), len(rows))


def read_tsv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=2, ensure_ascii=False, sort_keys=False)
        fh.write("\n")


# ---------------------------------------------------------------------------
# Germplasm name normalisation (heuristic)
# ---------------------------------------------------------------------------

# USDA GRIN plant introductions: "PI 548362", "PI548362", "PI_88788", "PI-437654 B", "PI 594599A"
_PI_RE = re.compile(r"(?<![A-Za-z0-9])P\.?I\.?[\s_\-:.]*(\d{5,6})(?:[\s_\-]?([A-Da-d])(?![A-Za-z0-9]))?", re.I)
# Values that say nothing about the line.
_NULLISH = {
    "", "na", "n/a", "not applicable", "not collected", "missing", "unknown", "none", "not provided",
    "-", "null", "nan", "not available", "restricted access", "glycine max", "glycine soja", "soybean",
    "wild soybean", "cultivated soybean", "landrace", "cultivar", "wild", "plant", "leaf", "leaves",
}


def extract_pi(*values: str) -> str:
    """Return the first USDA PI number found, formatted like GRIN ('PI 548362', 'PI 88788 A')."""
    for v in values:
        if not v:
            continue
        m = _PI_RE.search(v)
        if m:
            num = m.group(1)
            suffix = (m.group(2) or "").upper()
            return f"PI {num}" + (f" {suffix}" if suffix else "")
    return ""


def is_nullish(v: str) -> bool:
    return (v or "").strip().lower() in _NULLISH


def first_meaningful(*values: str) -> str:
    for v in values:
        if v and not is_nullish(v):
            return v.strip()
    return ""


def line_key(name: str) -> str:
    """Normalised key used to group the same line across sources.

    PI numbers map to 'PI548362'. Cultivar names are upper-cased with punctuation and
    spaces removed ('Williams 82' -> 'WILLIAMS82', 'Wm82' stays 'WM82' -- aliases are
    resolved through config/line_aliases.yaml).
    """
    if not name:
        return ""
    pi = extract_pi(name)
    if pi:
        return pi.replace(" ", "")
    return re.sub(r"[^A-Z0-9]", "", name.upper())


def species_from_name(organism: str) -> str:
    """Binomial from an organism name ('Glycine max x Glycine soja' kept as-is)."""
    organism = (organism or "").strip()
    parts = organism.split()
    if len(parts) >= 2 and parts[0] == "Glycine" and " x " not in organism:
        return " ".join(parts[:2])
    return organism
