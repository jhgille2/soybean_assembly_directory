"""Index pre-publication (Toronto agreement) Glycine assemblies listed in config/prepublication.yaml.

Writes data/prepublication/prepublication_assemblies.tsv. Every row carries the
provider's data-use policy and requested attribution. Only landing-page links are
stored, never direct file URLs. Rows that disappear from a source are kept and
marked listed_at_source=no, so a withdrawal or move to formal publication is visible.
"""
from __future__ import annotations

import csv
import datetime as dt
import io
import re

from common import CONFIG, DATA, extract_pi, http, load_yaml, log, read_tsv, session, write_tsv

OUT = DATA / "prepublication" / "prepublication_assemblies.tsv"

COLUMNS = [
    "record_id", "source_key", "release_status", "listed_at_source",
    "assembly_name", "species", "line_name", "pi_number",
    "total_length", "contig_n50", "scaffold_n50", "scaffold_l50", "ragtag_reference", "assembly_method",
    "lab", "institution", "contact", "landing_page_url", "jbrowse_url",
    "policy_name", "policy_url", "policy_source", "policy_checked", "policy_summary",
    "requested_attribution", "redistribution_notice",
    "publication_status", "publication_doi", "insdc_accessions", "first_seen", "last_seen",
]

SPECIES_PREFIX = "Glycine"


def num(v: str) -> str:
    v = (v or "").replace(",", "").strip()
    return v if v.isdigit() else ""


def strip_html(v: str) -> str:
    return re.sub(r"<[^>]+>", "", v or "").strip()


def fetch_source(sess, key: str, src: dict, today: str) -> list[dict]:
    text = http(sess, "GET", src["metadata_tsv"], timeout=120).text
    rows = list(csv.DictReader(io.StringIO(text.strip("\n")), delimiter="\t"))
    flt = src.get("include_where") or {}
    out = []
    for r in rows:
        r = {k.strip(): strip_html(v) for k, v in r.items() if k}
        if flt and r.get(flt["column"], "").strip().lower() != str(flt["equals"]).lower():
            continue
        name = r.get("Assembly", "")
        if not name:
            continue
        sp = r.get("Species", "").strip()
        line = r.get("Accession / Cultivar", "").strip()
        out.append({
            "record_id": f"{key}:{name}",
            "source_key": key,
            "release_status": "pre-publication",
            "listed_at_source": "yes",
            "assembly_name": name,
            "species": f"{SPECIES_PREFIX} {sp}" if sp and not sp.startswith(SPECIES_PREFIX) else sp,
            "line_name": line,
            "pi_number": extract_pi(line),
            "total_length": num(r.get("Total Length")),
            "contig_n50": num(r.get("Contig N50")),
            "scaffold_n50": num(r.get("Scaffold N50")),
            "scaffold_l50": num(r.get("Scaffold L50")),
            "ragtag_reference": "" if r.get("RagTag Reference", "").lower() in ("n/a", "") else r["RagTag Reference"],
            "assembly_method": r.get("Assembly Type", ""),
            "lab": src.get("lab", ""),
            "institution": src.get("institution", ""),
            "contact": src.get("contact", ""),
            "landing_page_url": src["landing_page"],
            "jbrowse_url": src.get("jbrowse", ""),
            "policy_name": src["policy_name"],
            "policy_url": src["policy_url"],
            "policy_source": src.get("policy_source", ""),
            "policy_checked": src.get("policy_checked", ""),
            "policy_summary": src["policy_summary"],
            "requested_attribution": src["requested_attribution"],
            "redistribution_notice": src.get("redistribution_notice", ""),
            "publication_status": src.get("publication_status", "unpublished"),
            "publication_doi": src.get("publication_doi", ""),
            "insdc_accessions": "",
            "first_seen": today,
            "last_seen": today,
        })
    log.info("prepublication %s: %d records", key, len(out))
    return out


def main() -> list[dict]:
    cfg = load_yaml(CONFIG / "prepublication.yaml") or {}
    today = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d")
    previous = {r["record_id"]: r for r in read_tsv(OUT)}
    sess = session()
    fresh: dict[str, dict] = {}
    failed = []
    for key, src in (cfg.get("sources") or {}).items():
        if not src.get("policy_name") or not src.get("requested_attribution"):
            raise SystemExit(f"{key}: policy_name and requested_attribution are required for pre-publication sources")
        try:
            for r in fetch_source(sess, key, src, today):
                fresh[r["record_id"]] = r
        except Exception as e:
            log.warning("prepublication %s failed: %s", key, e)
            failed.append(key)

    rows = []
    for rid, r in fresh.items():
        old = previous.get(rid)
        if old:
            r["first_seen"] = old.get("first_seen") or today
            # Keep hand-entered follow-up fields.
            for f in ("insdc_accessions",):
                r[f] = old.get(f, "") or r[f]
        rows.append(r)
    for rid, old in previous.items():
        if rid in fresh:
            continue
        if old["source_key"] in failed:
            rows.append(old)  # source unreachable this run: keep as is
        else:
            old["listed_at_source"] = "no"
            rows.append(old)
    rows.sort(key=lambda r: (r["source_key"], r["species"], r["assembly_name"]))
    if not rows:
        raise SystemExit("no pre-publication records found; refusing to write an empty table")
    write_tsv(OUT, rows, COLUMNS)
    if failed:
        raise SystemExit(f"pre-publication sources failed: {', '.join(failed)}")
    return rows


if __name__ == "__main__":
    main()
