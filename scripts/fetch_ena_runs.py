"""Fetch Glycine sequencing-run metadata from the ENA Portal API.

ENA mirrors all of INSDC (NCBI SRA, DDBJ DRA, ENA), so this covers SRR/ERR/DRR runs.
Writes data/runs/<category>_runs.tsv for each category in config/sources.yaml.
"""
from __future__ import annotations

import csv
import io
import re

from common import (CONFIG, DATA, extract_pi, first_meaningful, http, load_yaml, log, session,
                    species_from_name, write_tsv)

PORTAL = "https://www.ebi.ac.uk/ena/portal/api"

# Requested from ENA (intersected with what the API currently offers).
ENA_FIELDS = [
    "run_accession", "experiment_accession", "sample_accession", "secondary_sample_accession",
    "study_accession", "secondary_study_accession", "study_title", "tax_id", "scientific_name",
    "instrument_platform", "instrument_model", "library_name", "library_layout", "library_strategy",
    "library_source", "library_selection", "nominal_length", "read_count", "base_count",
    "first_public", "last_updated", "center_name", "experiment_title",
    "sample_alias", "sample_title", "sample_description", "cultivar", "variety", "strain", "isolate",
    "ecotype", "sub_species", "bio_material", "specimen_voucher", "culture_collection",
    "country", "location", "lat", "lon", "collection_date", "tissue_type", "dev_stage",
    "fastq_ftp", "fastq_bytes", "fastq_md5", "submitted_ftp", "submitted_format", "sra_ftp", "sra_bytes",
]

COLUMNS = [
    "run_accession", "bioproject", "study_accession_secondary", "study_title",
    "species", "scientific_name", "tax_id",
    "line_name", "line_name_source", "pi_number", "biosample", "sra_sample", "experiment_accession",
    "cultivar", "variety", "strain", "isolate", "ecotype", "sample_alias", "sample_title",
    "bio_material", "specimen_voucher", "country", "lat", "lon", "collection_date", "tissue_type",
    "library_strategy", "library_source", "library_selection", "library_layout", "library_name",
    "nominal_length", "instrument_platform", "instrument_model", "read_type",
    "read_count", "base_count", "fastq_bytes", "first_public", "last_updated", "center_name",
    "fastq_urls", "fastq_md5", "sra_normalized_url", "sra_ftp", "submitted_ftp", "submitted_format",
    "ena_url", "ncbi_sra_url",
]

# Fields searched (in order) for a germplasm/line name. The first four are explicit
# germplasm fields; the rest are free text and only a fallback.
LINE_FIELDS = ["cultivar", "variety", "strain", "isolate", "ecotype", "bio_material", "sample_title", "sample_alias"]
ACCESSION_LIKE = re.compile(r"^(SAM[NDE][A-Z]?\d+|[SED]RS\d+|[SED]R[RXP]\d+|PRJ[A-Z]+\d+)$")

LONG_READ_PLATFORMS = {"PACBIO_SMRT", "OXFORD_NANOPORE"}


def available_fields(sess) -> set[str]:
    r = http(sess, "GET", f"{PORTAL}/returnFields", params={"result": "read_run", "format": "json"})
    return {f["columnId"] for f in r.json()}


def https_list(v: str) -> str:
    return ";".join(f"https://{u}" if u and not u.startswith(("http", "ftp://")) else u for u in (v or "").split(";") if u)


def to_row(e: dict) -> dict:
    run = e.get("run_accession", "")
    line, line_src = "", ""
    for f in LINE_FIELDS:
        v = first_meaningful(e.get(f))
        if v and not ACCESSION_LIKE.match(v):
            line, line_src = v, f
            break
    pi = extract_pi(e.get("cultivar"), e.get("variety"), e.get("strain"), e.get("isolate"), e.get("ecotype"),
                    e.get("bio_material"), e.get("specimen_voucher"), e.get("culture_collection"),
                    e.get("sample_title"), e.get("sample_alias"), e.get("library_name"), e.get("sample_description"))
    platform = e.get("instrument_platform", "")
    return {
        "run_accession": run,
        "bioproject": e.get("study_accession", ""),
        "study_accession_secondary": e.get("secondary_study_accession", ""),
        "study_title": e.get("study_title", ""),
        "species": species_from_name(e.get("scientific_name", "")),
        "scientific_name": e.get("scientific_name", ""),
        "tax_id": e.get("tax_id", ""),
        "line_name": line,
        "line_name_source": line_src,
        "pi_number": pi,
        "biosample": e.get("sample_accession", ""),
        "sra_sample": e.get("secondary_sample_accession", ""),
        "experiment_accession": e.get("experiment_accession", ""),
        **{k: e.get(k, "") for k in ("cultivar", "variety", "strain", "isolate", "ecotype", "sample_alias",
                                      "sample_title", "bio_material", "specimen_voucher", "country", "lat",
                                      "lon", "collection_date", "tissue_type", "library_strategy",
                                      "library_source", "library_selection", "library_layout", "library_name",
                                      "nominal_length", "instrument_platform", "instrument_model",
                                      "read_count", "base_count", "first_public", "last_updated",
                                      "center_name", "fastq_md5", "submitted_format")},
        "read_type": "long" if platform in LONG_READ_PLATFORMS else ("short" if platform else ""),
        "fastq_bytes": e.get("fastq_bytes", ""),
        "fastq_urls": https_list(e.get("fastq_ftp", "")),
        "sra_normalized_url": f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}" if run[:3] in ("SRR", "ERR", "DRR") else "",
        "sra_ftp": https_list(e.get("sra_ftp", "")),
        "submitted_ftp": https_list(e.get("submitted_ftp", "")),
        "ena_url": f"https://www.ebi.ac.uk/ena/browser/view/{run}",
        "ncbi_sra_url": f"https://trace.ncbi.nlm.nih.gov/Traces/?run={run}",
    }


def search(sess, query: str, fields: list[str]) -> list[dict]:
    data = {"result": "read_run", "query": query, "fields": ",".join(fields), "format": "tsv", "limit": "0"}
    r = http(sess, "POST", f"{PORTAL}/search", data=data, timeout=1800)
    text = r.text
    if not text.strip():
        return []
    return list(csv.DictReader(io.StringIO(text), delimiter="\t"))


def main() -> dict[str, list[dict]]:
    cfg = load_yaml(CONFIG / "sources.yaml")
    taxid = cfg["taxa"]["root_taxid"]
    sess = session()
    avail = available_fields(sess)
    fields = [f for f in ENA_FIELDS if f in avail]
    missing = sorted(set(ENA_FIELDS) - avail)
    if missing:
        log.warning("ENA no longer offers fields: %s", ", ".join(missing))
    out = {}
    for name, cat in cfg["ena_runs"]["categories"].items():
        q = f"tax_tree({taxid}) AND ({cat['query']})"
        log.info("ENA query [%s]: %s", name, q)
        raw = search(sess, q, fields)
        rows = [to_row(e) for e in raw if e.get("run_accession")]
        rows.sort(key=lambda x: (x["bioproject"], x["biosample"], x["run_accession"]))
        if not rows:
            log.warning("ENA returned no rows for %s; keeping the existing table", name)
            continue
        write_tsv(DATA / "runs" / f"{name}_runs.tsv", rows, COLUMNS)
        out[name] = rows
    return out


if __name__ == "__main__":
    main()
