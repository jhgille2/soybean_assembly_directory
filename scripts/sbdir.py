#!/usr/bin/env python3
"""Query the soybean assembly directory from the command line.

Only needs the Python standard library plus PyYAML (for named collections).

Examples
--------
  # list tables and named collections
  python scripts/sbdir.py tables
  python scripts/sbdir.py collections

  # all rows of a named collection (TSV to stdout)
  python scripts/sbdir.py collection gsoja_assemblies

  # filter any table: exact matches, regex (~), numeric (>=, <=)
  python scripts/sbdir.py query genomic_runs bioproject=PRJNA555366 library_strategy=WGS
  python scripts/sbdir.py query assemblies "species~soja" "contig_n50>=1000000"

  # download manifest (one URL per line, or url<TAB>md5<TAB>run<TAB>line ...)
  python scripts/sbdir.py manifest genomic_runs bioproject=PRJNA555366 --format urls > urls.txt
  python scripts/sbdir.py manifest assemblies --collection all_chromosome_level_assemblies

  # everything known about one line (cultivar name or PI number)
  python scripts/sbdir.py line "Williams 82"
  python scripts/sbdir.py line "PI 468916"

  # restrict any command to a list of lines (one name or PI per line in a file)
  python scripts/sbdir.py manifest genomic_runs library_strategy=WGS --lines my_panel.txt
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
csv.field_size_limit(min(sys.maxsize, 2**31 - 1))

TABLES = {
    "assemblies": DATA / "assemblies" / "assemblies.tsv",
    "ncbi_assemblies": DATA / "assemblies" / "ncbi_assemblies.tsv",
    "gwh_assemblies": DATA / "assemblies" / "gwh_assemblies.tsv",
    "lis_datasets": DATA / "lis" / "lis_datasets.tsv",
    "genomic_runs": DATA / "runs" / "genomic_runs.tsv",
    "transcriptomic_runs": DATA / "runs" / "transcriptomic_runs.tsv",
    "other_runs": DATA / "runs" / "other_runs.tsv",
    "bioprojects": DATA / "projects" / "bioprojects.tsv",
    "lines": DATA / "lines" / "lines.tsv",
    "prepublication_assemblies": DATA / "prepublication" / "prepublication_assemblies.tsv",
}

# Which column(s) hold downloadable URLs for each table, and the matching checksum column.
URL_COLUMNS = {
    "assemblies": ["genome_fasta_url", "gff3_url", "protein_fasta_url"],
    "ncbi_assemblies": ["genome_fasta_url", "gff3_url", "protein_fasta_url"],
    "gwh_assemblies": ["genome_fasta_url", "gff3_url", "protein_fasta_url", "cds_fasta_url"],
    "lis_datasets": ["genome_fasta_url", "gff3_url", "protein_fasta_url", "cds_fasta_url", "vcf_urls"],
    "genomic_runs": ["fastq_urls"],
    "transcriptomic_runs": ["fastq_urls"],
    "other_runs": ["fastq_urls"],
}
ID_COLUMN = {
    "assemblies": "assembly_id", "ncbi_assemblies": "accession", "gwh_assemblies": "accession", "lis_datasets": "identifier",
    "genomic_runs": "run_accession", "transcriptomic_runs": "run_accession", "other_runs": "run_accession",
    "bioprojects": "bioproject", "lines": "line_key", "prepublication_assemblies": "record_id",
}


# ---------------------------------------------------------------------------
# Loading and filtering
# ---------------------------------------------------------------------------

def load(table: str) -> list[dict]:
    path = TABLES.get(table)
    if path is None:
        sys.exit(f"unknown table {table!r}; choose from {', '.join(TABLES)}")
    if not path.exists():
        return []
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def match_value(value: str, cond) -> bool:
    value = value or ""
    if isinstance(cond, dict):
        ok = True
        if "regex" in cond:
            ok &= re.search(cond["regex"], value, re.I) is not None
        if "min" in cond:
            n = _num(value)
            ok &= n is not None and n >= float(cond["min"])
        if "max" in cond:
            n = _num(value)
            ok &= n is not None and n <= float(cond["max"])
        if "nonempty" in cond:
            ok &= bool(value.strip()) == bool(cond["nonempty"])
        return ok
    if isinstance(cond, list):
        return any(match_value(value, c) for c in cond)
    return value.strip().lower() == str(cond).strip().lower()


def apply_filter(rows: list[dict], flt: dict) -> list[dict]:
    if not flt:
        return rows
    return [r for r in rows if all(match_value(r.get(col, ""), cond) for col, cond in flt.items())]


def parse_conditions(exprs: list[str]) -> dict:
    """'col=v' exact, 'col~regex', 'col>=n', 'col<=n', 'col!=' (non-empty). Repeated cols are ANDed."""
    flt: dict = {}
    for e in exprs:
        m = re.match(r"^([A-Za-z0-9_]+)\s*(>=|<=|!=|=|~)\s*(.*)$", e)
        if not m:
            sys.exit(f"cannot parse condition {e!r}")
        col, op, val = m.groups()
        cond = {"=": val, "~": {"regex": val}, ">=": {"min": val}, "<=": {"max": val}, "!=": {"nonempty": True}}[op]
        if col in flt:
            prev = flt[col]
            merged = dict(prev) if isinstance(prev, dict) else {"regex": f"^{re.escape(prev)}$"}
            merged.update(cond if isinstance(cond, dict) else {"regex": f"^{re.escape(cond)}$"})
            flt[col] = merged
        else:
            flt[col] = cond
    return flt


def load_collections() -> dict:
    import yaml
    with open(ROOT / "config" / "collections.yaml", encoding="utf-8") as fh:
        return (yaml.safe_load(fh) or {}).get("collections", {})


def resolve_collection(name: str) -> tuple[str, list[dict]]:
    cols = load_collections()
    if name not in cols:
        sys.exit(f"unknown collection {name!r}; see config/collections.yaml")
    c = cols[name]
    return c["table"], apply_filter(load(c["table"]), c.get("filter", {}))


def norm_key(name: str) -> str:
    m = re.search(r"(?<![A-Za-z0-9])P\.?I\.?[\s_\-:.]*(\d{5,6})(?:[\s_\-]?([A-Da-d])(?![A-Za-z0-9]))?", name or "", re.I)
    if m:
        return f"PI{m.group(1)}{(m.group(2) or '').upper()}"
    return re.sub(r"[^A-Z0-9]", "", (name or "").upper())


def restrict_to_lines(rows: list[dict], names: list[str]) -> list[dict]:
    aliases = load_aliases()
    keys = {aliases.get(norm_key(n), norm_key(n)) for n in names if n.strip()}

    def row_keys(r):
        ks = set()
        for c in ("line_key", "pi_number", "line_name", "cultivar", "variety", "strain", "isolate"):
            if r.get(c):
                k = norm_key(r[c])
                ks.add(aliases.get(k, k))
        return ks

    return [r for r in rows if row_keys(r) & keys]


def load_aliases() -> dict:
    path = ROOT / "config" / "line_aliases.yaml"
    if not path.exists():
        return {}
    import yaml
    with open(path, encoding="utf-8") as fh:
        raw = (yaml.safe_load(fh) or {}).get("aliases", {}) or {}
    out = {}
    for canonical, alts in raw.items():
        ck = norm_key(canonical)
        for a in [canonical, *(alts or [])]:
            out[norm_key(str(a))] = ck
    return out


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------

def emit(rows: list[dict], fmt: str, columns: list[str] | None = None) -> None:
    if not rows:
        print("(no rows)", file=sys.stderr)
        return
    cols = columns or list(rows[0].keys())
    if fmt == "json":
        json.dump([{c: r.get(c, "") for c in cols} for r in rows], sys.stdout, indent=1)
        print()
    elif fmt == "jsonl":
        for r in rows:
            print(json.dumps({c: r.get(c, "") for c in cols}))
    else:
        w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([r.get(c, "") for c in cols])
    print(f"# {len(rows)} rows", file=sys.stderr)


def manifest(table: str, rows: list[dict], fmt: str, url_cols: list[str] | None) -> None:
    if table == "prepublication_assemblies" and not url_cols:
        sys.exit("pre-publication assemblies have no direct file links: download them from landing_page_url, "
                 "where the provider's data-use policy must be accepted (see policy_summary).")
    url_cols = url_cols or URL_COLUMNS.get(table)
    if not url_cols:
        sys.exit(f"table {table!r} has no URL columns")
    idc = ID_COLUMN.get(table, "")
    n = 0
    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    if fmt == "tsv":
        w.writerow(["id", "line_name", "species", "bioproject", "url_type", "url", "md5"])
    for r in rows:
        md5s = (r.get("fastq_md5") or "").split(";")
        for col in url_cols:
            urls = [u for u in (r.get(col) or "").split(";") if u]
            for i, u in enumerate(urls):
                md5 = md5s[i] if col == "fastq_urls" and i < len(md5s) else ""
                n += 1
                if fmt == "urls":
                    print(u)
                else:
                    w.writerow([r.get(idc, ""), r.get("line_name", ""), r.get("species", ""),
                                r.get("bioproject", ""), col, u, md5])
    print(f"# {n} URLs from {len(rows)} rows", file=sys.stderr)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    sub.add_parser("tables", help="list tables with row counts and columns")
    sub.add_parser("collections", help="list named collections")

    for name in ("query", "manifest"):
        p = sub.add_parser(name)
        p.add_argument("table")
        p.add_argument("conditions", nargs="*", help="col=value, col~regex, col>=n, col<=n, col!= (non-empty)")
        p.add_argument("--collection", help="start from a named collection instead of the whole table")
        p.add_argument("--lines", help="file with one line name / PI number per line to restrict to")
        if name == "query":
            p.add_argument("--columns", help="comma-separated columns to output")
            p.add_argument("--format", choices=["tsv", "json", "jsonl"], default="tsv")
        else:
            p.add_argument("--format", choices=["tsv", "urls"], default="tsv")
            p.add_argument("--url-columns", help="comma-separated URL columns (default: table's main files)")

    p = sub.add_parser("collection", help="rows of a named collection")
    p.add_argument("name")
    p.add_argument("--columns")
    p.add_argument("--format", choices=["tsv", "json", "jsonl"], default="tsv")

    p = sub.add_parser("line", help="everything known about one line (name or PI)")
    p.add_argument("name")
    p.add_argument("--format", choices=["tsv", "json", "jsonl"], default="tsv")

    a = ap.parse_args(argv)

    if a.cmd == "tables":
        for t, path in TABLES.items():
            rows = load(t)
            cols = list(rows[0].keys()) if rows else []
            print(f"{t}\t{len(rows)} rows\t{path.relative_to(ROOT)}\t{','.join(cols)}")
        return
    if a.cmd == "collections":
        for n, c in load_collections().items():
            print(f"{n}\t{c['table']}\t{c.get('description', '')}")
        return
    if a.cmd == "collection":
        table, rows = resolve_collection(a.name)
        emit(rows, a.format, a.columns.split(",") if a.columns else None)
        return
    if a.cmd == "line":
        key = load_aliases().get(norm_key(a.name), norm_key(a.name))
        out = []
        for t in ("lines", "assemblies", "prepublication_assemblies", "lis_datasets", "genomic_runs", "transcriptomic_runs"):
            for r in restrict_to_lines(load(t), [a.name]):
                out.append({"table": t, "id": r.get(ID_COLUMN[t], ""), "line_name": r.get("line_name", ""),
                            "pi_number": r.get("pi_number", ""), "species": r.get("species", ""),
                            "bioproject": r.get("bioproject", ""),
                            "detail": r.get("library_strategy") or r.get("assembly_level") or r.get("collection_type")
                                      or r.get("release_status") or "",
                            "url": r.get("genome_fasta_url") or r.get("fastq_urls") or r.get("gff3_url")
                                   or r.get("landing_page_url") or ""})
        print(f"# key {key}", file=sys.stderr)
        emit(out, a.format)
        return

    # query / manifest
    if a.collection:
        table, rows = resolve_collection(a.collection)
        if table != a.table:
            sys.exit(f"collection {a.collection!r} is over table {table!r}, not {a.table!r}")
    else:
        table, rows = a.table, load(a.table)
    rows = apply_filter(rows, parse_conditions(a.conditions))
    if a.lines:
        with open(a.lines, encoding="utf-8") as fh:
            rows = restrict_to_lines(rows, [l.strip() for l in fh if l.strip() and not l.startswith("#")])
    if a.cmd == "query":
        emit(rows, a.format, a.columns.split(",") if a.columns else None)
    else:
        manifest(table, rows, a.format, a.url_columns.split(",") if a.url_columns else None)


if __name__ == "__main__":
    main()
