"""Build the derived tables from the fetched source tables.

Inputs : data/assemblies/ncbi_assemblies.tsv, data/assemblies/gwh_assemblies.tsv, data/lis/lis_datasets.tsv, data/runs/*_runs.tsv
Outputs: data/assemblies/assemblies.tsv   unified assembly list (NCBI + LegumeInfo/SoyBase + GWH)
         data/projects/bioprojects.tsv    one row per BioProject
         data/lines/lines.tsv             one row per germplasm line (heuristic grouping)
         data/collections.tsv             row counts for each named collection
         data/catalog.json                machine-readable index of every table
         data/SUMMARY.md                  human-readable overview
"""
from __future__ import annotations

import datetime as dt
import re
from collections import Counter, defaultdict

from common import DATA, ROOT, SCHEMA, load_yaml, log, read_tsv, write_json, write_tsv
import sbdir

ASSEMBLY_COLUMNS = [
    "assembly_id", "source", "species", "line_name", "line_key", "pi_number",
    "assembly_name", "assembly_level", "assembly_status", "release_date",
    "total_sequence_length", "contig_n50", "scaffold_n50", "number_of_chromosomes",
    "sequencing_tech", "annotated", "bioproject", "biosample", "ncbi_accession", "paired_accession",
    "lis_identifier", "publication_doi", "genome_fasta_url", "gff3_url", "protein_fasta_url", "info_url",
]
PROJECT_COLUMNS = [
    "bioproject", "title", "species", "n_runs", "n_genomic_runs", "n_wgs_runs", "n_wgs_samples",
    "n_transcriptomic_runs", "n_other_runs", "genomic_bases", "wgs_bases", "library_strategies", "platforms",
    "n_lines_named", "n_lines_with_pi", "n_assemblies", "assembly_ids", "first_public", "last_public",
    "center_names", "ena_url", "ncbi_url",
]
LINE_COLUMNS = [
    "line_key", "line_name", "pi_number", "species", "other_names", "n_assemblies", "assembly_ids",
    "n_lis_datasets", "n_prepublication_assemblies", "prepublication_ids", "n_wgs_runs", "n_wgs_samples", "wgs_bases", "n_genomic_runs",
    "n_transcriptomic_runs", "bioprojects", "biosamples",
]
EXPLICIT_LINE_FIELDS = {"cultivar", "variety", "strain", "isolate", "ecotype", "bio_material"}
JUNK_LINE = re.compile(r"^(SAM[NDE]|[SED]RS|[SED]R[RXP]|PRJ)|^\d{1,3}$|^(rep|sample|leaf|root|seed|control|mock|wt|wildtype)\d*$", re.I)


def today() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d")


def build_assemblies(ncbi: list[dict], lis: list[dict], aliases: dict, gwh: list[dict] | None = None) -> list[dict]:
    def key(name, pi):
        k = sbdir.norm_key(pi or name)
        return aliases.get(k, k)

    rows = []
    by_genbank = {r["accession"]: r for r in ncbi}
    for r in ncbi:
        rows.append({
            "assembly_id": r["accession"], "source": "NCBI", "species": r["species"],
            "line_name": r["line_name"], "line_key": key(r["line_name"], r["pi_number"]),
            "pi_number": r["pi_number"], "assembly_name": r["assembly_name"],
            "assembly_level": r["assembly_level"], "assembly_status": r["assembly_status"],
            "release_date": r["release_date"], "total_sequence_length": r["total_sequence_length"],
            "contig_n50": r["contig_n50"], "scaffold_n50": r["scaffold_n50"],
            "number_of_chromosomes": r["number_of_chromosomes"], "sequencing_tech": r["sequencing_tech"],
            "annotated": "yes" if r["gff3_url"] else "no", "bioproject": r["bioproject"],
            "biosample": r["biosample"], "ncbi_accession": r["accession"],
            "paired_accession": r["paired_accession"], "lis_identifier": "", "publication_doi": "",
            "genome_fasta_url": r["genome_fasta_url"], "gff3_url": r["gff3_url"],
            "protein_fasta_url": r["protein_fasta_url"], "info_url": r["ncbi_url"],
        })

    # Latest LIS annotation per genome, keyed by "<genotype>.gnmN"
    ann_for: dict[str, dict] = {}
    for a in lis:
        if a["collection_type"] == "annotations" and a["reference_genome"]:
            prev = ann_for.get(a["reference_genome"])
            if prev is None or a["annotation_version"] > prev["annotation_version"]:
                ann_for[a["reference_genome"]] = a

    for g in lis:
        if g["collection_type"] != "genomes":
            continue
        ann = ann_for.get(g["reference_genome"], {})
        gb = (g["genbank_accession"] or "").split(";")[0].strip()
        n = by_genbank.get(gb, {})
        rows.append({
            "assembly_id": f"LIS:{g['identifier']}", "source": "LIS", "species": g["species"],
            "line_name": g["line_name"], "line_key": key(g["line_name"], g["pi_number"]),
            "pi_number": g["pi_number"], "assembly_name": g["identifier"],
            "assembly_level": n.get("assembly_level", ""), "assembly_status": "",
            "release_date": g["dataset_release_date"],
            "total_sequence_length": n.get("total_sequence_length", ""), "contig_n50": n.get("contig_n50", ""),
            "scaffold_n50": n.get("scaffold_n50", ""), "number_of_chromosomes": n.get("number_of_chromosomes", ""),
            "sequencing_tech": n.get("sequencing_tech", ""), "annotated": "yes" if ann.get("gff3_url") else "no",
            "bioproject": g["bioproject"] or n.get("bioproject", ""), "biosample": n.get("biosample", ""),
            "ncbi_accession": gb, "paired_accession": "", "lis_identifier": g["identifier"],
            "publication_doi": g["publication_doi"], "genome_fasta_url": g["genome_fasta_url"],
            "gff3_url": ann.get("gff3_url", ""), "protein_fasta_url": ann.get("protein_fasta_url", ""),
            "info_url": g["collection_url"],
        })
    for g in gwh or []:
        rows.append({
            "assembly_id": g["accession"], "source": "GWH", "species": g["species"],
            "line_name": g["line_name"], "line_key": key(g["line_name"], g["pi_number"]) if (g["line_name"] or g["pi_number"]) else "",
            "pi_number": g["pi_number"], "assembly_name": g["assembly_name"],
            "assembly_level": g["assembly_level"], "assembly_status": "",
            "release_date": g["release_date"], "total_sequence_length": "", "contig_n50": "",
            "scaffold_n50": "", "number_of_chromosomes": "", "sequencing_tech": "",
            "annotated": "yes" if g["gff3_url"] else ("no" if g["metadata_status"] == "full" else ""),
            "bioproject": g["bioproject"], "biosample": g["biosample"], "ncbi_accession": "",
            "paired_accession": "", "lis_identifier": "", "publication_doi": g["publication_doi"],
            "genome_fasta_url": g["genome_fasta_url"], "gff3_url": g["gff3_url"],
            "protein_fasta_url": g["protein_fasta_url"], "info_url": g["gwh_url"],
        })
    rows.sort(key=lambda r: (r["species"], r["line_key"], r["source"], r["assembly_id"]))
    return rows


def build_projects(runs: dict[str, list[dict]], assemblies: list[dict]) -> list[dict]:
    p: dict[str, dict] = defaultdict(lambda: {
        "title": Counter(), "species": Counter(), "n_runs": 0, "n_genomic_runs": 0, "n_wgs_runs": 0,
        "wgs_samples": set(), "n_transcriptomic_runs": 0, "n_other_runs": 0, "genomic_bases": 0,
        "wgs_bases": 0, "strategies": Counter(), "platforms": Counter(), "lines": set(), "pis": set(),
        "assemblies": [], "dates": [], "centers": Counter(),
    })
    for cat, rows in runs.items():
        for r in rows:
            bp = r.get("bioproject") or "(none)"
            d = p[bp]
            d["n_runs"] += 1
            k = f"n_{cat}_runs"
            d[k] = d.get(k, 0) + 1
            if r.get("study_title"):
                d["title"][r["study_title"]] += 1
            d["species"][r.get("species", "")] += 1
            d["strategies"][r.get("library_strategy", "")] += 1
            d["platforms"][r.get("instrument_platform", "")] += 1
            if r.get("center_name"):
                d["centers"][r["center_name"]] += 1
            if r.get("first_public"):
                d["dates"].append(r["first_public"])
            bases = int(r["base_count"]) if (r.get("base_count") or "").isdigit() else 0
            if cat == "genomic":
                d["genomic_bases"] += bases
                if r.get("library_strategy") == "WGS":
                    d["n_wgs_runs"] += 1
                    d["wgs_bases"] += bases
                    d["wgs_samples"].add(r.get("biosample"))
            if r.get("line_name_source") in EXPLICIT_LINE_FIELDS:
                d["lines"].add(sbdir.norm_key(r["line_name"]))
            if r.get("pi_number"):
                d["pis"].add(r["pi_number"])
    for a in assemblies:
        if a["source"] == "NCBI" and a["bioproject"]:
            d = p[a["bioproject"]]
            d["assemblies"].append(a["assembly_id"])
            d["species"][a["species"]] += 1
    ncbi_titles = {}
    for r in read_tsv(DATA / "assemblies" / "ncbi_assemblies.tsv"):
        if r.get("bioproject") and r.get("bioproject_title"):
            ncbi_titles[r["bioproject"]] = r["bioproject_title"]

    out = []
    for bp, d in p.items():
        title = d["title"].most_common(1)[0][0] if d["title"] else ncbi_titles.get(bp, "")
        dates = sorted(d["dates"])
        out.append({
            "bioproject": bp, "title": title,
            "species": ";".join(s for s, _ in d["species"].most_common() if s),
            "n_runs": d["n_runs"], "n_genomic_runs": d["n_genomic_runs"], "n_wgs_runs": d["n_wgs_runs"],
            "n_wgs_samples": len(d["wgs_samples"] - {"", None}),
            "n_transcriptomic_runs": d["n_transcriptomic_runs"], "n_other_runs": d["n_other_runs"],
            "genomic_bases": d["genomic_bases"], "wgs_bases": d["wgs_bases"],
            "library_strategies": ";".join(f"{k}:{v}" for k, v in d["strategies"].most_common() if k),
            "platforms": ";".join(f"{k}:{v}" for k, v in d["platforms"].most_common() if k),
            "n_lines_named": len(d["lines"] - {""}), "n_lines_with_pi": len(d["pis"]),
            "n_assemblies": len(d["assemblies"]), "assembly_ids": ";".join(sorted(d["assemblies"])),
            "first_public": dates[0] if dates else "", "last_public": dates[-1] if dates else "",
            "center_names": ";".join(c for c, _ in d["centers"].most_common(3)),
            "ena_url": f"https://www.ebi.ac.uk/ena/browser/view/{bp}" if bp.startswith("PRJ") else "",
            "ncbi_url": f"https://www.ncbi.nlm.nih.gov/bioproject/{bp}" if bp.startswith("PRJ") else "",
        })
    out.sort(key=lambda r: (-r["n_wgs_samples"], -r["n_runs"], r["bioproject"]))
    return out


def build_lines(assemblies, lis, runs, aliases, prepub=()) -> list[dict]:
    L: dict[str, dict] = defaultdict(lambda: {
        "names": Counter(), "pi": Counter(), "species": Counter(), "assemblies": set(), "lis": set(), "prepub": set(),
        "wgs_runs": 0, "wgs_samples": set(), "wgs_bases": 0, "genomic_runs": 0, "tx_runs": 0,
        "bioprojects": set(), "biosamples": set(),
    })

    def keyfor(name, pi):
        if pi:
            k = sbdir.norm_key(pi)
        elif name and not JUNK_LINE.search(name.strip()):
            k = sbdir.norm_key(name)
        else:
            return ""
        k = aliases.get(k, k)
        return k if len(k) >= 2 else ""

    for a in assemblies:
        k = keyfor(a["line_name"], a["pi_number"])
        if not k:
            continue
        d = L[k]
        d["names"][a["line_name"]] += 1
        if a["pi_number"]:
            d["pi"][a["pi_number"]] += 1
        d["species"][a["species"]] += 1
        d["assemblies"].add(a["assembly_id"])
        if a["bioproject"]:
            d["bioprojects"].add(a["bioproject"])
    for g in lis:
        if g["collection_type"] not in ("genomes", "annotations"):
            continue
        k = keyfor(g["line_name"], g["pi_number"])
        if k:
            L[k]["lis"].add(g["identifier"])
    for p in prepub:
        k = keyfor(p["line_name"], p["pi_number"])
        if not k:
            continue
        d = L[k]
        d["names"][p["line_name"]] += 1
        if p["pi_number"]:
            d["pi"][p["pi_number"]] += 1
        d["species"][p["species"]] += 1
        d["prepub"].add(p["record_id"])
    for cat in ("genomic", "transcriptomic"):
        for r in runs.get(cat, []):
            explicit = r.get("line_name_source") in EXPLICIT_LINE_FIELDS
            k = keyfor(r["line_name"] if explicit else "", r.get("pi_number", ""))
            if not k:
                continue
            d = L[k]
            if explicit:
                d["names"][r["line_name"]] += 1
            if r.get("pi_number"):
                d["pi"][r["pi_number"]] += 1
            d["species"][r.get("species", "")] += 1
            if r.get("bioproject"):
                d["bioprojects"].add(r["bioproject"])
            if r.get("biosample"):
                d["biosamples"].add(r["biosample"])
            if cat == "genomic":
                d["genomic_runs"] += 1
                if r.get("library_strategy") == "WGS":
                    d["wgs_runs"] += 1
                    d["wgs_samples"].add(r.get("biosample"))
                    if (r.get("base_count") or "").isdigit():
                        d["wgs_bases"] += int(r["base_count"])
            else:
                d["tx_runs"] += 1

    out = []
    for k, d in L.items():
        names = [n for n, _ in d["names"].most_common()]
        pi = d["pi"].most_common(1)[0][0] if d["pi"] else ""
        out.append({
            "line_key": k, "line_name": names[0] if names else pi, "pi_number": pi,
            "species": d["species"].most_common(1)[0][0] if d["species"] else "",
            "other_names": ";".join(names[1:6]),
            "n_assemblies": len(d["assemblies"]), "assembly_ids": ";".join(sorted(d["assemblies"])),
            "n_lis_datasets": len(d["lis"]), "n_prepublication_assemblies": len(d["prepub"]),
            "prepublication_ids": ";".join(sorted(d["prepub"])), "n_wgs_runs": d["wgs_runs"],
            "n_wgs_samples": len(d["wgs_samples"] - {"", None}), "wgs_bases": d["wgs_bases"],
            "n_genomic_runs": d["genomic_runs"], "n_transcriptomic_runs": d["tx_runs"],
            "bioprojects": ";".join(sorted(d["bioprojects"])),
            "biosamples": ";".join(sorted(d["biosamples"])[:50]),
        })
    out.sort(key=lambda r: (-int(r["n_assemblies"]), -int(r["n_wgs_runs"]), r["line_key"]))
    return out


def summary_md(stats: dict, assemblies, projects, collections, prepub=()) -> str:
    lines = [
        "# Directory summary",
        "",
        f"_Auto-generated by `scripts/build_indexes.py` on {stats['generated']}. Do not edit by hand._",
        "",
        "## Counts",
        "",
        "| Table | Rows |",
        "|---|---:|",
    ]
    for t, n in stats["tables"].items():
        lines.append(f"| `{t}` | {n:,} |")
    lines += ["", "## Assemblies by species and source", "", "| Species | NCBI | LIS/SoyBase | GWH |", "|---|---:|---:|---:|"]
    by = defaultdict(Counter)
    for a in assemblies:
        if a["source"] == "NCBI" and a["assembly_status"] != "current":
            continue
        by[a["species"]][a["source"]] += 1
    for sp in sorted(by):
        lines.append(f"| {sp} | {by[sp]['NCBI']} | {by[sp]['LIS']} | {by[sp]['GWH']} |")
    lines += ["", "NCBI counts are current GenBank + RefSeq records (a GCA/GCF pair counts twice).", ""]
    if prepub:
        lines += ["## Pre-publication assemblies (restricted use)", "",
                  "Released before publication under the providers' own data-use policies. They are NOT in INSDC "
                  "and are listed separately in `data/prepublication/prepublication_assemblies.tsv`. Read each "
                  "row's `policy_summary` and `requested_attribution` before using them; download only from the "
                  "provider's landing page.", "",
                  "| Source | Species | Assemblies | Landing page | Policy |", "|---|---|---:|---|---|"]
        grp = defaultdict(Counter)
        meta = {}
        for p in prepub:
            if p.get("listed_at_source") == "no":
                continue
            grp[p["source_key"]][p["species"]] += 1
            meta[p["source_key"]] = p
        for key in sorted(grp):
            m = meta[key]
            for sp, n in sorted(grp[key].items()):
                lines.append(f"| {m['lab']}, {m['institution']} | {sp} | {n} | [link]({m['landing_page_url']}) | {m['policy_name']} |")
        lines.append("")
    lines += ["## Largest resequencing BioProjects (by WGS samples)", "",
              "| BioProject | WGS samples | WGS runs | Lines w/ PI | Species | Title |", "|---|---:|---:|---:|---|---|"]
    for p in projects[:40]:
        if not p["n_wgs_samples"]:
            break
        title = (p["title"] or "")[:90].replace("|", "/")
        lines.append(f"| [{p['bioproject']}]({p['ena_url']}) | {p['n_wgs_samples']} | {p['n_wgs_runs']} | "
                     f"{p['n_lines_with_pi']} | {p['species']} | {title} |")
    lines += ["", "## Named collections", "", "| Collection | Table | Rows | Description |", "|---|---|---:|---|"]
    for c in collections:
        lines.append(f"| `{c['collection']}` | {c['table']} | {c['rows']} | {c['description']} |")
    lines.append("")
    return "\n".join(lines)


def main() -> None:
    aliases = sbdir.load_aliases()
    ncbi = read_tsv(DATA / "assemblies" / "ncbi_assemblies.tsv")
    lis = read_tsv(DATA / "lis" / "lis_datasets.tsv")
    gwh = read_tsv(DATA / "assemblies" / "gwh_assemblies.tsv")
    cfg = load_yaml(ROOT / "config" / "sources.yaml")
    runs = {c: read_tsv(DATA / "runs" / f"{c}_runs.tsv") for c in cfg["ena_runs"]["categories"]}

    assemblies = build_assemblies(ncbi, lis, aliases, gwh)
    write_tsv(DATA / "assemblies" / "assemblies.tsv", assemblies, ASSEMBLY_COLUMNS)
    projects = build_projects(runs, assemblies)
    write_tsv(DATA / "projects" / "bioprojects.tsv", projects, PROJECT_COLUMNS)
    prepub = read_tsv(DATA / "prepublication" / "prepublication_assemblies.tsv")
    lines = build_lines(assemblies, lis, runs, aliases, prepub)
    write_tsv(DATA / "lines" / "lines.tsv", lines, LINE_COLUMNS)

    colls = []
    for name, c in sbdir.load_collections().items():
        n = len(sbdir.apply_filter(sbdir.load(c["table"]), c.get("filter", {})))
        colls.append({"collection": name, "table": c["table"], "rows": n, "description": c.get("description", "")})
    write_tsv(DATA / "collections.tsv", colls, ["collection", "table", "rows", "description"])

    schemas = load_yaml(SCHEMA / "tables.yaml")["tables"]
    tables = {}
    for t, path in sbdir.TABLES.items():
        rows = sbdir.load(t)
        tables[t] = {
            "path": str(path.relative_to(ROOT)),
            "rows": len(rows),
            "primary_key": sbdir.ID_COLUMN.get(t),
            "url_columns": sbdir.URL_COLUMNS.get(t, []),
            "description": schemas.get(t, {}).get("description", ""),
            "columns": list(rows[0].keys()) if rows else [],
        }
    stats = {"generated": today(), "tables": {t: v["rows"] for t, v in tables.items()}}
    tables["prepublication_assemblies"]["notice"] = (
        "PRE-PUBLICATION data released under the providers' own data-use policies (Toronto agreement). "
        "Not formally published; read policy_summary and requested_attribution on each row before use.")
    write_json(DATA / "catalog.json", {
        "name": "soybean_assembly_directory",
        "description": "Directory of Glycine (soybean and relatives) genome assemblies and sequencing runs with download URLs.",
        "generated": stats["generated"],
        "schema": "schema/tables.yaml",
        "collections": "config/collections.yaml",
        "sources": {
            "ncbi_datasets": "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/3846/dataset_report",
            "ena_portal": "https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=tax_tree(3846)",
            "lis_datastore": "https://data.legumeinfo.org/Glycine/",
            "prepublication": "config/prepublication.yaml",
            "gwh": "https://ngdc.cncb.ac.cn/gwh/api/public/genome/<id> (ids in config/sources.yaml)",
        },
        "tables": tables,
    })
    (DATA / "SUMMARY.md").write_text(summary_md(stats, assemblies, projects, colls, prepub), encoding="utf-8")
    log.info("indexes built: %s", stats["tables"])


if __name__ == "__main__":
    main()
