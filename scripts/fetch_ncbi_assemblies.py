"""Fetch Glycine genome assemblies from the NCBI Datasets v2 API.

Writes data/assemblies/ncbi_assemblies.tsv (one row per GenBank/RefSeq assembly accession).
Set NCBI_API_KEY to raise the rate limit (optional).
"""
from __future__ import annotations

import os
import re
import time

from common import CONFIG, DATA, http, load_yaml, log, session, species_from_name, extract_pi, first_meaningful, write_tsv

API = "https://api.ncbi.nlm.nih.gov/datasets/v2"

COLUMNS = [
    "accession", "paired_accession", "source_database", "assembly_name", "assembly_status",
    "species", "organism_name", "tax_id", "line_name", "pi_number", "infraspecific_type",
    "assembly_level", "assembly_type", "refseq_category", "release_date", "submitter",
    "sequencing_tech", "assembly_method", "genome_coverage",
    "total_sequence_length", "total_ungapped_length", "number_of_chromosomes", "number_of_contigs",
    "contig_n50", "number_of_scaffolds", "scaffold_n50", "gc_percent",
    "annotation_name", "annotation_provider", "protein_coding_genes",
    "bioproject", "bioproject_title", "biosample", "biosample_title", "biosample_attributes",
    "wgs_project", "ftp_dir", "genome_fasta_url", "gff3_url", "protein_fasta_url",
    "datasets_download_url", "ncbi_url",
]


def ftp_dir(accession: str, assembly_name: str) -> str:
    m = re.match(r"(GC[AF])_(\d{3})(\d{3})(\d{3})\.\d+$", accession)
    if not m:
        return ""
    safe = re.sub(r"[^A-Za-z0-9._-]", "_", assembly_name or "")
    base = f"{accession}_{safe}"
    return f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{m.group(1)}/{m.group(2)}/{m.group(3)}/{m.group(4)}/{base}/"


def parse_report(r: dict) -> dict:
    org = r.get("organism", {}) or {}
    info = r.get("assembly_info", {}) or {}
    stats = r.get("assembly_stats", {}) or {}
    ann = r.get("annotation_info", {}) or {}
    bs = info.get("biosample", {}) or {}
    wgs = r.get("wgs_info", {}) or {}
    infra = org.get("infraspecific_names", {}) or {}
    attrs = {a.get("name"): a.get("value") for a in bs.get("attributes", []) or [] if a.get("name")}

    acc = r.get("accession", "")
    name = info.get("assembly_name", "")
    infra_type, infra_val = "", ""
    for k in ("cultivar", "strain", "isolate", "ecotype", "breed"):
        if infra.get(k):
            infra_type, infra_val = k, infra[k]
            break
    line = first_meaningful(
        infra_val, attrs.get("cultivar"), attrs.get("strain"), attrs.get("isolate"),
        attrs.get("ecotype"), attrs.get("variety"), attrs.get("genotype"), attrs.get("sample_name"),
    )
    pi = extract_pi(line, *(v for v in attrs.values() if isinstance(v, str)), (bs.get("description") or {}).get("title", ""))

    projects = []
    for lin in info.get("bioproject_lineage", []) or []:
        for bp in lin.get("bioprojects", []) or []:
            projects.append(bp)
    bp_acc = info.get("bioproject_accession", "") or (projects[0]["accession"] if projects else "")
    bp_title = next((p.get("title", "") for p in projects if p.get("accession") == bp_acc), "")

    d = ftp_dir(acc, name)
    base = d.rstrip("/").rsplit("/", 1)[-1] if d else ""
    annotated = bool(ann)
    return {
        "accession": acc,
        "paired_accession": r.get("paired_accession", ""),
        "source_database": (r.get("source_database", "") or "").replace("SOURCE_DATABASE_", ""),
        "assembly_name": name,
        "assembly_status": info.get("assembly_status", ""),
        "species": species_from_name(org.get("organism_name", "")),
        "organism_name": org.get("organism_name", ""),
        "tax_id": org.get("tax_id", ""),
        "line_name": line,
        "pi_number": pi,
        "infraspecific_type": infra_type,
        "assembly_level": info.get("assembly_level", ""),
        "assembly_type": info.get("assembly_type", ""),
        "refseq_category": info.get("refseq_category", ""),
        "release_date": info.get("release_date", ""),
        "submitter": info.get("submitter", ""),
        "sequencing_tech": info.get("sequencing_tech", ""),
        "assembly_method": info.get("assembly_method", ""),
        "genome_coverage": stats.get("genome_coverage", ""),
        "total_sequence_length": stats.get("total_sequence_length", ""),
        "total_ungapped_length": stats.get("total_ungapped_length", ""),
        "number_of_chromosomes": stats.get("total_number_of_chromosomes", ""),
        "number_of_contigs": stats.get("number_of_contigs", ""),
        "contig_n50": stats.get("contig_n50", ""),
        "number_of_scaffolds": stats.get("number_of_scaffolds", ""),
        "scaffold_n50": stats.get("scaffold_n50", ""),
        "gc_percent": stats.get("gc_percent", ""),
        "annotation_name": ann.get("name", ""),
        "annotation_provider": ann.get("provider", ""),
        "protein_coding_genes": ((ann.get("stats") or {}).get("gene_counts") or {}).get("protein_coding", ""),
        "bioproject": bp_acc,
        "bioproject_title": bp_title,
        "biosample": bs.get("accession", ""),
        "biosample_title": (bs.get("description") or {}).get("title", ""),
        "biosample_attributes": attrs,
        "wgs_project": wgs.get("wgs_project_accession", ""),
        "ftp_dir": d,
        "genome_fasta_url": f"{d}{base}_genomic.fna.gz" if d else "",
        "gff3_url": f"{d}{base}_genomic.gff.gz" if d and annotated else "",
        "protein_fasta_url": f"{d}{base}_protein.faa.gz" if d and annotated else "",
        "datasets_download_url": f"{API}/genome/accession/{acc}/download?include_annotation_type=GENOME_FASTA,GENOME_GFF,PROT_FASTA,CDS_FASTA",
        "ncbi_url": f"https://www.ncbi.nlm.nih.gov/datasets/genome/{acc}/",
    }


def fetch_reports(taxid: int, version: str, page_size: int) -> list[dict]:
    sess = session()
    key = os.environ.get("NCBI_API_KEY")
    if key:
        sess.headers["api-key"] = key
    reports, token = [], None
    while True:
        params = {"page_size": page_size, "filters.assembly_version": version}
        if token:
            params["page_token"] = token
        r = http(sess, "GET", f"{API}/genome/taxon/{taxid}/dataset_report", params=params)
        d = r.json()
        reports.extend(d.get("reports", []) or [])
        token = d.get("next_page_token")
        log.info("NCBI: %d / %s reports", len(reports), d.get("total_count"))
        if not token:
            break
        time.sleep(0.4)
    return reports


def main() -> list[dict]:
    cfg = load_yaml(CONFIG / "sources.yaml")
    c = cfg["ncbi_assemblies"]
    reports = fetch_reports(cfg["taxa"]["root_taxid"], c.get("assembly_version", "current"), c.get("page_size", 1000))
    rows, seen = [], set()
    for rep in reports:
        row = parse_report(rep)
        if row["accession"] and row["accession"] not in seen:
            seen.add(row["accession"])
            rows.append(row)
    rows.sort(key=lambda x: (x["species"], x["line_name"].lower(), x["accession"]))
    if not rows:
        raise SystemExit("NCBI returned no assemblies; refusing to overwrite the existing table")
    write_tsv(DATA / "assemblies" / "ncbi_assemblies.tsv", rows, COLUMNS)
    return rows


if __name__ == "__main__":
    main()
