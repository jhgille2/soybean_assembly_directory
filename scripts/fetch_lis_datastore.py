"""Crawl the LegumeInfo / SoyBase Data Store for Glycine collections.

Directory layout: /Glycine/<species>/<collection_type>/<collection>/ with a
README.<collection>.yml describing each collection. Writes
data/lis/lis_datasets.tsv (one row per collection, any type).
"""
from __future__ import annotations

import html
import re
import time
from urllib.parse import urljoin

import yaml

from common import CONFIG, DATA, extract_pi, http, load_yaml, log, session, write_tsv

COLUMNS = [
    "identifier", "collection_type", "species", "species_dir", "line_name", "pi_number",
    "assembly_version", "annotation_version", "reference_genome", "synopsis", "description",
    "genbank_accession", "bioproject", "sraproject", "source", "dataset_doi",
    "publication_doi", "publication_title", "dataset_release_date",
    "collection_url", "readme_url", "genome_fasta_url", "gff3_url", "protein_fasta_url",
    "cds_fasta_url", "vcf_urls", "file_count", "files",
]

SKIP_TYPES = {"about_this_collection"}
LINK_RE = re.compile(r'<td class="fb-n"><a href="([^"]+)">')


def list_dir(sess, url: str) -> list[str]:
    r = http(sess, "GET", url, timeout=120)
    out = []
    for href in LINK_RE.findall(r.text):
        href = html.unescape(href)
        if href in ("..", "../") or href.startswith("?"):
            continue
        out.append(urljoin(url, href))
    return out


def pick(files: list[str], *patterns: str) -> str:
    for p in patterns:
        for f in files:
            if re.search(p, f.rsplit("/", 1)[-1]):
                return f
    return ""


def as_text(v) -> str:
    if v is None:
        return ""
    if isinstance(v, list):
        return ";".join(str(x) for x in v if x is not None)
    return str(v)


def parse_collection(sess, ctype: str, species_dir: str, coll_url: str, delay: float) -> dict:
    name = coll_url.rstrip("/").rsplit("/", 1)[-1]
    files = list_dir(sess, coll_url)
    time.sleep(delay)
    readme_url = pick(files, r"^README\..*\.ya?ml$")
    meta: dict = {}
    if readme_url:
        try:
            meta = yaml.safe_load(http(sess, "GET", readme_url, timeout=120).text) or {}
            if not isinstance(meta, dict):
                meta = {}
        except Exception as e:  # malformed README should not stop the crawl
            log.warning("LIS: could not parse %s: %s", readme_url, e)
        time.sleep(delay)
    genotype = as_text(meta.get("genotype"))
    gnm = re.search(r"\.(gnm\d+)", name)
    ann = re.search(r"\.(ann\d+)", name)
    data_files = [f for f in files if not f.endswith("/")]
    sci = as_text(meta.get("scientific_name")) or (
        "Glycine (genus-wide)" if species_dir == "GENUS" else f"Glycine {species_dir}")
    per_line = ctype in ("genomes", "annotations")
    ref = re.match(r"^(.+?\.gnm\d+)", name)
    return {
        "identifier": meta.get("identifier") or name,
        "collection_type": ctype,
        "species": sci,
        "species_dir": species_dir,
        "line_name": (genotype or name.split(".")[0]) if per_line else "",
        "pi_number": extract_pi(genotype, name) if per_line else "",
        "assembly_version": gnm.group(1) if gnm else "",
        "annotation_version": ann.group(1) if ann else "",
        "reference_genome": ref.group(1) if ref else "",
        "synopsis": as_text(meta.get("synopsis")),
        "description": as_text(meta.get("description"))[:1000],
        "genbank_accession": as_text(meta.get("genbank_accession")),
        "bioproject": as_text(meta.get("bioproject")),
        "sraproject": as_text(meta.get("sraproject")),
        "source": as_text(meta.get("source")),
        "dataset_doi": as_text(meta.get("dataset_doi")),
        "publication_doi": as_text(meta.get("publication_doi")),
        "publication_title": as_text(meta.get("publication_title")),
        "dataset_release_date": as_text(meta.get("dataset_release_date")),
        "collection_url": coll_url,
        "readme_url": readme_url,
        "genome_fasta_url": pick(data_files, r"genome_main\.fna\.gz$", r"\.fna\.gz$") if ctype == "genomes" else "",
        "gff3_url": pick(data_files, r"gene_models_main\.gff3\.gz$", r"\.gff3?\.gz$") if ctype == "annotations" else "",
        "protein_fasta_url": pick(data_files, r"protein_primary\.faa\.gz$", r"protein\.faa\.gz$") if ctype == "annotations" else "",
        "cds_fasta_url": pick(data_files, r"cds_primary\.fna\.gz$", r"cds\.fna\.gz$") if ctype == "annotations" else "",
        "vcf_urls": ";".join(f for f in data_files if re.search(r"\.vcf(\.b?gz)?$", f)),
        "file_count": len(data_files),
        "files": ";".join(f.rsplit("/", 1)[-1] for f in data_files),
    }


def main() -> list[dict]:
    cfg = load_yaml(CONFIG / "sources.yaml")["lis_datastore"]
    base = cfg["base_url"].rstrip("/")
    delay = float(cfg.get("request_delay_seconds", 0.1))
    sess = session()
    genus_url = base + cfg["genus_path"]
    rows = []
    for sp_url in list_dir(sess, genus_url):
        if not sp_url.endswith("/"):
            continue
        species_dir = sp_url.rstrip("/").rsplit("/", 1)[-1]
        if species_dir.startswith(("_", ".")):
            continue
        for type_url in list_dir(sess, sp_url):
            if not type_url.endswith("/"):
                continue
            ctype = type_url.rstrip("/").rsplit("/", 1)[-1]
            if ctype in SKIP_TYPES:
                continue
            for coll_url in list_dir(sess, type_url):
                if not coll_url.endswith("/"):
                    continue
                try:
                    rows.append(parse_collection(sess, ctype, species_dir, coll_url, delay))
                except Exception as e:
                    log.warning("LIS: skipping %s: %s", coll_url, e)
            log.info("LIS: %s/%s done (%d collections so far)", species_dir, ctype, len(rows))
    rows.sort(key=lambda r: (r["species"], r["collection_type"], r["identifier"]))
    if not rows:
        raise SystemExit("LIS crawl found nothing; refusing to overwrite the existing table")
    write_tsv(DATA / "lis" / "lis_datasets.tsv", rows, COLUMNS)
    return rows


if __name__ == "__main__":
    main()
