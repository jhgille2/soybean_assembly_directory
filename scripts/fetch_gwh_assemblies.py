"""Fetch Glycine genome assemblies from China's Genome Warehouse (GWH, NGDC/CNCB).

Many soybean assemblies (e.g. the Liu et al. 2020 pangenome, ZH13-T2T,
SoyW02 T2T, Chihei23_T2T, YJ21) are deposited only in GWH, not in INSDC.

The public GWH API (https://ngdc.cncb.ac.cn/gwh/api_documents) has no taxon
search, but each GWH "genome" (one per species) lists all of its assemblies:
  /genome/<genome_id>          -> representative + otherAssemblies
  /assembly/<accession>        -> metadata and download paths
  /bioSample/<accession>       -> sample attributes (cultivar, ...)
The genome ids to read are listed in config/sources.yaml (gwh_assemblies.genome_ids).

Writes data/assemblies/gwh_assemblies.tsv (one row per assembly accession,
latest version only).
"""
from __future__ import annotations

import re
import time

from common import CONFIG, DATA, extract_pi, http, load_yaml, log, session, write_tsv

COLUMNS = [
    "accession", "assembly_name", "species", "tax_id", "line_name", "pi_number", "assembly_level",
    "release_date", "bioproject", "biosample", "submitter_organization", "publication",
    "publication_doi", "metadata_status", "genome_fasta_url", "gff3_url", "protein_fasta_url",
    "cds_fasta_url", "gwh_url", "gwh_genome_id",
]
LINE_FIELDS = ("cultivar", "strain", "ecotype", "isolate", "breed", "variety")
ACC_RE = re.compile(r"^(GWH[A-Z]{4}\d{8})(?:\.(\d+))?$")


def get_json(sess, url: str) -> dict:
    r = http(sess, "GET", url, timeout=120)
    try:
        return r.json() or {}
    except ValueError:
        log.warning("GWH: non-JSON response from %s", url)
        return {}


def https(url) -> str:
    url = (url or "").strip()
    if url.startswith("http://"):
        url = "https://" + url[len("http://"):]
    if url.startswith("ftp://"):
        return ""
    return url


def latest_versions(entries: list[dict]) -> list[dict]:
    """The genome listing repeats an assembly as GWHxxxx00000000, .1, .2; keep the highest version."""
    best: dict[str, tuple[int, dict]] = {}
    for e in entries:
        m = ACC_RE.match((e.get("assemblyAccession") or "").strip())
        if not m:
            continue
        ver = int(m.group(2) or 0)
        if m.group(1) not in best or ver > best[m.group(1)][0]:
            best[m.group(1)] = (ver, e)
    return [e for _, e in best.values()]


def line_from_biosample(sess, api: str, acc: str) -> str:
    if not acc:
        return ""
    try:
        d = get_json(sess, f"{api}/bioSample/{acc}")
    except Exception as e:
        log.warning("GWH: biosample %s failed: %s", acc, e)
        return ""
    attrs = d.get("sampleAttribute") or {}
    if not isinstance(attrs, dict):
        return ""
    for f in LINE_FIELDS:
        v = attrs.get(f)
        if isinstance(v, str) and v.strip() and v.strip().lower() not in ("na", "n/a", "missing", "not applicable"):
            return v.strip()
    return ""


def main() -> list[dict]:
    cfg = load_yaml(CONFIG / "sources.yaml")["gwh_assemblies"]
    api = cfg.get("api_base", "https://ngdc.cncb.ac.cn/gwh/api/public").rstrip("/")
    delay = float(cfg.get("request_delay_seconds", 0.5))
    root_taxid = load_yaml(CONFIG / "sources.yaml")["taxa"]["root_taxid"]
    sess = session()
    rows, seen = [], set()
    for gid in cfg.get("genome_ids", []):
        g = get_json(sess, f"{api}/genome/{gid}")
        time.sleep(delay)
        if not g.get("organism"):
            log.warning("GWH: genome %s returned no data", gid)
            continue
        entries = list(g.get("otherAssemblies") or [])
        if g.get("representativeAssemblyAccession"):
            entries.append({
                "assemblyAccession": g["representativeAssemblyAccession"],
                "assemblyName": g.get("representativeAssemblyName"),
                "assemblyId": g.get("representativeAssemblyId"),
                "assemblyLevel": g.get("representativeAssemblyLevel"),
            })
        log.info("GWH: genome %s (%s): %d listed assemblies", gid, g["organism"], len(entries))
        for e in latest_versions(entries):
            acc = e["assemblyAccession"].strip()
            if ACC_RE.match(acc).group(1) in seen:
                continue
            seen.add(ACC_RE.match(acc).group(1))
            a, used = {}, ""
            for candidate in dict.fromkeys((acc, ACC_RE.match(acc).group(1))):
                try:
                    a = get_json(sess, f"{api}/assembly/{candidate}")
                except Exception as ex:
                    log.warning("GWH: assembly %s failed: %s", candidate, ex)
                    a = {}
                time.sleep(delay)
                if a.get("assemblyAccession"):
                    used = candidate
                    break
            full = bool(a.get("assemblyAccession"))
            biosample = (a.get("biosampleAccession") or "").strip()
            line = line_from_biosample(sess, api, biosample) if full else ""
            if biosample:
                time.sleep(delay)
            # The listing name belongs to the listed version; API metadata may be for the unversioned (older) record.
            name = (e.get("assemblyName") or a.get("assemblyName") or "").strip()
            status = "listing_only" if not full else ("full" if used == acc else "unversioned_metadata")
            doi = re.sub(r"^https?://(dx\.)?doi\.org/", "", (a.get("publicationLink") or "").strip())
            rows.append({
                "accession": acc,
                "assembly_name": name,
                "species": a.get("organism") or g["organism"],
                "tax_id": a.get("taxId") or g.get("taxId") or "",
                "line_name": line,
                "pi_number": extract_pi(line, name),
                "assembly_level": a.get("assemblyLevel") or e.get("assemblyLevel") or "",
                "release_date": (a.get("releaseTime") or "")[:10],
                "bioproject": a.get("bioprojectAccession") or "",
                "biosample": biosample,
                "submitter_organization": a.get("submitterOrganization") or "",
                "publication": a.get("publication") or "",
                "publication_doi": doi if doi.startswith("10.") else "",
                "metadata_status": status,
                "genome_fasta_url": https(a.get("ftpPathDna")),
                "gff3_url": https(a.get("ftpPathGff")),
                "protein_fasta_url": https(a.get("ftpPathProtein")),
                "cds_fasta_url": https(a.get("ftpPathCds")),
                "gwh_url": f"https://ngdc.cncb.ac.cn/gwh/Assembly/{e['assemblyId']}/show" if e.get("assemblyId") else "",
                "gwh_genome_id": gid,
            })
    if not rows:
        raise SystemExit("GWH: no assemblies found; refusing to overwrite the existing table")
    off = [r for r in rows if r["species"] and not str(r["species"]).startswith("Glycine")]
    for r in off:
        log.warning("GWH: %s is %s, not Glycine; dropped", r["accession"], r["species"])
    rows = [r for r in rows if r not in off]
    rows.sort(key=lambda r: (r["species"], r["assembly_name"], r["accession"]))
    write_tsv(DATA / "assemblies" / "gwh_assemblies.tsv", rows, COLUMNS)
    log.info("GWH: %d assemblies (%d with full metadata); root taxon %s", len(rows),
             sum(r["metadata_status"] != "listing_only" for r in rows), root_taxid)
    return rows


if __name__ == "__main__":
    main()
