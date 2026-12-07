# Soybean assembly directory

A self-updating directory of public **_Glycine_ genome assemblies and sequencing
reads** (soybean _G. max_, wild soybean _G. soja_, and perennial _Glycine_), with
metadata and direct download links, organised as plain TSV tables so that people,
scripts and AI assistants can find and download data for whole collections of lines.

The repository stores **metadata and URLs only**, no sequence data.

- Counts, largest resequencing panels and named collections: [`data/SUMMARY.md`](data/SUMMARY.md)
- Machine-readable index of all tables: [`data/catalog.json`](data/catalog.json)
- Column definitions: [`schema/tables.yaml`](schema/tables.yaml)
- Guide for AI agents (identifiers, joins, caveats): [`AGENTS.md`](AGENTS.md)

## What is in it

| Table | Contents | Source |
|---|---|---|
| [`data/assemblies/assemblies.tsv`](data/assemblies/assemblies.tsv) | Every assembly, one row each, with genome FASTA / GFF3 / protein links | NCBI + LegumeInfo/SoyBase + GWH |
| [`data/assemblies/ncbi_assemblies.tsv`](data/assemblies/ncbi_assemblies.tsv) | Full NCBI metadata (stats, BioSample attributes, all versions) | [NCBI Datasets v2](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/) |
| [`data/assemblies/gwh_assemblies.tsv`](data/assemblies/gwh_assemblies.tsv) | Assemblies in China's Genome Warehouse, many not in INSDC (Liu 2020 pangenome, ZH13-T2T, SoyW02 T2T…) | [GWH API](https://ngdc.cncb.ac.cn/gwh/api_documents) |
| [`data/lis/lis_datasets.tsv`](data/lis/lis_datasets.tsv) | Every collection on the LegumeInfo/SoyBase Data Store: genomes, annotations, diversity VCFs, markers, QTL, GWAS, pangenomes… | [data.legumeinfo.org](https://data.legumeinfo.org/Glycine/) |
| [`data/runs/genomic_runs.tsv`](data/runs/genomic_runs.tsv) | DNA sequencing runs: WGS resequencing, Hi-C, GBS, long reads… with FASTQ links and MD5s | [ENA Portal API](https://www.ebi.ac.uk/ena/portal/api/) (mirrors all of SRA/DDBJ) |
| [`data/runs/transcriptomic_runs.tsv`](data/runs/transcriptomic_runs.tsv) | RNA sequencing runs | ENA |
| [`data/runs/other_runs.tsv`](data/runs/other_runs.tsv) | All remaining _Glycine_ runs | ENA |
| [`data/projects/bioprojects.tsv`](data/projects/bioprojects.tsv) | One row per BioProject, sorted by number of resequenced samples | derived |
| [`data/lines/lines.tsv`](data/lines/lines.tsv) | One row per line (cultivar / PI), linking its assemblies and runs | derived (heuristic) |
| [`data/prepublication/prepublication_assemblies.tsv`](data/prepublication/prepublication_assemblies.tsv) | **Pre-publication** assemblies shared before formal release under the providers' data-use policies (restricted use; landing-page links only) | lab release pages listed in [`config/prepublication.yaml`](config/prepublication.yaml) |
| [`data/collections.tsv`](data/collections.tsv) | Row counts of the named collections in [`config/collections.yaml`](config/collections.yaml) | derived |

Each run row carries the BioProject, BioSample, line name (cultivar / variety /
strain…), parsed USDA **PI number**, platform, library strategy, read and base
counts, and download links (`fastq_urls` over HTTPS, plus the NCBI SRA file on AWS
Open Data in `sra_normalized_url`).

## Getting the data for a collection of lines

```bash
pip install -r requirements.txt   # requests + PyYAML (the query CLI only needs PyYAML)

# Which BioProjects are large resequencing panels?
python scripts/sbdir.py query bioprojects "n_wgs_samples>=100" --columns bioproject,n_wgs_samples,species,title

# FASTQ URLs for every WGS run in one BioProject
python scripts/sbdir.py manifest genomic_runs bioproject=PRJNA555366 library_strategy=WGS --format urls > urls.txt
aria2c -i urls.txt -j 8            # or: wget -i urls.txt

# Same, as a TSV with run, line name, URL and MD5 (for checksum verification)
python scripts/sbdir.py manifest genomic_runs bioproject=PRJNA555366 library_strategy=WGS > manifest.tsv

# WGS runs for your own panel of lines (names or PI numbers, one per line in a text file)
python scripts/sbdir.py manifest genomic_runs library_strategy=WGS --lines my_panel.txt

# Genome FASTA + GFF3 for every chromosome-level assembly, or all G. soja assemblies
python scripts/sbdir.py manifest assemblies --collection all_chromosome_level_assemblies --format urls
python scripts/sbdir.py collection gsoja_assemblies --columns assembly_id,line_name,genome_fasta_url,gff3_url

# Everything known about one line
python scripts/sbdir.py line "Williams 82"
python scripts/sbdir.py line "PI 548362"
```

The TSVs also open directly in Excel, R (`readr::read_tsv`) or pandas
(`pd.read_csv(path, sep="\t")`).

## How it stays up to date

[`.github/workflows/refresh.yml`](.github/workflows/refresh.yml) runs every Monday
(and on demand from the Actions tab). It runs [`scripts/refresh.py`](scripts/refresh.py), which

1. pulls all _Glycine_ assemblies (taxon 3846, all versions) from NCBI Datasets,
2. pulls all _Glycine_ run metadata from the ENA Portal API (which includes every SRA and DDBJ run),
3. crawls the LegumeInfo/SoyBase Data Store and parses each collection's README,
4. re-reads the pre-publication sources in `config/prepublication.yaml`,
5. rebuilds the unified assembly, BioProject, line and collection indexes,
6. validates every table against `schema/tables.yaml`,

and commits the result only when a table changed. If one source is down, its
previous table is kept and the run is marked failed so it shows up in Actions.

Optional: add an `NCBI_API_KEY` repository secret to raise NCBI rate limits.

## Pre-publication releases

Some labs share assemblies before publication under the Toronto agreement. These are
listed in a separate table, and only when the provider's data-use policy and requested
attribution were found. Both are copied onto every row. The directory links to the
provider's landing page, where the policy must be accepted, and stores no direct file
links. Typical terms: do not publish analyses of the data before the providers' own
paper, and do not redistribute it without permission. Sources are listed in
[`config/prepublication.yaml`](config/prepublication.yaml) and checked weekly. A monthly
review looks for new releases and for formal publications of existing ones.

## Customising

- [`config/sources.yaml`](config/sources.yaml): taxon, which run categories to fetch, LIS crawl settings.
- [`config/collections.yaml`](config/collections.yaml): named subsets (filters over any table). Add your own panels here.
- [`config/line_aliases.yaml`](config/line_aliases.yaml): synonyms for line names (`Wm82` = `Williams 82`).

## Coverage and limits

- **NCBI / ENA / DDBJ (INSDC)**: complete for anything tagged with a _Glycine_ taxon.
- **LegumeInfo / SoyBase**: complete for the Data Store, which mirrors many assemblies that are not in INSDC (for example the 26-genome wild and cultivated soybean pangenome from China's Genome Warehouse) along with annotations and diversity VCFs.
- **GWH (China)**: every assembly listed under the GWH species ids in `config/sources.yaml` (G. max, G. soja). GWH has no taxon search, so a new _Glycine_ species in GWH needs its id added there.
- **Not covered automatically**: Phytozome / JGI (needs a login), China's GSA raw reads (CRA), and data shared only as paper supplements.
- Line names and PI numbers come from submitter metadata, so `lines.tsv` groupings are approximate. See [`AGENTS.md`](AGENTS.md#caveats-to-tell-users).
