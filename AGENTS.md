# Guide for AI agents and scripts

This repository is a **lookup directory**, not a data store: it holds metadata and
download URLs for public *Glycine* (soybean, *G. soja*, perennial *Glycine*)
genome assemblies and sequencing runs. Use it to answer "where can I download
X for these lines?" without querying NCBI/ENA yourself.

## Start here

1. `data/catalog.json` lists every table, its path, row count, primary key,
   URL columns and column names.
2. `schema/tables.yaml` defines every column. Read it before interpreting a column.
3. `data/SUMMARY.md` gives counts, the largest resequencing BioProjects and the
   named collections.

## Tables (all tab-separated, UTF-8, header row, `;` inside multi-valued cells)

| Question | Table | Key columns |
|---|---|---|
| Which genome assemblies exist and where are the FASTA/GFF files? | `data/assemblies/assemblies.tsv` | `assembly_id`, `species`, `line_name`, `pi_number`, `genome_fasta_url`, `gff3_url` |
| Full NCBI assembly metadata (stats, BioSample attributes) | `data/assemblies/ncbi_assemblies.tsv` | `accession` |
| China Genome Warehouse (GWH) assemblies | `data/assemblies/gwh_assemblies.tsv` | `accession`, `metadata_status` |
| LegumeInfo/SoyBase Data Store collections (genomes, annotations, diversity VCFs, markers, QTL, ...) | `data/lis/lis_datasets.tsv` | `identifier`, `collection_type`, `collection_url` |
| DNA sequencing runs (WGS resequencing, Hi-C, GBS, long reads) | `data/runs/genomic_runs.tsv` | `run_accession`, `bioproject`, `biosample`, `line_name`, `pi_number`, `fastq_urls` |
| RNA sequencing runs | `data/runs/transcriptomic_runs.tsv` | same as above |
| Other runs (metagenomic, viral, ...) | `data/runs/other_runs.tsv` | same as above |
| Which BioProjects are big resequencing panels? | `data/projects/bioprojects.tsv` | `bioproject`, `n_wgs_samples`, `title` |
| What data exists for a given cultivar / PI? | `data/lines/lines.tsv` | `line_key`, `pi_number`, `assembly_ids`, `bioprojects` |
| **Pre-publication** assemblies shared by labs before formal release (restricted use) | `data/prepublication/prepublication_assemblies.tsv` | `record_id`, `line_name`, `pi_number`, `landing_page_url`, `policy_summary`, `requested_attribution` |
| Pre-defined subsets | `config/collections.yaml`, counts in `data/collections.tsv` | |

## Identifiers and joins

- **BioProject** (`PRJNA…`, `PRJEB…`, `PRJDB…`) groups a study's runs: `genomic_runs.bioproject` = `bioprojects.bioproject` = `assemblies.bioproject`.
- **BioSample** (`SAMN…`, `SAMEA…`, `SAMD…`) is one biological sample (≈ one line in a resequencing panel). A BioSample can have several runs; count lines with distinct `biosample`, not runs.
- **Run** (`SRR…`, `ERR…`, `DRR…`) is one sequencing run with its own FASTQ files.
- **PI number** (`pi_number`, formatted `PI 548362`) is the USDA GRIN plant introduction id, parsed from sample fields. It is the most reliable cross-study key for USDA germplasm.
- **line_key** normalises names (`Williams 82` → `WILLIAMS82`, `PI 548362` → `PI548362`; aliases in `config/line_aliases.yaml`). Joins `assemblies.line_key` ↔ `lines.line_key`. For runs, compute it with `sbdir.norm_key()` or use `sbdir.py line`.
- `line_name_source` in run tables says where `line_name` came from. `cultivar`, `variety`, `strain`, `isolate`, `ecotype`, `bio_material` are explicit germplasm fields; `sample_title` / `sample_alias` are free-text fallbacks and are often not line names.

## Download URLs

- `fastq_urls`: ENA FASTQ over HTTPS (paired-end runs have `_1` and `_2` files, sometimes an extra unpaired file). MD5s in `fastq_md5`, same order. Works with `wget`/`curl`/`aria2c`.
- `sra_normalized_url`: NCBI SRA file on AWS Open Data (`s3://sra-pub-run-odp/sra/<run>/<run>`); convert with `fasterq-dump`. Use when `fastq_urls` is empty.
- `genome_fasta_url`, `gff3_url`, `protein_fasta_url`: direct gzipped files (NCBI FTP over HTTPS, data.legumeinfo.org or download.cncb.ac.cn).
- `ncbi_assemblies.datasets_download_url`: NCBI Datasets zip with genome, GFF3, proteins and CDS.

## Pre-publication data (read before using)

`data/prepublication/prepublication_assemblies.tsv` lists assemblies that labs share
before publication under their own data-use policies (Toronto agreement), e.g. the
Michael lab (Salk Institute) Glycine pangenome. These are **not** formally released:

- Each row carries `policy_name`, `policy_url`, `policy_summary`, `requested_attribution`
  and `redistribution_notice`. Tell the user about these restrictions whenever you
  suggest using one of these assemblies. Typical terms: no publication of analyses
  before the providers' paper, and no redistribution without the PI's permission.
- No direct file links are stored. Send users to `landing_page_url`, where the
  policy is shown and accepted. `sbdir.py manifest` refuses this table on purpose.
- They never appear in `assemblies.tsv`. `lines.tsv` counts them separately
  (`n_prepublication_assemblies`), so a line can be matched to its public reads.
- Once a formal publication or INSDC accession appears, `publication_status`,
  `publication_doi` and `insdc_accessions` are updated.

## Command-line helper

`scripts/sbdir.py` needs only Python 3 and PyYAML:

```bash
python scripts/sbdir.py tables                                   # tables, row counts, columns
python scripts/sbdir.py collections                              # named collections
python scripts/sbdir.py collection gsoja_assemblies              # rows of a collection
python scripts/sbdir.py query bioprojects "n_wgs_samples>=100" --columns bioproject,n_wgs_samples,title
python scripts/sbdir.py query genomic_runs bioproject=PRJNA555366 library_strategy=WGS
python scripts/sbdir.py manifest genomic_runs bioproject=PRJNA555366 --format urls > urls.txt
python scripts/sbdir.py manifest genomic_runs library_strategy=WGS --lines my_lines.txt   # names or PIs, one per line
python scripts/sbdir.py manifest assemblies --collection all_chromosome_level_assemblies
python scripts/sbdir.py line "PI 548362"                         # every record for one line
```

Conditions: `col=value` (exact, case-insensitive), `col~regex`, `col>=n`, `col<=n`, `col!=` (non-empty).
Formats: `--format tsv|json|jsonl` for `query`/`collection`, `--format tsv|urls` for `manifest`.

Without the CLI, plain `grep`/`awk`/pandas on the TSVs works: e.g.
`awk -F'\t' '$2=="PRJNA555366"' data/runs/genomic_runs.tsv`.

## Caveats to tell users

- Line names and PI numbers are parsed from submitter metadata; spelling varies and some samples are mislabelled. `lines.tsv` is a heuristic grouping.
- GWH assemblies come from the GWH API for the species ids in `config/sources.yaml` (`source = GWH`); the same genome may also appear as an LIS mirror. Phytozome-only data needs a JGI login and is not listed.
- NCBI GenBank (`GCA_`) and RefSeq (`GCF_`) copies of one assembly are separate rows (`paired_accession`). Filter `assembly_status=current` to drop replaced versions.
- Data refresh weekly (see `.github/workflows/refresh.yml`); `data/catalog.json` has the date.

## Changing the pipeline

- What gets fetched: `config/sources.yaml`. New subsets: `config/collections.yaml`. Name synonyms: `config/line_aliases.yaml`.
- New columns must be documented in `schema/tables.yaml` (`scripts/validate.py` fails otherwise).
- Full refresh locally: `pip install -r requirements.txt && python scripts/refresh.py` (about 10–20 minutes; needs access to api.ncbi.nlm.nih.gov, www.ebi.ac.uk, data.legumeinfo.org and ngdc.cncb.ac.cn).
