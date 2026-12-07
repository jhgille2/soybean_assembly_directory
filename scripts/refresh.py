#!/usr/bin/env python3
"""Refresh the whole directory: fetch every source, rebuild indexes, validate.

Usage: python scripts/refresh.py [--only ncbi,ena,lis,gwh] [--skip-fetch]

A source that fails keeps its previous table (the run continues and exits 1 at
the end so the failure is visible in GitHub Actions), unless every source failed.
"""
from __future__ import annotations

import argparse
import sys
import traceback

from common import CONFIG, load_yaml, log

import build_indexes
import fetch_ena_runs
import fetch_gwh_assemblies
import fetch_lis_datastore
import fetch_ncbi_assemblies
import fetch_prepublication
import validate

SOURCES = {
    "ncbi": ("ncbi_assemblies", fetch_ncbi_assemblies.main),
    "ena": ("ena_runs", fetch_ena_runs.main),
    "lis": ("lis_datastore", fetch_lis_datastore.main),
    "prepub": ("prepublication", fetch_prepublication.main),
    "gwh": ("gwh_assemblies", fetch_gwh_assemblies.main),
}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", help="comma-separated subset of: " + ",".join(SOURCES))
    ap.add_argument("--skip-fetch", action="store_true", help="only rebuild indexes and validate")
    a = ap.parse_args()
    cfg = load_yaml(CONFIG / "sources.yaml")
    wanted = a.only.split(",") if a.only else list(SOURCES)
    failed = []
    if not a.skip_fetch:
        for name in wanted:
            section, fn = SOURCES[name]
            if not cfg.get(section, {}).get("enabled", True):
                log.info("source %s disabled in config", name)
                continue
            log.info("=== fetching %s ===", name)
            try:
                fn()
            except BaseException:  # SystemExit from a guard counts as a failure too
                traceback.print_exc()
                failed.append(name)
        if failed and len(failed) == len(wanted):
            log.error("all sources failed")
            return 2
    log.info("=== building indexes ===")
    build_indexes.main()
    log.info("=== validating ===")
    problems = validate.main()
    if failed:
        log.error("sources failed (previous tables kept): %s", ", ".join(failed))
    return 1 if (failed or problems) else 0


if __name__ == "__main__":
    sys.exit(main())
