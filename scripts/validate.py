#!/usr/bin/env python3
"""Sanity checks on the data tables. Returns the number of problems found."""
from __future__ import annotations

import sys

from common import ROOT, SCHEMA, load_yaml, log
import sbdir


def main() -> int:
    schema = load_yaml(SCHEMA / "tables.yaml")["tables"]
    problems = 0
    for t in sbdir.TABLES:
        rows = sbdir.load(t)
        spec = schema.get(t)
        if spec is None:
            log.error("%s: missing from schema/tables.yaml", t)
            problems += 1
            continue
        if not rows:
            log.warning("%s: table is empty or missing", t)
            continue
        cols = set(rows[0].keys())
        documented = set((spec.get("columns") or {}).keys())
        for c in sorted(cols - documented):
            log.error("%s: column %s is not documented in schema/tables.yaml", t, c)
            problems += 1
        for c in sorted(documented - cols):
            log.error("%s: documented column %s is missing from the table", t, c)
            problems += 1
        pk = sbdir.ID_COLUMN.get(t)
        if pk:
            ids = [r[pk] for r in rows]
            dup = len(ids) - len(set(ids))
            if dup:
                log.error("%s: %d duplicate values in primary key %s", t, dup, pk)
                problems += 1
            if any(not i for i in ids):
                log.error("%s: empty primary key values", t)
                problems += 1
        for c in sbdir.URL_COLUMNS.get(t, []):
            bad = [u for r in rows for u in (r.get(c) or "").split(";") if u and not u.startswith("https://")]
            if bad:
                log.error("%s.%s: %d non-https URLs, e.g. %s", t, c, len(bad), bad[0])
                problems += 1
        min_rows = spec.get("min_rows", 0)
        if len(rows) < min_rows:
            log.error("%s: only %d rows (expected at least %d)", t, len(rows), min_rows)
            problems += 1
        log.info("%s: %d rows OK", t, len(rows))
    return problems


if __name__ == "__main__":
    sys.exit(1 if main() else 0)
