#!/usr/bin/env python3
"""Pure-stdlib validator for data/errata_ledger.json (PC-008940)."""
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LEDGER = os.path.join(ROOT, "data", "errata_ledger.json")
REQUIRED_ERR_KEYS = {
    "id",
    "severity",
    "arxiv",
    "file",
    "line",
    "category",
    "verbatim_excerpt",
    "correction",
}
VALID_SEV = {"major", "moderate", "minor"}


def main():
    with open(LEDGER, "r", encoding="utf-8") as f:
        data = json.load(f)
    if data.get("problem") != "PC-008940":
        raise SystemExit("ERR: bad problem id")
    errata = data.get("errata", [])
    oks = data.get("verified_consistent_audits", [])
    if not errata or len(errata) != 13:
        raise SystemExit(f"ERR: expected 13 errata, got {len(errata)}")
    seen = set()
    sev_counts = {"major": 0, "moderate": 0, "minor": 0}
    for e in errata:
        missing = REQUIRED_ERR_KEYS - set(e.keys())
        if missing:
            raise SystemExit(f"ERR: {e.get('id')} missing {missing}")
        if e["id"] == "E9":
            raise SystemExit("ERR: E9 was removed in revision 2 (caveat, not erratum)")
        if e["id"] in seen:
            raise SystemExit(f"ERR: duplicate id {e['id']}")
        seen.add(e["id"])
        if e["severity"] not in VALID_SEV:
            raise SystemExit(f"ERR: bad severity in {e['id']}")
        if not isinstance(e["line"], int) or e["line"] <= 0:
            raise SystemExit(f"ERR: bad line in {e['id']}")
        if len(e["verbatim_excerpt"].strip()) < 8 or len(e["correction"].strip()) < 15:
            raise SystemExit(f"ERR: empty excerpt/correction in {e['id']}")
        sev_counts[e["severity"]] += 1
    if len(oks) < 6:
        raise SystemExit(f"ERR: expected >=6 OK audits, got {len(oks)}")
    print(
        f"ERRATA_LEDGER_VALIDATED={len(errata)}/{len(errata)} "
        f"(major={sev_counts['major']}, moderate={sev_counts['moderate']}, "
        f"minor={sev_counts['minor']}, ok_audits={len(oks)})"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
