#!/usr/bin/env python3
"""Deterministic sync for docs/data.json from per-study site_update.json files.

Run locally or via .github/workflows/sync-pages.yml on every push to main.
Idempotent: leaves docs/data.json byte-identical when no study metadata changed.
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA_PATH = ROOT / "docs" / "data.json"

UPDATABLE_FIELDS = {
    "verdict",
    "court",
    "anth_status",
    "impact",
    "survives_wc",
    "category",
    "cost_band",
    "tier",
    "wet_lab",
    "diy",
    "cheapest_test",
    "why_care",
    "weakness",
    "takeaway",
    "rank_score",
    "pre_reg_bucket",
    "deep_audited",
    "cro_cost_usd",
    "full_lab_usd",
    "grant_120k_fit",
    "cro_roi_10",
    "ext_verdict",
    "ext_finding",
    "null_score",
    "null_rating",
}


def main() -> int:
    data = json.loads(DATA_PATH.read_text(encoding="utf-8"))
    by_id = {int(row["id"]): row for row in data}
    changed = 0

    for update_file in sorted(ROOT.rglob("site_update.json")):
        if "docs" in update_file.parts:
            continue
        payload = json.loads(update_file.read_text(encoding="utf-8"))
        entries = payload if isinstance(payload, list) else [payload]
        for entry in entries:
            cid = int(entry["id"])
            if cid not in by_id:
                raise ValueError(f"{update_file}: unknown conjecture id {cid}")
            row = by_id[cid]
            for k, v in entry.items():
                if k in UPDATABLE_FIELDS and row.get(k) != v:
                    row[k] = v
                    changed += 1

    # Preserve existing order on ties, re-rank if rank_score changed
    if changed:
        data.sort(key=lambda r: (-float(r.get("rank_score") or 0), int(r.get("stack_rank") or 9999), int(r["id"])))
        for idx, row in enumerate(data, start=1):
            row["stack_rank"] = idx

    # Integrity checks
    ids = [int(r["id"]) for r in data]
    ranks = [int(r["stack_rank"]) for r in data]
    assert len(ids) == len(set(ids)), "Duplicate conjecture IDs in docs/data.json"
    assert sorted(ranks) == list(range(1, len(data) + 1)), "Non-contiguous stack_rank in docs/data.json"

    new_text = json.dumps(data, indent=2)
    old_text = DATA_PATH.read_text(encoding="utf-8")
    if new_text != old_text:
        DATA_PATH.write_text(new_text, encoding="utf-8")
        print(f"Updated docs/data.json ({changed} field change(s) applied across {len(data)} conjectures).")
    else:
        print(f"docs/data.json already up to date ({len(data)} conjectures, 0 changes).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
