#!/usr/bin/env python3

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path


COUNTERS = ("processed", "projected", "amplitude", "excluded", "delegated")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--shards", type=int, required=True)
    parser.add_argument("--k", type=int, nargs="+", required=True)
    args = parser.parse_args()

    rows = {}
    manifests = {}
    for path in args.root.rglob("result.json"):
        row = json.loads(path.read_text(encoding="utf-8"))
        key = (int(row["k"]), int(row["shard_index"]))
        if key in rows:
            raise SystemExit(f"duplicate result for {key}: {path}")
        rows[key] = row
        manifest_path = path.with_name("initial_manifest.json")
        if not manifest_path.exists():
            raise SystemExit(f"missing manifest beside {path}")
        manifests[key] = json.loads(manifest_path.read_text(encoding="utf-8"))

    expected = {(k, shard) for k in args.k for shard in range(args.shards)}
    if set(rows) != expected:
        missing = sorted(expected - set(rows))
        extra = sorted(set(rows) - expected)
        raise SystemExit(f"result-set mismatch; missing={missing}, extra={extra}")

    summaries = []
    common_sources = None
    for k in args.k:
        indices = []
        totals = set()
        counter = Counter()
        runtimes = []
        for shard in range(args.shards):
            key = (k, shard)
            row = rows[key]
            manifest = manifests[key]
            if row["status"] != "complete" or row["fails"] != 0 or row["queue"] != 0:
                raise SystemExit(f"uncertified shard {key}: {row}")
            if row["shard_count"] != args.shards or manifest["shard_count"] != args.shards:
                raise SystemExit(f"shard-count mismatch for {key}")
            if row["source_sha256"] != manifest["source_sha256"]:
                raise SystemExit(f"source hash mismatch within {key}")
            if common_sources is None:
                common_sources = row["source_sha256"]
            elif row["source_sha256"] != common_sources:
                raise SystemExit(f"source hash mismatch across shards at {key}")
            indices.extend(manifest["assigned_indices"])
            totals.add(manifest["initial_total"])
            for name in COUNTERS:
                counter[name] += int(row[name])
            runtimes.append(float(row["runtime_seconds"]))
        if len(totals) != 1:
            raise SystemExit(f"initial-total mismatch for k={k}: {totals}")
        total = totals.pop()
        if sorted(indices) != list(range(total)) or len(set(indices)) != total:
            raise SystemExit(f"initial-domain partition is not exact for k={k}")
        summary = {
            "k": k,
            **{name: counter[name] for name in COUNTERS},
            "fails": 0,
            "queue": 0,
            "shards": args.shards,
            "initial_boxes": total,
            "cpu_seconds_sum": sum(runtimes),
            "wall_seconds_max_shard": max(runtimes),
            "status": "CERTIFIED",
        }
        summaries.append(summary)

    args.outdir.mkdir(parents=True, exist_ok=True)
    payload = {
        "format": 1,
        "status": "CERTIFIED",
        "source_sha256": common_sources,
        "rows": summaries,
    }
    json_path = args.outdir / "certificate_summary.json"
    json_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    csv_path = args.outdir / "certificate_summary.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(summaries[0]))
        writer.writeheader()
        writer.writerows(summaries)

    files = sorted(path for path in args.root.rglob("*") if path.is_file()) + [json_path, csv_path]
    with (args.outdir / "SHA256SUMS").open("w", encoding="utf-8") as fh:
        for path in files:
            fh.write(f"{sha256(path)}  {path.as_posix()}\n")
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
