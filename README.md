# Finite unfair-trinomial certificates

This repository contains the reproducible finite certificates supporting the
low- and medium-degree part of *The Unfair 0–1 Polynomial Problem and
High-Degree Trinomials*.

The first GitHub recertification run concerns the C1c global cover for
`k = 23, 25, 27, 29`. Degree 23 is a control; degrees 25, 27, and 29 are the
previously unfinished cases. The workflow partitions the initial cover into 16
deterministic shards per degree and verifies that their manifests form an exact
partition of the domain.

A degree is certified only when the merged ledger reports both `fails=0` and
`queue=0` for every shard. A running, incomplete, or failed Actions job is not
evidence for the theorem.

## Local use

```bash
python -m pip install -r requirements.txt
python tests/test_structure.py
python c1c/c1c_verify.py 23 --shard-count 16 --shard-index 0 --outdir run/k23/shard00
```

The Actions artifacts retain the complete combined stdout/stderr, environment,
source hashes, shard manifests, result rows, and any unfinished checkpoint.
After a successful run, the merged artifact contains all raw shard evidence and
the aggregate certificate ledger.

See `audit/C1C_REPAIR_NOTE.md` for the interval-safety repair and the files with
`_ORIGINAL` suffixes for the conservative status of the reconstructed v2
archive before this recertification.
