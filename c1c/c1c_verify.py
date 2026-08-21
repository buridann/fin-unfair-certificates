#!/usr/bin/env python3
"""Rigorous, checkpointed C1c global cover with deterministic domain shards."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import pickle
import sys
import time
from collections import defaultdict, deque
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from c1c_interval import *  # noqa: E402,F403

iv.dps = 45
getcontext().prec = 60

TMAX = 19
JMIN = 100
ROOT_RADIUS = Decimal("0.001")
MAXX = 0.25
MAXT = 0.5


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def float_down(value) -> float:
    return math.nextafter(float(value), -math.inf)


def float_up(value) -> float:
    return math.nextafter(float(value), math.inf)


def nearest_i_m(k: int) -> int:
    """Choose the root angle closest to pi/2 using exact rational arithmetic."""

    def distance(m: int) -> Fraction:
        q = Fraction(2 * m + 1, k) - Fraction(1, 2)
        q -= 2 * math.floor((q + 1) / 2)
        return abs(q)

    return min(range(k), key=distance)


def root_map(k: int):
    out = defaultdict(list)
    with (HERE / "c1_root_boxes.csv").open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if int(row["k"]) != k:
                continue
            xc = (Decimal(row["xa"]) + Decimal(row["xb"])) / 2
            tc = (Decimal(row["ta"]) + Decimal(row["tb"])) / 2
            box = (
                float_down(xc - ROOT_RADIUS),
                float_up(xc + ROOT_RADIUS),
                float_down(tc - ROOT_RADIUS),
                float_up(tc + ROOT_RADIUS),
                int(row["m"]),
            )
            out[(int(row["c"]), int(row["p"]))].append(box)
    return out


def inside_root(box, sheet, roots):
    xlo, xhi, tlo, thi = box
    for xa, xb, ta, tb, m in roots.get(sheet, []):
        if xa <= xlo and xhi <= xb and ta <= tlo and thi <= tb:
            return m
    return None


def intersects_root(box, sheet, roots):
    xlo, xhi, tlo, thi = box
    for xa, xb, ta, tb, m in roots.get(sheet, []):
        if xlo < xb and xa < xhi and tlo < tb and ta < thi:
            return xa, xb, ta, tb, m
    return None


def max_j_upper(box):
    xlo, xhi, tlo, thi = box
    X = iv.mpf([xlo, xhi])
    T = iv.mpf([tlo, thi])
    return hi(T * (iv.exp(-X) - 1))


def all_initial_boxes(k: int, xmin: float, xstep=2.0, tstep=2.0):
    ratio = iv.mpf(TMAX) / (JMIN + TMAX)
    xmax = float_up(hi(iv.log(ratio)))
    sheets = tuple((c, p) for c in range(k) for p in (0, 1))
    boxes = []
    x = xmin
    while x < xmax:
        y = min(x + xstep, xmax)
        X = iv.mpf([x, x])
        tmin = float_down(lo(iv.mpf(JMIN) / (iv.exp(-X) - 1)))
        t = 0.0
        while t < TMAX:
            u = min(t + tstep, float(TMAX))
            if u > tmin:
                boxes.append(((x, y, max(t, tmin), u), sheets))
            t = u
        x = y
    return boxes


def projector_ratio(k, box, cache):
    xlo, xhi, tlo, thi = box
    key = (k, xlo, xhi)
    if key not in cache:
        A = iv.exp(iv.mpf([xlo, xhi]))
        m = nearest_i_m(k)
        zeta, b, R, lip = root_branch_box(k, m, A)
        lam = zeta * iv.exp(A * R / k)
        chip = k * lam ** (k - 1) + A * (k - 2) * lam ** (k - 3)
        C = -A * lam ** (k - 1) / ((lam**2 - 1) * chip)
        l1 = iv.mpf(0)
        for tt in range(k):
            if tt == k - 1:
                beta = iv.mpc(1)
            elif tt == k - 2:
                beta = lam
            else:
                beta = lam ** (k - 3 - tt) * (lam**2 + A)
            l1 += abs(beta / chip)
        cache[key] = (A, iv.re(R), abs(C), l1, (1 + A) / (2 + A))
    A, reR, cabs, l1, B = cache[key]
    T = iv.mpf([tlo, thi])
    expo = ((1 - A) * T - A * (iv.mpf(1) - iv.mpf(2) / k)) * reR
    return cabs * iv.exp(expo) / (l1 * B)


def amplitude_impossible(k, box, boxcache, ampcache):
    xlo, xhi, tlo, thi = box
    key = (k, xlo, xhi)
    if key not in boxcache:
        boxcache[key] = XCache(k, xlo, xhi)
    C = boxcache[key]
    A = C.A
    T = iv.mpf([tlo, thi])
    slo = lo(C.s)
    if key not in ampcache:
        ampcache[key] = [(R, abs(CD.v)) for zeta, R, Rx, CD, lip in C.roots]
    arr = ampcache[key]
    for h in (2, k):
        total = mp.mpf(0)
        for R, cabs in arr:
            emin = 2 - h
            emax = 2 * (k - 1) + 2 - h
            E = iv.mpf([emin, emax]) / k
            Q = (1 - A) * T + A * E
            ub = hi(cabs) * abs_upper(iv.exp(R * Q))
            total += ub
            if total >= slo:
                break
        if total < slo:
            return True
    return False


def split_box(box, sheets, roots):
    xlo, xhi, tlo, thi = box
    for sheet in sheets:
        hit = intersects_root(box, sheet, roots)
        if hit:
            xa, xb, ta, tb, m = hit
            cuts = []
            for z in (xa, xb):
                if xlo < z < xhi:
                    cuts.append(("x", z))
            for z in (ta, tb):
                if tlo < z < thi:
                    cuts.append(("t", z))
            if cuts:
                d, z = min(
                    cuts,
                    key=lambda q: abs(q[1] - (0.5 * (xlo + xhi) if q[0] == "x" else 0.5 * (tlo + thi))),
                )
                if d == "x":
                    return [(xlo, z, tlo, thi), (z, xhi, tlo, thi)]
                return [(xlo, xhi, tlo, z), (xlo, xhi, z, thi)]
    wx = xhi - xlo
    wt = thi - tlo
    if wt >= 2 * wx:
        z = 0.5 * (tlo + thi)
        return [(xlo, xhi, tlo, z), (xlo, xhi, z, thi)]
    z = 0.5 * (xlo + xhi)
    return [(xlo, z, tlo, thi), (z, xhi, tlo, thi)]


def krawczyk(box, J, f0):
    M = np.array([[float(mid(J[i][j])) for j in range(2)] for i in range(2)], dtype=float)
    if not np.isfinite(M).all() or abs(np.linalg.det(M)) < 1e-12:
        return None
    Y = np.linalg.inv(M)
    xc = 0.5 * (box[0] + box[1])
    tc = 0.5 * (box[2] + box[3])
    assert box[0] <= xc <= box[1] and box[2] <= tc <= box[3]
    DX = iv.mpf([box[0], box[1]]) - iv.mpf([xc, xc])
    DT = iv.mpf([box[2], box[3]]) - iv.mpf([tc, tc])
    K = []
    for i, z0 in enumerate((xc, tc)):
        z = iv.mpf([z0, z0])
        for ell in range(2):
            z -= iv.mpf(float(Y[i, ell])) * f0[ell]
        for j, delta in enumerate((DX, DT)):
            coeff = iv.mpf(1 if i == j else 0)
            for ell in range(2):
                coeff -= iv.mpf(float(Y[i, ell])) * J[ell][j]
            z += coeff * delta
        K.append(z)
    return K


def atomic_pickle(path: Path, state) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("wb") as fh:
        pickle.dump(state, fh, pickle.HIGHEST_PROTOCOL)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def write_outputs(outdir: Path, result: dict, manifest: dict) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "result.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    (outdir / "initial_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    fields = [
        "k", "shard_index", "shard_count", "status", "processed", "projected",
        "amplitude", "excluded", "delegated", "fails", "queue", "runtime_seconds",
    ]
    with (outdir / "result.csv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerow({key: result[key] for key in fields})


def verify(args) -> int:
    if not (0 <= args.shard_index < args.shard_count):
        raise ValueError("shard-index must satisfy 0 <= index < shard-count")
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    state_path = Path(args.state).resolve() if args.state else outdir / "state.pkl"
    sources = {name: sha256(HERE / name) for name in ("c1c_verify.py", "c1c_interval.py", "c1_root_boxes.csv")}

    roots = root_map(args.k)
    all_boxes = all_initial_boxes(args.k, args.xmin)
    assigned = [(idx, item) for idx, item in enumerate(all_boxes) if idx % args.shard_count == args.shard_index]
    manifest = {
        "format": 1,
        "k": args.k,
        "shard_index": args.shard_index,
        "shard_count": args.shard_count,
        "xmin": args.xmin,
        "initial_total": len(all_boxes),
        "assigned_indices": [idx for idx, item in assigned],
        "assigned_boxes": [[format(v, ".17g") for v in item[0]] for idx, item in assigned],
        "source_sha256": sources,
    }

    projected_cache = {}
    boxcache = {}
    pointcache = {}
    ampcache = {}
    started = time.time()

    if state_path.exists():
        with state_path.open("rb") as fh:
            state = pickle.load(fh)
        expected = (args.k, args.shard_index, args.shard_count, sources)
        observed = (state["k"], state["shard_index"], state["shard_count"], state["source_sha256"])
        if observed != expected:
            raise ValueError("checkpoint metadata/source hash mismatch")
        q = deque(state["queue"])
        proc = state["processed"]
        pex = state["projected"]
        amp = state["amplitude"]
        exc = state["excluded"]
        delegated = state["delegated"]
        fails = state["failure_details"]
        prior_runtime = state["runtime_seconds"]
        print(f"RESUME k={args.k} shard={args.shard_index}/{args.shard_count} processed={proc} queue={len(q)}", flush=True)
    else:
        q = deque(item for idx, item in assigned)
        proc = pex = amp = exc = delegated = 0
        fails = []
        prior_runtime = 0.0

    incomplete = False
    while q:
        elapsed = time.time() - started
        if args.slice_seconds and elapsed >= args.slice_seconds:
            incomplete = True
            break
        box, sheets = q.popleft()
        proc += 1
        if proc > args.max_boxes:
            fails.append(("limit", box, len(sheets)))
            break
        if max_j_upper(box) <= JMIN:
            continue
        if box[1] - box[0] > MAXX or box[3] - box[2] > MAXT:
            for child in split_box(box, sheets, roots):
                if max_j_upper(child) > JMIN:
                    q.append((child, tuple(sheets)))
            continue
        try:
            pr = projector_ratio(args.k, box, projected_cache)
            if lo(pr) > 1:
                pex += len(sheets)
                continue
        except Exception:
            pass
        try:
            if amplitude_impossible(args.k, box, boxcache, ampcache):
                amp += len(sheets)
                continue
        except Exception:
            pass
        unresolved = []
        by_c = defaultdict(list)
        for c, p in sheets:
            by_c[c].append(p)
        for c, parities in by_c.items():
            try:
                both = centered_both_parities_details(args.k, c, *box, boxcache, pointcache)
            except Exception as err:
                for p in parities:
                    fails.append(("eval", box, (c, p), repr(err)))
                continue
            for p in parities:
                sheet = (c, p)
                if inside_root(box, sheet, roots) is not None:
                    delegated += 1
                    continue
                hd, J, f0 = both[p]
                if not contains0(hd[0]) or not contains0(hd[1]):
                    exc += 1
                    continue
                try:
                    K = krawczyk(box, J, f0)
                except Exception:
                    K = None
                if K is not None:
                    if hi(K[0]) < box[0] or lo(K[0]) > box[1] or hi(K[1]) < box[2] or lo(K[1]) > box[3]:
                        exc += 1
                        continue
                    done = False
                    for xa, xb, ta, tb, m in roots.get(sheet, []):
                        if xa <= lo(K[0]) and hi(K[0]) <= xb and ta <= lo(K[1]) and hi(K[1]) <= tb:
                            delegated += 1
                            done = True
                            break
                    if done:
                        continue
                unresolved.append(sheet)
        if not unresolved:
            continue
        if max(box[1] - box[0], box[3] - box[2]) < args.min_width:
            fails.append(("terminal", box, tuple(unresolved)))
            continue
        for child in split_box(box, unresolved, roots):
            if max_j_upper(child) > JMIN:
                q.append((child, tuple(unresolved)))
        if proc % 500 == 0:
            print(
                f"PROGRESS k={args.k} shard={args.shard_index}/{args.shard_count} processed={proc} "
                f"queue={len(q)} projected={pex} amplitude={amp} excluded={exc} "
                f"delegated={delegated} fails={len(fails)} seconds={prior_runtime + time.time() - started:.1f}",
                flush=True,
            )

    runtime = prior_runtime + time.time() - started
    if incomplete:
        state = {
            "format": 1,
            "k": args.k,
            "shard_index": args.shard_index,
            "shard_count": args.shard_count,
            "source_sha256": sources,
            "queue": list(q),
            "processed": proc,
            "projected": pex,
            "amplitude": amp,
            "excluded": exc,
            "delegated": delegated,
            "failure_details": fails,
            "runtime_seconds": runtime,
        }
        atomic_pickle(state_path, state)
        status = "incomplete"
    else:
        status = "complete" if not fails and not q else "failed"
        if status == "complete":
            state_path.unlink(missing_ok=True)

    result = {
        "format": 1,
        "k": args.k,
        "shard_index": args.shard_index,
        "shard_count": args.shard_count,
        "status": status,
        "processed": proc,
        "projected": pex,
        "amplitude": amp,
        "excluded": exc,
        "delegated": delegated,
        "fails": len(fails),
        "queue": len(q),
        "runtime_seconds": runtime,
        "failure_examples": [repr(x) for x in fails[:10]],
        "source_sha256": sources,
    }
    write_outputs(outdir, result, manifest)
    print("FINAL " + json.dumps(result, sort_keys=True), flush=True)
    if status == "complete":
        return 0
    return 75 if status == "incomplete" else 1


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("k", type=int)
    parser.add_argument("--shard-index", type=int, default=0)
    parser.add_argument("--shard-count", type=int, default=1)
    parser.add_argument("--xmin", type=float, default=-16.75)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--state")
    parser.add_argument("--slice-seconds", type=float, default=0.0)
    parser.add_argument("--max-boxes", type=int, default=400000)
    parser.add_argument("--min-width", type=float, default=2e-7)
    args = parser.parse_args()
    if args.k < 7 or args.k % 2 == 0:
        parser.error("k must be odd and at least 7")
    return args


if __name__ == "__main__":
    raise SystemExit(verify(parse_args()))
