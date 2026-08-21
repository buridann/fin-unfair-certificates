#!/usr/bin/env python3

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "c1c"))

import mpmath as mp

import c1c_verify as verify
from c1c_interval import abs_lower, abs_upper, hi, iv, lo


def main():
    for k in (23, 25, 27, 29):
        boxes = verify.all_initial_boxes(k, -16.75)
        assert len(boxes) == 77
        assert len(verify.root_map(k)) == 17
        for shard_count in (1, 7, 16, 32):
            assigned = [
                idx
                for shard in range(shard_count)
                for idx in range(len(boxes))
                if idx % shard_count == shard
            ]
            assert sorted(assigned) == list(range(len(boxes)))
            assert len(set(assigned)) == len(boxes)

    x = iv.exp(iv.mpf(["-1.1", "0.3"]))
    assert lo(x) <= mp.exp(mp.mpf("-1.1"))
    assert hi(x) >= mp.exp(mp.mpf("0.3"))

    z = iv.mpc(["-2.1", "1.3"], ["-0.7", "3.2"])
    assert abs_upper(z) >= mp.sqrt(mp.mpf("2.1") ** 2 + mp.mpf("3.2") ** 2)
    assert abs_lower(z) == 0

    print("structural tests passed")


if __name__ == "__main__":
    main()
