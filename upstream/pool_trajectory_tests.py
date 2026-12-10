"""Figure 3C: adjust chromosome-shard P values across a complete developmental series."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def bh(p):
    p = np.asarray(p, dtype=float)
    if not np.isfinite(p).all() or (p < 0).any() or (p > 1).any():
        raise ValueError("Expected finite P values in [0, 1]")
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    q = np.empty_like(p)
    q[order] = np.minimum.accumulate(ranked[::-1])[::-1].clip(max=1)
    return q


def pool(config, shard_dir):
    frames = []
    for chrom in json.loads(config.read_text())["chroms"]:
        completed_rows = int((shard_dir / (chrom + ".ok")).read_text())
        frame = pd.read_csv(shard_dir / (chrom + "_tests.tsv.gz"), sep="\t")
        if len(frame) != completed_rows:
            raise ValueError(f"Incomplete test shard for {chrom}")
        frames.append(frame)
    tests = pd.concat(frames, ignore_index=True)
    if tests.duplicated(["gene", "tissue", "isoform"]).any():
        raise ValueError("A trajectory occurs in more than one shard")
    for p, q in [("peq", "q_stability"), ("pch", "q_change"), ("pbig", "q_exceed020")]:
        tests[q] = bh(tests[p].where(tests.support >= 20, 1.0))
    return tests


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("shard_dir", type=Path, help="Completed EP or EN directory")
    parser.add_argument("output", type=Path, help="Output .tsv or .tsv.gz")
    args = parser.parse_args()
    tests = pool(args.config, args.shard_dir)
    tests.to_csv(args.output, sep="\t", index=False)
    for pp in (10, 15, 20):
        hits = (tests.q_change < 0.05) & (tests.span >= pp / 100)
        print(f"{pp} pp: {hits.sum()} of {len(tests)} trajectories")
