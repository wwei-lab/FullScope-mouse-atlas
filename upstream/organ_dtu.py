"""Figure 2A,B: adjust all organ-versus-rest tests and count distinct DTU genes."""

import argparse
import csv
import gzip
import sys
from collections import defaultdict


def summarize(table):
    opener = gzip.open if table.endswith(".gz") else open
    with opener(table, "rt", encoding="utf-8-sig", newline="") as stream:
        tests = [(float(r["p_spatial"]), r["organ"], r["gene"], float(r["delta_IF"]))
                 for r in csv.DictReader(stream, delimiter="\t")]
    if not tests or any(not 0 <= p <= 1 for p, *_ in tests):
        raise ValueError("Expected the complete family of organ-versus-rest P values")
    # BH step-up cutoff for q < 0.05, applied before the 15-point effect cutoff.
    tests.sort(key=lambda row: row[0])
    n = len(tests)
    keep = max((i for i, (p, *_) in enumerate(tests, 1) if p < 0.05 * i / n), default=0)
    organs = {row[1] for row in tests}
    changed, enriched = defaultdict(set), defaultdict(set)
    for _, organ, gene, effect in tests[:keep]:
        if abs(effect) >= 0.15:
            changed[organ].add(gene)
        if effect >= 0.15:
            enriched[organ].add(gene)
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["organ", "DTU_genes", "genes_with_an_enriched_isoform"])
    for organ in sorted(organs):
        writer.writerow([organ, len(changed[organ]), len(enriched[organ])])
    writer.writerow(["All organs (union)", len(set().union(*changed.values())),
                     len(set().union(*enriched.values()))])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", help="Complete DTU_vs_rest.tsv[.gz], including nonsignificant tests")
    summarize(parser.parse_args().table)
