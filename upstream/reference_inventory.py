"""Figure 1D,E: pool uniquely assigned transcript counts and count supported forms per gene."""

import argparse
import csv
import gzip
import sys
from collections import Counter


def summarize(table, stages, reference_transcripts):
    if reference_transcripts <= 0 or len(stages) != len(set(stages)):
        raise ValueError("Use a positive reference size and distinct sample columns")
    supported_per_gene = Counter()
    detected = 0
    seen = set()
    opener = gzip.open if table.endswith(".gz") else open
    with opener(table, "rt", encoding="utf-8-sig", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        missing = {"gene", "isoform", *stages}.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing columns: {sorted(missing)}")
        for row in reader:
            key = row["gene"], row["isoform"]
            if key in seen:
                raise ValueError(f"Duplicate gene/transcript row: {key}")
            seen.add(key)
            counts = [int(row[column]) for column in stages]
            if min(counts) < 0:
                raise ValueError(f"Negative count: {key}")
            total = sum(counts)
            detected += total >= 1
            if total >= 20:
                supported_per_gene[key[0]] += 1
    if detected > reference_transcripts:
        raise ValueError("Detected forms exceed the reference denominator")
    categories = Counter(min(4, n) for n in supported_per_gene.values())
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["reference", "detected", "detected_pct", "supported", "genes",
                     "genes_with_1", "genes_with_2", "genes_with_3", "genes_with_4plus"])
    writer.writerow([reference_transcripts, detected, 100 * detected / reference_transcripts,
                     sum(supported_per_gene.values()), len(supported_per_gene),
                     *(categories[i] for i in range(1, 5))])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", help="F1_counts_by_stage.tsv[.gz]")
    parser.add_argument("--stages", nargs="+", default=["E11.5", "E13.5", "E16.5", "E", "P", "N"])
    parser.add_argument("--reference-transcripts", type=int, default=125424)
    args = parser.parse_args()
    summarize(args.table, args.stages, args.reference_transcripts)
