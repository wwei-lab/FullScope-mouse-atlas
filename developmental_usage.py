"""Summarize developmental changes in organ isoform usage (Fig. 3C)."""
import argparse
import csv
import io
import sys
from collections import Counter
from zipfile import ZipFile


def summarize(archive):
    member = "Figure_S7/all_17223_trajectories.tsv"
    with ZipFile(archive) as bundle, bundle.open(member) as table:
        rows = list(csv.DictReader(io.TextIOWrapper(table), delimiter="\t"))
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["minimum_range_pp", "tested", "passing", "organ", "passing_in_organ"])
    for cutoff in (10, 15, 20):
        passing = Counter(row["tissue"] for row in rows
                          if float(row["q_change"]) < 0.05 and float(row["span"]) >= cutoff / 100)
        for organ in sorted({row["tissue"] for row in rows}):
            writer.writerow([cutoff, len(rows), sum(passing.values()), organ, passing[organ]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", help="Path to Supplementary_Data_v82.zip supplied with the manuscript")
    summarize(parser.parse_args().archive)
