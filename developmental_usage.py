"""Summarize developmental changes in organ isoform usage (Fig. 3C)."""
import argparse
import csv
import sys
from collections import Counter
from zipfile import ZipFile
from atlas_tables import rows as read_rows


def summarize(archive, alternative=False):
    member = ("P0_2_alternative_17959_trajectories.tsv" if alternative
              else "all_17223_trajectories.tsv")
    with ZipFile(archive) as bundle:
        rows = list(read_rows(bundle, "Figure_S6/" + member, "Figure_S7/" + member))
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["minimum_range_pp", "tested", "passing", "organ", "passing_in_organ"])
    for cutoff in (10, 15, 20):
        passing = Counter(row["tissue"] for row in rows
                          if float(row["q_change"]) < 0.05 and float(row["span"]) >= cutoff / 100)
        for organ in sorted({row["tissue"] for row in rows}):
            writer.writerow([cutoff, len(rows), sum(passing.values()), organ, passing[organ]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", help="Manuscript source-data ZIP")
    parser.add_argument("--alternative-newborn", action="store_true",
                        help="Use P0-2 as the newborn endpoint")
    args = parser.parse_args()
    summarize(args.archive, args.alternative_newborn)
