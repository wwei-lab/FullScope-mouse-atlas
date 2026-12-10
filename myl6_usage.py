"""Figure 1F,G: calculate organ-wide Myl6 usage from all assigned reads."""

import argparse
import csv
import sys
from zipfile import ZipFile

from atlas_tables import rows


def summarize(archive):
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["organ", "isoform", "isoform_reads", "gene_reads", "usage"])
    with ZipFile(archive) as bundle:
        for row in rows(bundle, "Tables/Table_1E.tsv"):
            total = int(row["all"])
            first, second = int(row["201"]), int(row["206"])
            other = total - first - second
            if total <= 0 or min(first, second, other) < 0:
                raise ValueError(f"Inconsistent Myl6 counts for {row['organ']}")
            for label, count in [("Myl6-201", first), ("Myl6-206", second), ("Other", other)]:
                writer.writerow([row["organ"], label, count, total, count / total])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    summarize(parser.parse_args().archive)
