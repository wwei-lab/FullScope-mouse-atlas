"""Figure 4F: estimate spinal cord Myl6-201 usage from cell-group contributions."""

import argparse
import csv
import sys
from zipfile import ZipFile

from atlas_tables import rows


def summarize(archive):
    with ZipFile(archive) as bundle:
        groups = list(rows(bundle, "Tables/Table_4C.tsv"))
    modeled = [row for row in groups if row["In model"].lower() == "true"]
    cord_weight = sum(int(row["Cord gene reads"]) for row in modeled)
    predicted = 0.0
    for row in modeled:
        weight = int(row["Cord gene reads"]) / cord_weight
        if weight:
            rest_usage = int(row["Rest isoform reads"]) / int(row["Rest gene reads"])
            predicted += weight * rest_usage

    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["region", "estimate", "usage"])
    writer.writerow(["Spinal cord", "predicted", predicted])
    for label, prefix in [("Spinal cord", "Cord"), ("Other organs", "Rest")]:
        numerator = sum(int(row[prefix + " isoform reads"]) for row in groups)
        denominator = sum(int(row[prefix + " gene reads"]) for row in groups)
        writer.writerow([label, "observed", numerator / denominator])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    summarize(parser.parse_args().archive)
