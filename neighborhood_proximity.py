"""Figure 6C–E: calculate directional proximity and same-bin overlap by section."""

import argparse
import csv
import sys
from zipfile import ZipFile

from atlas_tables import rows


def summarize(archive):
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["section", "query", "reference", "metric", "numerator", "denominator", "fraction"])
    with ZipFile(archive) as bundle:
        for row in rows(bundle, "Tables/Table_6D.tsv"):
            shared = int(row["Shared bins"])
            query_bins = int(row["Sdc3 bins"])
            union = query_bins + int(row["Ncan bins"]) - shared
            near = int(row["Sdc3 near Ncan"])
            for metric, n, total in [("near_200um", near, query_bins),
                                      ("same_bin", shared, query_bins),
                                      ("jaccard", shared, union)]:
                writer.writerow([row["Section"], "Sdc3-201", "Ncan-201", metric, n, total,
                                 n / total if total else ""])
        for row in rows(bundle, "Tables/Table_6G.tsv"):
            for form in ["Included", "Skipped"]:
                n, total = int(row[form + " near"]), int(row[form + " bins"])
                writer.writerow([row["Section"], "Aplp2 exon " + form.lower(), "App-201",
                                 "near_200um", n, total, n / total if total else ""])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    summarize(parser.parse_args().archive)
