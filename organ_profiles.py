"""Compare E16.5 isoform usage profiles between individuals (Fig. 2)."""
import argparse
import csv
import sys
from collections import defaultdict
from zipfile import ZipFile
from atlas_tables import rows


def read_rows(bundle, member):
    yield from rows(bundle, "Figures_S3-S5/" + member, "Figures_S4-S6/" + member)


def summarize(archive):
    distances = defaultdict(float)
    with ZipFile(archive) as bundle:
        eligible = {(r["gene"], r["organ"]) for r in
                    read_rows(bundle, "genomewide_gene_organ_profiles.tsv.gz")
                    if r["primary"].lower() == "true"}
        for row in read_rows(bundle, "genomewide_matched_fractions.tsv.gz"):
            key = row["gene"], row["organ"]
            if key in eligible:
                first = int(row["reads_E16.5-1"]) / int(row["gene_reads_E16.5-1"])
                second = int(row["reads_E16.5-2"]) / int(row["gene_reads_E16.5-2"])
                distances[key] += abs(first - second) / 2
    if distances.keys() != eligible:
        raise ValueError("Missing matched isoform counts for eligible gene–organ profiles")
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["gene", "organ", "total_variation_distance"])
    for (gene, organ), distance in sorted(distances.items()):
        writer.writerow([gene, organ, format(distance, ".10g")])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", help="Manuscript source-data ZIP")
    summarize(parser.parse_args().archive)
