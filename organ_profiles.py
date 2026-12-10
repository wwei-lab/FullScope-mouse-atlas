"""Compare E16.5 isoform usage profiles between individuals (Supplementary Figs. 4–6)."""
import argparse
import csv
import gzip
import io
import sys
from collections import defaultdict
from zipfile import ZipFile


def read_rows(bundle, member):
    with bundle.open("Figures_S4-S6/" + member) as stream:
        with gzip.open(stream, "rt") as table:
            yield from csv.DictReader(table, delimiter="\t")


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
    parser.add_argument("archive", help="Path to Supplementary_Data_v82.zip supplied with the manuscript")
    summarize(parser.parse_args().archive)
