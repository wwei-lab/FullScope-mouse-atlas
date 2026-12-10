"""Figure 5J: summarize isoform hits and the corresponding gene-level tests."""

import argparse
import csv
import sys
from zipfile import ZipFile

from atlas_tables import rows


def summarize(archive):
    pairs = {}
    isoform_pairs = set()
    with ZipFile(archive) as bundle:
        for row in rows(bundle, "Figure_S10/J_iso_hits.tsv"):
            # The input contains passing tests. Its q values were adjusted
            # over the original families, before this table was exported.
            if not (float(row["q"]) < 0.05 and abs(float(row["effect"])) >= 0.05):
                raise ValueError("Unexpected nonpassing row in J_iso_hits.tsv")
            pair = (row["reg"], row["target"])
            iso_pair = (pair, row["r_iso"], row["t_iso"])
            if iso_pair in isoform_pairs:
                raise ValueError(f"Repeated isoform pair {iso_pair}")
            isoform_pairs.add(iso_pair)
            gene_q = float(row["gene_q"])
            if pairs.setdefault(pair, gene_q) != gene_q:
                raise ValueError(f"Inconsistent gene-level q for {pair}")
    both = sum(q < 0.05 for q in pairs.values())
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["isoform_hits", "gene_pairs", "significant_at_both_levels",
                     "isoform_only_gene_pairs", "isoform_only_fraction"])
    writer.writerow([len(isoform_pairs), len(pairs), both, len(pairs) - both,
                     (len(pairs) - both) / len(pairs)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    summarize(parser.parse_args().archive)
