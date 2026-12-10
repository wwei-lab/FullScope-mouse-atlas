"""Read TSV members of the manuscript source ZIP without extracting the archive."""

import csv
import gzip
import io


def rows(bundle, *members):
    """Read the first available path (current name first, historical names after)."""
    for member in members:
        if member in bundle.namelist():
            break
    else:
        raise ValueError(
            f"Missing {' or '.join(members)} in {bundle.filename}. "
            "Pass the inner Data file S1 ZIP from the manuscript supplement."
        )
    with bundle.open(member) as raw:
        stream = gzip.GzipFile(fileobj=raw) if member.endswith(".gz") else raw
        with io.TextIOWrapper(stream, encoding="utf-8-sig", newline="") as table:
            yield from csv.DictReader(table, delimiter="\t")
