"""Figure 4J: screen cross-organ cell groups for contrasting developmental trajectories."""
import argparse
import numpy as np
import pandas as pd

def select(tests):
    change = tests[(tests.q_change < 0.05) & (tests.IF_range >= 0.20) & (tests.n_stages == 4)]
    stable = tests[(tests.q_stable < 0.05) & (tests.IF_range <= 0.10) & (tests.n_stages == 4)]
    pairs = change.merge(stable, on=['gene', 'isoform'], suffixes=('_A', '_B'))
    pairs = pairs[(pairs.tissue_A != pairs.tissue_B) & (pairs.label_A != pairs.label_B)].copy()
    ages = ['IF_E13.5', 'IF_E18.5', 'IF_P0']
    for group in ['A', 'B']:
        columns = [age + '_' + group for age in ages]
        pairs['range_' + group + '_no16'] = np.ptp(pairs[columns].to_numpy(), axis=1)
    return pairs[(pairs.range_A_no16 >= 0.20) & (pairs.range_B_no16 <= 0.10)]

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tests", help="within_organ_type_temporal_tests.tsv.gz")
    parser.add_argument("output", help="TSV of passing pairs")
    args = parser.parse_args()
    select(pd.read_table(args.tests)).to_csv(args.output, sep='\t', index=False)
