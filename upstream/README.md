# Analyses from study intermediates

Run these commands from the repository root. Paths in angle brackets denote your copies of the study inputs. The inventory and organ DTU scripts use the Python standard library. The other scripts use NumPy, pandas and, for the block and RBP screens, SciPy. The study analysis environment used Python 3.10.20, NumPy 2.2.6, pandas 2.3.3 and SciPy 1.15.2.

## Figure 1D,E · Reference transcript detection

    python upstream/reference_inventory.py F1_counts_by_stage.tsv.gz > inventory.tsv

Supply one row per gene/transcript with integer counts for the individual input columns. The default pools `E11.5 E13.5 E16.5 E P N`; E is the updated E18.5 input, P is the corrected first newborn and N is the second newborn. Use the deduplicated, uniquely assigned counts. The detection denominator is 125,424 GENCODE M33 reference transcripts. At least one pooled read establishes detection and at least 20 establish support. The pooled inventory yields 113,350 detected transcripts (90.37%) and 82,369 supported transcripts from 24,464 genes.

## Figure 2A,B · Organ DTU

    python upstream/organ_dtu.py DTU_vs_rest.tsv.gz > organ_dtu.tsv

The input contains all tested E16.5 organ-versus-rest contrasts, with columns `p_spatial`, `delta_IF`, `gene` and `organ`. Supply the complete test family, including nonsignificant tests. The script applies Benjamini–Hochberg correction across this family, then filters at an absolute difference of 0.15. It reports both genes with a change in either direction and genes with an enriched isoform. The across-organ union contains 1,633 and 1,411 genes, respectively.

## Figure 3C · Developmental tests

    python upstream/developmental_block_tests.py --baseline <baseline> --features <updated_features> --out <tests> EP 0
    python upstream/pool_trajectory_tests.py <baseline>/config.json <tests>/EP primary_tests.tsv.gz

Run the first command for every zero-based index in the `chroms` list of `config.json` before pooling. Repeat with `EN` for the alternative newborn. The baseline directory supplies the original `config.json`, `inputs/gene_locations.tsv`, `inputs/contexts.tsv` and per-sample feature shards under `features/`. The updated feature directory supplies the matched E, P and N read-level shards and completion markers. Use trusted study-generated pandas pickle files for these inputs. Use a fresh output directory for each run.

The shard test matches read length and quality across the four ages and resamples spatial blocks. The pooling step checks every shard, applies BH correction across the entire series, and reports changing trajectories at three observed ranges. At 10, 15 and 20 percentage points the primary series yields 3,103, 1,876 and 1,157 trajectories; the series with the second newborn yields 3,277, 1,925 and 1,180.

## Figure 4J · Contrasting cell-group trajectories

    python upstream/cell_trajectory_pairs.py within_organ_type_temporal_tests.tsv.gz cell_group_pairs.tsv

Use the full four-stage cell-group test table. One group must have change q < 0.05 and an observed range of at least 20 percentage points. The comparison group must meet the equivalence test at the study’s 20-point margin (q < 0.05) and have an observed range of at most 10 points. The groups must differ in both organ and label. The range criteria are applied again after leaving out E16.5. These criteria yield 17 candidate contrasts; the manuscript illustrates two. Data file S1 contains the selected profiles and the screened pairs under `Figure4J/`.

## Figure 5A,J · Pooled RBP screen

    python upstream/rbp/screen.py --organ-counts iso.pkl --tiles <tile_counts> --annotation regulator_annotation_universe.tsv --out <new_output_directory>

Supply the study-generated mouse-by-organ count matrix (`iso.pkl`, columns indexed by gene and isoform), the regulator annotation with `gene` and `RBP_SF`, and all seven per-mouse `*_tile400.tsv.gz` count files. The file prefixes are `E11native`, `E13native`, `E16main`, `E16other`, `E18all4`, `P0native` and `P0all5`. The tile columns are `s` (section), `x`, `y` (400-µm tile indices), `g`, `iso` and `N`. Keep the two E16.5-2 sections distinct. The script adjusts for section and depth, tests spatial-block associations, and adjusts isoform and gene tests separately. Outputs include `A_tests.tsv`, `J_tests.tsv.gz`, `J_iso_hits.tsv` and `J_summary.tsv`. The full run evaluates approximately 13 million isoform pairs.

## Figure 6E and table S6J · Matched proximity tests

    python upstream/local_app_aplp2.py map_bins.tsv.gz Tables/Table_6G.tsv conditional_enrichment.tsv

The bin map provides section, bin ID (`b`), 50-µm grid indices (`ix`, `iy`), organ and depth strata, *App-201* detection (`fixed`), distance to the nearest *App-201*-positive bin in µm (`dist_fixed`), and boolean *Aplp2* inclusion and skipping flags (`Included`, `Skipped`). Extract table S6G from Data file S1 for the count checks. The analysis tests same-bin and 200-µm proximity with organ/depth matching and with additional local 400-µm blocks. Correction covers the 96 post hoc comparisons for this pair across eight sections.
