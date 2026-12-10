# FullScope mouse organogenesis atlas

Analysis code for *A whole-body spatiotemporal atlas of full-length RNA isoforms during mouse organogenesis*. We used Fullscope-seq and matched spatial transcriptomics to map RNA isoform usage in mouse whole-body sections at E11.5, E13.5, E16.5, E18.5 and birth (P0).

The study is registered at CNCB under BioProject [PRJCA083005](https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA083005). The scripts below reproduce selected analyses from each of the six main figures.

## Analyses from Data file S1

Use Python 3.8 or later. The six commands use only the standard library. Supply the inner source archive from the manuscript supplement (`Data_file_S1_v89.zip` for the current release). Each command reads the ZIP directly and writes a TSV to standard output. The Fig. 2 and Fig. 3 commands also recognize the earlier supplement directory names.

```sh
python myl6_usage.py Data_file_S1_v89.zip > fig1_myl6.tsv
python organ_profiles.py Data_file_S1_v89.zip > fig2_replicates.tsv
python developmental_usage.py Data_file_S1_v89.zip > fig3_primary.tsv
python cellular_contributions.py Data_file_S1_v89.zip > fig4_spinal_cord.tsv
python rbp_associations.py Data_file_S1_v89.zip > fig5_rbp.tsv
python neighborhood_proximity.py Data_file_S1_v89.zip > fig6_proximity.tsv
```

| Figure | Input within the source archive | Calculation |
| --- | --- | --- |
| 1F,G | `Tables/Table_1E.tsv` | Calculate the organ-wide fractions of *Myl6-201*, *Myl6-206* and other transcripts from all assigned *Myl6* reads, before display downsampling. |
| 2, cross-individual organ profiles | `Figures_S3-S5/genomewide_gene_organ_profiles.tsv.gz` and `genomewide_matched_fractions.tsv.gz` in the same directory | Calculate each isoform’s fraction from the two mice’s read counts. For each eligible gene–organ profile, total variation distance is half the sum of absolute differences in those fractions. |
| 3C | `Figure_S6/all_17223_trajectories.tsv` | Count trajectories satisfying adjusted P < 0.05 and usage ranges of at least 10, 15 or 20 percentage points. Add `--alternative-newborn` to use the four-stage series with P0-2 as its newborn endpoint. |
| 4F | `Tables/Table_4C.tsv` | Weight each modeled cell group’s *Myl6-201* usage outside the spinal cord by its share of spinal cord *Myl6* reads among modeled groups. Compare the prediction (45.9%) with the observed spinal cord fraction (46.4%). |
| 5J | `Figure_S10/J_iso_hits.tsv` | Group the 12,309 passing isoform pairs by regulator and target gene. Of 4,791 distinct gene pairs, 2,975 lack a significant matched gene-level association. The full screen produces the adjusted P values used here. |
| 6C–E | `Tables/Table_6D.tsv` and `Tables/Table_6G.tsv` | Calculate same-bin overlap and the fraction of *Sdc3-201* bins within 200 µm of *Ncan-201*. Calculate the analogous fraction near *App-201* separately for *Aplp2* exon inclusion and skipping. The denominator is the number of bins positive for the query form. |

## Analyses from upstream inputs

The [upstream analysis guide](upstream/README.md) gives commands and input specifications for the atlas detection inventory, organ DTU counts, developmental block tests, changing/stable cell-group screen, pooled RBP tests and locally matched ligand–receptor enrichment. These commands take study intermediates in addition to Data file S1.
