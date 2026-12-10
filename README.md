# FullScope mouse organogenesis atlas

Analysis code for *A whole-body spatiotemporal atlas of full-length RNA isoforms during mouse organogenesis*. We used Fullscope-seq and matched spatial transcriptomics to map RNA isoform usage in mouse whole-body sections at E11.5, E13.5, E16.5, E18.5 and birth (P0).

The study is registered at CNCB under BioProject **PRJCA083005**. This repository contains selected analyses of the processed tables that accompany the manuscript.

## Reproduce the analyses

Both scripts use Python 3.8 or later and its standard library. Supply the inner source-data archive, `Supplementary_Data_v82.zip`, from the manuscript supplement. The scripts read the compressed tables directly and write tab-separated results to standard output.

```sh
python developmental_usage.py Supplementary_Data_v82.zip > developmental_usage.tsv
python organ_profiles.py Supplementary_Data_v82.zip > organ_profiles.tsv
```

**Developmental changes (Fig. 3C).** The first script uses the adjusted P value and the observed usage range for each isoform–organ trajectory across E13.5, E16.5, E18.5 and P0. It counts trajectories per organ at three effect-size thresholds. Of 17,223 tested trajectories, 3,103, 1,876 and 1,157 pass the 10-, 15- and 20-percentage-point cutoffs, respectively, at adjusted P < 0.05. Input table: `Figure_S7/all_17223_trajectories.tsv`.

**Agreement between E16.5 individuals (Supplementary Figs. 4–6).** The second script recomputes total variation distance for every gene–organ profile marked `primary` in the supplement. For each isoform it divides its read count by the gene read count in the same organ and individual, then takes half the sum of absolute differences across the gene’s isoforms. A distance of zero indicates identical usage profiles. Inputs: `genomewide_gene_organ_profiles.tsv.gz` and `genomewide_matched_fractions.tsv.gz` under `Figures_S4-S6/`.
