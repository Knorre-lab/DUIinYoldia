# Historical R scripts

These scripts document earlier stages of figure preparation. Original figure numbers changed during revision. Personal working-directory commands were replaced with comments. Calculations and plotting choices were preserved. The scripts may require the original directory layout, spreadsheet exports, packages and interactive objects. They have not been tested as standalone programs.

| Historical file | Related panels | Historical inputs and current counterparts |
|---|---|---|
| [Figure1_CircularChromosome_bed_Yo.R](Figure1_CircularChromosome_bed_Yo.R) | 1 | Original genome FASTA and feature-rich annotation files. Related references and annotations are in `data/maps/`. |
| [Figure4X_CircularChromosome_RNAseq.R](Figure4X_CircularChromosome_RNAseq.R) | S2, S3 | Original genome files and transcriptomic coverage tables. See `data/maps/male.depth.tsv` and `female.depth.tsv`. |
| [Figure4&5.R](Figure4&5.R) | 4B, S4 | Uses RNAseqTrimmed.tsv. See `data/comparative/trimmed_counts.csv`. This file predates the current Figure 5 distance summary. |
| [Figure3_distances.R](Figure3_distances.R) | S5, S6 | Uses Mollusca_distances.tsv and Mollusca_distances_aa.tsv. See the divergence tables in `data/comparative/`. |
| [Figure6_dNdS.R](Figure6_dNdS.R) | 7 and an earlier S7 scatterplot | Uses dNdS.csv and divergence tables. The variable data_dist_co1 selects *cob*. See [limitations](../README.md#scope-and-limitations). |
| [DUIinYoldia.R](DUIinYoldia.R) | Superseded exploratory plots | Combines early distance, ω and expression work, including log₂ counts. Includes references to earlier dN_dS.tsv and dN_dS_model2.tsv exports. |

The related tables may differ in delimiter, column names, scope and formatting. Renaming them alone may be insufficient. For the tested reconstruction, use [the Python workflow](../README.md). For R alternatives written against the packaged inputs, see [optional/R](../optional/R/).
