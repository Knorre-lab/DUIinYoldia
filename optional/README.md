# Optional upstream and alternative workflows

Run commands from the repository root. These analyses are independent of the offline figure build. Results are written to `build/`.

## PAML branch fits

```bash
python optional/paml/run.py
python optional/paml/run.py --sample XZ7648 --gene cox1 --execute
```

With no arguments the script validates all 52 input triples, including the 53 taxa, codon counts, tree tips and branch labels. Execution requires PAML's `codeml` on PATH. The second command runs one optimization. Omit the two filters to run all fits. Each job has an isolated directory under `build/paml/`. Rerunning replaces the generated result in that directory. The supplied controls are the selected runs, not an exhaustive search over starting values. Numerical optima may vary. Check the log-likelihood differences and convergence before using new estimates. The default S12 script always uses the audited published-project reports and exclusions.

## Read mapping and consensus

The original coordinate-sorted BAMs are external inputs. Use only alignments against the supplied joint `optional/mapping/both_genomes.fa` reference and the original HISAT2 tags. Use a directory containing only the seven files named like `XZ7648_1_sorted.bam`. The current library set is recorded in `data/mapping/S5.tsv`.

```bash
bash optional/mapping/from_bam.sh /path/to/bams
python -m pip install biopython
python optional/mapping/orfan.py /path/to/bams
```

The first workflow requires Linux, Bash, GNU C++17 and zlib development headers. It compiles the original project scanner, recomputes S5B and COX1 tracks, and compares gene and library counts with the bundled table. The scanner is specific to these project BAMs. The second workflow regenerates ORFan consensus data and QC with the separate ORFan filters. Original read names may appear in newly generated files under `build/`. That directory is ignored by Git.

## R alternatives

Run only the scripts you need. R 4.2 or newer is recommended. Use ggplot2 3.4 or newer for the ggplot scripts.

| Command | Packages | Panels |
|---|---|---|
| `Rscript optional/R/comparative.R` | ggplot2 | 3B, 4B, 7, S4–S7 |
| `Rscript optional/R/maps.R` | circlize | Reference maps with composition, skew and available coverage |
| `Rscript optional/R/trees.R` | ape | CYTB and COX1 phylograms |
| `Rscript optional/R/orfan.R` | ggplot2, ggseqlogo, patchwork | S8, S9 |
| `Rscript optional/R/omega.R` | ggplot2 | S12 |

R alternatives are included for editing plots in the project's original environment. The default Python workflow was tested locally. See [the historical R scripts](../original_R_scripts/README.md) for earlier versions of the plots.
