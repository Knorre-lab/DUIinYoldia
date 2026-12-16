# Mitochondrial genome divergence in *Yoldia hyperborea*

Code and source data accompanying **Rapid divergence of male and female mitochondrial genomes in protobranch bivalve *Yoldia hyperborea***. The study also examines *Nuculana pernula* and compares mitochondrial lineages across bivalves.

The default Python workflow reconstructs Figures 1–8 and S1–S12 from archived data and artwork. It recalculates selected summaries and checks them against saved results. Several original figures were plotted in R. The [historical R scripts](original_R_scripts/README.md) document that work. See [scope and limitations](#scope-and-limitations) before interpreting differences between versions.

## Quick start

From the repository root on Linux or macOS, use Python 3.12.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python run.py
```

On Windows, create the environment with `py -3.12 -m venv .venv` and use `.venv\Scripts\python.exe` for the final two commands. After dependency installation the default build runs offline. It needs no R, BAM files or PAML installation.

The workflow writes 19 PNG/SVG pairs and a copy of the Figure 8 illustration to `build/`. It also writes intermediate tables. Run `python run.py distances` for one group, substituting any group below. A full build ends with verification. To recheck a completed build, run `python run.py check`.

![Overview of reconstructed panels](docs/figures.jpg)

## Figure guide

| Group | Figures | What the default workflow does |
|---|---|---|
| `maps` | 1, S2, S3 | Draws genome maps from FASTA and GFF files, computes GC content and skews, and plots supplied RNA depth. |
| `maps` | 3 | Draws archived alignment blocks and plots two sets of *cox2* similarity scores with the supplied observed identity of 49.64%. |
| `trees` | 2, 6, S1 | Displays supplied CYTB and NAD2/ORFan alignments and renders existing Newick trees. |
| `expression` | 4, S4 | Uses trimmed counts and feature lengths to reconstruct coverage and fit regressions for the two original gonadal libraries. Panel 4A uses existing artwork. |
| `distances` | 5, S11 | Calculates 715 pairwise entries from supplied codon alignments. Combines eligible three-gene comparisons with six archived comparisons from the original specimens. Figure 5 also uses a diagram template. |
| `comparative` | 7, S5–S7 | Plots supplied concatenated branch ω estimates and gene-specific nucleotide and amino acid divergences. |
| `scheme` | 8 | Copies the original conceptual illustration. |
| `trees` | S8, S9 | Displays the supplied ORFan nucleotide and protein consensus sequences. |
| `mapping` | S10, Table S5B | Checks saved counts for seven libraries and reconstructs the *cox1* tracks from the archived subset of displayed read ends. |
| `omega` | S12 | Checks specimen-level and reference estimates against QC records, orders genes by amino acid identity and draws the retained estimates using archived plotting coordinates. |

Useful outputs include `expression.csv`, `S4_fits.csv`, `S5B.tsv`, `S7_points.csv`, `pairwise.csv`, `Figure5_pairs.csv`, `Figure5_summary.csv`, `S12_QC.csv` and `S12_order.csv` under `build/`.

## Files and data

- [Data provenance and conventions](docs/DATA.md) describes the source tables, coordinates, thresholds and filtering. [Source inventory](checks/archive_sources.tsv) maps selected files to their earlier archive names.
- [data/](data/) contains the inputs used by the figure scripts in [scripts/](scripts/). [assets/](assets/) contains artwork. [checks/](checks/) holds reference outputs and a checksum manifest.
- [Optional workflows](optional/README.md) include PAML inputs for 52 specimen–gene fits, tools for recounting reads and calling ORFan consensus sequences from external BAM files, and alternative R plots.
- [Original R scripts](original_R_scripts/README.md) preserve earlier plotting and exploratory code. Their filenames reflect earlier figure numbers. The main build runs independently of them.

F and M denote mitotypes. Both occur in RNA from individuals of either sex. The *Yoldia* references are [PQ164718.1](https://www.ncbi.nlm.nih.gov/nuccore/PQ164718.1) (F) and [PP541907.1](https://www.ncbi.nlm.nih.gov/nuccore/PP541907.1) (M). The manuscript lists [PRJNA1577780](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1577780) for the seven additional RNA-seq libraries from four individuals.

## Scope and limitations

The workflow starts from intermediate data. Several upstream steps are documented in the manuscript only or represented by saved results. These include original assemblies and annotations, initial read mapping, generation of the full specimen consensus alignments, tree inference, simulation of *cox2* controls and the original comparative codeml analyses underlying Tables S2–S4. Raw reads, BAM files and some original spreadsheets are external. The repository contains selected supplementary data. Some panels use raster artwork. Layout and labels can differ from the manuscript.

| Figure | Points to consider when reusing the files |
|---|---|
| 1, S2, S3 | The reconstruction uses 200-bp circular windows at 100-bp intervals and log₁₀(1 + depth). Earlier R scripts use a nominal 100-bp window and log₁₀(depth). |
| 3 | The panel uses an archived alignment backbone. The manuscript describes MUSCLE for locating the syntenic region. The simulation design specified 1,000 replicates per null model. Each archived file contains 999 scores, all plotted. The reason for the difference is unknown. |
| 4, S4 | The Python code divides female depth by 0.9006. The ratio of summed trimmed counts across the 32 listed mitochondrial features, including rRNAs, is 1,224,405 / 1,359,473 ≈ 0.90065. The historical script uses 0.9006773. These totals differ from whole-library read counts. Values below one are set to one before log transformation for display and regression. |
| 6 | The reconstruction retains historical names. The revised figure uses *Ruditapes philippinarum*, *Macoma balthica*, *Arcuatula senhousia* and *Magallana gigas* for labels stored as *Venerupis philippinarum*, *Limnecola balthica*, *Musculista senhousia* and *Crassostrea gigas*, respectively. |
| S7 | The reconstruction uses *cox1* divergence. The historical R scatterplot selects *cob* (*cytb*). The locus used in the submitted panel remains unconfirmed. |
| S12 | Nine of 62 displayed specimen-level branch estimates come from fits with convergence warnings, including both *nad2* estimates for XZ7648. See the convergence_warning and include_plot columns of `build/S12_QC.csv`. Interpret flagged values cautiously. |

## Validation

The default build checks output file integrity, the pairwise comparison table, six Figure 5 contrasts, S4 fits, ORFan call counts and S12 gene order. Agreement with archived outputs does not establish that the upstream analyses are correct or that all figures match the manuscript visually.

Run `python optional/paml/run.py` without arguments to validate the 52 input sets. The default build and PAML input validation were tested locally. R scripts, BAM processing, codeml optimizations and the hosted GitHub Actions workflow were not run for this release. The [workflow](.github/workflows/figures.yml) is configured to run the Python build and upload its outputs as an artifact.

To verify all distributed files except the checksum manifest itself, run `sha256sum -c checks/SHA256SUMS` on Linux or `shasum -a 256 -c checks/SHA256SUMS` on macOS.
