# Data provenance and conventions

See [scope and limitations](../README.md#scope-and-limitations) for differences between the reconstruction and the original analyses. The descriptions below refer to the Python build.

## Sources

The selected files from the original technical archive are listed in [archive_sources.tsv](../checks/archive_sources.tsv). The first column is relative to the data directory. The second is relative to the original archive. The plotting code is independent of the original workstation and filenames.

| Local inputs | Project source |
|---|---|
| `comparative/concatenated_omega.csv` | Mollusca_dataset, dN/dS_all_genes_model1, columns A–D |
| `comparative/divergence_nt.csv`, `divergence_aa.csv` | Sequence_divergence_nucl and Sequence_divergence_aa, columns A–D |
| `comparative/trimmed_counts.csv` | DeSeq2 trimmed, columns A–E, 32 annotated features |
| `comparative/original_pairs.csv` | trans_distance_male_female, lower triangles for COX1, COX2 and COX3 |
| `codons/` | Supplementary Dataset S3, aligned_CDS in yoldia_10_sequences_codons.zip and the overlap thresholds in Pairs_detail |
| `mapping/` | S3 revision data for Table S5B and Figure S10. The four window counts were transcribed from the saved tracks. Displayed read names were replaced with local IDs. |
| `orfan/` | S3 ORFan consensus FASTA, translations and per-library quality statistics |
| `omega/` | S3 model-2 reports, model-1 reference rows, exclusion flags, display positions and density coordinates |
| `optional/paml/` | Per-specimen full53 model-2 result archives. Input triples were selected by matching the report log likelihood for every locus. |
| `assets/` | Authors’ workflow, comparative diagram template and conceptual illustration |

The project R files were curated by analysis. The expression and simulation sections of test_script.R and Pictures_to_art.R informed the comparative plots. Circular_maps_r.R and the GC/skew calculations in CircularChromosome_gff.R informed the genome maps. The genome_map_alignment.R and Phylotree_construction.R workflows were adapted to the bundled blocks, annotations and trees. Unrelated exercises, duplicate scripts and local machine paths were removed.

## Biological units

F and M denote mitochondrial lineages. They do not specify the sex of the specimen. XZ7647 and XZ7648 are male. XZ7664 and XZ7665 are female. Suffix 1 denotes gonad, 6 denotes gill. Seven libraries are kept separate for read counts. Consensus sequences and model-2 fits are grouped by specimen. The alignment tags 647, 648, 664 and 665 refer to these four specimens. Original gonadal RNA came from ZMMU WS30680 (female) and WS20682 (male).

Yoldia F and M reference accessions are PQ164718.1 and PP541907.1. The technical joint BAM reference has its own sequence origins. Use its coordinates for read tracks. GFF intervals are 1-based inclusive, while `mapping/features.tsv` is 0-based half-open. COX1 track start and end positions are 1-based inclusive.

## Figure-specific details

- **1, S2, S3.** Reference lengths are 26,278 bp for Nuculana, 20,771 for Yoldia M and 25,329 for Yoldia F. GC proportion and skews are computed every 100 bp over 200 bp circular windows. The lowest GC decile is highlighted. RNA track height is log₁₀(1 + depth) scaled within each panel.
- **2, 6, S1.** The supplied trees are rerooted on Lottia goshimai for rendering. Edge supports are retained. The CYTB panel shows alignment columns 90–149. The NAD2/ORFan panel shows columns 27–146. Both intervals are 1-based inclusive and the full supplied alignments are retained.
- **3.** The synteny diagram uses the original backbone with the current GFF annotation. The red outline marks the male COX2 interval. Each score file contains 999 values. The observed value 49.64% and half-percentage-point histogram bins come from Pictures_to_art.R.
- **4 and S4.** A reconstruction from the source columns gives depth = trimmed count × 150 / gene length, divided by 0.9006 for female gonadal RNA. Plotted values are log₁₀(max(depth, 1)). The floor applies to the display and model, while unfloored depths are retained in the output CSV. The two fitted slopes round to 0.96 and 0.53, with R² of 0.98 and 0.74. The label positions refer to the supplied row order.
- **5 and S11.** Compare A/C/G/T only. Require at least 150 comparable bases and at least half the shorter complete reference CDS. Use an equal-weight mean over COX1, COX2 and COX3 only when all three pass. The four group codes 0–3 are female F, female M, male F and male M. Within-sex contrasts pair the two lineages from one specimen. Between-sex contrasts use eligible pairs within each source dataset. The original six comparisons are included once each. No original-to-XZ comparisons are inferred. Means and ranges retain full precision until Figure 5 is formatted to four decimals.
- **7 and S5–S7.** Model-1 values are taken from the concatenated analysis. Lines link within-species pairs. S5 and S6 each show 14 species × 12 loci. S7 uses COX1 nucleotide divergence and concatenated ω for the 14 matching pairs, as selected for the reconstruction. The historical R script selects CYTB. The locus in the submitted panel remains unconfirmed.
- **S8–S9.** M reference interval 19032–19391 includes the stop codon. N and X denote unresolved sites. The protein logo summarizes called sample residues and excludes the reference.
- **S10.** The most informative gap-free 500-nt window contains 60 diagnostic sites. Each lineage must have at least one callable sequence per sex at a marker, and all callable sequences must agree with the corresponding reference. F positions 158–657 and M positions 143–642 are BAM coordinates. Base quality is at least 30. The subset contains 195 displayed read ends. Unique alignments have NH = 1 and MAPQ 30–254, excluding secondary, supplementary, unmapped, QC-failed and marked duplicate records. The longest aligned overlap assigns the gene. Ties are excluded.
- **S12.** The 104 specimen branch entries comprise 62 retained values, 29 absent sample branches, 12 flagged near-zero dS or boundary estimates and one additional unstable estimate (ω > 0.5 and dS < 0.02). The 24 reference entries contain 22 reported estimates. The primary plot uses 84 points. Missing sample branches never inherit a GenBank estimate. CYTB1 compares the additional F copy to the single M CYTB. Only groups with at least three eligible specimen estimates have a violin. Gene order uses amino acid identity under mitochondrial code 5, omitting unresolved and stop codons.
