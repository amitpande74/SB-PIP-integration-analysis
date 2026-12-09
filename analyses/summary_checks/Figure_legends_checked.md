# Checked figure legends

## 01_foldx_binding_summary_checked

Predicted changes in SB-PIP:PCNA interaction energy, transcribed from canonical_vs_noncanonical_ddg_data.tsv. The file contains eight model-derived values; raw FoldX inputs and outputs were not supplied. Q40/V43/Y46 are highlighted solely as the three positions discussed in the earlier response. K47 is motif position 8, not an x-position in the canonical Qxx-hydrophobic-xx-aromatic-aromatic pattern. No folding-stability thresholds, affinity measurements, replicate uncertainty or folding classifications are inferred.

## 02_plddt_confidence_checked

Prediction-confidence summaries recomputed from plddt_per_variant_table.tsv. Panel A displays the eight reported residue means at positions 40-47 for each genotype. The source table contains one confidence record per WT residue and summaries of five records per mutant residue. Panel B is the arithmetic mean of the eight residue means. No error bar is shown because the standard deviation of five modelwise regional means cannot be reconstructed from per-residue marginal summaries without their covariance. The source records have not been independently recovered from AlphaFold JSONs. These confidence values do not establish folding stability, accuracy of mutation-induced conformational changes, or absence of alternative conformations.

## 03_annotation_overlap_checked

Mutually exclusive site categories recalculated from rev2_3_per_variant_overlap_data.tsv only. This table reports 126,846 total sites, 627 microsatellite-associated sites, 10,051 perfect-palindrome-associated sites and 55 sites associated with both annotations. The shared sites represent 0.04336% of all sites, 0.5472% of palindrome-associated sites and 8.7719% of microsatellite-associated sites. The separate microsatellite-composition table reports different microsatellite counts for four variants; those counts are not silently merged or substituted here. This figure describes the supplied aggregate table; it does not demonstrate independence from sequence composition, low complexity or TA availability, and no new genomic intersections were performed.

## 04_alignment_columns_checked

The supplied FASTA is a seven-row, 355-column alignment. The SB row contains 110 ungapped residues, and SB residues 40-47 map to alignment columns 127-134. Shading indicates identity to the SB residue, grey indicates a gap, and outlined columns are Q40, V43 and Y46. The V43-aligned I/V/L count is 4/7 including gaps and the SB reference, or 4/5 among nongap entries; excluding SB it is 3/6 or 3/4, respectively. The source FASTA contains names but no accession identifiers. This is a reproducible description of that file, not a validated evolutionary conservation analysis or evidence of PCNA binding in other transposases.

## 05_binding_vs_microsatellite_exploratory

New exploratory calculation using the seven mutants with both supplied binding-energy and microsatellite-overlap summaries. Microsatellite frequency is n_MS/n_total from rev2_3_per_variant_overlap_data.tsv; binding-energy values come from canonical_vs_noncanonical_ddg_data.tsv. WT and I42A were not imputed. Pearson r=0.84556, two-sided exact permutation P=0.03036 (153 of all 5,040 permutations); approximate Fisher-z 95% confidence interval 0.2546-0.9767. Spearman rho=0.85714, exact permutation P=0.02381. Substitution of the composition-table microsatellite counts gives Pearson r=0.84349 and exact P=0.03075. All tests are exploratory and unadjusted for multiplicity; the source and rank comparisons are sensitivity checks of one association. Leave-one-variant-out Pearson r ranges from 0.75025 to 0.97938 for the overlap source. The large phenotype difference between T41A and V43A despite similar predicted binding-energy changes limits a simple energy-only explanation. The analysis does not measure PCNA affinity, establish a causal mechanism or replace TA-normalised targeting analysis.
