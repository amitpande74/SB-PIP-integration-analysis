# Dataset provenance and interpretation

The [file manifest](../manifests/file_manifest.tsv) records the archived files and checksums; [external sources](../manifests/external_sources.tsv) records retrieval sources. The distinctions below are needed before combining files from different stages of the project.

## Legacy WT/PIP-variant intervals

The original [BED archive](../SB_WT_PIP_mutants.zip) contains eight files, also available under [data/legacy_hg19](../data/legacy_hg19): `sb_wt.bed`, `Q40A.bed`, `T41A.bed`, `V43A.bed`, `R44A.bed`, `K45A.bed`, `Y46A.bed` and `K47A.bed`.

These contain BED3 intervals. The hg19 annotation is supported by associated analysis paths and contig names; it is not embedded in every BED record. WT intervals are 43 bp; variant files contain different and sometimes variable lengths. Strand, library identity and insertion-junction convention are not established by BED3 alone. Preserve the supplied coordinates and obtain the mapping rule before constructing TA-centred sequence windows.

The original [notebook export](../g4_and_palindromes_triplexes.py) contains repeated and partly conflicting analysis fragments. It records historical work but does not, by itself, identify which implementation generated every reported result. A file being preserved does not make every code block an endorsed current method.

## Published CD4 T-cell insertions

`GSM1419001_sites.SB.tab.txt.gz` is the published WT SB cohort associated with [GSE58744](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE58744) and [GSM1419001](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1419001). The deposited coordinates are hg18. It is distinct from the later hg38 T-cell working data.

The original cohort and its motif-matched controls must be harmonised to a common genome build before comparison with the processed hg38 timing reference. The archived later-cohort calculation is not a substitute for that analysis. The source file and metadata are retained under [data/public](../data/public).

## Timing references

The selected-column file derives from the shared processed matrix of [GSE130372](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130372). Its intervals are hg38, nominally 50 kb. Source column 88 is `Tlymph`; columns 42 and 43 both carry the label `GM06990` and are retained separately with their source-column identifiers. See [replication_timing](../data/public/replication_timing) and [source_metadata](../data/public/source_metadata).

The original T-cell measurement is [GSM931329](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM931329) in [GSE37987](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37987), an early/late Repli-chip profile originally measured on an hg18 array. It is not a six-fraction Repli-seq dataset. Six cell-cycle fractions cannot be recovered from a single early/late ratio. The duplicate GM06990 column labels alone do not authenticate independent biological-replicate identities.

The available normal T-cell reference is not donor matched to the integration experiments. Reference similarity does not eliminate cell-type, activation-state or genomic-coverage limitations.

## Later T-cell GSH working files

The scientific report in [reports/tcell](../reports/tcell) describes an existing analysis using one published GSH definition and a TA-based background. Available files in [gsh_subsets](../data/tcell/gsh_subsets) agree with the reported overlap counts. However, the available [full-WT candidate](../data/tcell/recovered_wt) does not contain all coordinates in the provided WT GSH subset.

The source relationship must be established before combining those files or extending the analysis to alternative definitions. Matching aggregate counts does not establish coordinate-level provenance. This is an input-lineage issue; the check alone does not identify which historical file or report is incorrect.

The recovered coordinate-preparation material is preserved in [archive/tcell_coordinate_preparation](../archive/tcell_coordinate_preparation). Its hg38, SB100X and T-cell labels derive from the recovered workflow and should remain linked to that source history.

## Structural and sequence summaries

The [earlier figures and tables](../archive/earlier_bioinformatics/figures_tables) are preserved as sources. [Later checks](../analyses/summary_checks) distinguish predicted interface-energy changes from folding-energy changes, record unresolved RMSD definitions, and correct descriptive reporting where supported by the supplied values. A checked aggregate table does not replace raw model outputs.

The supplied seven-sequence alignment lacks sufficient source identifiers to establish every sequence's identity and positional homology. Its descriptive counts must not be interpreted as proof of family-wide PCNA-mechanism conservation or lineage-specific motif origin.

## Annotation samples

[nonb_samples](../data/public/nonb_samples) contains retrieved mirror-repeat/Z-DNA annotation samples and source records. These samples are not a complete genome-wide feature catalogue. Coordinate conversions and build-specific annotations must be defined before using them in the common feature analysis.

## Archived analyses

The [sequence-preference pilot](../archive/tcell_sequence_pilot) retains existing exploratory work, including saved models. Original sequence FASTAs remain missing. Its model artefacts and outputs do not establish end-to-end reproducibility from the currently available inputs.

The [additional timing calculation](../archive/timing_on_hold) uses the later recovered WT candidate and its existing random-TA sample. It does not analyse the published hg18 cohort and contains no WT–K47A comparison. It remains **on hold for manuscript use** because input/cohort provenance is unresolved. Keep its script, inputs, outputs and hold notice together; historical suggested-response text is not an approved current manuscript result.

## Archive identifiers

Use the repository commit identifier and appropriate original source accessions until a correct archival DOI is verified. The DOI previously displayed in the original repository referred to a different project and is not retained as this project's citation.
