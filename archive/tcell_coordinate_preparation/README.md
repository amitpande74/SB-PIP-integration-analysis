# Recovered T-cell coordinate preparation

**ARCHIVED / PROVENANCE PENDING — 9 December 2026**

The candidate full WT coordinate set has an unresolved relationship to the provided GSH subset. Treat cohort labels as historical workflow annotations until reconciled.

The historical description follows. Its results are not newly computed or automatically approved for manuscript use.

---

# SB100X T-cell BED: initial model-preparation files

## Scope
This is a coordinate audit and a sequence-extraction manifest, not a trained model,
a set of verified integration events, or a list of synthesis-ready targeting oligonucleotides.
The supplied file was:
`SB100.final_TA_2bp.nuclear(1).bed`.
SHA256: afdefae76802b9fab600f99e92fbef11e5781ab2cc20fed83515078f3daa9df1

Cell type (T cells), transposase (SB100X), and reference (hg38) are assigned from
the user's earlier experimental workflow; BED3 does not encode these metadata.

## Coordinate results
- 36,880 nonempty records, each with exactly three columns.
- All intervals have width two bases.
- No duplicate chromosome/start/end records.
- All chromosomes are chr1-22, chrX, or chrY; no chrM or alternative contigs.
- All records and proposed context windows fit the canonical hg38 chromosome
  lengths supplied in the conversation. This is not an assembly-identification test.
- 36,880 retained without filtering on palindrome, G4, or TriplexFPP context.
- Reference sequence is not included in BED3. TA identity has not been re-verified here.
- No read support, MAPQ, replicate identity, or insertion orientation is included.

## Context windows
To retain compatibility with the preceding T-cell structural audit:
window = [BED_start - 70, BED_end + 71).
This is 70 upstream bases + the 2-base target interval + 71 downstream bases = 143 bp.
The target dinucleotide is at Python offsets [70:72] (positions 71-72 in 1-based
window coordinates). This is the T-cell audit's window convention, not an assertion
that it is identical to the original manuscript's 43-base footprint plus 50-base flanks.
No boundary clipping was needed for this uploaded set under the supplied sizes.

## Files
- SB100X_Tcell_site_manifest.tsv: one row per recovered coordinate with stable IDs,
  original source line, window coordinates, and provisional overlap-group labels.
- SB100X_Tcell_sites.named.bed: original 2-base intervals plus stable ID (BED4).
- SB100X_Tcell_windows143.named.bed: corresponding 143-base windows (BED4).
- chromosome_counts.tsv: actual chromosome counts computed from the upload.
- input_QC.json: machine-readable audit.
- README.md: this explanation.

## Overlap groups
385 windows belong to 180 groups with overlapping windows; the largest contains
11 windows. There are 36,675 groups in total including singletons.
These labels are preliminary QC groups only. If controls or other datasets are added,
overlap relationships must be recomputed across ALL records. Overlap groups alone
do not detect sequence homology/repetitive DNA or establish model independence.

## Next inputs
The earlier workflow already created:
- SB100.TA_143bp.fa
- Random_SB100.TA_143bp.upper.fa

Use these to verify coordinate-to-sequence matching, central TA identity, ambiguous
bases, and sequence duplication, then build a first experimental-vs-background model.
Random TA sites are genomic background, not experimentally proven false integrations.
This single T-cell set cannot establish cross-cell-line generalization.
The 143-base context is a model input, not the proposed <=30-base DNA targeting oligo.
No synthesis-ready sequence is selected by this coordinate-only audit.

## Optional extraction (only if the previous FASTA is unavailable)
Use the matching original hg38.fa:
bedtools getfasta -fi /path/to/hg38.fa \
  -bed SB100X_Tcell_windows143.named.bed -nameOnly \
  -fo SB100X_Tcell_windows143.fa

Reference:
https://bedtools.readthedocs.io/en/latest/content/tools/getfasta.html
https://genome.ucsc.edu/FAQ/FAQformat.html#format1
