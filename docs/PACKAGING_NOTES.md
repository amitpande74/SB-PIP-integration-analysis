# Repository consolidation — 9 December 2026

This update brings the recovered scientific scripts, data, models, tables,
figures and reports into the existing repository. The baseline is commit
`3784ea0dd79257ec0eb8bc5fe51731625f8f1153`.

## Changes made

- Preserved the original root script, BED ZIP, requirements and licence byte for
  byte. Preserved the old README in `archive/legacy_repository/README.original.txt`
  and replaced the root navigation with the current project guide.
- Copied existing scientific material into documented folders. Original model
  files were extracted as bytes; none was loaded, retrained or evaluated.
- Added provenance and hold notices to archived workflow READMEs. The previous
  DOI badge was removed from the entry point because it described another project.
- Changed only the default input path in the packaged
  `check_gsh_input_lineage.py` to follow the new folder layout; the original
  script is preserved in `archive/implementation_history/`.
- Added a file manifest and a standard-library verification helper. These check
  file metadata and syntax, not scientific validity or end-to-end reproducibility.

No scientific calculations, genomic overlap analyses, model fits, numerical
results or scientific figures were rerun or regenerated during consolidation.
Other scientific scripts and result files retain their supplied contents.

## Public metadata scope

Full GEO/ENCODE metadata snapshots are linked by public accession rather than
republished. Contact details and unrelated donor/sample metadata are not needed
for this code/data package. The technical source index retains accession URLs
and original snapshot checksums. The selected-column inventory omits unrelated
column labels from the full source matrix; its selected columns, existing
numerical summaries and build notes are retained. Scientific data/results were
not recalculated by this metadata minimisation.

## Scope and gaps

The repository includes the scientific files recovered for this project. It is
not a claim that every historic input is available. See
[INPUTS_NEEDED](INPUTS_NEEDED.md) for missing original files and unresolved
relationships. Private reviewer letters, annotated response documents and
manuscript drafts are outside the scientific code/data archive.

The original notebook export is a historical file with notebook-only commands
and an incomplete Python fragment. It is preserved unchanged and is the sole
documented exclusion from the syntax check; its bytes are still verified.
The archived analysis environments are dependency lists, not frozen environments.
