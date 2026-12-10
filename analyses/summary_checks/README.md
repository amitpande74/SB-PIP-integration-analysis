# Checks of supplied summaries

This package preserves scripts, source tables and plots, and saved check results.
The five [reconstructed plots](../../archive/reconstructed_figures) have their own
[numbering and legends](Figure_legends_checked.md). See the [main figures](../../figures)
and [supplementary files](../../supplementary) for the manuscript material.
No scientific calculation was rerun for
the repository consolidation on 9 December 2026.

## Contents and scope

- `source_tables/`: supplied interface-energy, confidence, annotation-overlap,
  microsatellite-composition and sequence-alignment summaries.
- `source_figures/`: historical SVG sources used to recover plotted values.
- `tables/` contains saved checks against the supplied summaries. Independent
  validation requires the raw models.
- `figures/` is the local output directory for regenerated plots. Running the
  script leaves the archived copies and manuscript PDFs unchanged.
- `scripts/`: the code used for those checks. `reproduce_summary_checks.py`
  performs numerical calculations and regenerates results if explicitly run.
- `notes/gsh_input_check/`: saved file-relationship checks and the GSH subsets.

The binding/microsatellite correlation files and figure 05 are exploratory.
They are not a completed comparison of alternative predictors or a
TA-normalised genomic enrichment analysis. Original FoldX/AlphaFold/HADDOCK
outputs, the complete ten-test matrix and sequence provenance are still needed.

## Execution status

Python syntax and packaged file integrity have been checked. Scientific scripts
were not executed in this consolidation. The original calling paths are
relative to this package, except that the GSH lineage checker now points to
`../../archive/timing_on_hold/inputs/input_records_qc.tsv` from the package root.
Its previous script is preserved under `../../archive/implementation_history/`.

For a file-only check, run `python tools/verify_repository.py` from the repository
root. That command does not run these analyses. If a scientific rerun is later
required, use a separate checkout and the package's `requirements.txt`; the
scripts overwrite their own saved result paths.
