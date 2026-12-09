# Additional timing calculation — manuscript use on hold

**Status: preserved research history; input/cohort provenance unresolved.**

This directory contains an already-performed calculation, its script, inputs,
saved tables and provisional figures. It was not rerun during repository
consolidation. It is not the original published CD4 T-cell Figure 1B analysis,
does not compare WT with K47A, and is not an independent biological replicate.

The calculation used the recovered WT candidate and its existing random-TA
sample. The saved file-lineage check found that the provided WT GSH subset is
not a subset of this candidate. This relationship must be resolved before using
these results for manuscript claims. The discrepancy does not alone identify
which historical file or report is incorrect.

`analysis_summary.json` records the computation's scope, existing source
checksums and hold status. `inputs/` contains the exact tabular inputs used.
Figures carry a provisional/hold notice. Historical suggested rebuttal wording
has not been promoted into the repository documentation.

`run_timing_sensitivity.py` performs calculations if explicitly run. Neither it
nor its `--plots-only` mode is invoked by repository verification. Keep this
directory out of active manuscript results until its input dependency is closed.

See [dataset provenance](../../docs/PROVENANCE.md) and
[inputs needed](../../docs/INPUTS_NEEDED.md).
