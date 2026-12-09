# T-cell working inputs

`gsh_subsets/` contains the two supplied GSH-overlap BED files. They are subsets,
not the complete insertion cohorts. `recovered_wt/` contains the recovered full
WT candidate. Two saved full-WT copies were byte-identical; one copy is retained.

The saved lineage check found that the supplied WT GSH subset is not contained
in that full-WT candidate. Do not combine them as a verified parent/subset pair.
The complete K47A TA-site BED and actual `Published_GSH_hg38.bed` are still needed.
The scientific GSH report is preserved in `../../reports/tcell/`.

See [provenance](../../docs/PROVENANCE.md) and
[inputs needed](../../docs/INPUTS_NEEDED.md).
