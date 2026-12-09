# Saved GSH input-relationship check

The existing JSON/TSV results record comparison of the supplied GSH subsets
with the recovered full-WT candidate. The WT subset is not contained in that
candidate, and the cause remains unresolved. This file check does not establish
the reference genome or TA sequence, redo a GSH intersection, or invalidate the
previous GSH report by itself.

The code is `../../scripts/check_gsh_input_lineage.py`. It was not run during
repository consolidation. Its default input path has been relocated to the
archived timing input table, without changing its calculations.
