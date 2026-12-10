# Archive guide

This directory preserves earlier source material and exploratory work. Files may retain historical filenames, labels, paths and interpretations. Their presence records what was available or previously produced; it does not make every result current manuscript evidence. Use [ANALYSIS_STATUS](../docs/ANALYSIS_STATUS.md) and [PROVENANCE](../docs/PROVENANCE.md) for the current interpretation.

| Archive | Contents | Reuse guidance |
| --- | --- | --- |
| [reconstructed_figures](reconstructed_figures) | Five summary plots in PNG and SVG formats | Numbers 01–05 refer to the [summary checks](../analyses/summary_checks/Figure_legends_checked.md). See the [main figures](../figures) for the manuscript artwork. |
| [earlier_bioinformatics/figures_tables](earlier_bioinformatics/figures_tables) | Supplied earlier tables, figures, alignment and associated text | Preserve source values. Consult later summary checks before reusing original labels, error bars or mechanistic interpretations. |
| [tcell_coordinate_preparation](tcell_coordinate_preparation) | Recovered T-cell coordinate-preparation package | Retain source filenames and cohort/build labels. Its full-WT candidate still needs reconciliation with the provided GSH subset. |
| [tcell_sequence_pilot](tcell_sequence_pilot) | Recovered exploratory scripts, data, outputs and saved model files | The original sequence FASTAs are missing. Models are archived artefacts, not a substitute for input provenance or a complete training reproduction. |
| [timing_on_hold](timing_on_hold) | Additional later-cohort timing script, inputs, outputs and figures | **On hold for manuscript use.** Read its hold notice before considering any result or historical suggested-response text. |
| [tcell_structural_context](tcell_structural_context) | Earlier scientific junction and DNA-context report | Underlying raw inputs are missing; read the provenance notice before reuse. |
| [implementation_history](implementation_history) | Earlier versions of three analysis scripts | Retained for history; use the documented package versions and current hold status. |
| [legacy_repository](legacy_repository) | Original repository README | Historical entry point; its absent-script reference and unrelated DOI are superseded. |
| [report_helpers](report_helpers) | Earlier document-generation helper | Private narrative dependencies are not included; not a runnable public report pipeline. |

## Original repository files

The root-level [g4_and_palindromes_triplexes.py](../g4_and_palindromes_triplexes.py), [SB_WT_PIP_mutants.zip](../SB_WT_PIP_mutants.zip) and [requirements.txt](../requirements.txt) remain as historical source files. The script is a notebook export containing shell/notebook syntax, hardcoded paths and repeated analysis fragments. It is not the maintained command-line entry point. The legacy requirements file does not describe every later workflow.

## Current versus historical interpretation

- FoldX interface predictions describe modelled binding-energy changes, not transposase folding stability.
- Prediction confidence and structural similarity do not independently validate mutation-induced conformational changes.
- Limited annotation overlap does not establish mechanistic independence or exclude unmeasured low-complexity sequence effects.
- The original published hg18 CD4 cohort differs from the later recovered hg38 T-cell working files.
- The additional timing calculation remains on hold and is not the original-cohort timing reanalysis or a WT–K47A comparison.

No analysis script, saved model or archived output is executed by the repository-integrity utility. Running an archived analysis is a separate scientific action that requires its stated inputs and dependencies. See the [file manifest](../manifests/file_manifest.tsv) for archived file identities.
