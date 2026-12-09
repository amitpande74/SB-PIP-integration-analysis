# Sleeping Beauty PIP integration analysis

Scripts, data, figures and analysis records for studying Sleeping Beauty integration-site preferences and variants in the PIP-like region. This repository brings together the original files and subsequent computational work in one versioned project.

**Status — 9 December 2026:** a working research archive. Original inputs, supplied summaries, later checks and exploratory analyses are distinguished below. Some source inputs remain missing or require provenance reconciliation; inclusion in the repository does not certify every result for manuscript use. No scientific analysis was rerun to organise this archive.

## Start here

- [Analysis status](docs/ANALYSIS_STATUS.md): what exists, what has been checked and what remains on hold.
- [Inputs still needed](docs/INPUTS_NEEDED.md): the exact files needed to finish the remaining work, starting with recovery of existing outputs.
- [Dataset provenance](docs/PROVENANCE.md): genome builds, coordinate conventions and cohort boundaries.
- [File manifest](manifests/file_manifest.tsv) and [external sources](manifests/external_sources.tsv): file inventory, checksums and source records.

## Repository contents

| Location | Contents | Status |
| --- | --- | --- |
| [data/legacy_hg19](data/legacy_hg19) | Eight original WT/PIP-variant interval BEDs | Preserved input; exact TA-junction semantics still need documentation. |
| [archive/earlier_bioinformatics/figures_tables](archive/earlier_bioinformatics/figures_tables) | Earlier tables, figures, alignment and associated text | Historical source material; some original interpretations have been qualified by later checks. |
| [analyses/summary_checks](analyses/summary_checks) | Later checking scripts, supplied source tables/figures, output tables and descriptive figures | Checks of the available summaries; not a complete genomic or structural-model reproduction. |
| [data/tcell](data/tcell) and [reports/tcell](reports/tcell) | Available GSH subsets, recovered full-WT candidate and scientific GSH report | Existing single-definition analysis; full-input/subset identity remains unresolved. |
| [data/public](data/public) | Published insertion sites, timing references, annotation samples and source metadata | Recovered public reference inputs with explicit build/source information. |
| [archive/tcell_coordinate_preparation](archive/tcell_coordinate_preparation) | Earlier coordinate-preparation files | Preserved working inputs and metadata. |
| [archive/tcell_sequence_pilot](archive/tcell_sequence_pilot) | Existing exploratory scripts, data, results and saved models | Archived pilot; original sequence FASTAs remain missing. |
| [archive/timing_on_hold](archive/timing_on_hold) | Additional timing code, inputs, outputs and figures | **On hold for manuscript use; input/cohort provenance unresolved.** |

The original root-level [notebook export](g4_and_palindromes_triplexes.py), [BED archive](SB_WT_PIP_mutants.zip), [requirements](requirements.txt) and [licence](LICENSE) are retained. The notebook export contains notebook commands, hardcoded paths and repeated analysis fragments; treat it as historical code, not as the current command-line workflow. Its requirements file also belongs to that legacy workflow. See [the archive guide](archive/README.md) before reusing historical material.

## Check the archive without running analyses

From the repository root:

```bash
python tools/verify_repository.py
```

This utility checks repository file integrity and Python syntax. It does not import or run the scientific analysis scripts, train models, recompute genomic overlaps or update scientific results. Analysis scripts are not executed automatically by the repository-maintenance check.

The summary-check wrapper and archived analytical scripts **do perform calculations if run**. Use their documented inputs and dependencies deliberately; they are not the default archive-verification command.

## Dataset boundaries

The original hg19 BEDs contain intervals of different lengths. Do not assume that their midpoints are insertion-junction TA sites. The published hg18 CD4 T-cell cohort and the later hg38 T-cell working files are distinct datasets. The processed timing reference is hg38, so comparison with the published cohort requires documented build harmonisation and appropriate controls. Details are in [PROVENANCE](docs/PROVENANCE.md).

A provided WT GSH subset is not contained in the recovered full-WT candidate set. Resolve file versions and cohort identity before combining them. This discrepancy alone does not establish that the previously reported GSH analysis is wrong.

## Citation and source terms

Use the repository commit identifier and the appropriate original study/dataset accessions when citing material. A project-specific archival DOI will be added only after its record is verified. The previous DOI badge was removed because it referred to a different project.

The existing [LICENSE](LICENSE) remains in place. Third-party inputs retain their original source terms; repository inclusion does not replace them. Public source links are recorded in [source_metadata](data/public/source_metadata/public_source_records.tsv) and [external_sources.tsv](manifests/external_sources.tsv). Full external metadata records containing contact or unrelated donor/sample details are linked at their source rather than republished.
