# Sleeping Beauty PIP integration analysis

This repository contains figures, supplementary materials, data and code for the study of Sleeping Beauty integration-site preferences and variants in the PIP-like region.

## [Main figures](figures)

The numbering below follows the supplied PDFs. Each file retains its original contents. The [file manifest](manifests/file_manifest.tsv) records the source filenames and checksums.

| File | Contents | Format |
| --- | --- | --- |
| [Figure 1](figures/Figure_1.pdf) | Transposon excision, integration and DNA repair assays | PDF |
| [Figure 2](figures/Figure_2.pdf) | Cell-cycle profiles, transposition and excision | PDF |
| [Figure 3](figures/Figure_3.pdf) | Transcriptional changes, protein interactions and DNA repair pathways | PDF |
| [Figure 4](figures/Figure_4.pdf) | Replication forks, insertion-site preferences and motif comparisons | PDF |
| [Figure 5](figures/Figure_5.pdf) | Sleeping Beauty domains, PCNA association and replication stress | PDF |
| [Figure 6](figures/Figure_6.pdf) | PIP-like motif substitutions, structural models and integration preferences | PDF |
| [Figure 7](figures/Figure_7.pdf) | Integration patterns, genomic safe harbours and transposition efficiency | PDF |

In the supplied Figure 6, panel G shows the correlation heatmap and panel H shows structure-recognition capacity. Use the panel labels in the artwork when comparing manuscript versions.

## [Supplementary material](supplementary)

| File | Contents | Format |
| --- | --- | --- |
| [Additional File 1](supplementary/Additional_File_1_Table_S1_Key_resources.xlsx) | Table S1. Key resources | XLSX |
| [Additional File 2](supplementary/Additional_File_2_Palindrome_analysis.pdf) | Palindrome analysis for SB100X and PIP variants | PDF |
| [Additional File 3](supplementary/Additional_File_3_Table_S2_Transcriptome.xlsx) | Table S2. Transcriptome data and experimental design | XLSX |
| [Additional File 4](supplementary/Additional_File_4_Supplementary_Figures_S1-S5.pdf) | Supplementary figures (S1–S5 on the cover) | PDF |
| [Additional File 5](supplementary/Additional_File_5_Table_S3_SILAC_MS.xlsx) | Table S3. SILAC mass spectrometry | XLSX |
| [Additional File 6](supplementary/Additional_File_6_Table_S4_Microsatellite_PIP.docx) | Table S4. Microsatellite integration and PIP structure–function relationships | DOCX |
| [Additional File 7](supplementary/Additional_File_7_Table_S5_NonB_DNA.xlsx) | Table S5. Global and local relationships with non-B DNA structures | XLSX |

The cover of Additional File 4 lists S1–S5. The five captions in the supplied PDF are numbered 1, 2, 3, 4 and 6. The PDF retains those labels.

## Analysis guide

The [reconstructed plots](archive/reconstructed_figures) and [earlier bioinformatics figures](archive/earlier_bioinformatics/figures_tables) are separate from the main figures and supplementary files. Some analyses still require source data or clarification of the input datasets. No scientific analyses were rerun to organise these files.

- [Analysis status](docs/ANALYSIS_STATUS.md) lists completed checks and analyses on hold.
- [Inputs still needed](docs/INPUTS_NEEDED.md) identifies missing files.
- [Dataset provenance](docs/PROVENANCE.md) describes genome builds, coordinate conventions and cohort boundaries.
- [External sources](manifests/external_sources.tsv) lists reference datasets.

## Repository contents

| Location | Contents | Status |
| --- | --- | --- |
| [data/legacy_hg19](data/legacy_hg19) | Eight original WT/PIP-variant interval BEDs | Preserved input; exact TA-junction semantics still need documentation. |
| [archive/earlier_bioinformatics/figures_tables](archive/earlier_bioinformatics/figures_tables) | Earlier tables, figures, alignment and associated text | Historical source material; some original interpretations have been qualified by later checks. |
| [analyses/summary_checks](analyses/summary_checks) | Checking scripts, source files and output tables | Checks of the available summaries; not a complete genomic or structural-model reproduction. |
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
