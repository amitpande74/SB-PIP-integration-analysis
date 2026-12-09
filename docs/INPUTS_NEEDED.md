# Inputs needed to complete the analysis archive

Recover existing outputs first. These are files that have not yet been recovered or linked unambiguously to their results; the list does not imply that the original work was never performed. See [ANALYSIS_STATUS](ANALYSIS_STATUS.md) for the corresponding work packages.

## 1. Exact integration-site and control definitions

- Original insertion-junction mapping script, or exact two-base TA-site BEDs for the WT/PIP-variant panel.
- Reference genome version, chromosome eligibility filters, deduplication rules and sample/biological-replicate manifest.
- Original matched-control coordinates, generation script and matching settings.
- Original 1,000-site/control identifiers used for the palindrome comparison, palindrome annotations and the selected distance/window rule.
- Original G4, perfect/imperfect palindrome, microsatellite and low-complexity annotation files and overlap commands; TriplexFPP prediction output if triplex results are retained.

The available [legacy BEDs](../data/legacy_hg19) contain variable-length intervals. They cannot be treated as exact insertion junctions by assuming a midpoint or an arbitrary edge. The eight public interval files are available; the missing information is the mapping from those intervals to the intended insertion sites and controls.

These inputs support the common DNA-feature comparison, stricter local-composition-matched palindrome controls, TA-normalised microsatellite analysis and the low-complexity overlap/exclusion comparison. Compatible mirror-repeat and Z-DNA annotations can use the same definitions if those classes are included. The currently archived annotation samples are not a complete genome-wide annotation set.

## 2. Complete T-cell GSH input lineage

- The actual complete WT and K47A TA-site BEDs that generated the saved GSH subsets.
- The actual `Published_GSH_hg38.bed`, with source catalogue/version and conversion command.
- Original intersection and randomisation settings/results.
- Explicit alternative GSH criteria and corresponding annotations for a robustness comparison.

Historical workflow filenames include `SB100.final_TA_2bp.nuclear.bed` and `Innocent.final_TA_2bp.nuclear.bed`. The available full-WT candidate in [recovered_wt](../data/tcell/recovered_wt) has not been reconciled with `sb100.in_GSH.bed` in [gsh_subsets](../data/tcell/gsh_subsets). The complete K47A input and actual GSH annotation must still be recovered. Match coordinates and versions before extending the analysis; matching totals alone is insufficient.

The scientific report in [reports/tcell](../reports/tcell) already describes the original-definition GSH analysis and its TA-background comparison. Alternative-definition testing is a separate extension. Named loci such as AAVS1, CCR5 and ROSA26 need explicit interval or eligibility definitions before they can form a reproducible comparison.

## 3. Original published-cohort replication timing

Already available in [data/public](../data/public): the published insertion file `GSM1419001_sites.SB.tab.txt.gz` and selected `GSE130372_Tlymph_GM06990_50kb.tsv` reference columns.

Still needed: the original analysis's motif-matched control coordinates and generation/filtering settings. Document genome-build harmonisation and common timing coverage before performing the comparison. If the original controls cannot be recovered, any replacement background needs an explicit new definition.

This work concerns the published CD4 T-cell cohort. It is separate from the archived [additional timing calculation](../archive/timing_on_hold) on the later recovered WT candidate. That archived result does not complete this task.

## 4. Structural-model and statistical provenance

- Supplementary Report S1 and the full-length FoldX BuildModel inputs, repaired structures, mutation lists, individual run outputs and folding-energy tables already cited in earlier work.
- Original HADDOCK models/reports and alignment logs defining each RMSD reference, fitted atoms and measured atoms.
- Original AlphaFold/ColabFold model-level confidence JSONs and logs, including software, architectures, seeds and model membership.
- Complete genotype-by-feature/RMSD matrix and all ten unrounded correlation outputs, with explicit sample membership.
- Versioned sequence accessions or engineered-sequence identifiers, original FASTA/MSA and alignment/cropping commands.

The [earlier supplied summaries](../archive/earlier_bioinformatics/figures_tables) and [later summary checks](../analyses/summary_checks) are already available. Recovering their upstream evidence is the first step; it is not an automatic instruction to repeat a full folding scan, prediction campaign, docking study or conservation analysis.

## 5. Conditional genomic G4-profile addition

If the comparative G4-profile panel is retained, recover its common bin table, coordinates and plotting/normalisation script. Confirm identical regions and bin sizes, total-insertion denominators and eligible-TA availability. This uses the shared genomic inputs above.

## 6. Archived sequence-preference pilot

The [pilot archive](../archive/tcell_sequence_pilot) retains the recovered scripts, tables, outputs and saved models. Its original observed and random sequence FASTAs have not been recovered. Preserve the original sequence-extraction, orientation, window and control-sampling definitions before attempting feature regeneration or training. Model files do not replace the missing input sequences or establish that a fresh training run is warranted.
