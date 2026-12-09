# Analysis status

Updated 9 December 2026. This page separates the existence of files, completed checks and remaining scientific dependencies. Repository consolidation did not rerun analyses.

## Status meanings

| Status | Meaning |
| --- | --- |
| **Source** | Preserved supplied or retrieved material with its provenance recorded. It is not automatically a validated biological result. |
| **Checked summary** | Existing aggregate values, figure labels or descriptive reporting were checked against available source material. Upstream models and genomic inputs may still require recovery. |
| **Exploratory** | Existing research analysis retained with its limited scope and assumptions. |
| **On hold** | Archived work that must not support manuscript claims until its stated dependency is resolved. |
| **Missing input** | Required source material or a file relationship has not yet been recovered. This does not imply that the work was never performed. |

## Available work and remaining dependencies

| Work package | Current status | Exact remaining dependency |
| --- | --- | --- |
| Legacy WT/PIP-variant integration intervals | **Source** | Establish exact junction semantics, sample/replicate metadata and original controls. |
| Microsatellite composition and microsatellite–palindrome overlap | Existing source summaries and **checked summaries** | Reconcile source counts and site memberships. TA-availability normalisation and low-complexity overlap/exclusions remain separate follow-ups. |
| FoldX interface and structural summaries | Existing source summaries and **checked summaries** | Recover folding report S1, model outputs and RMSD definitions before retaining claims that depend on them. |
| AlphaFold confidence summary | Existing source summary and corrected descriptive reporting | Recover model-level confidence JSONs/logs and verify uncertainty labels and model membership. |
| Correlation/multiple-testing table | Existing supplied answer | Recover the full genotype matrix and all ten unrounded results; reconcile sample membership. |
| Tc1/mariner sequence comparison | Existing alignment and descriptive checks | Recover versioned sequence identities and alignment/cropping provenance. |
| T-cell GSH analysis under its original definition | Existing completed report; **input reconciliation pending** | Identify complete WT/K47A sets and the actual GSH catalogue that produced the saved subsets. |
| GSH robustness across alternative criteria | **Missing inputs / pending analysis** | Resolve the preceding input lineage and define explicit alternative criteria on the same cohort. |
| Timing sensitivity for the original published cohort | Reference inputs recovered; **pending analysis** | Recover original motif-matched controls and document build harmonisation/common coverage. |
| Stricter composition-matched palindrome comparison | **Missing inputs / pending analysis** | Recover original site/control identifiers, exact junction rule, annotations and matching code. |
| Common DNA-feature comparison | **Missing inputs / pending analysis** | Use validated shared sites/controls and the actual feature annotations. |
| Comparative genomic G4-profile panel | Conditional additional work | Recover the common bin table/script and establish consistent coordinates, binning and denominators if retained. |
| Sequence-preference pilot | **Archived exploratory** | Original sequence FASTAs remain missing; preserve its original sampling/extraction definitions. |
| Additional later-cohort timing calculation | **Archived — on hold for manuscript use** | Resolve the recovered WT candidate's relationship to the GSH/cohort inputs. It does not complete the original-cohort timing task. |

## What completion requires

Recover the existing source files listed in [INPUTS_NEEDED](INPUTS_NEEDED.md) before choosing new calculations. Several pending genomic comparisons can share the same validated site, control and annotation inputs. Missing structural provenance does not automatically require a new folding scan, prediction campaign or docking study.

The additional predictor comparisons and archived pilot work are not prerequisites for the finite genomic completion tasks above. Scientific claims should be linked to the specific validated result, rather than to the presence of a script or model file in this repository.
