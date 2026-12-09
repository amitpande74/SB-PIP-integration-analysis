# Archived T-cell sequence-preference pilot

**ARCHIVED / PROVENANCE PENDING — 9 December 2026**

Exploratory results from a recovered WT candidate and sampled background. The relationship of this candidate to the GSH subset is unresolved. Original observed/random FASTAs and transient training caches are not bundled. All 26 model files present in the recovered ZIP are preserved here; none was loaded or retrained during consolidation.

The historical description follows. Its results are not newly computed or automatically approved for manuscript use.

---

# SB100X T-cell sequence-preference pilot

## What was analyzed
Two supplied 143-bp FASTA sets (36,880 observed and 36,880 chromosome-matched
random TA windows) and the observed nuclear 2-bp BED. Source checksums are in
qc_summary.json. Chromosome assembly is hg38 as specified by the supplied
workflow; the full reference genome was not re-downloaded in this pilot.

## Main result
Fivefold whole-chromosome-held-out AUROC:
- GC only: 0.560
- Composition/motif features: 0.670
- 1-5-mer sequence composition: 0.697
- Local 30-nt positional model: 0.824
- Combined boosted model: 0.863
- Within-chromosome shuffled labels: 0.502
Exact GC+chromosome-matched evaluation subset: combined AUROC 0.852.

These are observed-vs-sampled-background discrimination results, NOT a validated
true/false integration classifier, targeting efficiency, genomic safety score,
or evidence of DNA-oligo binding to chromosomal DNA. This is one experimental
population and one random draw, not cross-cell-line validation.

## Inclusion rules
All source sequences were uppercased. All 143-bp windows contain central TA at
zero-based offsets [70:72]. Three observed windows contain N and were excluded
from modeling. Sequences shared between the two labels were removed (48 observed
records and 15 random records, representing 15 shared canonical sequence groups).
Within each remaining label, only one copy of each 143-bp sequence or its reverse
complement was retained: 1,529 further observed and 8 random records were removed.
Final modeling set: 35,300 observed + 36,857 random = 72,157.
This changes only the modeling set; no original BED insertion was declared false.
The original source BED/FASTA files were not modified.

## Exact model definitions
- 692 canonical (reverse-complement-collapsed) 1-5-mer frequencies, with
  overlapping counts / (143-k+1).
- 56 strand-symmetric positional features representing the 14 bases on each
  side of the central TA, corresponding to a 30-nt context. TA itself is constant
  and not a feature. This is NOT a designed 30-nt targeting oligo.
- 12 composition/motif features, listed in feature_names.json. Perfect
  palindromes use reverse-complement equality for 8 and 10 bp (9-bp perfect
  palindromes are impossible for unambiguous A/C/G/T). G4 scanning uses
  G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}, both strands.
- TriplexFPP scores, RNA folding, chromatin and safety annotations are NOT inputs.
- Headers, chromosome, coordinates, source-file case, and read counts are NOT predictors.
- Logistic models: StandardScaler fitted on training fold only; L2 C=0.1,
  lbfgs max_iter=1000.
- Boosted trees: HistGradientBoostingClassifier, max_iter=160, learning_rate=0.08,
  max_leaf_nodes=15, min_samples_leaf=50, l2_regularization=2, early_stopping=False.
- No hyperparameter search was performed against the reported test folds.
- GroupKFold(5), grouping by chromosome; fold membership is in folds.json.
- Shuffled-label control permutes labels within chromosomes before CV.
- The 142-bp symmetric-core duplicate purge was checked ONLY for the local30
  model, with essentially unchanged AUROC (0.824). Similar but non-identical
  repeats may still cross chromosome folds. No genome-wide homology purge was run.

## Results files
model_summary.tsv                  pooled and fold-range metrics
fold_metrics.tsv                   metrics per held-out chromosome group
folds.json                         train/test counts and held-out chromosomes
heldout_predictions.tsv.gz          OOF scores for all modeled observed/background records
record_inclusion.tsv               per-input reason for exclusion/inclusion
input_records_qc.tsv               source coordinate/sequence checks
interpretable_features.tsv         12 feature values per modeled sequence
position_effects.tsv               descriptive position/base differences
chromosome_metrics.tsv             combined-model discrimination by chromosome
robustness_metrics.tsv             exact GC-matched and repeat-restricted test subsets
symmetric142_sensitivity.tsv        local-model training purge sensitivity
observed_context_ranking_EXPLORATORY.tsv.gz
                                   observed window sequences and OOF class-score ranking

No five final synthesis sequences were selected. High rank does not establish
safe genomic placement, mapping uniqueness, guide binding, or induced targeting.

## Reproduce the analysis
Use your original FASTA and BED files; they are not duplicated in this archive.
Inside the extracted analysis directory, create a separate Python environment,
install requirements_versions.txt (these are the versions used here), then run:

```bash
python qc_inputs.py \
  --observed /path/to/SB100.TA_143bp.fa \
  --random /path/to/Random_SB100.TA_143bp.upper.fa \
  --bed /path/to/SB100.final_TA_2bp.nuclear.bed
python build_features.py
python train_models.py
python sensitivity_checks.py
python evaluate_results.py
python make_figures.py
```

The scripts write caches and results beside themselves. Use a fresh extracted
copy to avoid overwriting the delivered results. make_report.py is the report
assembly script used in the analysis environment; its last output path may be
changed for your local machine. Main calculations do not require it.
Floating-point/library/platform differences can change final decimal places.

## Score a NEW independent 143-bp TA-centred FASTA
The final local30 model is supplied for transparent next-dataset testing:

```bash
python predict_local30.py --fasta independent.fa --out independent_scores.tsv
```

Invalid windows are retained with NA and a reason. Score = probability of the
sampled observed class under this model, not biological integration probability.
Use only trusted joblib files. The delivered model files were trained for this pilot.
Do not evaluate the final model on its own training set and call that validation.

## Figures
figures/ contains three separate 300-DPI PNG and vector SVG figures. Error bars
were not fabricated; fold ranges are in the performance table and are not
biological-replicate confidence intervals.

## Method references
- https://scikit-learn.org/stable/modules/cross_validation.html (grouped CV)
- https://scikit-learn.org/stable/modules/generated/sklearn.ensemble.HistGradientBoostingClassifier.html

## Limitations
Random genomic TA positions can be true potential substrates, not verified
negatives. Chromosome matching does not match mappability, chromatin accessibility,
cell selection or library capture. The prior calling pipeline and its MAPQ rules
have not been independently revalidated here. Measured sequence associations
can contain both biological preferences and processing effects. Independent
cell-line data and a justified genomic-recognition mechanism are required before
claiming directed integration or selecting synthesis-ready targeting hybrids.
