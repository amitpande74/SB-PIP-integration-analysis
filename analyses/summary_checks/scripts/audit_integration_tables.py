#!/usr/bin/env python3
"""Audit supplied aggregate tables; this does not rerun genomic intersections.

Run with Python and NumPy, pandas and SciPy. Inputs are ../source_tables/*.tsv.
Only seven mutants with both binding-energy and integration summaries enter
correlations. WT lacks a supplied mutant binding delta; I42A lacks integrations.
Exact permutation P values enumerate all 7! assignments and count absolute
correlations at least as large as observed. The Pearson confidence interval is
the approximate Fisher-z interval, not a simultaneous or exact interval.
"""

from itertools import permutations
from pathlib import Path
import json

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, rankdata, spearmanr


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "tables"
OUT.mkdir(parents=True, exist_ok=True)
INPUT = ROOT / "source_tables"
composition = pd.read_csv(INPUT / "ms_motif_class_per_mutant_data.tsv", sep="\t")
overlap = pd.read_csv(INPUT / "rev2_3_per_variant_overlap_data.tsv", sep="\t")
binding = pd.read_csv(INPUT / "canonical_vs_noncanonical_ddg_data.tsv", sep="\t")

order = overlap.mutant.tolist()
group = composition.groupby("mutant", sort=False)
comp = group.agg(
    n_total_composition=("n_total_integrations", "first"),
    n_MS_composition=("n_ms_overlapping", "first"),
    n_class_assignments=("n_integrations", "sum"),
)
assert group.n_total_integrations.nunique().max() == 1
assert group.n_ms_overlapping.nunique().max() == 1
summary = overlap.set_index("mutant").join(comp).loc[order]
assert (summary.n_total == summary.n_total_composition).all()
summary["n_MS_composition_minus_overlap"] = summary.n_MS_composition - summary.n_MS
summary["class_assignments_minus_composition_MS"] = summary.n_class_assignments - summary.n_MS_composition
summary["MS_pct_overlap_recomputed"] = 100 * summary.n_MS / summary.n_total
summary["MS_pct_composition_recomputed"] = 100 * summary.n_MS_composition / summary.n_total
summary["PerfectPal_pct_recomputed"] = 100 * summary.n_PerfectPal / summary.n_total
summary["both_pct_recomputed"] = 100 * summary.n_MS_and_PP / summary.n_total
summary["MS_and_PP_pct_of_PP"] = 100 * summary.n_MS_and_PP / summary.n_PerfectPal
summary["MS_and_PP_pct_of_MS"] = 100 * summary.n_MS_and_PP / summary.n_MS
wt = summary.loc["WT"]
summary["MS_freq_ratio_vs_WT_overlap"] = (summary.n_MS / summary.n_total) / (wt.n_MS / wt.n_total)
summary["PerfectPal_freq_ratio_vs_WT"] = (summary.n_PerfectPal / summary.n_total) / (wt.n_PerfectPal / wt.n_total)
summary["composition_class_percent_sum"] = 100 * summary.n_class_assignments / summary.n_MS_composition
for label, count in composition.pivot(index="mutant", columns="ms_class", values="n_integrations").items():
    summary[f"n_class_{label}"] = count
    summary[f"class_{label}_pct_of_composition_MS"] = 100 * count / summary.n_MS_composition

summary.to_csv(OUT / "recomputed_variant_summary.tsv", sep="\t", float_format="%.9g")

discrepancies = []
for mutant, row in summary.iterrows():
    if row.n_MS_composition != row.n_MS:
        discrepancies.append({
            "variant": mutant, "issue": "Microsatellite count differs across source tables",
            "overlap_table_value": int(row.n_MS), "composition_table_value": int(row.n_MS_composition),
            "interpretation": "Requires site-level reconciliation; do not silently select or average counts",
        })
    if row.n_class_assignments != row.n_MS_composition:
        discrepancies.append({
            "variant": mutant, "issue": "Sum of class counts differs from reported unique microsatellite-associated count",
            "overlap_table_value": int(row.n_MS_composition), "composition_table_value": int(row.n_class_assignments),
            "interpretation": "Could be multi-class site overlaps or counting error; feature classes can be exclusive while site windows hit several classes",
        })
pd.DataFrame(discrepancies).to_csv(OUT / "input_discrepancies.tsv", sep="\t", index=False)


def exact_permutation_p(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x = x - x.mean()
    y = y - y.mean()
    denominator = np.linalg.norm(x) * np.linalg.norm(y)
    observed = float(x @ y / denominator)
    values = np.asarray(list(permutations(y))) @ x / denominator
    n_extreme = int(np.sum(np.abs(values) >= abs(observed) - 1e-12))
    return observed, n_extreme / len(values), n_extreme, len(values)


correlations = []
loo = []
joined = summary.reset_index().merge(binding, left_on="mutant", right_on="variant", how="inner")
assert len(joined) == 7
for source, numerator in [("overlap_table", "n_MS"), ("composition_table", "n_MS_composition")]:
    x = joined.ddg_kcal.to_numpy()
    y = 100 * joined[numerator].to_numpy() / joined.n_total.to_numpy()
    pearson = pearsonr(x, y)
    ci = pearson.confidence_interval(confidence_level=0.95)
    spearman = spearmanr(x, y)
    for method, mx, my, asymptotic_p in [
        ("Pearson", x, y, pearson.pvalue),
        ("Spearman", rankdata(x), rankdata(y), spearman.pvalue),
    ]:
        coefficient, p_exact, n_extreme, n_permutations = exact_permutation_p(mx, my)
        correlations.append({
            "source": source, "method": method, "n_variants": len(joined),
            "coefficient": coefficient,
            "two_sided_exact_permutation_p": p_exact,
            "n_extreme_permutations": n_extreme, "n_permutations": n_permutations,
            "parametric_or_asymptotic_p": float(asymptotic_p),
            "approx_pearson_fisher_z_CI95_low": ci.low if method == "Pearson" else np.nan,
            "approx_pearson_fisher_z_CI95_high": ci.high if method == "Pearson" else np.nan,
            "inference_status": "Exploratory; no multiplicity correction; two methods and two source summaries are sensitivity checks of one association",
        })
    for i, variant in enumerate(joined.variant):
        keep = np.arange(len(joined)) != i
        loo.append({
            "source": source, "omitted_variant": variant, "n_variants": int(keep.sum()),
            "pearson_r": float(pearsonr(x[keep], y[keep]).statistic),
            "spearman_rho": float(spearmanr(x[keep], y[keep]).statistic),
            "purpose": "Sensitivity only; no confirmatory testing",
        })
corr_df = pd.DataFrame(correlations)
loo_df = pd.DataFrame(loo)
for source in corr_df.source.unique():
    current_loo = loo_df.loc[loo_df.source == source]
    corr_df.loc[corr_df.source == source, "leave_one_variant_out_pearson_r_min"] = current_loo.pearson_r.min()
    corr_df.loc[corr_df.source == source, "leave_one_variant_out_pearson_r_max"] = current_loo.pearson_r.max()
corr_df.to_csv(OUT / "exploratory_binding_ms_correlations.tsv", sep="\t", index=False, float_format="%.12g")
loo_df.to_csv(OUT / "exploratory_binding_ms_leave_one_out.tsv", sep="\t", index=False, float_format="%.12g")

totals = summary[["n_total", "n_MS", "n_PerfectPal", "n_MS_and_PP", "n_MS_only", "n_PP_only", "n_MS_composition", "n_class_assignments"]].sum()
report = {key: int(value) for key, value in totals.items()}
report.update({
    "MS_pct_overlap": 100 * totals.n_MS / totals.n_total,
    "MS_pct_composition": 100 * totals.n_MS_composition / totals.n_total,
    "PerfectPal_pct": 100 * totals.n_PerfectPal / totals.n_total,
    "both_pct_all": 100 * totals.n_MS_and_PP / totals.n_total,
    "both_pct_perfect_pal": 100 * totals.n_MS_and_PP / totals.n_PerfectPal,
    "both_pct_MS": 100 * totals.n_MS_and_PP / totals.n_MS,
    "expected_both_simple_pooled_independence": totals.n_MS * totals.n_PerfectPal / totals.n_total,
    "expected_both_sum_variant_specific_independence": float((summary.n_MS * summary.n_PerfectPal / summary.n_total).sum()),
    "class_counts": {key: int(value) for key, value in composition.groupby("ms_class").n_integrations.sum().items()},
    "missing_inputs": ["Per-site integration BED files", "Per-site MS/palindrome/low-complexity memberships", "Genome-wide eligible TA site denominator", "Original raw FoldX outputs", "Local and global RMSD values"],
    "method_limit": "Aggregate-table reanalysis only; not a new genomic overlap, TA-normalised enrichment, or biological replicate analysis",
})
(OUT / "recomputed_summary.json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(report, indent=2))
print(pd.DataFrame(correlations).to_string(index=False))
