#!/usr/bin/env python3
"""Provisional timing sensitivity on recovered loci; input provenance unresolved.

Manuscript use is on hold pending reconciliation of the analysed WT input with
the uploaded GSH subset. Only 119 of 436 uploaded WT GSH loci occur in the
analysed 36,880-locus set; two saved original full-WT BEDs confirm that set.
The recorded SB100X/T-cell cohort annotation is therefore provisional. This is
not a reanalysis of original Figure 1B, a mutant comparison, or a biological
replicate. It uses the supplied chromosome-matched random TA draw and the
published integrated 50-kb timing matrix. Use --plots-only to regenerate figures
from existing result tables without rerunning the analysis or bootstrap.
"""

import argparse
import hashlib
import itertools
import json
import platform
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.stats import spearmanr

TRACKS = ["Tlymph", "GM06990_source_column_42", "GM06990_source_column_43"]
AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
ALL_CHROMS = AUTOSOMES + ["chrX", "chrY"]
BLOCK_SIZE = 5_000_000
ANALYSIS_SCOPE = "provisional_recovered_locus_set_input_provenance_unresolved_not_original_Figure1B_or_mutant_comparison"
MANUSCRIPT_USE_STATUS = "on_hold_pending_full_WT_to_GSH_subset_provenance_reconciliation"
GSH_SUBSET_EVIDENCE = {
    "uploaded_WT_GSH_unique_loci": 436,
    "exact_matches_to_analysed_WT": 119,
    "absent_from_analysed_WT": 317,
    "analysed_WT_matches_two_saved_original_BEDs": True,
    "audit_applies_to_input_sites_sha256": "40840ff7de185ed3c80698e37a3c7b9e2ae6bf78194bb391a79cc65442b6d550",
}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def map_sites(sites, bins, shift=0):
    """Require both target bases to lie within one zero-based half-open bin."""
    result = np.full(len(sites), -1, dtype=int)
    for chrom, group in sites.groupby("chrom", sort=False):
        chrom_bins = bins.loc[bins.Chrom.eq(chrom)].sort_values("Start")
        if chrom_bins.empty:
            continue
        starts = chrom_bins.Start.to_numpy() + shift
        ends = chrom_bins.End.to_numpy() + shift
        indices = np.searchsorted(starts, group.ta_start.to_numpy(), side="right") - 1
        safe = np.maximum(indices, 0)
        valid = (indices >= 0) & (group.ta_end.to_numpy() <= ends[safe])
        result[group.index.to_numpy()[valid]] = chrom_bins.index.to_numpy()[indices[valid]]
    return result


def make_scope(sites, bins, chromosomes):
    scoped = sites.loc[sites.chrom.isin(chromosomes)].copy()
    covered = scoped.loc[scoped.bin_index.ge(0)].copy()
    scoped_bins = bins.loc[bins.Chrom.isin(chromosomes)].copy()
    counts = covered.groupby(["chrom", "label"]).size().unstack(fill_value=0)
    if not ((counts[0] > 0) & (counts[1] > 0)).all():
        raise ValueError("Every retained chromosome must contain both observed and random sites")
    weights = counts[1] / counts[1].sum()
    return scoped, covered, scoped_bins, counts, weights


def analyse_scope(name, sites, bins, chromosomes, bootstrap_n, rng):
    scoped, covered, sbins, counts, weights = make_scope(sites, bins, chromosomes)
    cutpoint_rows, qrows, erows, blocks_out = [], [], [], []
    edges = np.stack([np.quantile(sbins[track], [0.2, 0.4, 0.6, 0.8]) for track in TRACKS])
    # Quintile thresholds derive from all common covered bins, not site labels.
    for t, track in enumerate(TRACKS):
        cutpoint_rows.append({"scope": name, "track": track, "q20": edges[t, 0], "q40": edges[t, 1], "q60": edges[t, 2], "q80": edges[t, 3], "n_reference_bins": len(sbins)})
        covered[f"{track}_quintile"] = np.searchsorted(edges[t], covered[track], side="right")
        sbins[f"{track}_quintile"] = np.searchsorted(edges[t], sbins[track], side="right")
    # Shared 5-Mb blocks are resampled within each chromosome for both classes.
    # Fixed chromosome weights equal original covered-observed fractions.
    boot_obs = np.zeros((bootstrap_n, len(TRACKS)))
    boot_bg = np.zeros_like(boot_obs)
    boot_qobs = np.zeros((bootstrap_n, len(TRACKS), 5))
    boot_qbg = np.zeros_like(boot_qobs)
    valid_bootstrap = np.ones(bootstrap_n, dtype=bool)
    diagnostics = []
    for chrom in chromosomes:
        if chrom not in weights.index:
            continue
        cg = covered.loc[covered.chrom.eq(chrom)]
        cb = sbins.loc[sbins.Chrom.eq(chrom)]
        block_ids = np.sort(cb.Start.floordiv(BLOCK_SIZE).unique())
        block_map = {int(block): i for i, block in enumerate(block_ids)}
        n_blocks = len(block_ids)
        group_block = cg.ta_start.floordiv(BLOCK_SIZE).map(block_map).to_numpy(dtype=int)
        block_counts = np.zeros((n_blocks, 2), dtype=float)
        block_scores = np.zeros((n_blocks, 2, len(TRACKS)), dtype=float)
        block_quintiles = np.zeros((n_blocks, 2, len(TRACKS), 5), dtype=float)
        for label in [0, 1]:
            mask = cg.label.to_numpy() == label
            ix = group_block[mask]
            block_counts[:, label] = np.bincount(ix, minlength=n_blocks)
            for t, track in enumerate(TRACKS):
                block_scores[:, label, t] = np.bincount(ix, weights=cg.loc[mask, track], minlength=n_blocks)
                for q in range(5):
                    qmask = mask & cg[f"{track}_quintile"].eq(q).to_numpy()
                    block_quintiles[:, label, t, q] = np.bincount(group_block[qmask], minlength=n_blocks)
        multiplicities = rng.multinomial(n_blocks, np.full(n_blocks, 1 / n_blocks), size=bootstrap_n)
        sampled_n = multiplicities @ block_counts
        valid_chrom = (sampled_n[:, 0] > 0) & (sampled_n[:, 1] > 0)
        valid_bootstrap &= valid_chrom
        diagnostics.append({"scope": name, "chrom": chrom, "n_5Mb_blocks": n_blocks, "bootstrap_draws": bootstrap_n, "draws_without_one_or_both_classes": int((~valid_chrom).sum())})
        for label in [0, 1]:
            denominator = sampled_n[:, label]
            safe_denominator = np.where(denominator > 0, denominator, np.nan)
            bmean = multiplicities @ block_scores[:, label, :] / safe_denominator[:, None]
            bq = (multiplicities @ block_quintiles[:, label].reshape(n_blocks, -1)).reshape(bootstrap_n, len(TRACKS), 5) / safe_denominator[:, None, None]
            if label == 1:
                boot_obs += weights[chrom] * bmean
                boot_qobs += weights[chrom] * bq
            else:
                boot_bg += weights[chrom] * bmean
                boot_qbg += weights[chrom] * bq
        bbin_counts = cb.Start.floordiv(BLOCK_SIZE).value_counts()
        for block, idx in block_map.items():
            blocks_out.append({"scope": name, "chrom": chrom, "block_start": block * BLOCK_SIZE, "block_end": (block + 1) * BLOCK_SIZE, "n_timing_bins": int(bbin_counts.get(block, 0)), "n_observed": int(block_counts[idx, 1]), "n_random": int(block_counts[idx, 0])})
    if valid_bootstrap.sum() < 500:
        raise ValueError(f"Insufficient valid paired block bootstrap draws: {name}")
    deltas = (boot_obs - boot_bg)[valid_bootstrap]
    q_enrichment_bootstrap = (boot_qobs / boot_qbg)[valid_bootstrap]
    for t, track in enumerate(TRACKS):
        means = covered.groupby(["chrom", "label"])[track].mean().unstack()
        obs_mean = float((weights * means[1]).sum())
        random_mean_standardized = float((weights * means[0]).sum())
        raw_random = float(covered.loc[covered.label.eq(0), track].mean())
        interval = np.quantile(deltas[:, t], [0.025, 0.975])
        erows.append({"scope": name, "track": track, "n_observed": int(counts[1].sum()), "n_random": int(counts[0].sum()), "observed_mean": obs_mean, "random_mean_raw": raw_random, "random_mean_chromosome_standardized": random_mean_standardized, "raw_mean_difference": obs_mean - raw_random, "chromosome_standardized_mean_difference": obs_mean - random_mean_standardized, "block_bootstrap_CI95_low": interval[0], "block_bootstrap_CI95_high": interval[1], "bootstrap_draws": bootstrap_n, "valid_bootstrap_draws": int(valid_bootstrap.sum()), "inference": "spatial_block_resampling_within_one_cohort_and_one_random_draw"})
        for q in range(5):
            qc = covered.loc[covered[f"{track}_quintile"].eq(q)].groupby(["chrom", "label"]).size().unstack(fill_value=0).reindex(index=counts.index, columns=[0, 1], fill_value=0).fillna(0)
            observed = int(qc[1].sum())
            random = int(qc[0].sum())
            weighted_random_fraction = float((weights * (qc[0] / counts[0])).sum())
            observed_fraction = observed / counts[1].sum()
            expected = weighted_random_fraction * counts[1].sum()
            interval = np.quantile(q_enrichment_bootstrap[:, t, q], [0.025, 0.975])
            qrows.append({"scope": name, "track": track, "quintile_late_to_early": q + 1, "n_reference_bins": int(sbins[f"{track}_quintile"].eq(q).sum()), "observed_count": observed, "random_count": random, "observed_fraction": observed_fraction, "random_fraction_raw": random / counts[0].sum(), "random_fraction_chromosome_standardized": weighted_random_fraction, "expected_observed_count_from_stratified_random": expected, "observed_over_stratified_random_enrichment": observed / expected, "block_bootstrap_CI95_low": interval[0], "block_bootstrap_CI95_high": interval[1], "valid_bootstrap_draws": int(valid_bootstrap.sum())})
    return erows, qrows, cutpoint_rows, diagnostics, blocks_out


def make_plots(effects, quintiles, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False})
    labels = {"Tlymph": "T lymphocytes", "GM06990_source_column_42": "GM06990 (column 42)", "GM06990_source_column_43": "GM06990 (column 43)"}
    colours = ["#166978", "#636363", "#968759"]
    primary = effects.loc[effects.scope.eq("autosomes")].set_index("track").loc[TRACKS]
    fig, ax = plt.subplots(figsize=(8.6, 4.3))
    for i, (track, row) in enumerate(primary.iterrows()):
        value = row.chromosome_standardized_mean_difference
        ax.errorbar(value, 2 - i, xerr=[[value - row.block_bootstrap_CI95_low], [row.block_bootstrap_CI95_high - value]], fmt="o", color=colours[i], capsize=3, markersize=6)
    ax.axvline(0, color="#888888", linewidth=0.8, linestyle="--")
    ax.set_yticks([2, 1, 0], [labels[t] for t in TRACKS])
    ax.set_ylim(-0.65, 2.65)
    ax.set_xlabel("Observed minus chromosome-standardized random timing score")
    ax.set_title("PROVISIONAL — input provenance unresolved\nRecovered loci: autosomal timing comparison", loc="left", fontsize=12)
    fig.text(0.02, 0.065, "MANUSCRIPT USE ON HOLD: reconcile analysed WT inputs with the uploaded GSH subset.", fontsize=8.5, color="#9B3D00", weight="bold")
    fig.text(0.02, 0.018, "95% intervals: shared 5-Mb block bootstrap; one supplied locus set and sampled TA background.", fontsize=8)
    fig.tight_layout(rect=(0, 0.12, 1, 1))
    fig.savefig(out / "timing_mean_difference.svg")
    fig.savefig(out / "timing_mean_difference.png", dpi=200)
    plt.close(fig)
    fig, axes = plt.subplots(1, 3, figsize=(10.2, 4.6), sharey=True)
    for i, (ax, track) in enumerate(zip(axes, TRACKS)):
        d = quintiles.loc[quintiles.scope.eq("autosomes") & quintiles.track.eq(track)].sort_values("quintile_late_to_early")
        y = d.observed_over_stratified_random_enrichment.to_numpy()
        ax.errorbar(d.quintile_late_to_early, y, yerr=np.vstack([y - d.block_bootstrap_CI95_low, d.block_bootstrap_CI95_high - y]), fmt="o-", color=colours[i], capsize=2, linewidth=1.2)
        ax.axhline(1, color="#888888", linewidth=0.8, linestyle="--")
        ax.set_xticks(range(1, 6), ["1\nLate", "2", "3", "4", "5\nEarly"])
        ax.set_xlim(0.6, 5.4)
        ax.set_title(labels[track], fontsize=10)
        ax.set_xlabel("Timing-score quintile")
    axes[0].set_ylabel("Observed / chromosome-standardized random")
    fig.suptitle("PROVISIONAL — input provenance unresolved\nRecovered loci: autosomal timing distribution", x=0.06, ha="left", fontsize=12)
    fig.text(0.02, 0.065, "MANUSCRIPT USE ON HOLD: reconcile analysed WT inputs with the uploaded GSH subset.", fontsize=8.5, color="#9B3D00", weight="bold")
    fig.text(0.02, 0.018, "Quintiles use shared covered bins. 95% intervals: shared 5-Mb block bootstrap; sampled TA controls.", fontsize=8)
    fig.tight_layout(rect=(0, 0.12, 1, 0.95))
    fig.savefig(out / "timing_quintile_enrichment.svg")
    fig.savefig(out / "timing_quintile_enrichment.png", dpi=200)
    plt.close(fig)


def main():
    here = Path(__file__).resolve().parent
    parent = here.parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", type=Path, default=here / "inputs/input_records_qc.tsv")
    parser.add_argument("--timing", type=Path, default=here / "inputs/GSE130372_Tlymph_GM06990_50kb.tsv")
    parser.add_argument("--output-dir", type=Path, default=here)
    parser.add_argument("--bootstrap-draws", type=int, default=3000)
    parser.add_argument("--seed", type=int, default=20261209)
    parser.add_argument("--plots-only", action="store_true", help="Regenerate provisional plots from saved result tables; do not rerun analysis or bootstrap")
    args = parser.parse_args()
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    if args.plots_only:
        effects = pd.read_csv(out / "continuous_effects.tsv", sep="\t")
        quintiles = pd.read_csv(out / "quintile_enrichment.tsv", sep="\t")
        make_plots(effects, quintiles, out)
        print("Regenerated provisional figures from existing tables; manuscript use remains on hold.")
        return
    sites = pd.read_csv(args.sites, sep="\t", low_memory=False)
    raw_bins = pd.read_csv(args.timing, sep="\t")
    required_sites = ["site", "label", "chrom", "window_start", "window_end", "ta_start", "ta_end"]
    if not set(required_sites) <= set(sites.columns):
        raise ValueError("Required site columns absent")
    if set(sites.label.unique()) != {0, 1}:
        raise ValueError("Expected labels 1 observed, 0 random")
    if not (sites.ta_end - sites.ta_start).eq(2).all():
        raise ValueError("Some target intervals are not 2 bp")
    if sites.duplicated(["label", "chrom", "ta_start", "ta_end"]).any():
        raise ValueError("Within-class duplicate target coordinates")
    input_counts = sites.groupby(["chrom", "label"]).size().unstack(fill_value=0)
    if not input_counts[0].equals(input_counts[1]):
        raise ValueError("Original observed/random chromosome counts are not identical")
    if not raw_bins.Start.lt(raw_bins.End).all() or raw_bins.duplicated(["Chrom", "Start", "End"]).any():
        raise ValueError("Invalid or duplicated timing bins")
    common = np.isfinite(raw_bins[TRACKS]).all(axis=1)
    bins = raw_bins.loc[common].reset_index(drop=True)
    for chrom, group in bins.groupby("Chrom"):
        g = group.sort_values("Start")
        if np.any(g.Start.to_numpy()[1:] < g.End.to_numpy()[:-1]):
            raise ValueError(f"Overlapping timing bins on {chrom}")
    sites["bin_index"] = map_sites(sites, bins)
    sites["timing_covered"] = sites.bin_index.ge(0)
    for track in TRACKS:
        sites[track] = np.nan
        sites.loc[sites.timing_covered, track] = bins[track].to_numpy()[sites.loc[sites.timing_covered, "bin_index"]]
    sites["timing_mapping_status"] = np.where(sites.timing_covered, "whole_2bp_TA_within_common_timing_bin", "no_single_common_bin_contains_whole_2bp_TA")
    sites.to_csv(out / "mapped_sites.tsv.gz", sep="\t", index=False, compression="gzip")
    coverage_chr = []
    for chrom in ALL_CHROMS:
        row = {"chrom": chrom}
        for label, labname in [(1, "observed"), (0, "random")]:
            group = sites.loc[sites.chrom.eq(chrom) & sites.label.eq(label)]
            n = len(group); ncovered = int(group.timing_covered.sum())
            row.update({f"{labname}_input": n, f"{labname}_covered": ncovered, f"{labname}_excluded": n - ncovered, f"{labname}_coverage_fraction": ncovered / n})
        coverage_chr.append(row)
    pd.DataFrame(coverage_chr).to_csv(out / "coverage_by_chromosome.tsv", sep="\t", index=False)
    erows, qrows, cutpoints, diagnostics, blocks, coverage, concordance = [], [], [], [], [], [], []
    rng = np.random.default_rng(args.seed)
    for scope, chromosomes in [("autosomes", AUTOSOMES), ("sex_inclusive", ALL_CHROMS)]:
        sr = analyse_scope(scope, sites, bins, chromosomes, args.bootstrap_draws, rng)
        erows.extend(sr[0]); qrows.extend(sr[1]); cutpoints.extend(sr[2]); diagnostics.extend(sr[3]); blocks.extend(sr[4])
        scoped, covered, sbins, counts, weights = make_scope(sites, bins, chromosomes)
        for label, name in [(1, "observed"), (0, "random")]:
            n = int(scoped.label.eq(label).sum()); nc = int(covered.label.eq(label).sum())
            coverage.append({"scope": scope, "class": name, "input_sites": n, "covered_sites": nc, "excluded_sites": n - nc, "covered_fraction": nc / n, "common_timing_bins": len(sbins)})
        for a, b in itertools.combinations(TRACKS, 2):
            concordance.append({"scope": scope, "track_a": a, "track_b": b, "n_common_bins": len(sbins), "pearson_r": np.corrcoef(sbins[a], sbins[b])[0, 1], "spearman_rho": spearmanr(sbins[a], sbins[b]).statistic, "inference": "descriptive_spatially_correlated_bins_not_biological_replicates"})
    effect_df = pd.DataFrame(erows); quintile_df = pd.DataFrame(qrows)
    for filename, rows in [("continuous_effects.tsv", erows), ("quintile_enrichment.tsv", qrows), ("quintile_cutpoints.tsv", cutpoints), ("bootstrap_diagnostics.tsv", diagnostics), ("bootstrap_block_inventory.tsv", blocks), ("coverage_summary.tsv", coverage), ("track_concordance.tsv", concordance)]:
        pd.DataFrame(rows).to_csv(out / filename, sep="\t", index=False)
    # One-base shifts expose sensitivity to the unlabelled source indexing convention.
    boundary = []
    for shift in [-1, 0, 1]:
        m = map_sites(sites, bins, shift=shift)
        shifted = sites.copy(); shifted["bin_index"] = m
        for track in TRACKS:
            shifted[track] = np.nan
            mask = m >= 0
            shifted.loc[mask, track] = bins[track].to_numpy()[m[mask]]
        for scope, chromosomes in [("autosomes", AUTOSOMES), ("sex_inclusive", ALL_CHROMS)]:
            scoped, cov, sbins, counts, weights = make_scope(shifted, bins, chromosomes)
            for track in TRACKS:
                means = cov.groupby(["chrom", "label"])[track].mean().unstack()
                boundary.append({"scope": scope, "track": track, "all_timing_bin_boundaries_shift_bp": shift, "observed_covered": int(counts[1].sum()), "random_covered": int(counts[0].sum()), "changed_bin_assignment_vs_unshifted": int((scoped.bin_index != sites.loc[scoped.index, "bin_index"]).sum()), "chromosome_standardized_mean_difference": float((weights * (means[1] - means[0])).sum())})
    pd.DataFrame(boundary).to_csv(out / "boundary_convention_sensitivity.tsv", sep="\t", index=False)
    common_coords = set(map(tuple, sites.loc[sites.label.eq(0), ["chrom", "ta_start", "ta_end"]].to_numpy())) & set(map(tuple, sites.loc[sites.label.eq(1), ["chrom", "ta_start", "ta_end"]].to_numpy()))
    meta = {
        "scope": ANALYSIS_SCOPE,
        "manuscript_use_status": MANUSCRIPT_USE_STATUS,
        "input_provenance_status": "unresolved_full_WT_to_uploaded_GSH_subset_relationship;SB100X_Tcell_annotation_provisional",
        "new_GSH_subset_evidence": GSH_SUBSET_EVIDENCE,
        "input_sites": str(args.sites), "input_sites_sha256": sha256(args.sites),
        "input_timing": str(args.timing), "input_timing_sha256": sha256(args.timing),
        "raw_timing_bins": len(raw_bins), "common_finite_timing_bins": len(bins),
        "timing_width_counts": {str(k): int(v) for k, v in (bins.End - bins.Start).value_counts().items()},
        "all_timing_starts_on_50kb_grid": bool(bins.Start.mod(50_000).eq(0).all()),
        "timing_start_zero_present": bool(bins.Start.eq(0).any()),
        "coordinate_convention": "zero_based_half_open_inferred_from_start_zero_and_50kb_grid;source_metadata_does_not_explicitly_state_indexing;whole_2bp_target_required;plus_minus_1bp_boundary_sensitivity_reported",
        "assembly_evidence": "GSM3737008_meta.soft states processed shared matrix is 50kb HG38; GSE130372_series.soft states matrix integrates GSE130372 and GSE130373. Original Tlymph array coordinates are not used.",
        "score_direction": "larger_early_over_late_log2_derived_normalized_smoothed_score_means_earlier_replication;not_a_time_in_hours",
        "control_design": "one_existing_chromosome_matched_random_TA_draw;not_GC_chromatin_or_mappability_matched",
        "chromosome_standardization": "random_within_chromosome_means_or_quintile_fractions_weighted_by_covered_observed_chromosome_fractions",
        "quintiles": "per_track_equal_bin_quantile_thresholds_of_shared_finite_covered_genomic_universe_for_each_scope;Q1_late_Q5_early;ties_assigned_to_higher_quintile",
        "cross_class_shared_target_coordinates": len(common_coords),
        "shared_target_policy": "retained_in_primary_analysis;genomic_random_targets_are_not_verified_negatives",
        "bootstrap": {"draws": args.bootstrap_draws, "seed": args.seed, "block_bp": BLOCK_SIZE, "method": "resample_shared_genomic_blocks_with_replacement_within_chromosome_for_both_classes_and_all_tracks;fixed_observed_chromosome_weights;percentile_CI;discard_replicates_missing_a_class_in_any_chromosome", "interpretation": "within_dataset_spatial_resampling_not_biological_or_cross_cohort_replication"},
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__},
        "coverage": coverage, "effects": erows,
        "limitations": ["manuscript_use_on_hold_input_provenance_unresolved", "only_119_of_436_uploaded_WT_GSH_loci_match_analysed_full_WT", "original_Figure1B_cohort_not_reanalysed", "no_mutant_comparison", "coverage_differs_between_observed_and_random", "eligible_TA_universe_and_control_generation_not_independently_rebuilt", "Tlymph_and_duplicate_GM_columns_are_source_labels_not_new_replicates", "spatial_bootstrap_does_not_remove_sequence_or_capture_confounding", "genome_and_cell_metadata_from_prior_workflow_provisional"],
    }
    (out / "analysis_summary.json").write_text(json.dumps(meta, indent=2) + "\n")
    make_plots(effect_df, quintile_df, out)
    print(pd.DataFrame(coverage).to_string(index=False))
    print(effect_df[["scope", "track", "chromosome_standardized_mean_difference", "block_bootstrap_CI95_low", "block_bootstrap_CI95_high", "valid_bootstrap_draws"]].to_string(index=False))
    print(quintile_df.loc[quintile_df.scope.eq("autosomes"), ["track", "quintile_late_to_early", "observed_over_stratified_random_enrichment", "block_bootstrap_CI95_low", "block_bootstrap_CI95_high"]].to_string(index=False))


if __name__ == "__main__":
    main()
