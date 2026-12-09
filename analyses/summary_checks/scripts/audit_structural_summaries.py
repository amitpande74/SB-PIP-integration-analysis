#!/usr/bin/env python3
"""Audit the supplied structural summaries and original SVG graphics.

Run from any directory:
    python3 scripts/audit_structural_summaries.py

Dependencies: numpy, pandas, scipy. XML parsing uses the Python standard library.
Inputs are resolved relative to this script's package directory, not the cwd.
No network calls, raw structural modelling, or mutation predictions are performed.

The SVG parser deliberately supports the exact supplied Matplotlib SVG schema:
text ticks, linear axes, untransformed two-point error-bar paths, and labelled
markers. A changed/unrecognised schema raises an error rather than silently
substituting values. The reported RMSD label is not independently authenticated
against HADDOCK runs: these outputs recover what was plotted only.

pLDDT upper bound: if s_j is the sample SD across the same n models for residue
j, SD(mean_j X_j) <= mean_j(s_j), by the triangle inequality for centred vectors.
The TSV SDs are rounded to 0.01; the audit permits +0.005 rounding slack for this
bound. With n=1, inter-model SD is not estimable, regardless of tabulated zeroes.
Pooled SD is reconstructed by the standard within/between-group sum of squares;
its match to plotted bars is approximate because TSV means and SDs are rounded.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

SVG_NS = {"s": "http://www.w3.org/2000/svg"}
NUMERIC = re.compile(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?")
EXPECTED_VARIANTS = {"Q40A", "T41A", "I42A", "V43A", "R44A", "K45A", "Y46A", "K47A"}
TABLE_ROUNDING_SLACK = 0.0050001


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def element_text(node: ET.Element) -> str:
    return " ".join("".join(node.itertext()).split())


def parse_number(text: str) -> float:
    text = text.strip().replace("−", "-")
    require(NUMERIC.fullmatch(text) is not None, f"Expected numeric SVG tick, got {text!r}")
    return float(text)


class Svg:
    def __init__(self, path: Path):
        self.path = path
        self.root = ET.parse(path).getroot()
        require(self.root.tag == f"{{{SVG_NS['s']}}}svg", f"Not an SVG: {path.name}")
        self.parents = {child: parent for parent in self.root.iter() for child in parent}
        self.ids: dict[str, ET.Element] = {}
        for node in self.root.iter():
            if "id" in node.attrib:
                ident = node.attrib["id"]
                require(ident not in self.ids, f"Duplicate SVG id {ident!r} in {path.name}")
                self.ids[ident] = node

    def by_id(self, ident: str) -> ET.Element:
        require(ident in self.ids, f"Missing SVG group {ident!r} in {self.path.name}")
        return self.ids[ident]

    def assert_untransformed(self, node: ET.Element) -> None:
        current: ET.Element | None = node
        while current is not None:
            require(not current.attrib.get("transform"),
                    f"Unsupported transformed geometry in {self.path.name}: {current.attrib}")
            current = self.parents.get(current)

    def two_point_path(self, node: ET.Element) -> tuple[float, float, float, float]:
        self.assert_untransformed(node)
        content = node.attrib.get("d", "")
        # Only absolute M and L commands, with exactly four numeric coordinates.
        number = NUMERIC.pattern
        match = re.fullmatch(rf"\s*M\s*({number})[ ,]+({number})\s+L\s*({number})[ ,]+({number})\s*", content)
        require(match is not None,
                f"Expected a two-point M/L path in {self.path.name}, got {content[:120]!r}")
        return tuple(float(x) for x in match.groups())

    def tick_records(self, axis: str) -> list[tuple[str, float]]:
        require(axis in {"x", "y"}, "Axis must be x or y")
        axis_group = self.by_id("matplotlib.axis_1" if axis == "x" else "matplotlib.axis_2")
        ticks = [g for g in axis_group.findall("s:g", SVG_NS)
                 if g.attrib.get("id", "").startswith(f"{axis}tick_")]
        require(len(ticks) >= 2, f"Too few {axis} ticks in {self.path.name}")
        records = []
        for tick in ticks:
            text_nodes = tick.findall(".//s:text", SVG_NS)
            require(text_nodes, f"Missing text tick in {self.path.name}")
            label = " ".join(element_text(t) for t in text_nodes)
            uses = tick.findall(".//s:use", SVG_NS)
            require(len(uses) == 1, f"Expected one tick marker for {label!r} in {self.path.name}")
            self.assert_untransformed(uses[0])
            require(axis in uses[0].attrib, f"Missing {axis} tick coordinate")
            records.append((label, float(uses[0].attrib[axis])))
        require(len({x for _, x in records}) == len(records), "Duplicate tick coordinates")
        return records

    def linear_calibration(self, axis: str) -> tuple[float, float, list[dict]]:
        records = self.tick_records(axis)
        values = np.array([parse_number(label) for label, _ in records])
        coords = np.array([coord for _, coord in records])
        slope, intercept = np.polyfit(coords, values, deg=1)
        require(np.max(np.abs(slope * coords + intercept - values)) < 1e-6,
                f"Nonlinear/unsupported {axis} axis in {self.path.name}")
        require((slope > 0) if axis == "x" else (slope < 0), "Unexpected axis orientation")
        return float(slope), float(intercept), [
            {"label": label, "svg_coordinate": coord} for label, coord in records
        ]


def read_tables(package: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    energy = pd.read_csv(package / "source_tables" / "canonical_vs_noncanonical_ddg_data.tsv", sep="\t")
    require({"variant", "category", "ddg_kcal"}.issubset(energy.columns), "Binding TSV schema mismatch")
    require(not energy.variant.duplicated().any(), "Duplicate binding variants")
    require(set(energy.variant) == EXPECTED_VARIANTS, "Unexpected binding-variant set")
    require(np.isfinite(energy.ddg_kcal).all(), "Invalid binding-energy value")

    conf = pd.read_csv(package / "source_tables" / "plddt_per_variant_table.tsv", sep="\t")
    cols = {"variant", "residue", "mean_plddt", "sd_plddt", "min_plddt", "max_plddt", "count"}
    require(cols.issubset(conf.columns), "pLDDT TSV schema mismatch")
    require(set(conf.variant) == (EXPECTED_VARIANTS - {"I42A"}) | {"SB100X_WT"},
            "Unexpected confidence-variant set")
    require(not conf.duplicated(["variant", "residue"]).any(), "Duplicate pLDDT residue rows")
    for variant, group in conf.groupby("variant"):
        require(set(group.residue) == set(range(40, 48)), f"Unexpected residue set for {variant}")
        require(group['count'].nunique() == 1, f"Unequal model counts across residues for {variant}")
        counts = group['count'].to_numpy(dtype=float)
        require(np.all(counts >= 1) and np.all(counts == np.floor(counts)), "Invalid model counts")
        require(np.isfinite(group[list(cols - {'variant', 'residue'})].to_numpy(dtype=float)).all(),
                f"Nonfinite pLDDT summary for {variant}")
        require(group.mean_plddt.between(0, 100).all() and (group.sd_plddt >= 0).all(),
                f"Invalid confidence mean/SD for {variant}")
        require((group.min_plddt <= group.mean_plddt).all()
                and (group.mean_plddt <= group.max_plddt).all(), f"Invalid min/mean/max for {variant}")
    return energy, conf


def audit_rmsd(svg: Svg, energy: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    sx, ix, x_ticks = svg.linear_calibration("x")
    sy, iy, y_ticks = svg.linear_calibration("y")
    lines = svg.by_id("LineCollection_1").findall("s:path", SVG_NS)
    require(len(lines) == 7, "Expected seven horizontal RMSD error bars")
    # All real scatter markers lie in PathCollection groups; legends are outside.
    markers = []
    for ident, group in svg.ids.items():
        if ident.startswith("PathCollection_") and svg.parents.get(group) is svg.by_id("axes_1"):
            for use in group.findall(".//s:use", SVG_NS):
                svg.assert_untransformed(use)
                require("x" in use.attrib and "y" in use.attrib, "Unpositioned scatter marker")
                markers.append((float(use.attrib['x']), float(use.attrib['y'])))
    require(len(markers) == len(lines), "Scatter marker/error-bar count mismatch")
    labels = {}
    for node in svg.by_id("axes_1").findall(".//s:text", SVG_NS):
        label = element_text(node)
        if label in set(energy.variant):
            require(label not in labels, f"Duplicate point label {label}")
            require("x" in node.attrib and "y" in node.attrib, "Unsupported point-label positioning")
            labels[label] = (float(node.attrib['x']), float(node.attrib['y']))
    require(set(labels) == EXPECTED_VARIANTS - {"I42A"}, "Unexpected RMSD point labels")
    rows = []
    for line in lines:
        x0, y0, x1, y1 = svg.two_point_path(line)
        require(abs(y0-y1) < 1e-6 and x1 > x0, "RMSD error bar is not horizontal")
        centre = ((x0+x1)/2, y0)
        matches = [xy for xy in markers if np.linalg.norm(np.array(xy)-centre) < 1e-5]
        require(len(matches) == 1, "Error-bar midpoint does not match exactly one scatter marker")
        plotted_energy = sy*y0 + iy
        candidates = energy[np.abs(energy.ddg_kcal-plotted_energy) < 1e-5]
        require(len(candidates) == 1, "Plotted energy does not uniquely match binding TSV")
        row = candidates.iloc[0]
        variant = str(row.variant)
        require(variant in labels, "No matching label for inferred variant")
        require(np.linalg.norm(np.array(labels[variant])-centre) < 35,
                f"Point label not adjacent to inferred {variant} point")
        rows.append({
            "variant": variant,
            "rmsd_plotted_from_svg_A": sx*centre[0]+ix,
            "rmsd_error_halfwidth_from_svg_A": abs(sx*(x1-x0)/2),
            "rmsd_lower_from_svg_A": sx*x0+ix,
            "rmsd_upper_from_svg_A": sx*x1+ix,
            "binding_ddg_from_svg_kcal_mol": plotted_energy,
            "binding_ddg_from_tsv_kcal_mol": float(row.ddg_kcal),
            "rmsd_reference_status": "Original SVG label recovered; HADDOCK reference unverified",
        })
    out = pd.DataFrame(rows)
    require(out.variant.nunique() == 7, "Nonunique point-to-variant assignment")
    # Values are read from geometry, not rounded/hard-coded to published summaries.
    pear = pearsonr(out.rmsd_plotted_from_svg_A, out.binding_ddg_from_tsv_kcal_mol)
    # Equal data x positions must be tied; SVG arithmetic can introduce ~1e-15 noise.
    # Round geometry-derived RMSD to 8 decimals, far finer than the SVG pixel precision.
    spear = spearmanr(np.round(out.rmsd_plotted_from_svg_A, 8), out.binding_ddg_from_tsv_kcal_mol)
    details = {
        "n_variants": len(out), "pearson_r": float(pear.statistic), "pearson_p": float(pear.pvalue),
        "spearman_rho": float(spear.statistic), "spearman_p": float(spear.pvalue),
        "x_axis_calibration": {"slope": sx, "intercept": ix, "ticks": x_ticks},
        "y_axis_calibration": {"slope": sy, "intercept": iy, "ticks": y_ticks},
        "interpretation_limit": "Reproduces plotted association only; does not establish a common RMSD reference, independence, or folding stability.",
    }
    return out, details


def audit_confidence(svg: Svg, conf: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    sy, iy, ticks = svg.linear_calibration("y")
    categories = []
    for label, x in svg.tick_records("x"):
        variant = "SB100X_WT" if label == "SB100X (WT)" else label
        require(variant in set(conf.variant), f"Unrecognised confidence category: {label!r}")
        categories.append((variant, x))
    require(len(categories) == conf.variant.nunique(), "Category count differs from TSV")
    require(len({v for v, _ in categories}) == len(categories), "Duplicate confidence category")
    bars = svg.by_id("LineCollection_1").findall("s:path", SVG_NS)
    require(len(bars) == len(categories), "Error-bar/category count mismatch")
    rows = []
    for bar in bars:
        x0, y0, x1, y1 = svg.two_point_path(bar)
        require(abs(x0-x1) < 1e-6 and y0 > y1, "Confidence error bar is not vertical")
        matches = [v for v, x in categories if abs(x-x0) < 1e-5]
        require(len(matches) == 1, "Confidence bar does not match exactly one category")
        variant = matches[0]
        g = conf[conf.variant == variant]
        n = int(g['count'].iloc[0]); n_residues = len(g)
        mean = float(g.mean_plddt.mean())
        plotted_mean = sy*(y0+y1)/2 + iy
        displayed_sd = abs(sy*(y1-y0)/2)
        require(abs(mean-plotted_mean) < 0.01, f"Plotted regional mean disagrees with TSV for {variant}")
        n_total = int(g['count'].sum())
        pooled_mean = float(np.average(g.mean_plddt, weights=g['count']))
        total_ss = float(((g['count']-1)*g.sd_plddt**2
                          +g['count']*(g.mean_plddt-pooled_mean)**2).sum())
        pooled_sd = math.sqrt(total_ss/(n_total-1))
        bound = float(g.sd_plddt.mean()) if n > 1 else float('nan')
        exceeds = bool(displayed_sd > bound+TABLE_ROUNDING_SLACK) if n > 1 else None
        rows.append({
            "variant": variant, "n_models_per_residue": n, "n_residues": n_residues,
            "region_mean_from_tsv": mean, "region_mean_from_svg": plotted_mean,
            "sd_encoded_in_svg": displayed_sd,
            "max_possible_sd_model_region_means": bound,
            "bound_rounding_slack": TABLE_ROUNDING_SLACK if n > 1 else float('nan'),
            "exceeds_model_mean_sd_bound": exceeds,
            "pooled_residue_model_sd": pooled_sd,
            "displayed_minus_pooled_sd": displayed_sd-pooled_sd,
            "display_matches_pooled_sd_within_0_01": abs(displayed_sd-pooled_sd) < 0.01,
            "status": "Inter-model SD not estimable from one model" if n == 1 else
                      ("Displayed error exceeds upper bound on modelwise regional SD" if exceeds else
                       "Upper-bound check alone is inconclusive"),
        })
    out = pd.DataFrame(rows)
    require(out.variant.nunique() == len(categories), "Duplicate confidence error-bar mapping")
    means = conf.groupby('variant', sort=False).mean_plddt.mean()
    mutants = conf[conf.variant != 'SB100X_WT']
    details = {
        "mean_across_eight_genotype_region_means": float(means.mean()),
        "mean_across_seven_mutant_region_means": float(means.drop('SB100X_WT').mean()),
        "mutant_region_mean_min": float(means.drop('SB100X_WT').min()),
        "mutant_region_mean_max": float(means.drop('SB100X_WT').max()),
        "mutant_residue_mean_min": float(mutants.mean_plddt.min()),
        "mutant_residue_mean_max": float(mutants.mean_plddt.max()),
        "mutant_residue_sd_max": float(mutants.sd_plddt.max()),
        "y_axis_calibration": {"slope": sy, "intercept": iy, "ticks": ticks},
        "bound_definition": "SD across models of the arithmetic mean across residues cannot exceed the mean of residue-specific SDs, when calculated over the same models.",
        "rounding_slack": TABLE_ROUNDING_SLACK,
        "interpretation_limit": "Arithmetic check of aggregate table and SVG; original model-level JSONs and covariance are absent. Pooled-SD agreement is approximate, not proof of the original plotting code.",
    }
    return out, details


def audit_energy_groups(energy: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    selected = energy[energy.category == "Canonical PIP-box"]
    require(set(selected.variant) == {"Q40A", "V43A", "Y46A"}, "Unexpected selected group in source TSV")
    rest = energy[energy.category != "Canonical PIP-box"]
    require(len(rest) == 5, "Unexpected remaining-residue group")
    rows = []
    for label, group in [("Q40A, V43A, Y46A", selected), ("Remaining five alanine substitutions", rest)]:
        rows.append({"group": label, "n_variants": len(group),
                     "variants": ", ".join(group.variant),
                     "mean_binding_ddg_kcal_mol": float(group.ddg_kcal.mean())})
    ratio = float(selected.ddg_kcal.mean()/rest.ddg_kcal.mean())
    return pd.DataFrame(rows), {
        "selected_to_remaining_mean_ratio": ratio,
        "grouping_note": "Groups reproduce the source TSV partition. The remaining group is not labelled all spacer positions: K47 is motif position 8.",
        "interpretation_limit": "Group arithmetic only; binding ΔΔG is not folding stability or an experimentally measured affinity.",
    }


def main() -> None:
    package = Path(__file__).resolve().parents[1]
    inputs = [package/'source_figures'/'foldx_ddg_vs_palindrome_rmsd_v2.svg',
              package/'source_figures'/'plddt_pipbox_summary.svg',
              package/'source_tables'/'canonical_vs_noncanonical_ddg_data.tsv',
              package/'source_tables'/'plddt_per_variant_table.tsv']
    missing = [str(p.relative_to(package)) for p in inputs if not p.is_file()]
    require(not missing, "Missing package inputs: " + ", ".join(missing))
    energy, conf = read_tables(package)
    rmsd, rmsd_summary = audit_rmsd(Svg(inputs[0]), energy)
    confidence, confidence_summary = audit_confidence(Svg(inputs[1]), conf)
    groups, groups_summary = audit_energy_groups(energy)
    # All validation completes before output files are written.
    output = package/'tables'; output.mkdir(parents=True, exist_ok=True)
    rmsd.to_csv(output/'haddock_rmsd_values_recovered_from_svg.tsv', sep='\t', index=False)
    confidence.to_csv(output/'structural_plddt_errorbar_audit.tsv', sep='\t', index=False)
    groups.to_csv(output/'foldx_binding_group_arithmetic.tsv', sep='\t', index=False)
    summary = {
        "scope": "Recovery and arithmetic validation of supplied summary tables and original graphics; no structural-model rerun.",
        "inputs": [{"path": str(p.relative_to(package)), "sha256": hashlib.sha256(p.read_bytes()).hexdigest()} for p in inputs],
        "rmsd_plot": rmsd_summary, "plddt": confidence_summary, "binding_groups": groups_summary,
    }
    (output/'structural_summary_audit.json').write_text(json.dumps(summary, indent=2, allow_nan=False)+'\n')
    print(f"Structural summary audit complete: {len(rmsd)} RMSD points, {len(confidence)} confidence bars.")
    print("Wrote four audit outputs under tables/; original source files are unchanged.")


if __name__ == '__main__':
    try:
        main()
    except (ValueError, KeyError, ET.ParseError) as exc:
        print(f"Structural summary audit failed: {exc}", file=sys.stderr)
        sys.exit(1)
