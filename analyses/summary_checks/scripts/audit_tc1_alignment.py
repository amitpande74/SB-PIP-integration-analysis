#!/usr/bin/env python3
"""Audit the supplied focused MSA without changing or realigning its sequences.

This verifies file consistency and recalculates descriptive residue counts.
It does not authenticate sequence identities or establish biological homology.
Only Python's standard library is needed.
"""

import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path


def read_fasta(path):
    sequences = {}
    header = None
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            header = line[1:].strip()
            if not header or header in sequences:
                raise ValueError(f"Empty or duplicate FASTA header: {header!r}")
            sequences[header] = ""
        else:
            if header is None:
                raise ValueError("Sequence before first FASTA header")
            sequences[header] += line.upper()
    return sequences


def pct(count, denominator):
    return round(100 * count / denominator, 6) if denominator else "NA"


def entropy(values):
    counts = Counter(values)
    total = sum(counts.values())
    return round(-sum((n / total) * math.log2(n / total) for n in counts.values()), 6)


def write_tsv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--alignment", type=Path, default=here.parent / "figures_tables" / "tc1_pipbox_alignment.fasta")
    parser.add_argument("--prior-table", type=Path, default=here.parent / "figures_tables" / "tc1_pipbox_conservation.tsv")
    parser.add_argument("--output-dir", type=Path, default=here)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    sequences = read_fasta(args.alignment)
    lengths = {len(seq) for seq in sequences.values()}
    if len(lengths) != 1:
        raise ValueError(f"Rows are not equally long; aligned-column statistics are invalid: {sorted(lengths)}")
    if "SB100X" not in sequences:
        raise ValueError("SB100X reference row absent")
    permitted = set("ACDEFGHIKLMNPQRSTVWY-")
    for name, sequence in sequences.items():
        if set(sequence) - permitted:
            raise ValueError(f"Unrecognised character(s) in {name}: {set(sequence) - permitted}")
    sb = sequences["SB100X"]
    residue_to_column = {}
    residue = 0
    for column, aa in enumerate(sb):
        if aa != "-":
            residue += 1
            residue_to_column[residue] = column
    sequence_order = list(sequences)
    sb_index = sequence_order.index("SB100X")
    prior = {int(row["sb100x_residue"]): row for row in csv.DictReader(args.prior_table.open(), delimiter="\t")}
    rows = []
    for position in range(40, 48):
        column = residue_to_column[position]
        sb_aa = sb[column]
        values = [seq[column] for seq in sequences.values()]
        others = [aa for i, aa in enumerate(values) if i != sb_index]
        nongap = [aa for aa in values if aa != "-"]
        others_nongap = [aa for aa in others if aa != "-"]
        exact = values.count(sb_aa)
        exact_others = others.count(sb_aa)
        row = {
            "sb100x_residue": position,
            "sb100x_aa": sb_aa,
            "alignment_column_1based": column + 1,
            "queried_anchor": position in (40, 43, 46),
            "column_string": "".join(values),
            "n_sequences_including_sb": len(values),
            "n_gaps_including_sb": values.count("-"),
            "n_nongap_including_sb": len(nongap),
            "exact_matches_including_sb": exact,
            "pct_exact_all_including_sb": pct(exact, len(values)),
            "pct_exact_nongap_including_sb": pct(exact, len(nongap)),
            "n_sequences_excluding_sb": len(others),
            "n_gaps_excluding_sb": others.count("-"),
            "n_nongap_excluding_sb": len(others_nongap),
            "exact_matches_excluding_sb": exact_others,
            "pct_exact_all_excluding_sb": pct(exact_others, len(others)),
            "pct_exact_nongap_excluding_sb": pct(exact_others, len(others_nongap)),
            "shannon_entropy_with_gaps_bits": entropy(values),
            "shannon_entropy_nongap_bits": entropy(nongap),
            "counts_including_gaps": json.dumps(dict(sorted(Counter(values).items())), separators=(",", ":")),
            "v43_ivl_count_including_sb": sum(aa in "IVL" for aa in values) if position == 43 else "NA",
            "v43_ivl_pct_all_including_sb": pct(sum(aa in "IVL" for aa in values), len(values)) if position == 43 else "NA",
            "v43_ivl_pct_nongap_including_sb": pct(sum(aa in "IVL" for aa in values), len(nongap)) if position == 43 else "NA",
            "v43_ivl_count_excluding_sb": sum(aa in "IVL" for aa in others) if position == 43 else "NA",
            "v43_ivl_pct_all_excluding_sb": pct(sum(aa in "IVL" for aa in others), len(others)) if position == 43 else "NA",
            "v43_ivl_pct_nongap_excluding_sb": pct(sum(aa in "IVL" for aa in others), len(others_nongap)) if position == 43 else "NA",
            "matches_prior_column_string": prior[position]["column_string"] == "".join(values),
            "interpretation_status": "descriptive_only_sequence_provenance_unverified",
        }
        rows.append(row)
    inventory = [{
        "fasta_header": name,
        "aligned_length": len(seq),
        "ungapped_length_in_focused_alignment": len(seq.replace("-", "")),
        "total_gaps": seq.count("-"),
        "has_explicit_source_accession_in_header": False,
        "sequence_sha256_ungapped": hashlib.sha256(seq.replace("-", "").encode()).hexdigest(),
    } for name, seq in sequences.items()]
    write_tsv(args.output_dir / "tc1_pipbox_conservation_corrected_descriptive.tsv", rows)
    write_tsv(args.output_dir / "tc1_sequence_inventory.tsv", inventory)
    summary = {
        "alignment_file": args.alignment.name,
        "alignment_sha256": sha256(args.alignment),
        "prior_table_file": args.prior_table.name,
        "prior_table_sha256": sha256(args.prior_table),
        "sequence_order": sequence_order,
        "n_sequences": len(sequences),
        "aligned_length": next(iter(lengths)),
        "sb100x_ungapped_length": len(sb.replace("-", "")),
        "sb100x_40_47": "".join(row["sb100x_aa"] for row in rows),
        "all_prior_column_strings_match": all(row["matches_prior_column_string"] for row in rows),
        "source_accessions_present": False,
        "provenance_assessment": "Headers contain names only; stated UniProt identifiers are absent. No full-length source FASTA, accession-version manifest, or alignment command/log was provided in the audited files.",
        "biological_interpretation": "Descriptive counts are reproducible; biological identity, positional homology, phylogenetic breadth, and PCNA-binding mechanism are not validated by this audit.",
    }
    (args.output_dir / "audit_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
