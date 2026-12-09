#!/usr/bin/env python3
"""Check uploaded GSH subsets against the recovered WT candidate coordinates.

This verifies file relationships, not genome assembly, TA sequence or GSH calls.
It does not rerun or invalidate the earlier reported GSH analysis.
"""
from pathlib import Path
from collections import Counter
import csv
import hashlib
import json

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'notes/gsh_input_check'
INPUT = ROOT / 'analyses/timing_sensitivity_newer_cohort/inputs/input_records_qc.tsv'

def read_bed(path):
    rows = []
    for line in path.read_text().splitlines():
        if line.strip():
            fields = line.split()
            rows.append((fields[0], int(fields[1]), int(fields[2])))
    return rows

with INPUT.open() as handle:
    wt = {(r['chrom'], int(r['ta_start']), int(r['ta_end']))
          for r in csv.DictReader(handle, delimiter='\t') if r['label'] == '1'}

summary = {'recovered_WT_unique_loci': len(wt), 'subsets': {}}
for name in ['sb100.in_GSH.bed', 'SBinno.in_GSH.bed']:
    path = OUT / name
    rows = read_bed(path)
    summary['subsets'][name] = {
        'sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
        'rows': len(rows), 'unique_loci': len(set(rows)),
        'duplicate_rows': len(rows) - len(set(rows)),
        'interval_length_counts': dict(Counter(e-s for c,s,e in rows)),
        'invalid_intervals': sum(s < 0 or e <= s for c,s,e in rows),
    }

subset = set(read_bed(OUT / 'sb100.in_GSH.bed'))
missing = sorted(subset - wt)
summary['WT_file_relationship'] = {
    'exact_matches': len(subset & wt), 'absent_from_recovered_WT': len(missing),
    'global_coordinate_shift_matches': {
        str(k): sum((c, s+k, e+k) in wt for c,s,e in subset)
        for k in range(-5, 6)
    },
    'conclusion': 'not_an_exact_subset; cause_unresolved; do_not_merge_versions',
}
(OUT / 'uploaded_WT_GSH_loci_absent_from_recovered_WT.tsv').write_text(
    'chrom\tstart\tend\n' + ''.join(f'{c}\t{s}\t{e}\n' for c,s,e in missing))
(OUT / 'gsh_input_lineage_check.json').write_text(json.dumps(summary, indent=2)+'\n')
print(json.dumps(summary, indent=2))
