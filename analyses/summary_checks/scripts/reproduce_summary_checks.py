#!/usr/bin/env python3
"""Reproduce checks and descriptive figures from the supplied aggregate tables.

No genomic intersections, FoldX runs or AlphaFold predictions are performed.
Requires Python >=3.10, numpy, pandas, scipy >=1.10, matplotlib.
Run from any directory: python scripts/reproduce_summary_checks.py
"""
from pathlib import Path
import hashlib
import json
import subprocess
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[1]
SRC, TAB, FIG = ROOT/'source_tables', ROOT/'tables', ROOT/'figures'
TAB.mkdir(exist_ok=True)
FIG.mkdir(exist_ok=True)
subprocess.run([sys.executable, str(ROOT/'scripts/audit_integration_tables.py')], check=True)
subprocess.run([sys.executable, str(ROOT/'scripts/audit_tc1_alignment.py'),
                '--alignment', str(SRC/'tc1_pipbox_alignment.fasta'),
                '--prior-table', str(SRC/'tc1_pipbox_conservation.tsv'),
                '--output-dir', str(TAB)], check=True)
subprocess.run([sys.executable, str(ROOT/'scripts/audit_structural_summaries.py')], check=True)

plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':10,
    'axes.spines.top':False, 'axes.spines.right':False,
    'svg.fonttype':'none', 'pdf.fonttype':42, 'axes.titleweight':'normal'})
BLUE, GRAY, ORANGE = '#31688e', '#92979c', '#d08036'
ORDER = ['WT','Q40A','T41A','V43A','R44A','K45A','Y46A','K47A']
ANCHORS = ['Q40A','V43A','Y46A']
legends = []

def save(fig, stem):
    fig.savefig(FIG/(stem+'.svg'), bbox_inches='tight')
    fig.savefig(FIG/(stem+'.png'), dpi=240, bbox_inches='tight')
    plt.close(fig)

# 1. Interaction-energy values have no inferred folding thresholds.
binding = pd.read_csv(SRC/'canonical_vs_noncanonical_ddg_data.tsv', sep='\t')
binding['motif_position'] = binding.position - 39
binding['display_group'] = np.where(binding.variant.isin(ANCHORS),
    'Q40/V43/Y46', 'Other tested residues')
binding['status'] = 'Supplied model-derived binding-energy summary; raw FoldX outputs absent'
binding.to_csv(TAB/'foldx_binding_summary_checked.tsv', sep='\t', index=False)
fig, ax = plt.subplots(figsize=(7.1,3.8))
cols=[BLUE if v in ANCHORS else GRAY for v in binding.variant]
bars=ax.bar(binding.variant, binding.ddg_kcal, width=.65, color=cols)
for rect, value in zip(bars,binding.ddg_kcal):
    ax.text(rect.get_x()+rect.get_width()/2, value+.045, f'{value:.2f}', ha='center', va='bottom', fontsize=9)
ax.set_ylim(0,3.1)
ax.set_ylabel('Predicted interaction-energy change\n'+r'$\Delta\Delta G_{binding}$ (kcal/mol)')
ax.set_title('Supplied SB-PIP:PCNA binding-energy summary', loc='left', pad=12)
ax.grid(axis='y', color='#eeeeee'); ax.set_axisbelow(True)
fig.text(.01,-.025,'Blue: Q40, V43 and Y46; grey: remaining tested residues. Values describe binding, not folding.',fontsize=8)
save(fig,'01_foldx_binding_summary_checked')
legends.append(('01_foldx_binding_summary_checked',
 'Predicted changes in SB-PIP:PCNA interaction energy, transcribed from canonical_vs_noncanonical_ddg_data.tsv. '
 'The file contains eight model-derived values; raw FoldX inputs and outputs were not supplied. '
 'Q40/V43/Y46 are highlighted solely as the three positions discussed in the earlier response. '
 'K47 is motif position 8, not an x-position in the canonical Qxx-hydrophobic-xx-aromatic-aromatic pattern. '
 'No folding-stability thresholds, affinity measurements, replicate uncertainty or folding classifications are inferred.'))

# 2. Per-residue summary means; modelwise regional SD is not recoverable.
plddt=pd.read_csv(SRC/'plddt_per_variant_table.tsv',sep='\t')
plddt['display_variant']=plddt.variant.replace({'SB100X_WT':'WT'})
matrix=plddt.pivot(index='display_variant',columns='residue',values='mean_plddt').loc[ORDER]
region=plddt.groupby('display_variant',sort=False).agg(
 mean_across_residues_40_47=('mean_plddt','mean'),
 min_residue_mean=('mean_plddt','min'),max_residue_mean=('mean_plddt','max'),
 max_reported_per_residue_sd=('sd_plddt','max'),
 records_per_residue=('count','first')).loc[ORDER]
region['uncertainty_display']='No inter-model regional SD shown; raw paired per-model residue values absent'
region.to_csv(TAB/'plddt_region_means_checked.tsv',sep='\t',float_format='%.8g')
fig,(ax,ax2)=plt.subplots(1,2,figsize=(10,4.7),gridspec_kw={'width_ratios':[1.8,1]})
im=ax.imshow(matrix.to_numpy(),vmin=80,vmax=100,cmap='viridis',aspect='auto')
ax.set_xticks(range(8),[f'{r}\n{a}' for r,a in zip(range(40,48),'QTIVRKYK')])
ax.set_yticks(range(8),[v+(' (1 record)' if v=='WT' else ' (5 records)') for v in ORDER])
for i,row in enumerate(matrix.to_numpy()):
 for j,value in enumerate(row):
  ax.text(j,i,f'{value:.1f}',ha='center',va='center',color='white' if value<90 else '#101010',fontsize=8)
ax.set_title('A  Per-residue pLDDT summaries',loc='left',pad=10)
fig.colorbar(im,ax=ax,fraction=.035,pad=.025,label='pLDDT')
means=region.mean_across_residues_40_47.to_numpy()
ax2.scatter(means,range(8),c=[GRAY]+[BLUE]*7,s=40,zorder=3)
ax2.set_yticks(range(8),ORDER)
ax2.set_ylim(7.5,-.5);ax2.set_xlim(85,95)
ax2.set_xlabel('Mean over residues 40-47')
ax2.set_title('B  Regional means',loc='left',pad=10)
for i,value in enumerate(means):ax2.text(value+.22,i,f'{value:.2f}',va='center',fontsize=8)
ax2.grid(axis='x',color='#eeeeee');ax2.set_axisbelow(True)
fig.tight_layout()
fig.text(.01,-.02,'WT and mutants have different source record counts. Confidence does not validate mutation-induced structural changes.',fontsize=8)
save(fig,'02_plddt_confidence_checked')
legends.append(('02_plddt_confidence_checked',
 'Prediction-confidence summaries recomputed from plddt_per_variant_table.tsv. Panel A displays the eight reported residue means '
 'at positions 40-47 for each genotype. The source table contains one confidence record per WT residue and summaries of five records '
 'per mutant residue. Panel B is the arithmetic mean of the eight residue means. No error bar is shown because the standard deviation '
 'of five modelwise regional means cannot be reconstructed from per-residue marginal summaries without their covariance. '
 'The source records have not been independently recovered from AlphaFold JSONs. These confidence values do not establish folding '
 'stability, accuracy of mutation-induced conformational changes, or absence of alternative conformations.'))

# 3. Use a single named overlap source, without correcting incompatible counts.
overlap=pd.read_csv(SRC/'rev2_3_per_variant_overlap_data.tsv',sep='\t').set_index('mutant').loc[ORDER]
fig,ax=plt.subplots(figsize=(8,4.7))
left=np.zeros(len(ORDER)); y=np.arange(len(ORDER))
for col,label,color in [('n_PP_only','Perfect palindrome only',BLUE),('n_MS_only','Microsatellite only',GRAY),('n_MS_and_PP','Both annotations',ORANGE)]:
 values=100*overlap[col].to_numpy()/overlap.n_total.to_numpy()
 ax.barh(y,values,left=left,label=label,color=color,height=.65)
 left+=values
ax.set_yticks(y,[f'{v}  (N={int(overlap.loc[v,"n_total"]):,})' for v in ORDER]);ax.invert_yaxis()
ax.set_xlabel('Integration sites in each category (% of all sites)')
ax.set_xlim(0,11.8);ax.grid(axis='x',color='#eeeeee');ax.set_axisbelow(True)
ax.set_title('Microsatellite and perfect-palindrome overlap',loc='left',pad=12)
ax.legend(loc='lower center',bbox_to_anchor=(.5,-.30),ncol=3,frameon=False,fontsize=8)
save(fig,'03_annotation_overlap_checked')
legends.append(('03_annotation_overlap_checked',
 'Mutually exclusive site categories recalculated from rev2_3_per_variant_overlap_data.tsv only. This table reports 126,846 total '
 'sites, 627 microsatellite-associated sites, 10,051 perfect-palindrome-associated sites and 55 sites associated with both annotations. '
 'The shared sites represent 0.04336% of all sites, 0.5472% of palindrome-associated sites and 8.7719% of microsatellite-associated sites. '
 'The separate microsatellite-composition table reports different microsatellite counts for four variants; those counts are not silently '
 'merged or substituted here. This figure describes the supplied aggregate table; it does not demonstrate independence from sequence '
 'composition, low complexity or TA availability, and no new genomic intersections were performed.'))

# 4. Display actual checked alignment columns, without evolutionary claims.
seqs={}; label=None
for line in (SRC/'tc1_pipbox_alignment.fasta').read_text().splitlines():
 if line.startswith('>'):label=line[1:].strip();seqs[label]=''
 else:seqs[label]+=line.strip()
assert len({len(s) for s in seqs.values()})==1
sb=seqs['SB100X']; pos=0;indices=[]
for i,aa in enumerate(sb):
 if aa!='-':
  pos+=1
  if 40<=pos<=47:indices.append(i)
names=list(seqs);arr=[[seqs[n][i] for i in indices] for n in names]
fig,ax=plt.subplots(figsize=(7,4.3))
for i,row in enumerate(arr):
 for j,aa in enumerate(row):
  bg='#dae8ef' if aa=='QTIVRKYK'[j] else ('#eeeeee' if aa=='-' else '#ffffff')
  ax.add_patch(Rectangle((j-.5,i-.5),1,1,facecolor=bg,edgecolor='#d4d4d4',lw=.6))
  ax.text(j,i,aa,ha='center',va='center',fontsize=13)
for j in [0,3,6]:ax.add_patch(Rectangle((j-.5,-.5),1,len(names),fill=False,edgecolor=BLUE,lw=1.2))
ax.set_xlim(-.5,7.5);ax.set_ylim(len(names)-.5,-.5)
ax.set_xticks(range(8),[f'{p}\n{a}' for p,a in zip(range(40,48),'QTIVRKYK')]);ax.xaxis.tick_top()
ax.set_yticks(range(len(names)),names);ax.tick_params(length=0)
for spine in ax.spines.values():spine.set_visible(False)
ax.set_title('Supplied alignment: SB residues 40-47',loc='left',pad=35)
fig.text(.02,-.02,'Descriptive column counts only; source accessions and positional homology require verification.',fontsize=8)
save(fig,'04_alignment_columns_checked')
legends.append(('04_alignment_columns_checked',
 'The supplied FASTA is a seven-row, 355-column alignment. The SB row contains 110 ungapped residues, and SB residues 40-47 map '
 'to alignment columns 127-134. Shading indicates identity to the SB residue, grey indicates a gap, and outlined columns are Q40, V43 and Y46. '
 'The V43-aligned I/V/L count is 4/7 including gaps and the SB reference, or 4/5 among nongap entries; excluding SB it is 3/6 or 3/4, '
 'respectively. The source FASTA contains names but no accession identifiers. This is a reproducible description of that file, not a validated '
 'evolutionary conservation analysis or evidence of PCNA binding in other transposases.'))

# 5. Requested exploratory association, using only seven shared mutant records.
joined=overlap.reset_index().merge(binding,left_on='mutant',right_on='variant',how='inner')
assert len(joined)==7
joined['microsatellite_pct']=100*joined.n_MS/joined.n_total
joined[['variant','ddg_kcal','n_MS','n_total','microsatellite_pct']].to_csv(TAB/'binding_ms_scatter_source.tsv',sep='\t',index=False,float_format='%.9g')
fig,ax=plt.subplots(figsize=(6.3,4.6))
offsets={'Q40A':(7,-14),'V43A':(-36,8),'T41A':(7,-15),'R44A':(7,8),'K45A':(7,8),'K47A':(-34,-15),'Y46A':(-32,8)}
for row in joined.itertuples():
 ax.scatter(row.ddg_kcal,row.microsatellite_pct,c=ORANGE if row.variant=='K47A' else BLUE,s=55,zorder=3)
 ax.annotate(row.variant,(row.ddg_kcal,row.microsatellite_pct),xytext=offsets[row.variant],textcoords='offset points',fontsize=9)
ax.set_xlim(.12,2.95);ax.set_ylim(.02,1.30)
ax.set_xlabel(r'Supplied $\Delta\Delta G_{binding}$ (kcal/mol)')
ax.set_ylabel('Microsatellite-associated integration sites (%)')
ax.set_title('Exploratory association across seven mutants',loc='left',pad=12)
ax.text(.03,.97,'Pearson r = 0.846\nExact permutation P = 0.0304\nn = 7; 5,040 permutations',transform=ax.transAxes,ha='left',va='top',fontsize=9)
ax.grid(color='#eeeeee');ax.set_axisbelow(True)
fig.text(.01,-.02,'Aggregate summaries; unadjusted exploratory P. TA-normalised enrichment and binding affinity were not measured here.',fontsize=8)
save(fig,'05_binding_vs_microsatellite_exploratory')
legends.append(('05_binding_vs_microsatellite_exploratory',
 'New exploratory calculation using the seven mutants with both supplied binding-energy and microsatellite-overlap summaries. '
 'Microsatellite frequency is n_MS/n_total from rev2_3_per_variant_overlap_data.tsv; binding-energy values come from '
 'canonical_vs_noncanonical_ddg_data.tsv. WT and I42A were not imputed. Pearson r=0.84556, two-sided exact permutation P=0.03036 '
 '(153 of all 5,040 permutations); approximate Fisher-z 95% confidence interval 0.2546-0.9767. Spearman rho=0.85714, exact permutation '
 'P=0.02381. Substitution of the composition-table microsatellite counts gives Pearson r=0.84349 and exact P=0.03075. '
 'All tests are exploratory and unadjusted for multiplicity; the source and rank comparisons are sensitivity checks of one association. '
 'Leave-one-variant-out Pearson r ranges from 0.75025 to 0.97938 for the overlap source. The large phenotype difference between T41A '
 'and V43A despite similar predicted binding-energy changes limits a simple energy-only explanation. The analysis does not measure '
 'PCNA affinity, establish a causal mechanism or replace TA-normalised targeting analysis.'))

fisher=fisher_exact([[600,400],[180,820]],alternative='two-sided')
pd.DataFrame([{'observed_with_palindrome':600,'observed_without_palindrome':400,
 'control_with_palindrome':180,'control_without_palindrome':820,
 'fold_enrichment':(600/1000)/(180/1000),'odds_ratio':fisher.statistic,
 'fisher_two_sided_p':fisher.pvalue,
 'status':'Arithmetic reproduction of manuscript-stated counts; does not validate controls or data-selected distance window'}]).to_csv(TAB/'palindrome_fisher_arithmetic.tsv',sep='\t',index=False)

(ROOT/'Figure_legends_checked.md').write_text('# Checked figure legends\n\n'+'\n\n'.join('## '+s+'\n\n'+t for s,t in legends)+'\n')
manifest=[]
for p in sorted(SRC.iterdir()):
 if p.is_file():manifest.append({'file':str(p.relative_to(ROOT)),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
pd.DataFrame(manifest).to_csv(TAB/'source_table_manifest.tsv',sep='\t',index=False)
summary={'plddt_all_genotype_mean':float(region.mean_across_residues_40_47.mean()),
 'plddt_mutant_mean':float(region.loc[ORDER[1:],'mean_across_residues_40_47'].mean()),
 'foldx_q40_v43_y46_mean':float(binding.loc[binding.variant.isin(ANCHORS),'ddg_kcal'].mean()),
 'foldx_remaining_mean':float(binding.loc[~binding.variant.isin(ANCHORS),'ddg_kcal'].mean()),
 'fisher_two_sided_p':float(fisher.pvalue),'status':'Supplied summary calculations only; raw-source provenance not established'}
(TAB/'root_check_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
print('Created five SVG/PNG figures and source-qualified tables in',ROOT)
