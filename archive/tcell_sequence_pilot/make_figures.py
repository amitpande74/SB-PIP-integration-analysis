from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve,roc_auc_score,precision_recall_curve,average_precision_score
OUT=Path(__file__).resolve().parent;FIG=OUT/'figures';FIG.mkdir(exist_ok=True)
p=pd.read_csv(OUT/'heldout_predictions.tsv.gz',sep='\t');y=p.label.to_numpy()
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'svg.fonttype':'none','pdf.fonttype':42})
# Each graphic is separate, with no fabricated error bars.
fig,ax=plt.subplots(figsize=(7.6,5.3))
for name,label in [('combined_sequence','Combined sequence model'),('local30_sequence','30-nt positional model'),('composition_motifs','Composition + motif counts'),('GC_only','GC-only baseline'),('shuffled_label_control','Shuffled-label control')]:
 truth=p.permuted_label.to_numpy() if name=='shuffled_label_control' else y
 scores=p[name+'_oof'].to_numpy();fp,tp,_=roc_curve(truth,scores)
 ax.plot(fp,tp,lw=1.9,label=f'{label}: {roc_auc_score(truth,scores):.3f}')
ax.plot([0,1],[0,1],linestyle='--',lw=1,label='Chance: 0.500')
ax.set(xlim=(0,1),ylim=(0,1.015),xlabel='False-positive rate (sampled background classified as observed)',ylabel='True-positive rate (observed sites)',title='SB100X sequence signal on held-out chromosomes')
ax.legend(loc='lower right',fontsize=9,frameon=False);ax.spines[['top','right']].set_visible(False)
fig.tight_layout();fig.savefig(FIG/'01_chromosome_heldout_ROC.png',dpi=300);fig.savefig(FIG/'01_chromosome_heldout_ROC.svg');plt.close(fig)

pos=pd.read_csv(OUT/'position_effects.tsv',sep='\t');pos=pos[pos.offset_from_TA_start.between(-14,15)]
fig,ax=plt.subplots(figsize=(7.6,4.6))
for b in 'ACGT':
 z=pos[pos.base.eq(b)].sort_values('offset_from_TA_start');ax.plot(z.offset_from_TA_start,z.difference_percentage_points,marker='o',markersize=3,lw=1.6,label=b)
ax.axhline(0,linestyle='--',lw=.8);ax.axvline(0,linestyle=':',lw=.8);ax.axvline(1,linestyle=':',lw=.8)
ax.set(xlabel='Base offset from the T of the central TA (T = 0, A = 1)',ylabel='Observed minus random base frequency\n(percentage points)',title='A strong position-dependent signal surrounds the shared TA')
ax.legend(title='Base',frameon=False,loc='upper left',bbox_to_anchor=(1.01,1.0));ax.spines[['top','right']].set_visible(False)
fig.tight_layout();fig.savefig(FIG/'02_local_base_frequency_difference.png',dpi=300);fig.savefig(FIG/'02_local_base_frequency_difference.svg');plt.close(fig)

fig,ax=plt.subplots(figsize=(7.6,4.8))
for name,label in [('combined_sequence','Combined model'),('local30_sequence','30-nt positional model'),('composition_motifs','Composition + motifs')]:
 scores=p[name+'_oof'].to_numpy();prec,rec,_=precision_recall_curve(y,scores)
 ax.plot(rec,prec,lw=1.7,label=f'{label}: AP {average_precision_score(y,scores):.3f}')
ax.axhline(y.mean(),linestyle='--',lw=1,label=f'Sampled prevalence: {y.mean():.3f}')
ax.set(xlim=(0,1),ylim=(0,1.02),xlabel='Recall of observed-labelled sequences',ylabel='Precision within this sampled case-background dataset',title='Precision–recall: not a probability of genuine integration')
ax.legend(loc='lower left',fontsize=9,frameon=False);ax.spines[['top','right']].set_visible(False)
fig.tight_layout();fig.savefig(FIG/'03_precision_recall.png',dpi=300);fig.savefig(FIG/'03_precision_recall.svg');plt.close(fig)
print('Saved 3 PNG and 3 vector SVG figures.')
