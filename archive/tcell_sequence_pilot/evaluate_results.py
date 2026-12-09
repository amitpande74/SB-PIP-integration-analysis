from pathlib import Path
import json, numpy as np,pandas as pd,joblib
from sklearn.metrics import roc_auc_score,average_precision_score,balanced_accuracy_score,roc_curve
OUT=Path(__file__).resolve().parent
p=pd.read_csv(OUT/'heldout_predictions.tsv.gz',sep='\t');y=p.label.to_numpy();F=np.load(OUT/'features.npz');ids=np.load(OUT/'GC_matched_eval_indices.npy')
sens=[]
for name in ['GC_only','composition_motifs','local30_sequence','kmer1to5_sequence','combined_sequence']:
 scores=p[name+'_oof'].to_numpy()
 sens.append({'model':name,'evaluation':'exact_GC_and_chromosome_matched','n':len(ids),'observed_n':int(y[ids].sum()),'AUROC':roc_auc_score(y[ids],scores[ids]),'average_precision':average_precision_score(y[ids],scores[ids])})
 # descriptive subset check, not a new training set or condition.
 good=(F['structural'][:,1]>=1.5)&(F['structural'][:,9]<5)&(F['structural'][:,6]<10)&(F['structural'][:,7]<10)
 sens.append({'model':name,'evaluation':'exclude_simple_repeat_extremes_from_test_only','n':int(good.sum()),'observed_n':int(y[good].sum()),'AUROC':roc_auc_score(y[good],scores[good]),'average_precision':average_precision_score(y[good],scores[good])})
pd.DataFrame(sens).to_csv(OUT/'robustness_metrics.tsv',sep='\t',index=False)
print(pd.DataFrame(sens).to_string(index=False))
# Results by chromosome for combined model, no biological replicate interpretation.
chrrows=[]
for c,d in p.groupby('chrom',sort=False):
 chrrows.append({'chromosome':c,'observed_n':int(d.label.sum()),'random_n':int(d.label.eq(0).sum()),'AUROC':roc_auc_score(d.label,d.combined_sequence_oof),'average_precision':average_precision_score(d.label,d.combined_sequence_oof)})
pd.DataFrame(chrrows).to_csv(OUT/'chromosome_metrics.tsv',sep='\t',index=False)
# Export an annotation table with sequences and out-of-fold scores only. Not oligos.
d=pd.read_pickle(OUT/'model_records.pkl')
t=p[p.label.eq(1)].copy();t['class_score_not_integration_probability']=t.combined_sequence_oof
t['sequence_143bp']=d.loc[t.index,'sequence'].to_numpy();t['sequence_30bp_centered_on_TA']=t.sequence_143bp.str.slice(56,86)
t=t.sort_values('class_score_not_integration_probability',ascending=False)
t[['site','chrom','ta_start','ta_end','fold','class_score_not_integration_probability','local30_sequence_oof','sequence_30bp_centered_on_TA','sequence_143bp']].to_csv(OUT/'observed_context_ranking_EXPLORATORY.tsv.gz',sep='\t',index=False,compression='gzip')
# Save single final local model, useful for later scoring; evaluation above uses ONLY OOF scores.
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from threadpoolctl import threadpool_limits
model=make_pipeline(StandardScaler(),LogisticRegression(C=.1,max_iter=1000,random_state=20261022))
with threadpool_limits(limits=2):model.fit(F['local30'],y)
joblib.dump(model,OUT/'local30_final_model.joblib',compress=3)
# Human-readable positional effects on nonredundant data; exploratory rather than inference.
pos=pd.read_csv(OUT/'base_position_frequencies.tsv',sep='\t').pivot(index=['offset_from_TA_start','base'],columns='label',values='fraction').reset_index().rename(columns={0:'random_fraction',1:'observed_fraction'})
pos['difference_percentage_points']=100*(pos.observed_fraction-pos.random_fraction)
pos.to_csv(OUT/'position_effects.tsv',sep='\t',index=False)
