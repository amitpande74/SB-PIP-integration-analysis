"""Prespecified pilot models; all test predictions are chromosome-held-out."""
import os
os.environ.setdefault('OMP_NUM_THREADS','4');os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
from pathlib import Path
import json,time, warnings
import numpy as np,pandas as pd,sklearn,joblib
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score,average_precision_score,balanced_accuracy_score,accuracy_score,log_loss,roc_curve
from sklearn.exceptions import ConvergenceWarning
from threadpoolctl import threadpool_limits
OUT=Path(__file__).resolve().parent
F=np.load(OUT/'features.npz');d=pd.read_pickle(OUT/'model_records.pkl');y=F['y'];groups=d.chrom.to_numpy()
SEED=20261022
# Do not use chromosome, coordinates, FASTA case, file headers, or read counts as predictors.
Xdict={
 'GC_only':F['structural'][:,[0]],
 'composition_motifs':F['structural'],
 'local30_sequence':F['local30'],
 'kmer1to5_sequence':F['kmer'],
 'combined_sequence':np.column_stack([F['kmer'],F['local30'],F['structural']]),
}
def make_model(name):
 if name in ('composition_motifs','combined_sequence'):
  return HistGradientBoostingClassifier(max_iter=160,learning_rate=0.08,max_leaf_nodes=15,min_samples_leaf=50,l2_regularization=2.0,early_stopping=False,random_state=SEED)
 return make_pipeline(StandardScaler(),LogisticRegression(C=0.1,max_iter=1000,solver='lbfgs',random_state=SEED))
folds=list(GroupKFold(n_splits=5).split(Xdict['GC_only'],y,groups))
fold_info=[];testfold=np.zeros(len(y),dtype=int)
for k,(tr,te) in enumerate(folds):
 testfold[te]=k+1
 assert set(groups[tr]).isdisjoint(set(groups[te]))
 assert set(d.iloc[tr].canonical_sequence).isdisjoint(set(d.iloc[te].canonical_sequence))
 fold_info.append({'fold':k+1,'train_n':len(tr),'test_n':len(te),'observed_test_n':int(y[te].sum()),'random_test_n':int((y[te]==0).sum()),'held_out_chromosomes':sorted(set(groups[te]))})
(OUT/'folds.json').write_text(json.dumps(fold_info,indent=2))
metrics=[];outputs=d[['site','label','chrom','window_start','window_end','ta_start','ta_end','input_row']].copy();outputs['fold']=testfold
print('sklearn',sklearn.__version__,'n=',len(y),'positive fraction',y.mean(),flush=True)
for name,X in Xdict.items():
 pred=np.zeros(len(y));start=time.time()
 for k,(tr,te) in enumerate(folds):
  model=make_model(name)
  with threadpool_limits(limits=4):
   model.fit(X[tr],y[tr]);p=model.predict_proba(X[te])[:,1]
  pred[te]=p
  row={'model':name,'fold':k+1,'n':len(te),'auc':roc_auc_score(y[te],p),'average_precision':average_precision_score(y[te],p),'balanced_accuracy_at_0_5':balanced_accuracy_score(y[te],p>=.5),'log_loss':log_loss(y[te],p),'chromosomes':','.join(sorted(set(groups[te])))}
  metrics.append(row)
  print(name,'fold',k+1,'AUROC',round(row['auc'],4),'AP',round(row['average_precision'],4),'elapsed',round(time.time()-start,1),flush=True)
  joblib.dump(model,OUT/f'{name}.fold{k+1}.joblib',compress=3)
 outputs[name+'_oof']=pred
 outputs.to_csv(OUT/'heldout_predictions.tsv.gz',sep='\t',index=False,compression='gzip')
 pd.DataFrame(metrics).to_csv(OUT/'fold_metrics.tsv',sep='\t',index=False)
print('Fitting a shuffled-label negative control (combined model)...',flush=True)
# Label permutation within chromosome preserves each chromosome's sampled prevalence.
rng=np.random.default_rng(SEED);yp=y.copy()
for c in np.unique(groups):
 ix=np.flatnonzero(groups==c);yp[ix]=rng.permutation(yp[ix])
pred=np.zeros(len(y));X=Xdict['combined_sequence']
for k,(tr,te) in enumerate(folds):
 model=make_model('combined_sequence')
 with threadpool_limits(limits=4):model.fit(X[tr],yp[tr]);p=model.predict_proba(X[te])[:,1]
 pred[te]=p
 metrics.append({'model':'shuffled_label_control','fold':k+1,'n':len(te),'auc':roc_auc_score(yp[te],p),'average_precision':average_precision_score(yp[te],p),'balanced_accuracy_at_0_5':balanced_accuracy_score(yp[te],p>=.5),'log_loss':log_loss(yp[te],p),'chromosomes':','.join(sorted(set(groups[te])))})
 print('shuffled fold',k+1,'AUROC',round(metrics[-1]['auc'],4),flush=True)
outputs['permuted_label']=yp;outputs['shuffled_label_control_oof']=pred
outputs.to_csv(OUT/'heldout_predictions.tsv.gz',sep='\t',index=False,compression='gzip')
pd.DataFrame(metrics).to_csv(OUT/'fold_metrics.tsv',sep='\t',index=False)
summary=[]
for name in list(Xdict)+['shuffled_label_control']:
 truth=yp if name=='shuffled_label_control' else y
 p=outputs[name+'_oof'].to_numpy();rows=[r for r in metrics if r['model']==name]
 aucs=[r['auc'] for r in rows]
 summary.append({'model':name,'pooled_out_of_fold_AUROC':roc_auc_score(truth,p),'mean_fold_AUROC':np.mean(aucs),'min_fold_AUROC':min(aucs),'max_fold_AUROC':max(aucs),'pooled_average_precision':average_precision_score(truth,p),'pooled_balanced_accuracy_at_0_5':balanced_accuracy_score(truth,p>=.5),'positive_fraction':float(truth.mean())})
pd.DataFrame(summary).to_csv(OUT/'model_summary.tsv',sep='\t',index=False)
print(pd.DataFrame(summary).to_string(index=False),flush=True)
(OUT/'training_done.txt').write_text('complete\n')
