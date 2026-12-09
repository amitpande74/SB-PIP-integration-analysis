import os
os.environ.setdefault('OMP_NUM_THREADS','2')
from pathlib import Path
import json
import pandas as pd,numpy as np
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score,average_precision_score
from threadpoolctl import threadpool_limits
OUT=Path(__file__).resolve().parent
D=pd.read_pickle(OUT/'model_records.pkl'); F=np.load(OUT/'features.npz');y=F['y'];g=D.chrom.to_numpy();X=F['local30']
TRANS=str.maketrans('ACGT','TGCA')
keys=D.sequence.map(lambda s:min(s[:142],s[:142].translate(TRANS)[::-1])).to_numpy()
rows=[];poof=np.zeros(len(y))
for k,(tr,te) in enumerate(GroupKFold(n_splits=5).split(X,y,g)):
 testkeys=set(keys[te]);drop=np.array([s in testkeys for s in keys[tr]])
 kept=tr[~drop];m=make_pipeline(StandardScaler(),LogisticRegression(C=.1,max_iter=1000,random_state=20261022))
 with threadpool_limits(limits=2):m.fit(X[kept],y[kept]);p=m.predict_proba(X[te])[:,1]
 poof[te]=p
 rows.append({'fold':k+1,'train_purged_142bp_reverse_complement_matches':int(drop.sum()),'test_n':len(te),'auroc':roc_auc_score(y[te],p),'AP':average_precision_score(y[te],p)})
pd.DataFrame(rows).to_csv(OUT/'symmetric142_sensitivity.tsv',sep='\t',index=False)
print(pd.DataFrame(rows).to_string(index=False),flush=True)
print('Pooled AUROC after 142bp purging',roc_auc_score(y,poof),flush=True)
# Matched evaluation subset: exact GC nucleotide count AND chromosome.
rng=np.random.default_rng(20261022);gc=np.rint(F['structural'][:,0]*143).astype(int)
ids=[]
for c in np.unique(g):
 for count in np.unique(gc[g==c]):
  a=np.flatnonzero((g==c)&(gc==count)&(y==1));b=np.flatnonzero((g==c)&(gc==count)&(y==0));n=min(len(a),len(b))
  if n:ids.extend(rng.choice(a,n,False));ids.extend(rng.choice(b,n,False))
ids=np.array(sorted(ids));np.save(OUT/'GC_matched_eval_indices.npy',ids)
# Probe whether central sequence conservation is driven only by repeats.
print('Exact GC+chromosome matched eval n per class',int(len(ids)//2),flush=True)
pd.DataFrame({'site':D.site,'symmetric142purged_local30_oof':poof}).to_csv(OUT/'symmetric142_predictions.tsv.gz',sep='\t',index=False,compression='gzip')
