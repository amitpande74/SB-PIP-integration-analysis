from pathlib import Path
import re,json,sys
import numpy as np,pandas as pd
from numba import njit
from itertools import product
OUT=Path(__file__).resolve().parent
TRAN=str.maketrans('ACGT','TGCA')
raw=pd.read_pickle(OUT/'inputs.pkl')
raw['analysis_status']='included'
raw.loc[raw.invalid_bases.ne(''),'analysis_status']='ambiguous_bases'
v=raw.loc[raw.analysis_status.eq('included')]
shared=set(v.loc[v.label.eq(1),'canonical_sequence'])&set(v.loc[v.label.eq(0),'canonical_sequence'])
raw.loc[raw.canonical_sequence.isin(shared),'analysis_status']='same_sequence_in_both_classes'
valid=raw.loc[raw.analysis_status.eq('included')]
dup=valid.duplicated('canonical_sequence',keep='first')
raw.loc[valid.index[dup],'analysis_status']='repeated_sequence_same_class'
d=raw.loc[raw.analysis_status.eq('included')].copy().reset_index().rename(columns={'index':'input_row'})
# Deterministic nonredundancy screen, no model-derived exclusion.
raw.drop(columns=['sequence','canonical_sequence']).to_csv(OUT/'record_inclusion.tsv',sep='\t',index=False)
sumry=raw.groupby(['label','analysis_status']).size().reset_index(name='n')
sumry.to_csv(OUT/'inclusion_summary.tsv',sep='\t',index=False)
print(sumry.to_string(index=False),flush=True)
base_map=np.full(256,255,dtype=np.uint8)
for i,b in enumerate(b'ACGT'):base_map[b]=i
arr=np.array([base_map[np.frombuffer(s.encode(),dtype=np.uint8)] for s in d.sequence],dtype=np.uint8)
assert arr.shape[1]==143 and np.all(arr<4) and np.all(arr[:,70:72]==np.array([3,0]))
# Canonical k-mers: a word and its reverse-complement share a feature.
km_names=[];maps=[];offset=0
for k in range(1,6):
 words=[''.join(p) for p in product('ACGT',repeat=k)]
 canonical=sorted(set(min(s,s.translate(TRAN)[::-1]) for s in words))
 lookup={s:i for i,s in enumerate(canonical)}
 mp=np.array([lookup[min(s,s.translate(TRAN)[::-1])]+offset for s in words],dtype=np.int32)
 maps.append(mp); km_names.extend([f'k{k}_{s}' for s in canonical]);offset+=len(canonical)
@njit(cache=True)
def kmfeat(a,lookup):
 out=np.zeros((a.shape[0],int(np.max(lookup))+1),dtype=np.float32)
 for r in range(a.shape[0]):
  for k in range(1,6):
   start=(4**k-4)//3
   norm=a.shape[1]-k+1
   for i in range(norm):
    code=0
    for j in range(k): code=code*4+int(a[r,i+j])
    out[r,lookup[start+code]]+=1.0/norm
 return out
km=kmfeat(arr,np.concatenate(maps))
@njit(cache=True)
def structural(a):
 out=np.zeros((a.shape[0],11),dtype=np.float32)
 for r in range(a.shape[0]):
  s=a[r]; counts=np.zeros(4,dtype=np.int32)
  for z in s:counts[z]+=1
  out[r,0]=(counts[1]+counts[2])/len(s)
  h=0.0
  for c in counts:
   if c>0:
    p=c/len(s);h-=p*np.log2(p)
  out[r,1]=h
  for i in range(len(s)-1):
   if s[i]==1 and s[i+1]==2:out[r,2]+=1 # CpG
   if s[i]==3 and s[i+1]==0:out[r,3]+=1 # TA
  for L in [8,10]:
   col=4 if L==8 else 5
   for i in range(len(s)-L+1):
    ok=True
    for j in range(L//2):
     if s[i+j]+s[i+L-1-j]!=3:ok=False;break
    if ok:out[r,col]+=1
  max_at=0;max_gc=0;max_pur=0
  for i in range(len(s)):
   j=i+1
   while j<len(s) and s[j]==s[i]:j+=1
   if s[i]==0 or s[i]==3:max_at=max(max_at,j-i)
   else:max_gc=max(max_gc,j-i)
   j=i+1
   while j<len(s) and s[j]%2==s[i]%2:j+=1
   max_pur=max(max_pur,j-i)
  out[r,6]=max_at;out[r,7]=max_gc;out[r,8]=max_pur
  max_rep=0
  for i in range(len(s)-3):
   if s[i]==s[i+1]:continue
   j=i+2
   while j<len(s) and s[j]==s[i+(j-i)%2]:j+=1
   max_rep=max(max_rep,(j-i)//2)
  out[r,9]=max_rep
  out[r,10]=(out[r,4]+out[r,5])
 return out
struc=structural(arr)
struct_names=['GC_fraction','mononucleotide_entropy','CpG_count','TA_count','perfect_palindrome_8nt_hits','perfect_palindrome_10nt_hits','max_polyAT_run','max_polyGC_run','max_purine_or_pyrimidine_run','max_dinucleotide_repeat_units','perfect_palindrome_total_hits']
g4pat=re.compile(r'G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}')
g4=np.array([int(bool(g4pat.search(s) or g4pat.search(s.translate(TRAN)[::-1]))) for s in d.sequence],dtype=np.float32)
struc=np.column_stack([struc,g4]);struct_names+=['canonical_G4_pattern_present']
# 30-nt centered window: 14 bp + TA + 14 bp. The central TA is constant and omitted.
# Each feature combines mirrored-complementary positions to avoid arbitrary reference strand.
local_cols=[];local_names=[]
for i in range(56,70):
 for b in range(4):
  local_cols.append(((arr[:,i]==b).astype(np.float32)+(arr[:,141-i]==3-b).astype(np.float32))/2)
  local_names.append(f'pair_distance_{70-i}_{"ACGT"[b]}')
local=np.column_stack(local_cols)
# 142-bp symmetric context used for positional features; not used for main kmer counts.
alllocal=[];allnames=[]
for i in range(70):
 for b in range(4):
  alllocal.append(((arr[:,i]==b).astype(np.float32)+(arr[:,141-i]==3-b).astype(np.float32))/2)
  allnames.append(f'pair_distance_{70-i}_{"ACGT"[b]}')
position142=np.column_stack(alllocal)
# Positional side summaries across all original valid rows, for observed-pattern QC.
comp=[]
for lab in [1,0]:
 a=arr[d.label.to_numpy()==lab]
 for i in range(143):
  for b in range(4):comp.append((lab,i-70,'ACGT'[b],float(np.mean(a[:,i]==b))))
pd.DataFrame(comp,columns=['label','offset_from_TA_start','base','fraction']).to_csv(OUT/'base_position_frequencies.tsv',sep='\t',index=False)
d.to_pickle(OUT/'model_records.pkl')
np.savez_compressed(OUT/'features.npz',kmer=km,structural=struc,local30=local,position142=position142,y=d.label.to_numpy(dtype=np.int32))
(OUT/'feature_names.json').write_text(json.dumps({'kmer':km_names,'structural':struct_names,'local30':local_names,'position142':allnames},indent=2))
pd.concat([d[['site','label','chrom']],pd.DataFrame(struc,columns=struct_names)],axis=1).to_csv(OUT/'interpretable_features.tsv',sep='\t',index=False)
print('Features:',km.shape,struc.shape,local.shape,position142.shape,flush=True)
print('OBS means:',dict(zip(struct_names,struc[d.label.eq(1)].mean(0))),flush=True)
print('RND means:',dict(zip(struct_names,struc[d.label.eq(0)].mean(0))),flush=True)
