"""Score new 143-bp TA-centred FASTA with the frozen local30 pilot model.
Scores distinguish sampled observed-like sequence context from sampled background.
They are NOT probabilities of actual integration, genomic safety, or targeting success.
Load only trusted joblib model files.
"""
from pathlib import Path
import argparse,csv
import numpy as np,joblib

def fasta(path):
 name=None;parts=[]
 with open(path) as handle:
  for line in handle:
   line=line.strip()
   if not line:continue
   if line.startswith('>'):
    if name is not None:yield name,''.join(parts).upper()
    name=line[1:].split()[0];parts=[]
   else:
    if name is None:raise ValueError('Sequence before first FASTA header')
    parts.append(line)
  if name is not None:yield name,''.join(parts).upper()

def features(s):
 # 14 upstream bp + TA + 14 downstream bp; strand-symmetric paired bases.
 values=[]
 for i in range(56,70):
  for b,comp in zip('ACGT','TGCA'):
   values.append(((s[i]==b)+(s[141-i]==comp))/2)
 return values

def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--fasta',type=Path,required=True)
 parser.add_argument('--out',type=Path,required=True)
 parser.add_argument('--model',type=Path,default=Path(__file__).with_name('local30_final_model.joblib'))
 args=parser.parse_args();rows=[];valid=[];X=[]
 for name,s in fasta(args.fasta):
  status='ok'
  if len(s)!=143:status='not_143bp'
  elif set(s)-set('ACGT'):status='ambiguous_bases'
  elif s[70:72]!='TA':status='central_TA_missing'
  rows.append([name,status,'NA'])
  if status=='ok':valid.append(len(rows)-1);X.append(features(s))
 if not rows:raise ValueError('FASTA is empty')
 if X:
  model=joblib.load(args.model)
  scores=model.predict_proba(np.array(X,dtype=np.float32))[:,1]
  for i,x in zip(valid,scores):rows[i][2]=float(x)
 with open(args.out,'w',newline='') as handle:
  w=csv.writer(handle,delimiter='\t');w.writerow(['site','status','local30_class_score_not_integration_probability']);w.writerows(rows)
 print(f'Records: {len(rows)}; scored: {len(valid)}; retained as NA: {len(rows)-len(valid)}')
 print(args.out)
if __name__=='__main__':main()
