from pathlib import Path
from collections import Counter
import pandas as pd, re, json, hashlib
import argparse
parser=argparse.ArgumentParser(description='Validate observed/random SB FASTA inputs before modeling.')
parser.add_argument('--observed', type=Path, required=True)
parser.add_argument('--random', type=Path, required=True)
parser.add_argument('--bed', type=Path, required=True)
args=parser.parse_args()
OUT=Path(__file__).resolve().parent
ROOT=Path('.')
TRANS=str.maketrans('ACGTN','TGCAN')
def read_fa(path):
    name=None; seq=[]
    with open(path) as f:
        for line in f:
            line=line.strip()
            if not line: continue
            if line.startswith('>'):
                if name is not None: yield name,''.join(seq)
                name=line[1:].split()[0]; seq=[]
            else: seq.append(line)
        if name is not None: yield name,''.join(seq)
rows=[]; summaries={}
for label,fn in [(1,args.observed),(0,args.random)]:
    data=list(read_fa(ROOT/fn)); counter=Counter(); invalid=[]; lengths=Counter(); no_ta=[]; keys=[]; canon=[]
    for name,raw in data:
        m=re.search(r'(chr[^:]+):(\d+)-(\d+)(?:\([+-]\))?$',name)
        if not m: raise ValueError(name)
        chrom,s,e=m[1],int(m[2]),int(m[3]); seq=raw.upper(); lengths[len(seq)]+=1
        counter[chrom]+=1; keys.append((chrom,s+70,s+72))
        if len(seq)!=e-s: raise ValueError(f'Window/header mismatch {name}')
        invalidbase=''.join(sorted(set(seq)-set('ACGT')))
        if invalidbase: invalid.append((name,invalidbase))
        if seq[70:72]!='TA': no_ta.append((name,seq[70:72]))
        rc=seq.translate(TRANS)[::-1]; canonical=min(seq,rc); canon.append(canonical)
        rows.append(dict(site=name,label=label,chrom=chrom,window_start=s,window_end=e,ta_start=s+70,ta_end=s+72,length=len(seq),invalid_bases=invalidbase,central_TA=(seq[70:72]=='TA'),lowercase_fraction=sum(c.islower() for c in raw)/len(raw),sequence=seq,canonical_sequence=canonical))
    summaries['observed' if label else 'random']={'file':str(fn),'sha256':hashlib.sha256((ROOT/fn).read_bytes()).hexdigest(),'records':len(data),'lengths':dict(lengths),'invalid_records':invalid,'central_TA_missing':no_ta[:30],'central_TA_missing_count':len(no_ta),'chromosomes':dict(counter),'duplicate_coordinates':len(keys)-len(set(keys)),'duplicate_sequences_up_to_reverse_complement':len(canon)-len(set(canon))}
df=pd.DataFrame(rows)
obs=df[df.label.eq(1)]; rnd=df[df.label.eq(0)]
summaries['cross_class_exact_coordinate_matches']=len(set(zip(obs.chrom,obs.ta_start))&set(zip(rnd.chrom,rnd.ta_start)))
summaries['cross_class_sequence_matches_up_to_rc']=len(set(obs.canonical_sequence)&set(rnd.canonical_sequence))
summaries['chromosome_counts_match']=summaries['observed']['chromosomes']==summaries['random']['chromosomes']
bed=pd.read_csv(args.bed,sep='\t',header=None,names=['chrom','start','end'])
summaries['observed_fasta_coordinates_equal_uploaded_bed']=set(zip(bed.chrom,bed.start,bed.end))==set(zip(obs.chrom,obs.ta_start,obs.ta_end))
df.to_pickle(OUT/'inputs.pkl')
df.drop(columns=['sequence','canonical_sequence']).to_csv(OUT/'input_records_qc.tsv',sep='\t',index=False)
(OUT/'qc_summary.json').write_text(json.dumps(summaries,indent=2))
print(json.dumps(summaries,indent=2))
