"""Optional re-extraction for a single archived human CML data set.
Uses fixed original label definitions, never creates sequences. Outputs counts only.
"""
from pathlib import Path
from collections import Counter
import gzip,hashlib,sys,pandas as pd, numpy as np,concurrent.futures,re
from itertools import islice
from inputs import D,P,cache,W
def location(run,mate):
 stem=run+'_'+str(mate)
 for folder,suf in [('fastq','.fastq.gz'),('verified','.block')]:
  p=W/folder/(stem+suf)
  if p.exists():return p
 raise FileNotFoundError(stem)
def batch_run(job):
 run,N=job
 info=pd.read_csv(D/'ena.csv').query('id==@run').iloc[0]
 key=info['name']
 if 'unedit' in key:label='unedit'
 else:label=key.split('_')[-1]+re.search('Rep([12])',key)[1]
 fref='Count_K562PE4K_HTS_Exon5_Rep1_Imatinib.csv'
 vals=pd.read_csv(cache/fref)
 assert hashlib.sha1(('blob '+str((cache/fref).stat().st_size)+'\0').encode()+(cache/fref).read_bytes()).hexdigest()=='c82655089dedea55309f02da11ba815687e30d8d'
 sel=vals[vals.Label.eq('SynPE')].reset_index(drop=True)
 v=sel.variant if 'variant' in sel else sel.AA_var
 assert len(v)==496 and sel.RefSeq.is_unique
 match={x.encode():i for i,x in enumerate(sel.RefSeq)}
 wt=vals[vals.Label=='WT_refseq'].iloc[0].RefSeq.encode()
 comp=bytes.maketrans(b'ATCG',b'TAGC')
 hashes=[hashlib.sha256(),hashlib.sha256()]
 logs=[];tables=[];bs=250000
 assert N%bs==0
 with gzip.open(location(run,1),'rb') as f1,gzip.open(location(run,2),'rb') as f2:
  for j in range(N//bs):
   strict=Counter();single=Counter();w=0;agree=0;metadata=0
   for k in range(10):
    a=b''.join(islice(f1,bs*4//10));b=b''.join(islice(f2,bs*4//10))
    hashes[0].update(a);hashes[1].update(b)
    L=a.splitlines();Q=b.splitlines();assert len(L)==len(Q)==bs*4//10
    for i in range(0,len(L),4):
     assert L[i].split(b' ',1)[0]==Q[i].split(b' ',1)[0]==(b'@'+run.encode()+b'.'+str(j*bs+k*(bs//10)+i//4+1).encode())
     assert len(L[i+3])==len(Q[i+3])==150 and L[i+2]==Q[i+2]==b'+'
     r1=L[i+1];r2=Q[i+1];assert len(r1)==len(r2)==150
     seq=r2[23:133].translate(comp)[::-1]
     ok=(seq[:67]==r1[83:])
     agree+=int(ok)
     if seq==wt:w+=int(ok)
     idx=match.get(seq)
     if idx is not None:
      single[idx]+=1
      if ok:strict[idx]+=1
   x=pd.DataFrame({'id':run,'condition':label,'block':j+1,'row':np.arange(1,497),'variant':v,'strict':[strict[i] for i in range(496)],'read2':[single[i] for i in range(496)]})
   tables.append(x)
   logs.append(dict(id=run,condition=label,block=j+1,pairs=bs,agree=agree,WT=w,strict=sum(strict.values()),read2=sum(single.values()),**{f'prefix_R{m}':v.hexdigest() for m,v in enumerate(hashes,1)}))
 print(run,label,N,round(sum(t['strict'] for t in logs)/N,3),flush=True)
 return pd.concat(tables,ignore_index=True),pd.DataFrame(logs)
def run(n):
 m=pd.read_csv(D/'ena.csv')
 ids=sorted(m.loc[m.name.str.contains('Imatinib|DMSO|Ponatinib|Asciminib|unedit'),'id'].unique())
 with concurrent.futures.ProcessPoolExecutor(4)as pool:
  val=list(pool.map(batch_run,[(id,n) for id in ids]))
 for i,k in enumerate(['C_blocks','C_inventory']):
  f=D if n==2000000 else W
  pd.concat([d[i] for d in val],ignore_index=True).to_csv(f/(k+'.csv'),index=False,lineterminator='\n')
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 2000000)

