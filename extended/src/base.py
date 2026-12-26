"""Statistical summaries for previously measured human leukaemia cell phenotypes."""
import os
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import rankdata
from itertools import combinations
P=Path(__file__).resolve().parents[1];D=P/'data';R=P/'results'
R.mkdir(exist_ok=True)
read=lambda k:pd.read_csv(D/(k+'.csv'))
get=lambda k:pd.read_csv(R/(k+'.csv'))
def save(a,k):
 if not isinstance(a,pd.DataFrame):a=pd.DataFrame(a)
 a.to_csv(R/(k+'.csv'),index=False,float_format='%.12g',lineterminator='\n')
def rho(a,b):
 a=np.asarray(a);b=np.asarray(b)
 if len(a)<3 or not a.ptp() or not b.ptp():return np.nan
 return np.corrcoef(rankdata(a),rankdata(b))[0,1]
def wrank(x,w):
 _,id=np.unique(x,return_inverse=True)
 i=np.argsort(id,kind='stable')
 s=np.add.reduceat(w[:,i],np.flatnonzero(np.r_[True,np.diff(id[i])>0]),axis=1)
 return (np.cumsum(s,axis=1)-.5*s)[:,id]
def wc(x,y,w):
 with np.errstate(all='ignore'):
  u=wrank(x,w);v=wrank(y,w)
  u=u-np.sum(u*w,axis=1,keepdims=True)/w.sum(1,keepdims=True)
  v=v-np.sum(v*w,axis=1,keepdims=True)/w.sum(1,keepdims=True)
  return (u*v*w).sum(1)/np.sqrt((u*u*w).sum(1)*(v*v*w).sum(1))
def weights(t,B=4000,seed=8258):
 p,inv=np.unique(t.pos,return_inverse=True);n=len(p)
 rng=np.random.default_rng(seed)
 for j in range(0,B,200):
  yield rng.multinomial(n,np.full(n,1/n),size=min(200,B-j))[:,inv]
def corrtab(t,x,y,B=4000):
 t=t.dropna(subset=[x,y,'high']);hi=t.high.astype(bool).to_numpy();a=t[x].values;b=t[y].values
 u,v=[rho(a[f],b[f])for f in [~hi,hi]]
 z=dict(x=x,y=y,n=len(t),positions=t.pos.nunique(),nlo=(~hi).sum(),nhi=hi.sum(),total=rho(a,b),low=u,high=v,gap=v-u)
 if B and min(hi.sum(),(~hi).sum())>=8:
  tmp=[]
  for w in weights(t,B):
   lo,up=[wc(a[f],b[f],w[:,f])for f in [~hi,hi]]
   tmp.append(np.stack([lo,up,up-lo]))
  out=np.hstack(tmp)
  for dat,j in zip(out,['low','high','gap']):
   z[j+'_l'],z[j+'_h']=np.nanquantile(dat,[.025,.975])
  z['valid']=np.isfinite(out[2]).sum()
 return z
from functools import lru_cache
@lru_cache(maxsize=1)
def growth_median():
 frame=read('imatinib_match')
 assert frame.raw0.notna().all() and frame.variant.is_unique
 return frame.raw0.median()
def project():
 a=read('human_region_167').set_index('variant')
 b=read('Inam');b=b[b.dose==0].set_index('variant')
 assert len(a)==167 and a.high.nunique()==2 and a.pos.nunique()==29
 assert np.allclose(b.loc[a.index,'raw'],a.raw0)
 assert (a.high==(a.raw0>=growth_median())).all()
 a['rawA']=b.rawrep1;a['rawB']=b.rawrep2
 a['function']=read('PE_function').set_index('variant').function
 return a
drugs=['Imatinib','Asciminib','Ponatinib','Nilotinib','Bosutinib']
def align(t,score='score'):
 p=t[t.sheet.isin([7,17])].pivot(index='variant',columns=['cell','agent'],values=score)
 return p
def measurement():
 f=read('Jung_region');q=project()
 for typ,tag in [('score','m'),('r1','1'),('r2','2')]:
  p=align(f,typ)
  for x in 'KC':
   for d in drugs:q[x+d[0]+tag]=p[x,d]
 assert np.allclose(q.KIm,q.score_K562) and np.allclose(q.CIm,q.score_KCL22)
 return q

