"""Dose-independent growth bands and a conditional count-thinning sensitivity analysis."""
from base import *
def run():
 t=get('paired_raw');b=get('external_matched')
 band=[]
 for q,k,prefix in [(t,'raw0','human_lines'),(b,'raw','human_studies')]:
  for j,g in q.groupby(pd.qcut(q[k],4,labels=False)):
   for l,r in ([('KIU','CIU'),('KAU','CAU'),('KIA','CIA')] if prefix=='human_lines' else [('A','norm'),('I','norm'),('AU','norm')]):
    band.append(dict(cohort=prefix,quartile=j+1,n=len(g),sites=g.pos.nunique(),median_growth=g[k].median(),lower=g[k].min(),upper=g[k].max(),x=l,y=r,rho=rho(g[l],g[r])))
 save(band,'growth_bands')
 a=[]
 for name,g in [('all',t),('both_reps_agree',t[(t.rawA>=growth_median())==(t.rawB>=growth_median())]),('rep1',t.assign(high=t.rawA>=growth_median())),('rep2',t.assign(high=t.rawB>=growth_median()))]:
  for v in ['IU','AU','IA','IP','PA']:
   a.append(dict(subset=name,**corrtab(g,'K'+v,'C'+v,2500)))
 save(a,'basal_repeats')
 # Independent binomial thinning within variant, line and count sample.
 # The retention probability is fixed across all arms and repeats within each line/variant.
 # No interval here represents biological uncertainty.
 sim=[];rng=np.random.default_rng(29793)
 for target in [50,100,200]:
  z=t[(t.KUmin>=target)&(t.CUmin>=target)]
  hi=z.high.to_numpy();n=len(z);B=1000
  q={}
  for c in 'KC':
   prob=target/z[c+'Umin'].to_numpy()
   for v in ['U','readI','readA','readP']:
    a=z[[c+v+'1',c+v+'2']].to_numpy().astype(int)
    q[c+v[-1]]=np.log2(rng.binomial(a,prob[:,None],size=(B,n,2))+.5).mean(axis=2)
  for p in ['IU','AU','PU','IA']:
   def ranks(c,mask):
    y=rankdata((q[c+p[0]]-q[c+p[1]])[:,mask],axis=1)
    y=y-y.mean(axis=1,keepdims=True)
    return y/np.linalg.norm(y,axis=1,keepdims=True)
   s=[(ranks('K',m)*ranks('C',m)).sum(axis=1) for m in [~hi,hi]]
   d=corrtab(z,'K'+p,'C'+p,0)
   for k,v in zip(['sim_low','sim_high','sim_gap'],s+[s[1]-s[0]]):
    d[k+'_q025'],d[k+'_median'],d[k+'_q975']=np.quantile(v,[.025,.5,.975])
   sim.append(dict(target=target,endpoint=p,iterations=B,**d))
 save(sim,'thinning')
 print('Fitness bands and conditional sampling stress test complete')
if __name__=='__main__':run()
