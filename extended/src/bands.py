"""Two populations, separate within-sample quartiles. Resample whole residue positions."""
from base import *
def evaluate(t,base,ls,design):
 q=pd.qcut(t[base],4,labels=False).values
 growth=t[base].values
 assert not t[base].isna().any()
 v={};rows=[]
 for mode in ['fixed','recompute']:
  for j,w in enumerate([np.ones((1,len(t))),*weights(t,4000,12916)]):
   if mode=='fixed':
    bins=np.broadcast_to(q,w.shape)
   else:
    # For linear empirical quartiles a value belongs to the lower interval
    # if its first rank is no greater than floor((n-1)*p)+1.
    _,ix=np.unique(growth,return_inverse=True)
    order=np.argsort(ix,kind='stable')
    counts=np.add.reduceat(w[:,order],np.flatnonzero(np.r_[True,np.diff(ix[order])>0]),axis=1)
    before=(counts.cumsum(1)-counts)[:,ix]
    bins=sum(before>np.floor((w.sum(1,keepdims=True)-1)*p) for p in [.25,.50,.75])
    if j==0:assert np.array_equal(q,bins[0])
   for x,y in ls:
    r=np.vstack([wc(t[x].values,t[y].values,w*(bins==k)) for k in range(4)])
    v.setdefault((mode,x,y),[]).append(r)
 for (mode,x,y),b in v.items():
  a=np.hstack(b);d=dict(cohort=design,mode=mode,x=x,y=y,n=len(t),sites=t.pos.nunique())
  for lab,k in zip(['q1','q2','q3','q4','q4_minus_q1','trend'],[*a,a[3]-a[0],np.array([-.3,-.1,.1,.3])@a]):
   d[lab]=k[0];d[lab+'_l'],d[lab+'_h']=np.nanquantile(k[1:],[.025,.975])
  d['valid']=np.isfinite(a[:,1:]).all(0).sum()
  rows.append(d)
 return rows
def run():
 t=get('paired_raw');b=get('external_matched')
 a=evaluate(t,'raw0',[('KIU','CIU'),('KAU','CAU'),('KIA','CIA'),('KPU','CPU')],'human_lines')
 for flag,x in [('human_studies',b),('studies_outside',b[~b.pos.between(275,303)]),('studies_overlap',b[b.pos.between(275,303)]),('studies_no_248',b[b.pos!=248]),('studies_no_458_473',b[~b.pos.between(458,473)])]:
  a+=evaluate(x,'raw',[('A','norm'),('AU','norm'),('I','norm'),('U','norm'),('Asciminib','norm')],flag)
 # A separate induction-plus-exposure measurement from a second imatinib source.
 y=read('imatinib_match')
 for tag,z in [('im_all',y),('im_paired',y[y.variant.isin(b.variant)])]:
  # Restrict to the imatinib contrasts for this assay.
  a+=evaluate(z,'raw0',[('I','y_adj'),('drug','y_adj'),('Imatinib','y'),('Imatinib','y_adj')],tag)
 save(a,'trend')
 print('Cluster intervals for re-estimated quartiles complete')
if __name__=='__main__':run()
