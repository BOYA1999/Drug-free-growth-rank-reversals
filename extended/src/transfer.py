"""How much does agreement change with the reference drug or a change of assay?"""
from base import *
from external import paired
def study(t,x,y,u,v,B=4000):
 a=t.high.values.astype(bool)
 acc=[]
 for w in [np.ones((1,len(a))),*weights(t,B,7729)]:
  z=[]
  for h in [~a,a]:
   def r(j,k):return wc(t[j].values[h],t[k].values[h],w[:,h])
   z.append(r(x,y)-r(u,v))
  acc.append(np.stack(z+[z[1]-z[0]]))
 out=np.hstack(acc);record=dict(x=x,y=y,u=u,v=v,n=len(t))
 for key,b in zip(['low','high','gap'],out):
  record[key]=b[0];record[key+'_l'],record[key+'_h']=np.nanquantile(b[1:],[.025,.975])
 return record
def repeated(t,p):
 mat=t[['K'+p+'1','K'+p+'2','C'+p+'1','C'+p+'2']].to_numpy()
 hi=t.high.to_numpy();entries=[]
 for w in [np.ones((1,len(t))),*weights(t,3000,1701)]:
  values=[]
  for h in [~hi,hi]:
   def r(i,j):return wc(mat[h,i],mat[h,j],w[:,h])
   within=(r(0,1)+r(2,3))/2
   cross=(r(0,2)+r(0,3)+r(1,2)+r(1,3))/4
   values.extend([within,cross,within-cross])
  entries.append(np.stack(values+[values[2]-values[5]]))
 z=np.hstack(entries);d={'endpoint':p}
 for k,row in zip(['within_low','cross_low','loss_low','within_high','cross_high','loss_high','low_loss_minus_high'],z):
  d[k]=row[0];d[k+'_l'],d[k+'_h']=np.nanquantile(row[1:],[.025,.975])
 return d
def run():
 t=get('paired_raw').set_index('variant')
 save([repeated(t,p)for p in ['IU','AU','PU','IA','IP','PA']],'loss')
 save([study(t,'K'+x,'C'+x,'K'+y,'C'+y) for x,y in [('IU','IA'),('IU','IP'),('AU','IA'),('PU','IP')]],'ref_change')
 rec=[];dose=[];u=measurement()
 d=read('Jung_region').query('sheet==13')
 for (drug,day),f in d.groupby(['agent','day']):
  a=drug[0];q=u.copy();q['C']=q['C'+a+'m']
  names=[]
  for conc,g in f.groupby('dose'):
   name=str(conc);names.append(name)
   for k in ['r1','r2','score']:q[name+k]=g.set_index('variant')[k]
   assert q[name+'score'].notna().all()
   rec.append(dict(drug=drug,day=day,dose=conc,**corrtab(q,name+'score','C',3000)))
  for x,y in combinations(names,2):
   # Compare ranks only, since the published score scales may differ with dose.
   for k in ['r1','r2','score']:q['delta'+k]=(q[y+k].rank()-q[x+k].rank())/len(q)
   for j1,j2 in [('deltascore','C'),('deltar1','deltar2'),(x+'score',y+'score')]:
    dose.append(dict(drug=drug,day=day,lower=x,upper=y,**corrtab(q,j1,j2,2500)))
 save(rec,'dose');save(dose,'dose_between')
 b=get('external_matched').set_index('variant')
 b['IU']=b.I-b.U
 f=read('Inam').query('dose==0').set_index('variant').loc[b.index]
 d=[]
 for pop,z in [('all',b),('without_248',b[b.pos!=248]),('without_458_473',b[~b.pos.between(458,473)]),('only_458_473',b[b.pos.between(458,473)]),('base_rep1',b.assign(high=f.rawrep1>=growth_median())),('base_rep2',b.assign(high=f.rawrep2>=growth_median())),('both_agree',b[(f.rawrep1>=growth_median())==(f.rawrep2>=growth_median())])]:
  for x,y in [('A','I'),('AU','IU'),('Asciminib','Imatinib'),('A','U')]:
   d.append(dict(subset=pop,positions=z.pos.nunique(),nhi=z.high.sum(),**paired(z,x,y)))
 save(d,'drug_specificity')
 leave=[]
 for p in b.pos.unique():
  s=b[b.pos!=p]
  v=[]
  for high,q in s.groupby('high'):
   v.append(rho(q.A,q.norm)-rho(q.I,q.norm))
  leave.append(dict(removed_position=p,n=len(s),low=v[0],high=v[1],gap=v[1]-v[0]))
 save(leave,'leave_site')
 print('Human dose comparisons and paired study contrasts complete')
if __name__=='__main__':run()
