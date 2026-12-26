"""Counts for equal-length human sample prefixes and published K562 populations."""
from base import *
from order import compare
agents={'I':'Imatinib','A':'Asciminib','P':'Ponatinib','U':'DMSO'}
pairs0=['IU','AU','PU','IA','IP','PA']
def Cframe(k='strict',blocks=None):
 a=read('C_blocks')
 if blocks is not None:a=a[a.block.isin(blocks)]
 z=a.pivot_table(index=['row','variant'],columns='condition',values=k,aggfunc='sum').reset_index()
 return z.drop(columns='row')
def measure(k,c,ps=.5,upto=2000000):
 t=project()
 sub=[];merged=[]
 for label,d in [('K',k),('C',c)]:
  s=d.groupby('variant').sum(numeric_only=True)
  syn=(s.index.str[0]==s.index.str[-1])
  names={v+i:u+i for u,v in agents.items() for i in '12'}
  z=s[list(names)+['unedit']].rename(columns=names)
  if label=='K':
   sizes=read('K_total').query("exon==5").set_index('condition').total
   tot={u:sizes[v] for v,u in names.items()};tot['unedit']=sizes.unedit
  else:tot={u:upto for u in z}
  y=pd.DataFrame(index=z.index)
  y['unedit']=z.unedit
  for l in '12':
   y['U'+l]=z['U'+l];y['frac'+l]=(z['U'+l]+ps)/tot['U'+l]
   y['over'+l]=np.log2(y['frac'+l]/((z.unedit+ps)/tot['unedit']))
   for h in 'IAP':y['read'+h+l]=z[h+l]
  for j in pairs0:
   for l in '12':
    a,b=[p+l for p in j]
    v=np.log2((z[a]+ps)/(z[b]+ps))
    y[j+l]=v-v.loc[syn].median()
   y[j]=.5*(y[j+'1']+y[j+'2'])
  y['Umin']=y[['U1','U2']].min(axis=1)
  y['minAll']=z.drop(columns='unedit').min(axis=1)
  y['over']=y[['over1','over2']].min(axis=1)
  merged.append(y.add_prefix(label))
 y=pd.concat(merged,axis=1)
 y['kind']=k.groupby('variant').kind.first()
 return t.join(y),y
def run():
 k=read('K_counts');c=Cframe()
 assert k.variant.equals(c.variant)
 assert read('C_inventory').groupby('condition').pairs.sum().eq(2000000).all()
 q=measurement()
 t,y=measure(k,c)
 save(y.reset_index(),'all_raw')
 save(t.reset_index(),'paired_raw')
 stats=[];reps=[];anchors=[];sigma=[];orders=[];deltas=[];sensitivity=[]
 for p in pairs0:
  for pop,s in [('all',t),('control_100',t[(t.KUmin>=100)&(t.CUmin>=100)]),('control_250',t[(t.KUmin>=250)&(t.CUmin>=250)]),('all_20',t[(t.KminAll>=20)&(t.CminAll>=20)]),('fourfold_background',t[(t.Kover>=2)&(t.Cover>=2)]),('tenfold_background',t[(t.Kover>=np.log2(10))&(t.Cover>=np.log2(10))])]:
   stats.append(dict(subset=pop,endpoint=p,**corrtab(s,'K'+p,'C'+p,4000 if pop in ['all','fourfold_background','control_100','all_20'] else 0)))
  for a in 'KC':
   reps.append(dict(line=a,endpoint=p,**corrtab(t,a+p+'1',a+p+'2',3000)))
   if p[1]=='U':
    u=t.copy();u['reported']=q[a+p[0]+'m']
    anchors.append(dict(line=a,endpoint=p,**corrtab(u,a+p,'reported',3000)))
  for h,g in t.groupby('high'):
   for a in 'KC':
    x=g[a+p+'1'].values;z=g[a+p+'2'].values
    sigma.append(dict(endpoint=p,line=a,high=h,n=len(g),within=rho(x,z),median_vehicle_min=g[a+'Umin'].median(),median_abs_repeat=np.median(abs(x-z)),median=g[a+p].median(),IQR=g[a+p].quantile(.75)-g[a+p].quantile(.25)))
  aa,bb=compare(t,['K'+p,'C'+p]);orders.extend(dict(endpoint=p,**v)for v in aa);deltas.extend(dict(endpoint=p,**v)for v in bb)
 for lab,kind,blocks,ps in [('read2','read2',None,.5),('early','strict',[1,2,3,4],.5),('late','strict',[5,6,7,8],.5),('ps1','strict',None,1.),('ps_01','strict',None,.1)]+[('block'+str(i),'strict',[i],.5) for i in range(1,9)]:
  t1,_=measure(k,Cframe(kind,blocks),ps,len(blocks)*250000 if blocks else 2000000)
  for p in pairs0:
   sensitivity.append(dict(subset=lab,endpoint=p,**corrtab(t1,'K'+p,'C'+p,0)))
 save(stats,'raw_gap');save(reps,'raw_reliability');save(anchors,'raw_vs_published')
 save(sigma,'raw_spread');save(orders,'raw_pairs');save(deltas,'raw_pair_differences');save(sensitivity,'block_estimates')
 controls=[]
 for kind,g in y.groupby('kind'):
  for p in pairs0:
   controls.append(dict(kind=kind,endpoint=p,n=len(g),K_median=g['K'+p].median(),C_median=g['C'+p].median(),cross=rho(g['K'+p],g['C'+p]),withinK=rho(g['K'+p+'1'],g['K'+p+'2']),withinC=rho(g['C'+p+'1'],g['C'+p+'2'])))
 save(controls,'raw_control')
 # Condition on pre-existing initial abundance in K562 and vehicle abundance in both lines.
 t['K0']=k.groupby('variant').day01.sum()
 t['U_K']=t.KU1+t.KU2;t['U_C']=t.CU1+t.CU2
 for name,v in [('K0',t.K0),('U_K',t.U_K),('U_C',t.U_C)]:
  assert (v>0).all()
 save(t[['pos','high','K0','U_K','U_C','KUmin','CUmin','Kover','Cover']].reset_index(),'depth')
 print('Paired human counts and stable replicates complete')
if __name__=='__main__':run()

