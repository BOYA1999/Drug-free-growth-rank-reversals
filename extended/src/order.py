from base import *
def compare(t,prefixes,B=3000):
 m=t.high.to_numpy();n=len(t);pp,g=np.unique(t.pos,return_inverse=True);ng=len(pp)
 # The same pairs appear under both perturbations and are never used as independent sampling units.
 stats=[];dist={};Ps=np.random.default_rng(5060).multinomial(ng,np.ones(ng)/ng,B) if B else None
 for h in [False,True]:
  ix=np.flatnonzero(m==h);l,r=np.triu_indices(len(ix),1);l=ix[l];r=ix[r]
  signs=[]
  for p in prefixes:
   for i in ['1','2']:
    y=t[p+i].values;signs.append(np.sign(y[l]-y[r]))
  a,b,c,d=signs
  left=(a==b)&(a!=0);right=(c==d)&(c!=0)
  same=left&right&(a==c);rev=left&right&(a!=c)
  for z,filter_ in [('all',np.ones(len(l),bool)),('same_pos',g[l]==g[r])]:
   if not filter_.any():continue
   def nun(k):return (k&filter_).sum()
   total=filter_.sum();nr=nun(rev);ns=nun(same);both=nr+ns
   row=dict(high=h,scope=z,n=len(ix),pairs=total,left_stable=nun(left),right_stable=nun(right),both=both,agree=ns,reverse=nr,other=total-both,reverse_all=nr/total,resolve=both/total,reverse_resolved=nr/both if both else np.nan)
   if B:
    def hist(k):
     w=k&filter_
     a1=np.bincount(g[l[w]]*ng+g[r[w]],minlength=ng**2).reshape(ng,ng)
     # Repeated sites contribute once per copy for intra-site pairs.
     diag=np.diag(a1).copy();np.fill_diagonal(a1,0)
     return ((Ps@a1)*Ps).sum(1)+Ps@diag
    x,y,u=hist(rev),hist(same),hist(filter_)
    with np.errstate(all='ignore'):
     for k,f in [('reverse_all',x/u),('reverse_resolved',x/(x+y)),('resolve',(x+y)/u)]:
      dist[h,z,k]=f
      row[k+'_l'],row[k+'_h']=np.nanquantile(f,[.025,.975])
   stats.append(row)
 delta=[]
 if B:
  for z in ['all','same_pos']:
   for k in ['reverse_all','reverse_resolved','resolve']:
    if (False,z,k) not in dist or (True,z,k) not in dist:continue
    dif=dist[False,z,k]-dist[True,z,k]
    a,b=[next(row[k] for row in stats if row['scope']==z and row['high']==h)for h in [False,True]]
    lo,hi=np.nanquantile(dif,[.025,.975]);delta.append(dict(scope=z,quantity=k,low_minus_high=a-b,lo=lo,hi=hi,valid=np.isfinite(dif).sum()))
 return stats,delta
def run():
 t=measurement()
 for p in 'KC':
  for k in '12':
   a=t[[p+d[0]+k for d in drugs]].rank()
   t[p+'select'+k]=(5*a[p+'I'+k]-a.sum(axis=1))/(4*len(a))
   t[p+'common'+k]=a.mean(axis=1)/len(a)
 rows=[];deltas=[];repeat=[]
 for v in [z[0] for z in drugs]+['select','common']:
  s,u=compare(t,['K'+v,'C'+v])
  rows.extend(dict(endpoint=v,**z)for z in s)
  deltas.extend(dict(endpoint=v,**z)for z in u)
  for h,g in t.groupby('high'):
   a,b,c,d=[g[p+v+k] for p in 'KC'for k in '12']
   repeat.append(dict(endpoint=v,high=h,n=len(g),within_K=rho(a,b),within_C=rho(c,d),cross11=rho(a,c),cross12=rho(a,d),cross21=rho(b,c),cross22=rho(b,d)))
 save(rows,'stable_pairs');save(deltas,'stable_differences');save(repeat,'repeat_correlations')
 # Confirm the joint allele-level findings with the same exact nucleotide labels.
 f=read('Jung_region')
 w=f[f.sheet.isin([6,16,10])].pivot(index=['variant','kind','key'],columns=['cell','agent'],values='score')
 rec=[];ctrl=[]
 for d in drugs:
  v=pd.DataFrame({p:w[p,d]for p in 'KCM'}).reset_index()
  for left,right in [('K','C'),('K','M')]:
   z=v.dropna(subset=[left,right])
   for kind,q in z.groupby('kind'):
    if kind!='Missense':
     ctrl.append(dict(assay='label',agent=d,cell1=left,cell2=right,control=kind,n=len(q),rho=rho(q[left],q[right])))
   z=z.join(t[['high','pos']],on='variant').dropna(subset=['high'])
   for tag,k in [('each_label',z),('one_per_protein',z[~z.variant.duplicated(False)]),('average',z.groupby('variant').agg({'pos':'first','high':'first',left:'mean',right:'mean'}))]:
    rec.append(dict(analysis=tag,agent=d,**corrtab(k,left,right,3000 if d=='Imatinib' else 0)))
  p=align(f);s=f[f.sheet==17].drop_duplicates('variant').set_index('variant').kind
  z=pd.DataFrame({j:p[j,d] for j in 'KC'}).join(s).dropna()
  for k in ['Synonymous','Nonsense']:
   a=z[z.kind==k]
   ctrl.append(dict(assay='protein',agent=d,cell1='K',cell2='C',control=k,n=len(a),rho=rho(a.K,a.C),K_median=a.K.median(),C_median=a.C.median()))
 save(rec,'exact_labels');save(ctrl,'controls')
 print('Biological repeats and same substitution pairs evaluated')
if __name__=='__main__':run()

