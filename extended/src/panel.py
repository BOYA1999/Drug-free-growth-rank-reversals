"""Published single-substitution IC50 summaries. Right censoring supplies a lower bound only."""
from base import *
def run():
 t=read('Lucini26_s3')
 a=read('Lucini26_table1a').set_index('variant').stack().rename('published').rename_axis(['variant','drug']).reset_index()
 f=t.merge(a,on=['variant','drug'],validate='one_to_one')
 assert len(f)==231
 f['main_bound']=f.published.astype(str).str.startswith('>')
 f['main_value']=f.published.astype(str).str.lstrip('>').astype(float)
 f['bound']=f.main_bound|f.right_censored
 f['value']=np.where(f.main_bound,f.main_value,f.estimate_or_limit)
 assert (f.bound|(abs(f.main_value-f.value)<=.501)).all()
 assert set(f.loc[f.main_bound!=f.right_censored,'variant'])=={'Y253H','T315I'}
 a=read('Inam').query('dose == 0').set_index('variant')
 j=read('K562').set_index('variant')
 s=read('Sokirniy26').set_index('variant')
 h=read('Redaelli_II').set_index('variant')
 q=f.join(a.raw,on='variant').join(s.norm,on='variant')
 for lab,p in [('Jung',j),('Redaelli',h)]:
  q[lab]=[p.at[v,d] if v in p.index and d in p else np.nan for v,d in zip(q.variant,q.drug)]
 q['pos']=q.variant.str.extract(r'(\d+)')[0].astype(float)
 save(q,'lucini_matched')
 rows=[]
 for d,g in q.groupby('drug'):
  g=g[g.variant!='WT']
  for m in (['Jung','Redaelli']+(['norm'] if d=='Asciminib' else [])):
   x=g.dropna(subset=[m])
   if len(x)<2:continue
   for name,t in [('all',x),('except248',x[x.pos!=248])]:
    # Each pair's ordering must be determined given interval censoring.
    npairs=good=drop=tie=0
    for l,r in combinations(t.itertuples(),2):
     npairs+=1
     if (l.bound and r.bound)or(l.bound and l.value<r.value)or(r.bound and r.value<l.value):
      drop+=1;continue
     direction=1 if l.bound else -1 if r.bound else np.sign(l.value-r.value)
     prod=direction*np.sign(getattr(l,m)-getattr(r,m))
     if prod==0:tie+=1
     if prod>0:good+=1
    n=npairs-tie-drop
    rows.append(dict(drug=d,source=m,subset=name,n=len(t),paired_baseline=t.raw.notna().sum(),low=(t.raw<growth_median()).sum(),positions=t.pos.nunique(),allpairs=npairs,censored_unknown=drop,ties=tie,determinate=n,concordant=good,fraction=good/n if n else np.nan))
 save(rows,'panel_order')
 rows=[]
 for d,g in q.groupby('drug'):
  z=g.set_index('variant')
  l,r,w=[z.loc[v] for v in ['L248R','L248V','WT']]
  assert not(r.bound or w.bound)
  v=get('case_drugs').query('left=="L248R" and choice=="pool" and drug==@d')
  rows.append(dict(drug=d,WT=w.value,R=l.value,R_bound=l.bound,sd_R=l.sd,V=r.value,sd_V=r.sd,R_over_V=l.value/r.value,R_over_WT=l.value/w.value,V_over_WT=r.value/w.value,Red_RV=l.Redaelli/r.Redaelli,K_RV=v.ratio.iloc[0] if len(v) else np.nan))
 z=pd.DataFrame(rows).set_index('drug')
 z['vs_asc']=z.R_over_V/z.at['Asciminib','R_over_V']
 z['K_vs_asc']=z.K_RV/z.at['Asciminib','K_RV']
 save(z.reset_index(),'panel_248')
 print('Lucini Table 1a and Supplemental 3a paired')
if __name__=='__main__':run()
