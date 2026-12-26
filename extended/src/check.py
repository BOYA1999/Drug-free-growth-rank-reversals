from base import *
def check():
 c=read('C_inventory')
 assert c.id.nunique()*c.block.nunique()==len(c) and c.strict.between(0,c.pairs).all()
 y=read('C_blocks').groupby(['id','block'])[['strict','read2']].sum()
 assert y.equals(c.set_index(['id','block'])[['strict','read2']].sort_index())
 assert all(c[f"prefix_R{j}"].nunique()==len(c) for j in (1,2))
 assert np.isfinite(growth_median())
 x=get('paired_raw')
 assert x.variant.is_unique and x.high.nunique()==2 and x[['KminAll','CminAll']].min().min()>=20
 for s in ['stable_pairs','raw_pairs','external_pairs','three_pairs']:
  a=get(s)
  assert (a.both==a.reverse+a.agree).all() and (a.pairs==a.other+a.both).all()
 a=get('stable_pairs').query("scope=='all' and endpoint=='I'")
 assert (a['reverse']<=a.both).all() and (a.both<=a.pairs).all()
 t=get('three_way')
 assert t.variant.is_unique and t.high.nunique()==2
 assert get('external_matched').variant.is_unique

 assert set(t.variant)==set(get('external_matched').variant)&set(x.variant)
 u=get('trend')
 assert u.valid.min()>3900
 a=get('three_estimates').query("subset=='all' and x=='CAU' and y=='norm'").iloc[0]
 assert np.isclose(rho(t[t.high].CAU,t[t.high].norm),a.high)
 v=get('panel_248').set_index('drug')
 assert np.isfinite(v.V.dropna().values).all()
 assert v.index.is_unique
 assert v.K_RV.notna().any()
 assert (v.K_RV.dropna()>0).all()
 assert len(get('conformation'))>0

 # Compare weighted ranks with literal duplication of tied observations.
 x=np.array([1,1,3,5,2,8]);y=np.array([9,1,1,2,9,4]);w=np.array([[2,1,0,0,1,3]])
 assert np.isclose(wc(x,y,w)[0],rho(np.repeat(x,w[0]),np.repeat(y,w[0])))
 a=get('position_balance').query('mode=="balanced"').set_index('comparison')
 assert (a.sites>0).all() and (a.sites<=a.n).all()



 assert get('exact_overlap').assignments.nunique()==1
 assert get('conditional_family').holm.between(0,1).all()
 assert (get('within_position').eligible>=0).all()
 # Recover the balanced correlation by literal replication with the same mass per position.
 from math import lcm
 d=get('three_way')
 common=d.groupby('pos').high.nunique()
 d=d[d.pos.isin(common.index[common==2])]
 for h,c in [(True,'high'),(False,'low')]:
  b=d[d.high==h]
  sizes=b.groupby('pos').pos.transform('size').values
  w=lcm(*map(int,sizes))//sizes
  assert np.isclose(rho(np.repeat(b.CAU.values,w),np.repeat(b.norm.values,w)),a.at['across_teams_lines',c])
 # Direct checks of position deletion and repeat-rank calculations
 from scipy.stats import t as student
 a=get('cluster_estimates')
 v=a.query("comparison=='IM_counts' and mode=='pooled'").iloc[0]
 z=get('paired_raw')
 dif=[]
 for i in z.pos.unique():
  b=z[z.pos!=i]
  dif.append(b[b.high].KIU.corr(b[b.high].CIU,method='spearman')-b[~b.high].KIU.corr(b[~b.high].CIU,method='spearman'))
 assert np.allclose([min(dif),max(dif),np.std(dif)*np.sqrt(28)],[v.loo_min,v.loo_max,v.se])
 assert np.isclose(v.ci_low,v.gap-v.se*student.ppf(.975,28))
 r=get("repeat_model").query("comparison=='IM_167' and mode=='pooled'")
 o=get("other_drugs").query("comparison=='IM_167' and mode=='pooled' and target_repeat=='average'")
 for flag,k in [(True,'high'),(False,'low')]:
  b=z[z.high==flag]
  H=b[['KIU1','KIU2','CIU1','CIU2']].rank().corr().values
  assert np.isclose(H[:2,2:].mean()/np.sqrt(H[0,1]*H[2,3]),r[(r.metric=='adjusted')&(r.stratum==k)].value.item())
  res=[]
  for f in 'KC':
   T=b[[f+j for j in ('IU','AU','PU')]].rank().values
   T=(T-T.mean(0))/T.std(0)
   Z=np.column_stack([np.ones(len(b)),T[:,1:].mean(1)])
   res.append(T[:,0]-Z@np.linalg.lstsq(Z,T[:,0],rcond=None)[0])
  assert np.isclose(np.corrcoef(*res)[0,1],o[(o.metric=='residual')&(o.stratum==k)].value.item())
 assert len(get('case_label_intervals'))>0
 assert (get('case_label_intervals').negative_count>=0).all()
 assert get('case_label_grid').maximum.notna().all()
 print('Checks passed for counts, ranks, position jackknife, repeat model, residuals and labels')
if __name__=='__main__':check()
