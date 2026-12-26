"""Position-balanced comparisons for the ABL1 secondary analysis.
All inputs are pre-existing human-cell measurements and their fixed group assignments.
"""
from base import *
from scipy.stats import rankdata
from math import comb,prod

def contrasts():
    g=get('paired_raw')
    t=get('three_way')
    a=get('external_matched')
    c=a.loc[~a.pos.between(275,303)].copy()
    assert set(a.variant)-set(t.variant)==set(c.variant)
    assert not set(c.pos)&set(g.pos)
    assert g.high.nunique()==t.high.nunique()==2
    assert len(t)==92 and len(c)==233
    return [
      ('IM_reported',g,'score_K562','score_KCL22'),
      ('IM_counts',g,'KIU','CIU'),
      ('Asc_counts',g,'KAU','CAU'),
      ('IM_Asc',g,'KIA','CIA'),
      ('both_Jung',t,'KAU','CAU'),
      ('both_K562',t,'KAU','norm'),
      ('across_teams_lines',t,'CAU','norm'),
      ('external_all',a,'AU','norm'),
      ('external_outside',c,'AU','norm'),
      ('external_start_all',a,'A','norm'),
      ('external_start_outside',c,'A','norm'),
    ]

def gap(x,y,high,weights):
    result=[wc(x[mask],y[mask],weights[:,mask]) for mask in [~high,high]]
    return np.vstack([*result,result[1]-result[0]])

def standardize(t,x,y,mode,B=4000):
    tab=pd.crosstab(t.pos,t.high)
    common=tab.index[tab.min(axis=1)>=1]
    g=t if mode=='pooled' else t[t.pos.isin(common)]
    pos,inverse=np.unique(g.pos,return_inverse=True)
    hi=g.high.values
    X=g[x].values;Y=g[y].values
    w=1/g.groupby(['pos','high']).pos.transform('size').values if mode=='balanced' else np.ones(len(g))
    check=gap(X,Y,hi,w[None,:])[:,0]
    sims=np.hstack([gap(X,Y,hi,d*w) for d in weights(g,B,seed=(8258 if mode=='pooled' else 8329))])
    z=dict(mode=mode,n=len(g),sites=len(pos),nlow=(~hi).sum(),nhigh=hi.sum(),valid=np.isfinite(sims[-1]).sum())
    for name,value,val in zip(['low','high','gap'],check,sims):
        z[name]=value;z[name+'_l'],z[name+'_h']=np.nanquantile(val,[.025,.975])
    return z

def conditional(t,x,y,B=9999):
    # Under an exchangeable-label null, preserve the number in each stratum at each position.
    # This is a sensitivity comparison, not randomized exposure assignment.
    tab=pd.crosstab(t.pos,t.high)
    hi=t.high.values
    sites=[np.flatnonzero(t.pos.values==p)for p in tab.index[tab.min(axis=1)>0]]
    possibilities=prod(comb(len(i),int(hi[i].sum())) for i in sites)
    observed=rho(t[x][hi],t[y][hi])-rho(t[x][~hi],t[y][~hi])
    rng=np.random.default_rng(591041)
    X=t[x].values;Y=t[y].values
    stat=[]
    for j in range(0,B,250):
        m=min(250,B-j);W=np.broadcast_to(hi,(m,len(t))).copy()
        for k in sites:
            W[:,k]=hi[k][rng.random((m,len(k))).argsort(axis=1)]
        stat.append(wc(X,Y,W.astype(float))-wc(X,Y,(~W).astype(float)))
    a=np.concatenate(stat)
    assert np.isfinite(a).all()
    q=np.quantile(a,[.025,.5,.975])
    hi_tail=(1+(a>=observed-1e-11).sum())/(B+1)
    lo_tail=(1+(a<=observed+1e-11).sum())/(B+1)
    return dict(n=len(t),n_positions=t.pos.nunique(),variable_sites=len(sites),movable=sum(len(u) for u in sites),possible=str(possibilities),
        observed=observed,conditional_p025=q[0],conditional_median=q[1],conditional_p975=q[2],upper_tail=hi_tail,lower_tail=lo_tail,two_sided=min(1,2*min(hi_tail,lo_tail)),draws=B)

def within(t,x,y,name,B=10000):
    # Use identical positions in both strata and give equal weight to each position.
    a=[]
    for p,g in t.groupby('pos'):
        l=g[~g.high];h=g[g.high]
        z=dict(comparison=name,pos=p,n_low=len(l),n_high=len(h),shared=len(l)*len(h)>0,paired=min(len(l),len(h))>=2)
        for side,r in [('low',l),('high',h)]:
            i,j=np.triu_indices(len(r),1)
            b=np.sign(r[x].values[i]-r[x].values[j])*np.sign(r[y].values[i]-r[y].values[j])
            z[side+'_pairs']=len(i);z[side+'_ties']=(b==0).sum()
            z[side+'_agreement']=np.mean((b+1)/2) if len(b) else np.nan
        z['gain']=z['high_agreement']-z['low_agreement']
        a.append(z)
    s=pd.DataFrame(a);u=s[s.paired]
    z=dict(comparison=name,sites=len(s),shared=s.shared.sum(),eligible=len(u),n_low=u.n_low.sum(),n_high=u.n_high.sum(),
           pairs_low=u.low_pairs.sum(),pairs_high=u.high_pairs.sum(),low=u.low_agreement.mean(),high=u.high_agreement.mean(),gain=u.gain.mean())
    if len(u)>=5:
        samples=np.random.default_rng(828).choice(u.gain.values,size=(B,len(u)),replace=True).mean(axis=1)
        z['gain_l'],z['gain_h']=np.quantile(samples,[.025,.975])
    return a,z

def run():
    bal=[];perm=[];individual=[];con=[]
    for name,d,x,y in contrasts():
        assert not d[[x,y,'high','pos']].isna().any().any()
        for method in ['pooled','overlap','balanced']:
            bal.append(dict(comparison=name,x=x,y=y,**standardize(d,x,y,method)))
        perm.append(dict(comparison=name,**conditional(d,x,y)))
        z,u=within(d,x,y,name);individual.extend(z);con.append(u)
    p=pd.DataFrame(perm)
    # Holm correction across all listed, correlated sensitivity contrasts.
    v=p.two_sided.sort_values()
    p['holm']=pd.Series(np.minimum(1,np.maximum.accumulate(v.values*np.arange(len(v),0,-1))),index=v.index)
    save(bal,'position_balance');save(p,'conditional_labels')
    save(individual,'within_position_detail');save(con,'within_position')
    print('Balanced and within-position comparisons completed')
if __name__=='__main__':run()

