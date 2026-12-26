"""Enumerate all within-site allocations in the 92-substitution overlap.
Only measurement ranks are used. All three endpoint columns are untied.
"""
from base import *
from math import prod

def run():
    t=get('three_way')
    hi=t.high.to_numpy();n=len(t);k=int(hi.sum());m=n-k
    assert n==len(t) and min(k,m)>1
    cells=['KAU','CAU','norm']
    assert (t[cells].nunique()==n).all()
    labels=['both_Jung','both_K562','across_teams_lines']
    idx=[(0,1),(0,2),(1,2)]
    sorted_idx=[np.argsort(t[a].values) for a in cells]
    reverse_idx=[np.argsort(i) for i in sorted_idx]
    ranks=[np.arange(1,n+1,dtype=np.int16)[i] for i in reverse_idx]
    def evaluate(w):
        r=[np.cumsum(w[:,a],axis=1,dtype=np.int16)[:,b] for a,b in zip(sorted_idx,reverse_idx)]
        out=[]
        for i,j in idx:
            d=r[i]-r[j]
            e=(ranks[i]-ranks[j])-d
            below=((e*e)*(~w)).sum(axis=1,dtype=np.int32)
            above=((d*d)*w).sum(axis=1,dtype=np.int32)
            out.append(6*below/(m*(m*m-1))-6*above/(k*(k*k-1)))
        return np.stack(out,axis=1)
    conf=[]
    for _,g in t.groupby('pos'):
        a=g.index.values;h=int(g.high.sum())
        if 0<h<len(g):
            choices=list(combinations(range(len(g)),h))
            mask=np.zeros((len(choices),len(g)),dtype=bool)
            for j,ix in enumerate(choices):mask[j,list(ix)]=True
            conf.append((a,mask))
    size=prod(len(mask)for _,mask in conf)
    assert size>0
    movable=sum(len(ix) for ix,_ in conf)
    base=evaluate(hi[None,:])[0]
    sim=np.empty((size,3),float)
    for j in range(0,size,5000):
        counter=np.arange(j,min(size,j+5000))
        w=np.broadcast_to(hi,(len(counter),n)).copy()
        for ix,mask in conf:
            w[:,ix]=mask[counter%len(mask)]
            counter//=len(mask)
        sim[j:j+len(w)]=evaluate(w)
        if j==0:
            for row in [0,3,19,82,93,1051,4999]:
                h=w[row]
                for l,(a,b) in enumerate(idx):
                    x=t[cells[a]];y=t[cells[b]]
                    assert np.isclose(sim[row,l],rho(x[h],y[h])-rho(x[~h],y[~h]))
    out=[]
    for l,name in enumerate(labels):
        a,b=idx[l];x=t[cells[a]];y=t[cells[b]]
        assert abs(base[l]-rho(x[hi],y[hi])+rho(x[~hi],y[~hi]))<1e-9
        nums=sim[:,l]
        lo,med,up=np.quantile(nums,[.025,.5,.975])
        ng=int((nums>=base[l]-1e-11).sum())
        nl=int((nums<=base[l]+1e-11).sum())
        out.append(dict(comparison=name,observed=base[l],positions=t.pos.nunique(),shared=len(conf),movable=movable,fixed=n-movable,
                        assignments=size,null_low=lo,null_median=med,null_high=up,
                        at_least=ng,at_most=nl,upper_tail=ng/size,two_sided=min(1,2*min(ng,nl)/size)))
    save(out,'exact_overlap')
    a=get('conditional_labels').set_index('comparison')
    ex=pd.DataFrame(out).set_index('comparison')
    assert np.allclose(a.loc[ex.index,'observed'],ex.observed)
    r=a[['observed','two_sided','draws']].copy()
    r['type']='Monte Carlo'
    r.loc[ex.index,'type']='exact'
    r.loc[ex.index,'draws']=size
    r.loc[ex.index,'two_sided']=ex.two_sided
    v=r.two_sided.sort_values()
    r['holm']=pd.Series(np.minimum(1,np.maximum.accumulate(v.values*np.arange(len(v),0,-1))),index=v.index)
    save(r.reset_index(),'conditional_family')
    print('Exact conditional enumeration:',size,'allocations for three comparisons')
if __name__=='__main__':run()

