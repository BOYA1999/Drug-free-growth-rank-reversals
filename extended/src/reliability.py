"""Rank-composite disattenuation sensitivity and omitted-drug proxies.
Use only matched replicate readouts. Never clip inadmissible estimates.
"""
from base import *
from cluster import scheme
from scipy.stats import t as student

def std(z,w):
    q=w/w.sum(axis=1,keepdims=True)
    u=z-(z*q).sum(axis=1,keepdims=True)
    return u/np.sqrt((u*u*q).sum(axis=1,keepdims=True))

def scores(g,w):
    q=w/w.sum(axis=1,keepdims=True)
    z={}
    def s(k):
        if k not in z:z[k]=std(wrank(g[k].to_numpy(),w),w)
        return z[k]
    def cor(a,b):return (a*b*q).sum(axis=1)
    return s,cor

def latent(g,w,x,y):
    s,cor=scores(g,w)
    a,b,c,d=[s(k+j) for k in [x,y] for j in '12']
    r=cor(a,b);t=cor(c,d)
    cross=cor(a+b,c+d)/4
    obs=cor(std(a+b,w),std(c+d,w))
    sb1=2*r/(1+r);sb2=2*t/(1+t)
    pos=(r>0)&(t>0)
    dis=np.where(pos,cross/np.sqrt(r*t),np.nan)
    assert np.allclose(dis[pos],(obs/np.sqrt(sb1*sb2))[pos],atol=2e-8,equal_nan=True)
    return dict(rep_left=r,rep_right=t,rel_left=sb1,rel_right=sb2,cross4=cross,composite=obs,adjusted=dis)

def proxy(g,w,x,y,drugs,j):
    # Target drug excluded. For two Jung lines project each outcome on its
    # own two-drug proxy. For external growth use the same Jung proxy twice.
    s,cor=scores(g,w)
    k={'':'','1':'2','2':'1'}[j]
    def panel(line):
        return std(sum(s(line+drug+k) for drug in drugs),w)
    a=s(x+j);b=s(y if y=='norm' else y+j)
    u=panel(x[0]);v=u if y=='norm' else panel(y[0])
    ra=cor(a,u);rb=cor(b,v);orig=cor(a,b)
    res=cor(std(a-ra[:,None]*u,w),std(b-rb[:,None]*v,w))
    return dict(observed=orig,left_proxy=ra,right_proxy=rb,proxies=cor(u,v),
                left_r2=ra**2,right_r2=rb**2,residual=res,change=orig-res)

def summary(name,g,mode,fn,keys,B=4000):
    z,base=scheme(g,mode);p=np.unique(z.pos);G=len(p)
    arr={};m=z.high.to_numpy()
    for a in [np.r_[-1,p][:,None]!=z.pos.to_numpy(),*weights(z,B,seed=86417)]:
        w=a*base
        with np.errstate(all='ignore'):
            v=[fn(z[mask],w[:,mask],*keys) for mask in [~m,m]]
            for key in v[0]:
                lo=v[0][key];hi=v[1][key]
                for typ,vals in zip(['low','high','gap'],[lo,hi,hi-lo]):
                    arr.setdefault((key,typ),[]).append(vals)
    out=[]
    for (key,typ),lst in arr.items():
        vec=np.concatenate(lst);u=vec[0];loo=vec[1:G+1];boot=vec[G+1:]
        valid=np.isfinite(boot)
        assert len(boot)==B
        a,b=np.quantile(boot[valid],[.025,.975]) if valid.any() else [np.nan]*2
        sd=np.sqrt((G-1)/G*np.sum((loo-loo.mean())**2)) if np.isfinite(loo).all() else np.nan
        diff=sd*student.ppf(.975,G-1)
        rec=dict(comparison=name,mode=mode,x=keys[0],y=keys[1],n=len(z),sites=G,nlo=(~m).sum(),nhi=m.sum(),
                 metric=key,stratum=typ,value=u,cluster_low=u-diff,cluster_high=u+diff,
                 boot_low=a,boot_high=b,draws=B,finite=valid.sum(),undefined=(~valid).sum())
        if key=='adjusted':
            c,d=[np.concatenate(arr[key,i]) for i in ('low','high')]
            inad=(np.abs(c)>1+1e-10)|(np.abs(d)>1+1e-10)
            rec['outside_either']=inad[G+1:].sum()
            rec['usable_both']=(np.isfinite(c[G+1:]+d[G+1:])&~inad[G+1:]).sum()
            rec['point_usable']=bool(np.isfinite(c[0]+d[0]) and not inad[0])
        out.append(rec)
    return out

def run():
    g=get('paired_raw');t=get('three_way');e=get('external_matched')
    v=t.dropna(subset=['ext1','ext2']);f=e.dropna(subset=['ext1','ext2'])
    assert len(v)==90 and len(f)==314
    rel=[];cross=[]
    settings=[('IM_167',g,'KIU','CIU'),('Asc_167',g,'KAU','CAU'),('IA_167',g,'KIA','CIA'),
              ('Asc_92',t,'KAU','CAU'),('K_ext_90',v,'KAU','ext'),('C_ext_90',v,'CAU','ext'),
              ('AU_ext_314',f,'AU','ext'),('A_ext_314',f,'A','ext')]
    for name,z,x,y in settings:
        for mode in ['pooled','balanced']:
            rel.extend(summary(name,z,mode,latent,(x,y)))
    for name,z,x,y,drugs in [('IM_167',g,'KIU','CIU',['AU','PU']),
      ('Asc_167',g,'KAU','CAU',['IU','PU']),('K_92',t,'KAU','norm',['IU','PU']),
      ('C_92',t,'CAU','norm',['IU','PU'])]:
        for mode in ['pooled','balanced']:
            for j in ['','1','2']:
                vals=summary(name,z,mode,proxy,(x,y,drugs,j))
                cross.extend(dict(proxy='+'.join(drugs),target_repeat=j or 'average',**u) for u in vals)
    save(rel,'repeat_model');save(cross,'other_drugs')
    print('Repeat-rank sensitivity and separate-replicate drug proxies complete')

if __name__=='__main__':run()
