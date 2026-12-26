"""Position-cluster jackknife and within-cohort reference comparisons."""
from base import *
from site_balance import contrasts, gap, standardize
from scipy.stats import t as student
from external import paired

def scheme(t,mode):
    if mode!='pooled':
        t=t[t.groupby('pos').high.transform('nunique')==2]
    w=1/t.groupby(['pos','high']).pos.transform('size').values if mode=='balanced' else np.ones(len(t))
    return t,w

def run():
    est=[];omit=[];ref=[]
    z=get('three_way');u=get('external_matched')
    assert set(z.variant)==set(get('paired_raw').variant)&set(u.variant)
    b=read('imatinib_match')
    assert b.variant.is_unique and np.isfinite(b.raw0).all()
    assert (set(get('paired_raw').variant)|set(u.variant))<=set(b.variant)
    contrasts2=contrasts()+[('K562_92_'+x,z,x,'norm') for x in ['A','AU','Kpub','U','I']]
    for name,d,x,y in contrasts2:
        for mode in ['pooled','overlap','balanced']:
            g,w=scheme(d,mode)
            p=np.unique(g.pos);G=len(p)
            mat=w*(np.r_[-1,p][:,None]!=g.pos.to_numpy())
            a=gap(g[x].values,g[y].values,g.high.values,mat)
            point=a[-1,0];loo=a[-1,1:]
            # Cluster jackknife for a nonlinear statistic. Ranks change each time.
            se=np.sqrt((G-1)/G*np.sum((loo-loo.mean())**2))
            margin=student.ppf(.975,G-1)*se
            result=dict(comparison=name,x=x,y=y,mode=mode,n=len(g),sites=G,df=G-1,low=a[0,0],high=a[1,0],gap=point,se=se,
                        ci_low=point-margin,ci_high=point+margin,loo_min=loo.min(),loo_max=loo.max(),
                        pos_min=p[loo.argmin()],pos_max=p[loo.argmax()])
            if name.startswith('K562_92'):
                v=standardize(d,x,y,mode)
                result.update(boot_low=v['gap_l'],boot_high=v['gap_h'])
            est.append(result)
            for j,k in enumerate(p):
                omit.append(dict(comparison=name,mode=mode,omit=k,low=a[0,j+1],high=a[1,j+1],gap=loo[j],change=loo[j]-point))
    z1=pd.DataFrame(est)
    ref1=get('position_balance')
    assert np.allclose(z1.gap[:len(ref1)],ref1.gap)
    for name,q in [('K562_92',z),('K562_325',u),('K562_233',u[~u.pos.between(275,303)])]:
        for mode in ['pooled','overlap']:
            g,w=scheme(q,mode)
            for x,y in [('A','AU'),('A','U'),('A','I')]:
                ref.append(dict(cohort=name,mode=mode,sites=g.pos.nunique(),**paired(g,x,y)))
    save(z1,'cluster_estimates');save(omit,'cluster_omissions');save(ref,'reference_held_set')
    print('Cluster jackknife and paired reference contrasts checked')

if __name__=='__main__':run()
