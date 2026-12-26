"""Exact finite label and replicate sensitivities for the reported cases."""
from base import *
from itertools import product

def draws(n):
    return list(product(range(n),repeat=n))
def run():
    out=[];joint=[];bounds=[];tab=get('case_drugs')
    counts=read('K_anchors')
    for l,r in [('L248R','L248V'),('Y253N','Y253F'),('Y253N','Y253H')]:
        x,y=[counts[counts.variant==v].sort_values('day01',ascending=False) for v in (l,r)]
        for d in drugs:
            def val(g):
                return np.log2(g[[d+'1',d+'2']].values/g[['DMSO1','DMSO2']].values)
            def pool(g):
                return np.log2(g[[d+'1',d+'2']].sum().values/g[['DMSO1','DMSO2']].sum().values)
            a,b=val(x),val(y)
            z=dict(left=l,right=r,drug=d)
            def record(lbl,s):
                out.append(dict(**z,method=lbl,r1=s[0],r2=s[1],mean=np.mean(s),minimum=min(s),maximum=max(s)))
            record('pooled',pool(x)-pool(y))
            record('equal',a.mean(0)-b.mean(0))
            for i,u in enumerate(a):record('left'+str(i+1),u-pool(y))
            for i,v in enumerate(b):record('right'+str(i+1),pool(x)-v)
            for i,j in product(range(len(a)),range(len(b))):
                record('left'+str(i+1)+'_right'+str(j+1),a[i]-b[j])
            # Label identities follow both replicates. Crossed resampling of
            # independent labels per side and shared replicate indices.
            obs=(a[:,None,:]-b[None,:,:]).ravel()
            sim=[]
            for ii,jj,kk in product(draws(len(a)),draws(len(b)),draws(2)):
                value=(a[list(ii)][:,list(kk)]-b[list(jj)][:,list(kk)].mean(axis=0)).mean()
                sim.append(value)
                joint.append(dict(**z,left_draw=''.join(str(i+1) for i in ii),right_draw=''.join(str(i+1) for i in jj),
                         repeats=''.join(str(i+1) for i in kk),equal=value))
            assert np.isclose(np.mean(sim),a.mean()-b.mean())
            assert np.allclose([min(sim),max(sim)],[min(obs),max(obs)])
            ref=tab[(tab.left==l)&(tab.right==r)&(tab.drug==d)]
            assert np.isclose(ref[ref.choice=='pool'].log2.item(),np.mean(pool(x)-pool(y)))
            assert np.isclose(ref[ref.choice=='equal_rows'].log2.item(),np.mean(sim))
            bounds.append(dict(**z,pooled=np.mean(pool(x)-pool(y)),equal=np.mean(sim),n_configurations=len(obs),
              observed_low=min(obs),observed_high=max(obs),negative_count=sum(obs<0),draws=len(sim),
              p025=np.quantile(sim,.025),p975=np.quantile(sim,.975)))
    save(out,'case_label_grid');save(joint,'case_label_draws');save(bounds,'case_label_intervals')
    print('Case label choices and exact crossed resampling checked')

if __name__=='__main__':run()
