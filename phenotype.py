"""Descriptive rank and classification analysis of previously published measurements."""
import argparse, itertools
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import t as student, spearmanr
def save(x,name):
    pd.DataFrame(x).to_csv(out/(name+'.csv'),index=False,float_format='%.12g',lineterminator='\n')

def compare(g,x='KIU',y='CIU',mode='balanced',test=False):
    if mode!='all':g=g[g.groupby('pos').high.transform('nunique')==2]
    g=g.reset_index(drop=True);p=g.pos.unique()
    sites=[v.index.values for _,v in g.groupby('pos')]
    def rho(A):
        W=A.astype(float)
        if mode=='balanced':
            for ix in sites:W[:,ix]/=np.maximum(1,W[:,ix].sum(axis=1,keepdims=True))
        def ranked(k):
            x=g[k].values
            order=np.argsort(x)
            assert len(np.unique(x))==len(x)
            u=(np.cumsum(W[:,order],axis=1)-.5*W[:,order])[:,np.argsort(order)]
            return u-W.sum(axis=1)[:,None]/2
        u,v=ranked(x),ranked(y)
        return (u*v*W).sum(1)/np.sqrt((u*u*W).sum(1)*(v*v*W).sum(1))
    high=g.high.values.astype(bool)
    valid=(g.pos.to_numpy()[None,:]!=np.r_[-1,p][:,None])
    low=rho(valid&~high);up=rho(valid&high)
    d=up-low;obs=d[0]
    se=np.sqrt(len(p)-1)*d[1:].std()
    m=student.ppf(.975,len(p)-1)*se
    if test:
        rng=np.random.default_rng(591041); B=9999; draws=[]
        for start in range(0,B,250):
            H=np.tile(high,(min(250,B-start),1))
            for ix in sites:H[:,ix]=high[ix][rng.random((len(H),len(ix))).argsort(axis=1)]
            draws.extend(rho(H)-rho(~H))
        sim=np.array(draws)
        t1=int((sim>=obs-1e-11).sum());t2=int((sim<=obs+1e-11).sum())
        save([dict(observed=obs,B=B,ge=t1,le=t2,lo=np.quantile(sim,.025),med=np.median(sim),hi=np.quantile(sim,.975),p=min(1,2*(1+min(t1,t2))/(B+1)))],'balanced_null')
    return dict(mode=mode,n=len(g),sites=len(p),low=low[0],high=up[0],gap=obs,lo=obs-m,hi=obs+m,delete_min=d[1:].min(),delete_max=d[1:].max())

def stability(g,cols,scale):
    rows=[];amp=[];stats=[];events=[]
    for h,q in g.groupby('high'):
        i,j=np.triu_indices(len(q),1)
        x=q[cols].values
        d=x[i]-x[j]
        ok=(d[:,0]*d[:,1]>0)&(d[:,2]*d[:,3]>0)
        swap=(d[:,0]*d[:,2]<0)&ok
        ss=((q.Kcat=='Sensitive')&(q.Ccat=='Sensitive')).values
        same=q.pos.values[i]==q.pos.values[j]
        for scope,sel in [('all',i>=0),('both_SS',ss[i]&ss[j]),('remaining',~(ss[i]&ss[j])),('same_site',same),('same_site_SS',same&ss[i]&ss[j])]:
            rows.append(dict(scale=scale,high=h,scope=scope,total=sel.sum(),stable=(ok&sel).sum(),flip=(swap&sel).sum(),rate=(swap&sel).sum()/max(1,(ok&sel).sum())))
        if scale=='counts':
            for w in np.flatnonzero(same&swap):
                events.append(dict(a=q.variant.iloc[i[w]],b=q.variant.iloc[j[w]],high=h,both_SS=bool(ss[i[w]] and ss[j[w]]),min_abs=min(abs(d[w])),**dict(zip(cols,d[w]))))
            for v in [0,.1,.2,.3,.4,.5]:
                eligible=ok&(np.min(abs(d),axis=1)>=v)
                amp.append(dict(high=h,min_margin=v,stable=eligible.sum(),flip=(eligible&swap).sum(),both_SS_flip=(eligible&swap&ss[i]&ss[j]).sum()))
            for p in sorted(q.pos.unique()):
                s=same&(q.pos.values[i]==p)
                stats.append(dict(pos=p,high=h,total=s.sum(),stable=(ok&s).sum(),flip=(swap&s).sum()))
    if scale=='counts':
        save(amp,'pair_margins');save(stats,'same_site_pairs');save(sorted(events,key=lambda x:-x['min_abs']),'stable_local_reversals')
    return rows
def main(g, cutoff):
    g=g.copy();g['high']=g.high.astype(int)
    assert len(g)==g.variant.nunique()==167 and g.high.nunique()==2
    cats=['Sensitive','Intermediate','Resistant']
    assert set(g.Kcat)==set(g.Ccat)==set(cats)
    tab=[];summary=[];hits=[]
    for h,q in g.groupby('high'):
        for a,b in itertools.product(cats,repeat=2):
            tab.append(dict(high=h,K=a,C=b,n=((q.Kcat==a)&(q.Ccat==b)).sum()))
        for name,x in [('all',q),('both_SS',q[(q.Kcat=='Sensitive')&(q.Ccat=='Sensitive')])]:
            mask=(x.Kcat=='Resistant')|(x.Ccat=='Resistant')
            k=x.KIU;c=x.CIU
            summary.append(dict(high=h,scope=name,n=len(x),resistant_either=mask.sum(),resistant_both=((x.Kcat=='Resistant')&(x.Ccat=='Resistant')).sum(),
                    discord=(x.Kcat!=x.Ccat).sum(),rho=spearmanr(k,c)[0],mean_abs=(k-c).abs().mean(),opposite_sign=((k*c)<0).sum()))
    save(tab,'class_matrix');save(summary,'class_summary')
    counts=['KIU1','KIU2','CIU1','CIU2']
    scores=['rep1_K562','rep2_K562','rep1_KCL22','rep2_KCL22']
    save(stability(g,counts,'counts')+stability(g,scores,'scores'),'reversals')
    for k in [5,10,15,20,25,30,40,50]:
        for scale,u,v in [('counts','KIU','CIU'),('scores','score_K562','score_KCL22')]:
            assert all(g[x].nlargest(k+1).iloc[-1]!=g[x].nlargest(k+1).iloc[-2] for x in [u,v])
            a=g.nlargest(k,u);b=g.nlargest(k,v)
            hits.append(dict(k=k,scale=scale,overlap=len(set(a.variant)&set(b.variant)),low_K=(a.high==0).sum(),low_C=(b.high==0).sum()))
    save(hits,'top_lists')
    estimates=[dict(contrast='primary',**compare(g,mode=m,test=m=='balanced')) for m in ('all','shared','balanced')]
    for hh in ['rawA','rawB']:
        if hh in g:estimates.append(dict(contrast=hh,**compare(g.assign(high=(g[hh]>=cutoff).astype(int)))))
    if 'rawA' in g and 'rawB' in g:estimates.append(dict(contrast='same_growth_group',**compare(g[(g.rawA>=cutoff)==(g.rawB>=cutoff)])))
    save(estimates,'primary')
    g['label_pair']=g.Kcat.str[0]+g.Ccat.str[0]
    g['Krank']=g.KIU.rank(ascending=False);g['Crank']=g.CIU.rank(ascending=False)
    save(g[['variant','pos','high','label_pair','Krank','Crank']+counts],'phenotypes')
    save(g[['variant']].assign(log10_initial=np.log10(g.K0)),'initial_abundance')
def labels(g):
    kk=pd.read_csv(inp/'K_counts.csv')
    cc=pd.read_csv(inp/'C_blocks.csv').pivot_table(index=['row','variant'],columns='condition',values='strict',aggfunc='sum').reset_index()
    assert kk.variant.equals(cc.variant)
    calc=g.set_index('variant').copy()
    results=[];cutoffs=[];individual=[];changes=[]
    for mode in ['pool','equal','equal20','dominant']:
        for cell,df in [('K',kk),('C',cc)]:
            d=df.copy()
            if mode=='pool':d=d.groupby('variant',as_index=False).sum(numeric_only=True)
            if mode=='equal20':d=d[d[['DMSO1','DMSO2']].min(axis=1)>=20].copy()
            if mode=='dominant':d=d.loc[d.assign(total=d.DMSO1+d.DMSO2).groupby('variant').total.idxmax()].copy()
            for r in ['1','2']:
                d['a'+r]=np.log2((d['Imatinib'+r]+.5)/(d['DMSO'+r]+.5))
            a=d.groupby('variant')[['a1','a2']].mean()
            syn=a[a.index.str[0]==a.index.str[-1]]
            a=a-syn.median()
            a.columns=[cell+'1',cell+'2']
            calc[a.columns]=a
            calc[cell]=a.mean(axis=1)
            if mode=='pool':
                assert len(syn)==26 and np.max(abs(calc[cell]-calc[cell+'IU']))<1e-9
                for r in ['1','2']:assert np.max(abs(calc[cell+r]-calc[cell+'IU'+r]))<1e-9
            if mode=='equal':
                for v in ['I293M','I293L','K285N','K285R','E292G','V289L']:
                    for j,(_,e) in enumerate(d[d.variant==v].iterrows()):
                        individual.append(dict(variant=v,cell=cell,label=j+1,vehicle1=e.DMSO1,vehicle2=e.DMSO2,relative1=e.a1-syn.a1.median(),relative2=e.a2-syn.a2.median()))
            syn=a.loc[syn.index]
            for q in [.90,.95,.975]:
                cuts=syn.quantile(q)
                cutoffs.append(dict(mode=mode,cell=cell,n=len(syn),quantile=q,c1=cuts.iloc[0],c2=cuts.iloc[1]))
                calc[cell+'p'+str(q)]=(calc[a.columns]>cuts).all(axis=1)
        z=calc.dropna(subset=['K','C']).reset_index()
        results.append(dict(labels=mode,**compare(z,'K','C')))
        mask=z.Kcat.eq('Sensitive')&z.Ccat.eq('Resistant')
        for q in [0,.1,.2,.3,.90,.95,.975]:
            if q<.9:
                A=(z[['K1','K2']]>q).all(axis=1);B=(z[['C1','C2']]>q).all(axis=1)
            else:A=z['Kp'+str(q)];B=z['Cp'+str(q)]
            for h,sel in [('low',z.high==0),('high',z.high==1),('SR',mask)]:
                changes.append(dict(mode=mode,rule='value' if q<.9 else 'syn',threshold=q,group=h,n=sel.sum(),
                        K_only=(A&~B&sel).sum(),C_only=(B&~A&sel).sum(),both=(A&B&sel).sum(),neither=(~A&~B&sel).sum(),
                        C_only_SR=' '.join(sorted(z.loc[mask&~A&B&sel,'variant']))))
    save(individual,'case_labels');save(results,'label_sensitivity');save(changes,'thresholds');save(cutoffs,'synonymous_limits')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--inputs',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--core-only',action='store_true')
    args=p.parse_args()
    inp=args.inputs;out=args.out;out.mkdir(exist_ok=True,parents=True)
    g=pd.read_csv(inp/'cohort.csv')
    main(g, pd.read_csv(inp/"imatinib_match.csv", usecols=["raw0"]).raw0.median())
    if not args.core_only:labels(g)
