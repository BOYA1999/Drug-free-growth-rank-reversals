"""Supplementary comparisons using classifications supplied by the source authors."""
import pandas as pd, numpy as np, argparse
from pathlib import Path
from scipy.stats import spearmanr, t as student
p=argparse.ArgumentParser()
p.add_argument('--inputs',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
p.add_argument('--workbook',type=Path)
a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
def save(d,n):pd.DataFrame(d).to_csv(a.out/(n+'.csv'),index=False,float_format='%.12g',lineterminator='\n')
g=pd.read_csv(a.inputs/'cohort.csv').set_index('variant').sort_index()
g.high=g.high.astype(int); g['class_pair']=g.Kcat.str[0]+g.Ccat.str[0]
if a.workbook:
    import openpyxl
    w=openpyxl.load_workbook(a.workbook,read_only=True,data_only=True)
    h=[];codes={};ctl=[]
    for i,j,cell in [(7,5,'K'),(17,6,'C')]:
        z=list(w['STable'+str(i)].values)
        for k in range(2,22,4):
            drug=z[j-3][k]
            assert z[j-2][k+3]=='Classification'
            for kind in ['Nonsense','Synonymous']:
                vals=[r[k+3] for r in z[j-1:] if r[1]==kind and 275<=int(r[0][1:4])<=303]
                ctl.append(dict(drug=drug,cell=cell,kind=kind,n=len(vals),R=vals.count('Resistant'),I=vals.count('Intermediate'),S=vals.count('Sensitive')))
            b=pd.Series({row[0]:row[k+3] for row in z[j-1:] if row[1]=='Missense'}).loc[g.index]
            assert set(b)<=set(['Sensitive','Intermediate','Resistant'])
            if drug=='Imatinib':assert (b==g[cell+'cat']).all()
            codes[cell,drug]=b.str[0]
    w.close()
    save(ctl,'regional_controls')
    for drug in [d for c,d in codes if c=='K']:
        x=codes['K',drug]; y=codes['C',drug]
        for m,b in g.groupby('high'):
            s=x.loc[b.index]+y.loc[b.index]
            h.append(dict(drug=drug,high=m,n=len(b),any_R=s.str.contains('R').sum(),**{r:(s==r).sum() for r in ['SS','SI','SR','IS','II','IR','RS','RI','RR']}))
    save(h,'five_class')
    pairs=pd.DataFrame({d:codes['K',d]+codes['C',d] for c,d in codes if c=='K'})
    cls=g[['pos','high']].join(pairs)
    assert not cls.isna().any().any()
    metrics=[];follow=[]
    for drug in pairs:
        label=cls[drug];ext=label.isin(['SR','RS'])
        for hi,b in cls.groupby('high'):
            idx=b.index
            sites=b.pos.unique()
            sub=ext.loc[idx]
            cnt=sub.groupby(b.pos).sum()
            for mode in ['full','shared_equal']:
                if mode=='shared_equal':
                    ss=cls[cls.groupby('pos').high.transform('nunique')==2].pos.unique()
                    mat=sub.groupby(b.pos).mean().reindex(ss).values
                    est=mat.mean();n=len(ss);l=(mat.sum()-mat)/(n-1)
                else:
                    est=sub.mean();n=len(sites);l=np.array([sub[b.pos!=p].mean()for p in sites])
                m=student.ppf(.975,n-1)*l.std()*np.sqrt(n-1)
                metrics.append(dict(drug=drug,high=hi,mode=mode,rate=est,lo=est-m if m else np.nan,hi=est+m if m else np.nan,npositions_with_conflict=(cnt.loc[ss]>0).sum() if mode=='shared_equal' else (cnt>0).sum(),largest=cnt.loc[ss].max() if mode=='shared_equal' else cnt.max(),omit_min=min(l),omit_max=max(l)))
        if drug not in ['Imatinib','Asciminib','Ponatinib']:continue
        for cell,df in [('K',pd.read_csv(a.inputs/'K_counts.csv')),('C',pd.read_csv(a.inputs/'C_blocks.csv').pivot_table(index=['row','variant'],columns='condition',values='strict',aggfunc='sum').reset_index())]:
            vals=df.groupby('variant').sum(numeric_only=True)
            syn=vals.index.str[0]==vals.index.str[-1]
            for r in ['1','2']:
                s=np.log2((vals[drug+r]+.5)/(vals['DMSO'+r]+.5))
                cls[cell+r]=s-s[syn].median()
                cls[cell+'s'+r]=s>s[syn].quantile(.95)
        for hi,b in cls.groupby('high'):
            for rule in ['positive','point1','point2','syn95']:
                def flags(c):
                    if rule=='syn95':return b[c+'s1']&b[c+'s2']
                    cut={'positive':0,'point1':.1,'point2':.2}[rule]
                    return (b[c+'1']>cut)&(b[c+'2']>cut)
                K=flags('K');C=flags('C')
                rr=b[drug].isin(['SR','RS'])
                consistent=((C&~K)&(b[drug]=='SR'))|((K&~C)&(b[drug]=='RS'))
                follow.append(dict(drug=drug,high=hi,rule=rule,n=len(b),K_only=(K&~C).sum(),C_only=(C&~K).sum(),both=(K&C).sum(),neither=(~K&~C).sum(),n_direct=rr.sum(),same_side=consistent.sum(),only_K_if_direct=(K&~C&rr).sum(),only_C_if_direct=(C&~K&rr).sum()))
    save(metrics,'drug_conflicts');save(follow,'drug_confirmation')
    # Paired, position-deletion uncertainty for all drug pairs in both groups.
    from itertools import combinations
    z1=[];z2=[]
    for hi,b in cls.groupby('high'):
        idx=b.index;p0=b.pos.unique()
        for d1,d2 in combinations(pairs.columns,2):
            x=pairs.loc[idx,d1].isin(['SR','RS']).astype(float)
            y=pairs.loc[idx,d2].isin(['SR','RS']).astype(float)
            v=x-y; delete=np.array([v[b.pos!=i].mean() for i in p0])
            m=student.ppf(1-.05/(2*20),len(p0)-1)*np.sqrt(len(p0)-1)*delete.std()
            z1.append(dict(high=hi,d1=d1,d2=d2,sites=len(p0),diff=v.mean(),low=v.mean()-m if m>0 else np.nan,upper=v.mean()+m if m>0 else np.nan))
    save(z1,'class_drug_contrasts')
    # Nucleotide weighting and apparent direction for the main counterexample.
    for cell,df in [('K',pd.read_csv(a.inputs/'K_counts.csv')),('C',pd.read_csv(a.inputs/'C_blocks.csv').pivot_table(index=['row','variant'],columns='condition',values='strict',aggfunc='sum').reset_index())]:
        for mode in ['pool','equal','equal20','dominant']:
            if mode=='pool':z=df.groupby('variant',as_index=False).sum(numeric_only=True)
            elif mode=='equal20':z=df[df[['DMSO1','DMSO2']].min(axis=1)>=20].copy()
            elif mode=='dominant':z=df.loc[df.assign(total=df.DMSO1+df.DMSO2).groupby('variant').total.idxmax()].copy()
            else:z=df.copy()
            for r in ['1','2']:
                s=np.log2((z['Asciminib'+r]+.5)/(z['DMSO'+r]+.5)).groupby(z.variant).mean()
                syn=s[s.index.str[0]==s.index.str[-1]]
                cls[mode+cell+r]=s>syn.quantile(.95)
    for hi,b in cls.groupby('high'):
        for mode in ['pool','equal','equal20','dominant']:
            K=b[mode+'K1']&b[mode+'K2'];C=b[mode+'C1']&b[mode+'C2']
            agree=((b.Asciminib=='SR')&C&~K)|((b.Asciminib=='RS')&K&~C)
            z2.append(dict(high=hi,mode=mode,n=len(b),K_only=(K&~C).sum(),C_only=(C&~K).sum(),aligned=agree.sum()))
    save(z2,'asciminib_labels')
    if (a.inputs/'Sokirniy26.csv').exists():
        # Independent K562 measurement. Match unaltered variant names only.
        ext=cls.join(pd.read_csv(a.inputs/'Sokirniy26.csv').set_index('variant').norm,how='inner')
        from phenotype import compare
        t0=g.join(ext[['norm']],how='inner').reset_index()
        ex=[]
        for pair,x,y in [('KC','KAU','CAU'),('KS','KAU','norm'),('CS','CAU','norm')]:
            for mode in ['all','shared','balanced']:
                ex.append(dict(pair=pair,**compare(t0,x,y,mode)))
        save(ex,'asciminib_overlap')
        ext['pair']=np.where(ext.Asciminib.isin(['SR','RS']),'direct',np.where(ext.Asciminib=='RR','RR',np.where(ext.Asciminib=='SS','SS','other')))
        save(ext.groupby(['high','pair']).norm.agg(['size','median','min','max']).reset_index(),'asciminib_third')
d=pd.read_csv(a.inputs/'Inam.csv')
q=d[d.variant.isin(g.index)].copy()
q=q.merge(g[['high','class_pair','raw0','KIU','CIU']],left_on='variant',right_index=True,validate='many_to_one')
assert q.shape[0]==4*167 and not q.duplicated(['variant','dose']).any()
q['change']=q.raw-q.raw0
q['rank']=q.groupby(['dose','high']).raw.rank(ascending=False)
q['change_rank']=q.groupby(['dose','high']).change.rank(ascending=False)
q['repmin']=q[['rawrep1','rawrep2']].min(axis=1);q['repmax']=q[['rawrep1','rawrep2']].max(axis=1)
save(q.loc[q['class_pair'].isin(['SR','RS'])|q.variant.isin(['I293M','I293L']),['variant','high','class_pair','dose','raw','repmin','repmax','change','rank','change_rank']].sort_values(['variant','dose']),'case_growth')
z=[]
for (hi,dose),b in q.groupby(['high','dose']):
    for cl,e in b.groupby('class_pair'):
        z.append(dict(high=hi,dose=dose,pair=cl,n=len(e),sites=e.pos.nunique(),median_growth=e.raw.median(),median_change=e.change.median()))
save(z,'growth_class')
z=[]
for (hi,dose),b in q[q.dose>0].groupby(['high','dose']):
    b=b.sort_values('variant')
    for dep in ['raw','change']:
        places=b.pos.unique();vals=[]
        for k in [-1,*places]:
            e=b[b.pos!=k]
            v=[spearmanr(e[dep],e[l]).statistic for l in ['KIU','CIU']]
            vals.append([*v,v[0]-v[1]])
        v=np.array(vals);width=student.ppf(.975,len(places)-1)*np.sqrt(len(places)-1)*v[1:].std(axis=0)
        z.append(dict(high=hi,dose=dose,target=dep,n=len(b),sites=len(places),K=v[0,0],C=v[0,1],gap=v[0,2],lo=v[0,2]-width[2],hi=v[0,2]+width[2]))
save(z,'growth_correlations')
z=[]
for v,u in [('L248R','L248V'),('Y253N','Y253F'),('Y253N','Y253H')]:
    b=d[d.variant==v].set_index('dose');e=d[d.variant==u].set_index('dose')
    dd=b.raw-e.raw
    for dose in [300,600,1200]:
        z.append(dict(first=v,second=u,dose=dose,untreated=dd.loc[0],treated=dd.loc[dose],difference_of_changes=dd.loc[dose]-dd.loc[0]))
save(z,'reference_pairs')
def statistics(b):
    x=b[['KIU1','KIU2','CIU1','CIU2']].values
    i,j=np.triu_indices(len(x),1);u=x[i]-x[j]
    stable=(u[:,0]*u[:,1]>0)&(u[:,2]*u[:,3]>0)
    rev=stable&(u[:,0]*u[:,2]<0)
    ss=b.class_pair.values=='SS';same=ss[i]&ss[j]
    return [rev.sum()/stable.sum(),(rev&same).sum()/(stable&same).sum(),(rev&same).sum()/rev.sum(),(stable&same).sum()/stable.sum(),(b.KIU-b.CIU).abs().mean(),(b.Kcat!=b.Ccat).mean()]
z=[]
for panel,b in [('all',g),('shared',g[g.groupby('pos').high.transform('nunique')==2])]:
    places=b.pos.unique()
    res=np.array([[statistics(e) for _,e in b[b.pos!=p].groupby('high')] for p in [-1,*places]])
    for name,v in [('lower',res[:,0,:]),('higher',res[:,1,:]),('lower_minus_higher',res[:,0,:]-res[:,1,:])]:
        width=student.ppf(.975,len(places)-1)*np.sqrt(len(places)-1)*v[1:].std(axis=0)
        for k,m in enumerate(['reversal_fraction','SS_reversal_fraction','SS_share_reversed','SS_share_stable','absolute_gap','unequal_class']):
            z.append(dict(panel=panel,group=name,measure=m,value=v[0,k],lo=v[0,k]-width[k],hi=v[0,k]+width[k]))
save(z,'paired_uncertainty')
