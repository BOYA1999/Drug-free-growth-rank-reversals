"""Measured cellular phenotypes and independent, non-target reporter controls."""
from base import *
def run():
 k=read('K_anchors')
 reds=read('Redaelli_II').set_index('variant')
 s=read('Sokirniy26').set_index('variant')
 rows=[]
 for l,r in [('L248R','L248V'),('Y253N','Y253F'),('Y253N','Y253H')]:
  a=k[k.variant==l].sort_values('day01',ascending=False)
  b=k[k.variant==r].sort_values('day01',ascending=False)
  for index,(choice,h,g)in enumerate([('pool',a,b),('major_both',a.iloc[:1],b.iloc[:1]),('major_right',a,b.iloc[:1]),('minor_right',a,b.iloc[-1:]),('equal_rows',a,b)]):
   for d in drugs:
    def dif(t,i):
     x=t[d+i].values;y=t['DMSO'+i].values
     return np.log2(x/y).mean() if choice=='equal_rows' else np.log2(x.sum()/y.sum())
    z=[dif(h,i)-dif(g,i)for i in '12']
    ref=reds.at[l,d]/reds.at[r,d] if l in reds.index and r in reds.index and d in reds else np.nan
    rows.append(dict(left=l,right=r,choice=choice,drug=d,left_d0=h.day01.sum(),right_d0=g.day01.sum(),d1=z[0],d2=z[1],log2=np.mean(z),ratio=2**np.mean(z),IC50_ratio=ref,groups_left=len(a),groups_right=len(b)))
 p=pd.DataFrame(rows);save(p,'case_drugs')
 t=p[p.choice=='pool'].copy()
 for d in ['Imatinib','Asciminib']:
  a=t[t.drug==d].set_index(['left','right'])
  for m in ['d1','d2','log2']:t[d+'Minus_'+m]=t.set_index(['left','right']).index.map(a[m])-t[m]
 save(t,'case_contrasts')
 sig=[]
 for v in ['L248R','L248V','Y253N','Y253F','Y253H']:
  u=k[k.variant==v].sort_values('day01',ascending=False)
  for j,(_,h) in enumerate(u.iterrows()):
   for d in drugs:
    sig.append(dict(variant=v,label=j+1,d0=h.day01,weight=h.day01/u.day01.sum(),drug=d,d1=np.log2(h[d+'1']/h.DMSO1),d2=np.log2(h[d+'2']/h.DMSO2),unedit=h.unedit))
 save(sig,'label_details')
 f=read('Figure5_FRET')
 # Treat each source row as a measurement, not each gated cell. Retain the '1s' row in WT.
 a=f[f.Conc.isin([0,10,1000])].groupby(['Cell','Conc']).FRET.agg(['mean','std','size']).unstack()
 assert a['size'].eq(3).all().all()
 a.columns=[h+str(j) for h,j in a]
 a['response']=a.mean1000-a.mean0;a['early']=a.mean10-a.mean0
 for j in ['mean0','mean10','mean1000','response','early']:a[j+'_vs_WT']=a[j]-a.at['WT',j]
 save(a.reset_index(),'conformation')
 plates=read('Figure5_plates').merge(read('Figure5_plate_order'),validate='many_to_one').merge(read('Figure5_doses'),validate='many_to_one')
 v=plates[plates.Cell.isin(a.index)].groupby(['Cell','Drug','Conc']).Signal.agg(['mean','std','size']).reset_index()
 assert v['size'].eq(3).all() and len(v)==200
 v=v.join(v[v.Conc==0].set_index(['Cell','Drug'])['mean'].rename('vehicle'),on=['Cell','Drug'])
 v['relative']=v['mean']/v.vehicle
 save(v,'plate_readout')
 structure=read('contact_targets')
 structure=structure[structure.full&structure.ligand.isin(['STI','AY7'])]
 save(structure.groupby(['pos','ligand','pdb']).group_distance.agg(['median','min','max','size']).reset_index(),'distances')
 y=read('f3')
 z=y[y.species.isin(['Wt','Y253N','L248R'])].melt(id_vars=['species','replicate'],var_name='nM',value_name='viability')
 z.nM=z.nM.astype(int)
 save(z.groupby(['species','nM']).viability.agg(['mean','median','std','size']).reset_index(),'single_viability')
 ext=s.loc[['L248R','L248V','M244V'],['norm','Asc_1_Fold_Change','Asc_2_Fold_Change','row','countrow']].join(read('Inam').query('dose==0').set_index('variant')[['raw','rawrep1','rawrep2']])
 save(ext.reset_index(),'case_external')
 print('Target contrasts and controls calculated')
if __name__=='__main__':run()
