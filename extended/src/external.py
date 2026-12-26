"""Independent K562 growth versus the same protein substitutions in Jung et al."""
from base import *
from order import compare
def make():
 s=read('Sokirniy26').set_index('variant')
 b=read('Inam').query('dose==0').set_index('variant')
 t=read('K562').set_index('variant').join(s[['norm','region','Asc_1_Fold_Change','Asc_2_Fold_Change','count_rows']],how='inner')
 t=t.join(b[['raw']],how='inner').dropna(subset=['norm','raw'])
 assert len(t)==325 and t.pos.nunique()==58
 t['high']=t.raw.ge(growth_median())
 x=read('human_counts').groupby(['exon','variant']).sum().reset_index()
 x['ctl']=(x.variant.str[0]==x.variant.str[-1])&(x.iloc[:,2:].min(axis=1)>0)
 x['shared_values']=x.day0_1.eq(x.day0_2)
 for d,j in zip(['DMSO','Imatinib','Asciminib'],'UIA'):
  for r in '12':
   a=x[d+'_'+r];b=x['day0_'+r]
   ratio=np.log2(a.where((a>0)&(b>0))/b.where(b>0))
   x[j+r]=ratio-ratio.where(x.ctl).groupby(x.exon).transform('median')
 for r in '12':
  x['AU'+r]=x['A'+r]-x['U'+r];x['AI'+r]=x['A'+r]-x['I'+r]
  t['ext'+r]=t['Asc_'+r+'_Fold_Change']
 for j in ['U','A','I','AU','AI']:x[j]=.5*(x[j+'1']+x[j+'2'])
 t=t.join(x.set_index('variant').drop(columns=['ctl']))
 assert t.AU.notna().all()
 return t
def paired(t,X,Y,target='norm'):
 hi=t.high.values;out=[]
 for w in [np.ones((1,len(t))),*weights(t,4000,8272)]:
  part=[]
  for h in [np.ones(len(t),bool),~hi,hi]:
   def calc(f):return wc(t[f].values[h],t[target].values[h],w[:,h])
   part.append(calc(X)-calc(Y))
  out.append(np.vstack(part+[part[-1]-part[-2]]))
 a=np.hstack(out);o={'x':X,'y':Y,'target':target,'n':len(t)}
 for j,d in enumerate(['all','low','high','gap']):
  o[d]=a[j,0];o[d+'_l'],o[d+'_h']=np.nanquantile(a[j,1:],[.025,.975])
 return o
def run():
 t=make();save(t.reset_index(),'external_matched')
 counts=[];pairs=[];diff=[];deltas=[]
 sub=t.dropna(subset=['ext1','ext2'])
 for pop,z in [('all',t),('except248',t[t.pos!=248]),('without_458_473',t[~t.pos.between(458,473)]),('single_row',sub),('one_Jung_row',t[t.index.isin(read('human_counts').groupby('variant').size().loc[lambda a:a==1].index)])]:
  for x in ['U','A','AU','AI','Asciminib','I','Imatinib']:
   counts.append(dict(subset=pop,**corrtab(z,x,'norm',4000 if pop=='all' or x in ['A','AU'] else 0)))
  for x,y in [('A','AU'),('A','U'),('AU','U'),('A','I')]:
   deltas.append(dict(subset=pop,**paired(z,x,y)))
 for p in ['A','U','I','AU','AI']:
  s,d=compare(sub,[p,'ext'])
  pairs.extend(dict(endpoint=p,**v) for v in s)
  diff.extend(dict(endpoint=p,**v) for v in d)
 save(counts,'external_ranks');save(deltas,'external_delta');save(pairs,'external_pairs');save(diff,'external_pair_delta')
 print('Two K562 studies:',len(t),'growth measurements and',len(sub),'unique repeat mappings')
if __name__=='__main__':run()
