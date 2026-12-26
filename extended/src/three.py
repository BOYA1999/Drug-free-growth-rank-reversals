"""Three human measurements compared on identical protein substitutions."""
from base import *
from external import paired
from order import compare
def run():
 b=get('external_matched').set_index('variant')
 t=get('paired_raw').set_index('variant').join(b[['norm','ext1','ext2','A','AU','raw']],how='inner')
 u=measurement().loc[t.index]
 assert len(t)==92 and t.pos.nunique()==16 and np.allclose(t.raw0,t.raw)
 t['Kpub']=u.KAm;t['Cpub']=u.CAm
 save(t.reset_index(),'three_way')
 links=[('KAU','CAU'),('KAU','norm'),('CAU','norm'),('Kpub','Cpub'),('Kpub','norm'),('Cpub','norm'),('KIU','norm'),('CIU','norm'),('KPU','norm'),('CPU','norm'),('KIA','norm'),('CIA','norm')]
 a=[];w=[];leave=[]
 shared=t.groupby('pos').high.nunique().loc[lambda s:s==2].index
 for tag,g in [('all',t),('shared_positions',t[t.pos.isin(shared)]),('agree',t[(t.rawA>=growth_median())==(t.rawB>=growth_median())]),('rep1',t.assign(high=t.rawA>=growth_median())),('rep2',t.assign(high=t.rawB>=growth_median())),('one_to_one',t.dropna(subset=['ext1','ext2']))]:
  for x,y in (links if tag=='all' else links[:3]):
   a.append(dict(subset=tag,**corrtab(g,x,y,4000)))
  if tag=='all':
   for x,y in [('KAU','CAU'),('KAU','KIU'),('CAU','CIU'),('KAU','KPU'),('CAU','CPU')]:
    w.append(dict(subset=tag,**paired(g,x,y)))
 for p in t.pos.unique():
  for x,y in links[:3]:
   leave.append(dict(removed=p,**corrtab(t[t.pos!=p],x,y,0)))
 save(a,'three_estimates');save(w,'three_comparison');save(leave,'three_omissions')
 q=t.dropna(subset=['ext1','ext2']);out=[];diff=[]
 for left,right in [('KAU','CAU'),('KAU','ext'),('CAU','ext')]:
  x,y=compare(q,[left,right])
  out.extend(dict(left=left,right=right,**m) for m in x)
  diff.extend(dict(left=left,right=right,**m) for m in y)
 save(out,'three_pairs');save(diff,'three_pair_delta')
 print('Three-way overlap:',len(t),len(q),'repeat-resolved inputs')
if __name__=='__main__':run()
