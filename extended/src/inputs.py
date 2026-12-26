"""Optional extraction of quantified control measurements from frozen third-party files."""
from pathlib import Path
import pandas as pd,numpy as np,sys,hashlib,requests,io,time,concurrent.futures
P=Path(__file__).resolve().parents[1];D=P/'data';W=P/'work';cache=W/'cache';cache.mkdir(parents=True,exist_ok=True)
commit='3e922462dcbbbb234644bc83e1a49093a5f4a637'
url='https://raw.githubusercontent.com/Goosang-Yu/CML_VUS/'+commit+'/SupplementaryCode4/data/read_counts/'
def fetch(t):
 p=cache/t.file
 for i in range(3):
  try:
   if not p.exists():
    a=requests.get(url+t.file,timeout=36);a.raise_for_status();raw=a.content
   else:raw=p.read_bytes()
   assert hashlib.sha1(('blob '+str(len(raw))+'\0').encode()+raw).hexdigest()==t.sha
   if not p.exists():p.write_bytes(raw)
   return True
  except Exception as e:
   if i==2:print('unavailable',t.file,str(e)[:80],flush=True)
   time.sleep(i+1)
 return False
def acquire():
 t=pd.read_csv(D/'k_file.csv')
 with concurrent.futures.ThreadPoolExecutor(6) as ex:print('retrieved',sum(ex.map(fetch,t.itertuples())),len(t))
def extract(f):
 assert hashlib.sha256(f.read_bytes()).hexdigest()==pd.read_csv(D/'cell_sources.csv').iloc[0].sha256
 wb=pd.ExcelFile(f)
 rows=[];keys={}
 for n,offset,start,cell in [(6,3,4,'K'),(7,2,4,'K'),(10,3,5,'M'),(16,3,5,'C'),(17,2,5,'C'),(13,2,7,'Kdose')]:
  x=wb.parse('STable'+str(n),header=None)
  for i in range(start,len(x)):
   s=x.iloc[i]
   v=s.iloc[offset-2];kind=s.iloc[offset-1]
   if offset==3:
    if not str(s.iloc[0]).startswith('exon5_'):continue
    k=keys.setdefault(s.iloc[0],len(keys)+1)
   else:
    if int(''.join(q for q in str(v) if q.isnumeric())) not in range(275,304):continue
    k=0
   for j in range(offset,x.shape[1],4):
    drug=x.iloc[3 if n==13 else start-2,j]
    day,dose=(int(x.iloc[4,j]),float(str(x.iloc[5,j]).replace('nM','').strip())) if n==13 else (np.nan,np.nan)
    rows.append([n,i+1,cell,k,v,kind,drug,day,dose,s.iloc[j],s.iloc[j+1],s.iloc[j+2]])
 t=pd.DataFrame(rows,columns='sheet row cell key variant kind agent day dose r1 r2 score'.split())
 assert not t[['r1','r2','score']].isna().any().any()
 print(t.groupby(['sheet','kind']).size())
 t.to_csv(D/'Jung_region.csv',index=False,lineterminator='\n',float_format='%.15g')
def kcounts():
 names=pd.read_csv(D/'k_file.csv')
 names=names[names.file.str.contains('Exon5')]
 x=None
 for f in names.file:
  z=pd.read_csv(cache/f)
  if 'unedit' in f:
   key='unedit'
  else:
   stem=f.removesuffix('.csv').split('_')
   key=stem[-1]+stem[-2][-1]
  if x is None:
   x=z[z.Label.eq('SynPE')].set_index('RefSeq',verify_integrity=True)[['AA_var']].rename(columns={'AA_var':'variant'})
  x[key]=z.set_index('RefSeq')['count'].reindex(x.index)
 assert x.notna().all().all()
 x['kind']=np.select([x.variant.str.endswith('Stop'),x.variant.str[0].eq(x.variant.str[-1])],['Nonsense','Synonymous'],default='Missense')
 x.reset_index(drop=True).to_csv(D/'K_counts.csv',index=False,lineterminator='\n')
 print(x.shape,x.variant.nunique())
 meta=[];ref=None
 for h in pd.read_csv(D/'k_file.csv').itertuples():
  w=pd.read_csv(cache/h.file)
  ex=4 if 'Exon4' in h.file else 5
  stem=h.file.removesuffix('.csv').split('_')
  key='unedit' if 'unedit' in h.file else stem[-1]+stem[-2][-1]
  meta.append(dict(exon=ex,condition=key,total=w['count'].sum(),synpe=w.loc[w.Label=='SynPE','count'].sum()))
  if ex==4:
   if ref is None:
    ref=w[(w.Label=='SynPE')&w.AA_var.str[1:4].isin(['248','253'])].set_index('RefSeq')[['AA_var']].rename(columns={'AA_var':'variant'})
   ref[key]=w.set_index('RefSeq')['count'].reindex(ref.index)
 pd.DataFrame(meta).to_csv(D/'K_total.csv',index=False,lineterminator='\n')
 ref.reset_index(drop=True).to_csv(D/'K_anchors.csv',index=False,lineterminator='\n')
if __name__=='__main__':
 if sys.argv[1:]==['--fetch']:acquire();kcounts()
 elif len(sys.argv)==2 and not sys.argv[1].startswith('-'):extract(Path(sys.argv[1]))
 else:raise SystemExit('Supply a local workbook or --fetch to request public files explicitly.')

