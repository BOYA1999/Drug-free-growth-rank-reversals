"""Offline numerical replay. Run python run.py from any working directory."""
import os,sys,hashlib
if not __debug__:raise RuntimeError('Please run without -O to keep numerical assertions enabled.')
from pathlib import Path
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'src'));sys.dont_write_bytecode=True
def fingerprint(folder):
 return {p.relative_to(root).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((root/folder).rglob('*')) if p.is_file()}
def verify(key):
 import json
 path=root/'expected.json'
 if path.exists():
  expected=json.loads(path.read_text())[key]
  if key=='data':
   from check_inputs import AUXILIARY
   expected={k:v for k,v in expected.items() if k not in AUXILIARY}
  a=fingerprint(key)
  changed=[f for f,h in expected.items() if a.get(f)!=h]
  if changed:raise ValueError('Check numerical libraries and file line endings for '+str(changed))
  print(key,len(expected),'reference file hashes matched')
if __name__=='__main__':
 verify('data')
 import order,raw,external,transfer,cases,panel,gradient,bands,three,site_balance,exact_sites,cluster,reliability,labels,check
 for step in [order.run,raw.run,external.run,transfer.run,cases.run,panel.run,gradient.run,bands.run,three.run,site_balance.run,exact_sites.run,cluster.run,reliability.run,labels.run,check.check]:
  print(step.__module__,step.__name__,flush=True)
  step()
 if '--numeric-only' not in sys.argv:verify('results')

