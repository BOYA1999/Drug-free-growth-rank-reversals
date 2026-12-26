"""Optional extraction of numerical means, SDs and right-censoring from Supplemental Table 3a."""
from pathlib import Path
import hashlib,pandas as pd,sys,re
def extract(path):
 from docx import Document
 assert hashlib.sha256(path.read_bytes()).hexdigest()=='2f11a15f407839e300e08bd33362807a54357c4b81e93871569aba01cb6def2d'
 tbl=Document(path).tables[2]
 out=[]
 for j,row in enumerate(tbl.rows[5:],6):
  cells=[v.text.strip().replace(' ','') for v in row.cells]
  for k in [3,6,7,8,9,10,11]:
   name=tbl.rows[1].cells[k].text.strip().capitalize()
   values=cells[k].replace(',','.').split('±')
   c=values[0].startswith('>')
   assert c==(len(values)==1),(name,cells)
   out.append((cells[1],name,float(values[0].lstrip('>')),c,None if c else float(values[1]),j,k+1))
 t=pd.DataFrame(out,columns=['variant','drug','estimate_or_limit','right_censored','sd','row','grid_column'])
 assert len(t)==33*7 and t.variant.nunique()==33
 t.to_csv(Path(__file__).resolve().parents[1]/'data/Lucini26_s3.csv',index=False,lineterminator='\n')
if __name__=='__main__':extract(Path(sys.argv[1]))
