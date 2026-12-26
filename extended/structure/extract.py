"""Optional re-extraction of the minimal deposited geometry.
Usage: python extract.py DIRECTORY_CONTAINING_2hyy.cif_AND_8ssn.cif
The generated JSON includes all coordinates needed to redraw the two panels.
"""
from pathlib import Path
import json,hashlib,sys
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

P=Path(__file__).resolve().parent
def get(c,key,*attrs):
    return zip(*(c[key+'.'+a] for a in attrs))

def extract(d,pdb,lig):
    path=d/(pdb+'.cif')
    a=MMCIF2Dict(path)
    z=dict(pdb=pdb.upper(),source_url='https://files.rcsb.org/download/'+pdb.upper()+'.cif',sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
           title=a['_struct.title'][0],resolution=a['_refine.ls_d_res_high'][0],ligand=lig,chain='A',backbone={},Leu248={},drug={})
    i,j=next((i,j) for i,j,k in get(a,'_struct_ref_seq','pdbx_auth_seq_align_beg','db_align_beg','pdbx_strand_id') if 'A' in k)
    z['offset']=offset=int(i)-int(j)
    for rec,ch,au,aa,k,elem,alt,x,y,w in get(a,'_atom_site','group_PDB','auth_asym_id','auth_seq_id','auth_comp_id','auth_atom_id','type_symbol','label_alt_id','Cartn_x','Cartn_y','Cartn_z'):
        if ch!='A' or elem=='H' or alt not in ['.','A']:continue
        n=int(au)-offset
        xyz=[float(x),float(y),float(w)]
        if rec=='ATOM' and 228<=n<=498:
            if k in ('CA','C','O'):
                z['backbone'].setdefault(n,{})[k]=xyz
            if n==248:
                assert aa=='LEU'
                z['Leu248'][k]=xyz
        if rec=='HETATM' and aa==lig:
            z['drug'][k]=[elem,*xyz]
            z['ligand_auth_seq_id']=au
    assert len(z['drug'])=={'STI':37,'AY7':31}[lig]
    z['bonds']=[[u,v]for l,u,v in get(a,'_chem_comp_bond','comp_id','atom_id_1','atom_id_2') if l==lig and u in z['drug'] and v in z['drug']]
    for key,field in [('_struct_conf','helices'),('_struct_sheet_range','sheets')]:
        z[field]=[[int(i)-offset,int(j)-offset] for i,j,c in get(a,key,'beg_auth_seq_id','end_auth_seq_id','beg_auth_asym_id') if c=='A' and int(j)-offset>=228 and int(i)-offset<=498]
    print(pdb,z['offset'],len(z['backbone']),len(z['drug']),len(z['bonds']),z['sha256'])
    return z

if __name__=='__main__':
    coords=[extract(Path(sys.argv[1]),s,l) for s,l in [('2hyy','STI'),('8ssn','AY7')]]
    (P/'coordinates.json').write_text(json.dumps(coords,separators=(',',':')),encoding='utf8')
