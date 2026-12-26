"""Build inputs for the extended workflow in a new private working copy.

Only user-supplied local sources are read. Inputs and outputs stay outside
the distribution. Missing independently transcribed tables are reported.
"""
import argparse, csv, hashlib, io, json, shutil, subprocess, sys
from pathlib import Path
import pandas as pd
import numpy as np
import openpyxl
from rebuild import BLOBS, GIT, SOURCES, acquire

BASE=Path(__file__).resolve().parent
EXT=BASE/'extended'
EXPECTED=json.loads((EXT/'expected.json').read_text('utf8'))['data']
PDB_IDS="2g2i 2gqg 2hyy 3cs9 3pyy 3ue4 4xey 5mo4 6npe 6npu 6npv 7n9g 8ssn".split()

def checked(path):
    key='data/'+path.name
    if hashlib.sha256(path.read_bytes()).hexdigest()!=EXPECTED[key]:
        raise ValueError('Reconstruction mismatch: '+key)
    print('Verified',path.name,flush=True)

def structure_table(coords,dest):
    import gemmi
    from scipy.spatial.distance import cdist
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    def atoms(residue):
        xyz={}
        for a in sorted(residue,key=lambda a:(-a.occ,a.altloc)):
            if a.occ>0 and not a.element.is_hydrogen and a.name not in xyz:
                xyz[a.name]=np.array([a.pos.x,a.pos.y,a.pos.z])
        return xyz
    def distance(a,b):
        return cdist(list(a.values()),list(b.values())).min() if a and b else np.nan
    rows=[]
    for pdb in PDB_IDS:
        path=coords/(pdb+'.cif')
        d=MMCIF2Dict(path)
        offsets={}
        for names,seq,db,acc in zip(*(d['_struct_ref_seq.'+k] for k in
                       ('pdbx_strand_id','seq_align_beg','db_align_beg','pdbx_db_accession'))):
            if acc=='P00519':
                for chain in names.split(','):
                    offsets.setdefault(chain.strip(),int(db)-int(seq))
        model=gemmi.read_structure(str(path))[0]
        for chain,offset in sorted(offsets.items()):
            ch=model[chain]
            res={v.label_seq+offset:v for v in ch if v.label_seq and 229<=v.label_seq+offset<=500}
            for lig in ch:
                if lig.name not in ['NIL','1N1','STI','ADP','AY7','SKI','DB8']:continue
                la=atoms(lig)
                if not la:continue
                role='STI_allosteric' if lig.name=='STI' and pdb=='7n9g' else lig.name
                if role=='STI':assert distance(atoms(res[315]),la)<10
                if role in ['AY7','STI_allosteric']:assert distance(atoms(res[468]),la)<10
                for pos in [248,253]:
                    keys=['CD1','CD2'] if pos==248 else ['CG','CD1','CD2','CE1','CE2','CZ']
                    atom=atoms(res[pos]) if pos in res else {}
                    side={k:v for k,v in atom.items() if k in keys}
                    full=len(side)==len(keys)
                    rows.append(dict(pdb=pdb,chain=chain,ligand=role,pos=pos,
                        aa=res[pos].name if pos in res else None,full=full,
                        group_distance=distance(side,la) if full else np.nan,
                        closest_observed=distance(atom,la),
                        ca_distance=distance({k:v for k,v in atom.items() if k=='CA'},la)))
    pd.DataFrame(rows).to_csv(dest,index=False,lineterminator='\n',float_format='%.12g')
    checked(dest)

def counts(folder,out):
    totals=[];blocks=[]
    for name in sorted(BLOBS):
        if 'Exon4_' not in name and 'Exon5_' not in name and not name.endswith(('Exon4.csv','Exon5.csv')):
            continue
        frame=pd.read_csv(io.BytesIO(acquire(folder/name,GIT+name,BLOBS[name],False)))
        stem=Path(name).stem.split('_')
        key='unedit' if 'unedit' in name else stem[-1]+stem[-2][-1]
        totals.append(dict(exon=4 if 'Exon4' in name else 5,condition=key,total=frame['count'].sum(),
                           synpe=frame.loc[frame.Label=='SynPE','count'].sum()))
    pd.DataFrame(totals).to_csv(out/'K_total.csv',index=False,lineterminator='\n')
    checked(out/'K_total.csv')
    for ex in range(4,10):
        table=None
        for rep in (1,2):
            for drug in ['day0','DMSO','Imatinib','Asciminib']:
                name=f'Count_K562PE4K_HTS_Exon{ex}_Rep{rep}_{drug}.csv'
                raw=acquire(folder/name,GIT+name,BLOBS[name],False)
                frame=pd.read_csv(io.BytesIO(raw),usecols=['RefSeq','Label','AA_var','count'])
                frame=frame[(frame.Label=='SynPE')&frame.AA_var.str.fullmatch('[A-Z][0-9]+[A-Z]',na=False)]
                frame=frame.set_index('RefSeq',verify_integrity=True)
                if table is None:
                    table=frame[['AA_var']].rename(columns={'AA_var':'variant'}).copy()
                    table['exon']=ex
                assert table.index.symmetric_difference(frame.index).empty
                frame=frame.loc[table.index]
                assert frame.AA_var.equals(table.variant)
                table[f'{drug}_{rep}']=frame['count'].astype(int)
        blocks.append(table.reset_index(drop=True))
    pd.concat(blocks,ignore_index=True).to_csv(out/'human_counts.csv',index=False,lineterminator='\n')
    checked(out/'human_counts.csv')

def protein(pe,rebuilt,out):
    acquire(pe,*SOURCES['pe.xlsx'],False)
    wb=openpyxl.load_workbook(pe,read_only=True,data_only=True)
    try:
        rows=list(wb['STable7'].values)
    finally:wb.close()
    drugs=['Asciminib','Imatinib','Nilotinib','Ponatinib','Bosutinib']
    cols={rows[2][i]:i+2 for i in range(2,22,4)}
    scores=pd.DataFrame([dict(variant=r[0],**{d:float('%.13g'%r[cols[d]]) for d in drugs})
                         for r in rows[4:] if r[1]=='Missense'])
    func=pd.read_csv(rebuilt/'PE_function.csv')[['variant','position','function','domain']]
    frame=scores.merge(func,on='variant',how='left',validate='one_to_one').sort_values('variant')
    frame=frame.rename(columns={'position':'pos'})[['variant','pos',*drugs,'function','domain']]
    data=frame.to_csv(index=False,float_format='%.11g',lineterminator='\n')
    pd.read_csv(io.StringIO(data)).to_csv(out/'K562.csv',index=False,lineterminator='\r\n')
    checked(out/'K562.csv')

def stage(a):
    if a.out.resolve().is_relative_to(BASE):
        raise ValueError('Use a new directory outside the code candidate.')
    a.out.mkdir(parents=True,exist_ok=False)
    for line in (EXT/'SHA256SUMS.txt').read_text('utf8').splitlines():
        digest,name=line.split('  ',1)
        source=EXT/name
        if hashlib.sha256(source.read_bytes()).hexdigest()!=digest:
            raise ValueError('Unexpected source bytes for '+name)
        (a.out/name).parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(source,a.out/name)
    shutil.copyfile(EXT/'SHA256SUMS.txt',a.out/'SHA256SUMS.txt')
    out=a.out/'data'
    out.mkdir()
    for name in ['C_blocks','C_inventory','Inam','Jung_region','K_anchors','K_counts','PE_function','imatinib_match','Sokirniy26']:
        origin=a.run/'inputs' if name=='Sokirniy26' else a.rebuilt
        dest=out/(name+'.csv')
        shutil.copyfile(origin/dest.name,dest)
        checked(dest)
    cols='variant pos raw0 high U I drug specific rep1_K562 rep1_KCL22 rep2_K562 rep2_KCL22 score_K562 score_KCL22'.split()
    panel=pd.read_csv(a.rebuilt/'cohort.csv')[cols]
    panel.high=panel.high.astype(bool)
    panel.to_csv(out/'human_region_167.csv',index=False,float_format='%.12g',lineterminator='\n')
    checked(out/'human_region_167.csv')
    counts(a.counts,out)
    protein(a.pe,a.rebuilt,out)
    if a.coords:
        structure_table(a.coords,out/'contact_targets.csv')
        subprocess.run([sys.executable,'-B',str(a.out/'structure/extract.py'),str(a.coords)],check=True)
    if a.extra:
        for stem in ['Figure5_plates','Figure5_plate_order','Figure5_doses','Figure5_FRET','f3','Redaelli_II','Lucini26_table1a','Lucini26_s3','contact_targets']:
            path=a.extra/(stem+'.csv')
            if path.is_file() and not (out/path.name).exists():
                checked(path)
                shutil.copyfile(path,out/path.name)
        doc=a.extra/'supp.docx'
        if doc.exists() and not (out/'Lucini26_s3.csv').exists():
            subprocess.run([sys.executable,'-B',str(a.out/'src/supp.py'),str(doc)],check=True)
            checked(out/'Lucini26_s3.csv')
    subprocess.run([sys.executable,'-B',str(a.out/'check_inputs.py'),'--tables'],check=True)
    print('All numerical inputs verified. Use the working copy in',a.out)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('rebuilt','run','counts','pe','out','coords','extra'):
        parser.add_argument('--'+name,type=Path,required=name not in ('coords','extra'))
    if not __debug__:parser.error('Do not use -O.')
    stage(parser.parse_args())
