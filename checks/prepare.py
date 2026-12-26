"""Rebuild the rank-check inputs from the main run and original prime-editing workbook."""
import argparse, csv, hashlib, os, subprocess, sys
from pathlib import Path


EXPECTED = {
    "asciminib_ranks.csv": "9d367365ac3938aca297e8e993e709503b0f1d6621020804ae3b00ea30b49b75",
    "five_drug_pairs.csv": "6b2ab73f96f5e329842ea645334cac34e2772b197dff4655f3f79665a1e1a6d8",
    "imatinib_ranks.csv": "02b6a96b745b70cfbf70338a9c572795010d19aa75e4dca2ff63353186a3a1a9",
    "phenotypes.csv": "75f5dc3f055e4c266428d7bb861564b2e123c7c842959406eae9693f714dae61",
    "range_flags.csv": "548d3aeca48a6fd2851c69575805d11d77b43b4d31560ae78f6aa175955cfedc"
}

def verify(path, expected):
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError('Unexpected contents: '+path.name)

def rank(frame, fields, output):
    rows = frame.sort_values(['pos','variant']).copy()
    q = rows.groupby('high')[fields].rank()
    if q.isna().any().any() or (q % 1 != 0).any().any():
        raise ValueError('Missing or tied values in rank inputs')
    rows[fields] = q.astype(int)
    rows[['variant','pos','high',*fields]].to_csv(output, index=False, lineterminator='\n')

def codes(workbook, frame, output):
    drugs = ['Imatinib','Nilotinib','Bosutinib','Ponatinib','Asciminib']
    records = {v:{d:'' for d in drugs} for v in frame.variant}
    import openpyxl
    book = openpyxl.load_workbook(workbook,read_only=True,data_only=True)
    try:
        for sheet, first in [('STable7',5),('STable17',6)]:
            rows = list(book[sheet].values)
            cols = {rows[first-3][i]:i+3 for i in range(2,22,4)}
            assert set(cols)==set(drugs) and all(rows[first-2][v]=='Classification' for v in cols.values())
            seen = set()
            for row in rows[first-1:]:
                v = row[0]
                if row[1]!='Missense' or v not in records:
                    continue
                assert v not in seen
                seen.add(v)
                for drug in drugs:
                    value = row[cols[drug]]
                    assert value in ('Sensitive','Intermediate','Resistant')
                    records[v][drug] += value[0]
            assert seen==records.keys()
    finally:
        book.close()
    with output.open('x',newline='',encoding='utf8') as fh:
        w = csv.writer(fh,lineterminator='\n')
        w.writerow(['variant','high']+drugs)
        for row in frame.sort_values('variant').itertuples():
            w.writerow([row.variant,row.high]+[records[row.variant][d] for d in drugs])

def main():
    import pandas as pd
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('run','pe','out'):
        p.add_argument('--'+key,type=Path,required=True)
    a=p.parse_args()
    if not __debug__:
        p.error('Run without -O.')
    verify(a.pe,'62ed383f91c2d4b684f9c210ed667aedf4635d745f5f940f4df5f36aa0dc4552')
    inputs=a.run/'inputs'
    out=a.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    os.environ['ABL_CHECK_DIR']=str(out)
    from check_ranks import read_ranks, OUTPUT
    from range_check import make_flags
    OUTPUT.mkdir()
    c=pd.read_csv(inputs/'cohort.csv')
    ext=pd.read_csv(inputs/'Sokirniy26.csv',usecols=['variant','norm'])
    merged=c.merge(ext,on='variant',how='inner',validate='one_to_one')
    rank(c,['KIU','CIU','KIU1','KIU2','CIU1','CIU2'],out/'imatinib_ranks.csv')
    rank(merged,['KAU','CAU','norm'],out/'asciminib_ranks.csv')
    codes(a.pe,c,out/'five_drug_pairs.csv')
    (out/'phenotypes.csv').write_bytes((a.run/'results/phenotypes.csv').read_bytes().replace(b'\r\n',b'\n'))
    flags=make_flags(read_ranks('imatinib_ranks.csv'),inputs/'cohort.csv')
    with (out/'range_flags.csv').open('x',encoding='utf8',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=['variant',*next(iter(flags.values()))],lineterminator='\n')
        w.writeheader()
        w.writerows(dict(variant=v,**flags[v]) for v in sorted(flags))
    for name,sha in EXPECTED.items():
        verify(out/name,sha)
    print('Verified all five regenerated rank-check inputs.',flush=True)
    for name in ['check_ranks','check_pairing','check_phenotypes','range_check']:
        cmd=[sys.executable,'-B',str(Path(__file__).with_name(name+'.py'))]
        if name=='range_check':
            cmd.extend(['--source',str(inputs/'cohort.csv')])
        subprocess.run(cmd,check=True)

if __name__=='__main__':
    main()
