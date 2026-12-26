"""Sensitivity of imatinib ranking to range restriction and adjacent sites.
python range_check.py
python range_check.py --source path/to/results/paired_raw.csv
The first command uses the derived inclusion flags. The second verifies the
flags against the processed enrichment values from the full analysis.
"""
import csv, argparse
from pathlib import Path
from check_ranks import read_ranks,save,estimate,ROOT,OUTPUT

def quantile(values,p):
    x=sorted(values)
    h=(len(x)-1)*p
    j=int(h)
    return x[j]+(h-j)*(x[min(j+1,len(x)-1)]-x[j])

def make_flags(rows,source):
    with Path(source).open(encoding='utf-8-sig',newline='') as f:
        original={r['variant']:r for r in csv.DictReader(f)}
    assert set(original)=={r['variant'] for r in rows}
    flags={v:{} for v in original}
    cuts=[]
    for q in (0,5,10):
        for key in ('KIU','CIU'):
            values=[[float(original[r['variant']][key]) for r in rows if r['high']==g] for g in (0,1)]
            lo=max(quantile(a,q/100) for a in values)
            hi=min(quantile(a,1-q/100) for a in values)
            assert lo<hi
            cuts.append({'trim_percent':q,'endpoint':key,'lower':lo,'upper':hi})
            for v in flags:
                flags[v][key+str(q)]=int(lo<=float(original[v][key])<=hi)
    save('range_bounds.csv',cuts)
    return flags

def shared(t):
    a,b=({r['pos']for r in t if r['high']==g}for g in (0,1))
    return [r for r in t if r['pos'] in a&b]

def describe(rows,flags):
    lines=[]
    for q in (0,5,10):
        for axis,cols in [('K562',['KIU']),('KCL22',['CIU']),('Both',['KIU','CIU'])]:
            t=[r for r in rows if all(flags[r['variant']][k+str(q)] for k in cols)]
            for mode,z in [('pooled',t),('balanced',shared(t))]:
                n0=sum(r['high']==0 for r in z)
                sites=len({r['pos']for r in z})
                point=estimate(z,'KIU','CIU',mode) if sites>=5 else dict(low='',high='',gap='')
                source=[r for r in rows if r['pos'] in {a['pos']for a in z}]
                before=estimate(source,'KIU','CIU',mode)['gap'] if sites>=5 else ''
                lines.append(dict(trim_percent=q,axis=axis,mode=mode,sites=sites,n_lower=n0,n_higher=len(z)-n0,before=before,**point))
    save('range_results.csv',lines)
    return lines

def windows(rows):
    out=[]
    for mode,t in [('pooled',rows),('balanced',shared(rows))]:
        for width in (3,5):
            for start in range(275,305-width):
                left=[r for r in t if not start<=r['pos']<start+width]
                point=estimate(left,'KIU','CIU',mode)
                out.append(dict(mode=mode,width=width,start=start,end=start+width-1,
                                retained_sites=len({r['pos']for r in left}),n=len(left),**point))
            diffs=[x['gap'] for x in out if x['mode']==mode and x['width']==width]
            assert len(diffs)==30-width
            print(mode,width,'adjacent residues, deletion range',min(diffs),max(diffs))
    save('adjacent_deletions.csv',out)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--source')
    args=parser.parse_args()
    OUTPUT.mkdir(exist_ok=True)
    rows=read_ranks('imatinib_ranks.csv')
    with (ROOT/'range_flags.csv').open(newline='',encoding='utf8') as f:
        flags={r['variant']:{k:int(v) for k,v in r.items() if k!='variant'} for r in csv.DictReader(f)}
    assert set(flags)=={r['variant']for r in rows}
    assert all(v in (0,1) for r in flags.values() for v in r.values())
    if args.source:
        assert flags==make_flags(rows,args.source)
        print('All range indicators match the full workflow.')
    for r in describe(rows,flags):
        print(r['trim_percent'],r['axis'],r['mode'],r['sites'],r['n_lower'],r['n_higher'],r['gap'])
    windows(rows)
