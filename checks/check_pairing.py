"""Exact bounds under relabeling within position, drug and growth stratum."""
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from itertools import permutations
from math import factorial
import csv

from check_ranks import ROOT as base
with (base / "five_drug_pairs.csv").open(encoding="utf-8-sig") as f:
    records = list(csv.DictReader(f))
assert len(records) == len({r['variant'] for r in records}) == 167

def bounds(pairs):
    a,b = map(Counter,zip(*pairs))
    n = len(pairs)
    direct = ("SR","RS")
    return (sum(max(a[i]+b[j]-n,0) for i,j in direct),
            sum(min(a[i],b[j]) for i,j in direct),
            sum(Fraction(a[i]*b[j],n) for i,j in direct))

summary,locations,distribution = [],[],[]
for drug in list(records[0])[2:]:
    for high in ["0","1"]:
        bypos = defaultdict(list)
        allpairs = []
        for r in records:
            if r['high'] != high:
                continue
            pair = r[drug]
            assert len(pair)==2 and set(pair)<=set('SIR')
            allpairs.append(pair)
            bypos[int(r['variant'][1:-1])].append(pair)
        freq = Counter({0:1})
        for pos,pairs in sorted(bypos.items()):
            k,c = zip(*pairs)
            assert len(k)<=7
            counts = Counter(sum(a+b in ('SR','RS') for a,b in zip(k,perm)) for perm in permutations(c))
            # Exchanges of identical calls have constant multiplicity.
            ways = sum(counts.values())
            assert ways == factorial(len(k))
            mean = Fraction(sum(i*j for i,j in counts.items()),ways)
            assert (min(counts),max(counts),mean) == bounds(pairs)
            here = sum(p in ('SR','RS') for p in pairs)
            locations.append([drug,high,pos,len(k),here,min(counts),max(counts),float(mean)])
            joint = Counter()
            for i,x in freq.items():
                for j,y in counts.items():
                    joint[i+j] += x*y
            freq = joint
        total = sum(freq.values())
        observed = sum(p in ('SR','RS') for p in allpairs)
        assert freq[observed] > 0
        for x,mass in sorted(freq.items()):
            distribution.append([drug,high,x,mass,total,float(Fraction(mass,total))])
        lo,hi,unrestricted_mean = bounds(allpairs)
        mean = Fraction(sum(x*m for x,m in freq.items()),total)
        summary.append([drug,high,len(allpairs),len(bypos),observed,lo,hi,float(unrestricted_mean),
                        min(freq),max(freq),float(mean),sum(len(p)==1 for p in bypos.values())])
assert all(s[8] <= s[4] <= s[9] and s[5] <= s[4] <= s[6] for s in summary)

out = base / 'rank_results'
out.mkdir(exist_ok=True)
for stem,header,rows in [
    ('pairing','drug high n sites observed global_min global_max global_mean site_min site_max site_mean singletons',summary),
    ('pairing_positions','drug high pos n observed minimum maximum mean',locations),
    ('pairing_distribution','drug high conflicts ways total probability',distribution)]:
    with (out/(stem+'.csv')).open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)
print("Checked the within-position pairing ranges and means for all 10 drug-stratum combinations.")
