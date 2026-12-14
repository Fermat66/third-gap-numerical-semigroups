# profundidad1_T3.py -- Independent count of the semigroups of depth 1 in the
# T_3-forest (Section 6), built directly as in the proof of Proposition 6.3:
# gaps ({1..g-2} \ {m}) U {a, b, c} with g-1 <= a < b < c <= 2g-1.
# Usage: python3 profundidad1_T3.py GMAX
# Output per genus g: t_{g,1} and its distribution by multiplicity m.
# Compare with t_{g,1} in data/profundidades_T3.json (key "T", position 1).
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t3enum import is_sg, T3
from itertools import combinations
def depth1(g):
    res={}
    for m in range((g-1+1)//2, g-1):
        cnt=0
        for a,b,c in combinations(range(g-1,2*g),3):
            gm=0
            for x in range(1,g-1):
                if x!=m: gm|=1<<x
            gm|=(1<<a)|(1<<b)|(1<<c)
            if is_sg(gm) and is_sg(T3(gm,m)): cnt+=1
        res[m]=cnt
    return res
if __name__=='__main__':
    for g in range(5,int(sys.argv[1])+1):
        r=depth1(g); print(g,sum(r.values()),[r[m] for m in sorted(r)])
