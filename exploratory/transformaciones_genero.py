# transformaciones_genero.py -- Exploration of genus-preserving transforms.
# Usage: python3 transformaciones_genero.py G [names]
#   names in {ordinarization, T2, BlancoRosales, R_m} (default: all four).
# For each transform it iterates until the transform is no longer defined,
# counts the semigroups of each genus g <= G by depth, and reports the pairs
# (g, depth) where the count decreases from g to g+1 ("viol").
# R_m is the transform R of Remark 5.7 (remove the largest minimal generator
# in (m, F), add F).
import sys
from collections import Counter, defaultdict
sys.setrecursionlimit(10000)
G=int(sys.argv[1])
def gen_level(G):
    level=[(0b10,1,2)]; out={1:level}
    for g in range(2,G+1):
        nxt=[]
        for gm,F,m in level:
            for x in range(F+1,F+m+1):
                if all(((gm>>a)&1) or ((gm>>(x-a))&1) for a in range(m,x//2+1)):
                    nm=gm|(1<<x); m2=m
                    if x==m:
                        m2=m+1
                        while (nm>>m2)&1: m2+=1
                    nxt.append((nm,x,m2))
        level=nxt; out[g]=level
    return out
def isin(gm,x): return x>=0 and not ((gm>>x)&1)
def mingens_below(gm,m,F):
    # minimal generators in (m,F)
    res=[]
    for x in range(m+1,F):
        if isin(gm,x) and not any(isin(gm,a) and isin(gm,x-a) for a in range(m,x//2+1)):
            res.append(x)
    return res
def is_sg(gm):
    F=gm.bit_length()-1
    for a in range(1,F+1):
        if isin(gm,a):
            for b in range(a,F+1-a):
                if isin(gm,b) and not isin(gm,a+b): return False
    return True
def step(gm,m,F,choice):
    xs=mingens_below(gm,m,F)
    if not xs: return None
    x=max(xs) if choice=='max' else min(xs)
    ng=(gm|(1<<x))&~(1<<F)
    return ng

lev=gen_level(G)
def gaps(gm): return [x for x in range(gm.bit_length()) if (gm>>x)&1]
def mult(gm):
    x=1
    while (gm>>x)&1: x+=1
    return x
def ordz(gm):
    m=mult(gm); F=gm.bit_length()-1
    if m>F: return None
    return (gm|(1<<m))&~(1<<F)
def T2(gm):
    m=mult(gm); gp=sorted(gaps(gm),reverse=True)
    if len(gp)<2 or gp[1]<m: return None
    ng=(gm|(1<<m))&~(1<<gp[1])
    return ng if is_sg(ng) else 'fail'
def BR(gm):
    m=mult(gm); F=gm.bit_length()-1
    if F<=2*m: return None
    return (gm|(1<<m))&~(1<<(F-m))
def Rm(gm):
    m=mult(gm); F=gm.bit_length()-1
    return step(gm,m,F,'max')
def depth(gm,f):
    d=0
    while True:
        n=f(gm)
        if n is None: return d
        if n=='fail': return ('fail',d)
        gm=n; d+=1
res={}
for name,f in [(n,f) for n,f in [('ordinarization',ordz),('T2',T2),('BlancoRosales',BR),('R_m',Rm)] if n in sys.argv[2:] or len(sys.argv)==2]:
    C={g:Counter(depth(gm,f) for gm,_,_ in lev[g]) for g in range(2,G+1)}
    viol=[]
    for g in range(2,G):
        for r,c in C[g].items():
            if c>C[g+1].get(r,0): viol.append((g,r,c,C[g+1].get(r,0)))
    print(name,'viol',len(viol),viol[:8])
    print('  g=%d dist'%G, sorted(C[G].items(),key=str)[:12])
