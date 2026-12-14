# arbol_R_inmersion.py -- Trees of the transform R of Remark 5.7 for fixed
# multiplicity 3 <= m <= 8 (nodes in Kunz coordinates), and a test of whether
# the tree of genus g embeds into the tree of genus g+1 (as rooted trees).
# Usage: python3 arbol_R_inmersion.py G
# Needs transformaciones_genero.py in the same folder (it reuses its code).
# Output per m: list of (g, size of tree g, size of tree g+1, result), where
# result is R (embedding root to root), any (embedding elsewhere) or NO.
# Exploratory: the paper draws no conclusion from it.
import sys
from collections import defaultdict
from functools import lru_cache
sys.setrecursionlimit(100000)
exec(open(__file__.replace('arbol_R_inmersion.py','transformaciones_genero.py')).read().split('lev=gen_level(G)')[0])
lev=gen_level(G)
def kunz(gm,m):
    k=[]
    for i in range(1,m):
        w=i
        while (gm>>w)&1: w+=m
        k.append((w-i)//m)
    return tuple(k)
def tree(g,M):
    par={}
    for gm,F,m in lev[g]:
        if m!=M: continue
        p=step(gm,m,F,'max')
        par[kunz(gm,m)]=kunz(p,m) if p is not None else None
    ch=defaultdict(list); root=None
    for k,p in par.items():
        if p is None: root=k
        else: ch[p].append(k)
    return root,ch,par
canon={}
def cls(v,ch):
    key=tuple(sorted(cls(c,ch) for c in ch[v]))
    if key not in canon: canon[key]=len(canon)
    return canon[key]
kids={}
def build(v,ch):
    c=cls(v,ch); kids[c]=sorted(cls(x,ch) for x in ch[v]); return c
@lru_cache(None)
def emb(a,b):
    A=kids[a]; B=kids[b]
    if len(A)>len(B): return False
    match={}
    def aug(i,seen):
        for j in range(len(B)):
            if j in seen or not emb(A[i],B[j]): continue
            seen.add(j)
            if j not in match or aug(match[j],seen):
                match[j]=i; return True
        return False
    return all(aug(i,set()) for i in range(len(A)))
def allnodes(v,ch):
    yield v
    for c in ch[v]: yield from allnodes(c,ch)
for M in range(3,9):
    out=[]
    for g in range(M-1,G):
        r1,c1,p1=tree(g,M); r2,c2,p2=tree(g+1,M)
        if r1 is None or r2 is None: continue
        a=build(r1,c1)
        cls2={v:cls(v,c2) for v in allnodes(r2,c2)}
        for v in cls2: kids[cls2[v]]=sorted(cls(x,c2) for x in c2[v])
        for v in allnodes(r1,c1): kids[cls(v,c1)]=sorted(cls(x,c1) for x in c1[v])
        rootok=emb(a,cls2[r2])
        anyok=rootok or any(emb(a,cls2[v]) for v in cls2)
        out.append((g,len(p1),len(p2),'R' if rootok else ('any' if anyok else 'NO')))
    print(M,out)
