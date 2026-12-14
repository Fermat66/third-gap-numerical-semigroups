# verifica_T3.py -- Exhaustive check of the criterion for T_3 (Theorems 3.2 and 4.3).
# Usage: python3 verifica_T3.py GMAX      (GMAX=22 takes a few seconds)
# Traverses the tree of numerical semigroups (gaps stored as a bit mask) and,
# for every S of genus 3..GMAX, checks that T_3(S) is a numerical semigroup
# exactly when the conditions of Theorem 3.2 (k=3) and of Theorem 4.3 hold
# (an AssertionError means a counterexample).
# Output per genus: g, n_g, #{S: T_3(S) is a semigroup}, proportion,
# "caseB" = #{S: F-F_3 > m} (then F-F_2 = m, Lemma 4.2),
# "noninj" = number of images with more than one preimage,
# "2g3=m" = list of semigroups with 2F_3 = m (only in the exceptional set E).
import sys
from collections import defaultdict
G=int(sys.argv[1])
# semigroup: (gapmask, F, m); gaps as bitmask bits
def is_sgp_mask(gm):
    # closure: x gap => no a,b nonneg-gap with a+b=x ; check via elements
    F=gm.bit_length()-1
    S=[(not (gm>>x)&1) for x in range(F+1)]
    for x in range(1,F+1):
        if not S[x]:
            for a in range(1,x//2+1):
                if S[a] and S[x-a]: return False
    return True
def children(gm,F,m):
    out=[]
    for x in range(F+1,F+m+1):
        # x is generator iff not sum of two nonzero elements
        gen=True
        for a in range(m,x//2+1):
            if not (gm>>a)&1 and not (gm>>(x-a))&1: gen=False;break
        if gen:
            nm=gm|(1<<x); nmult=m if x!=m else m+1
            if x==m:
                nmult=x+1
                while (nm>>nmult)&1: nmult+=1
            out.append((nm,x,nmult))
    return out
level=[(0b10,1,2)]
for g in range(2,G+1):
    nxt=[]
    for s in level: nxt+=children(*s)
    level=nxt
    if g<3: continue
    ok=0; img=defaultdict(int); bad=[]; caseB=0
    for gm,F,m in level:
        gaps=[x for x in range(F,0,-1) if (gm>>x)&1]
        g2,g3=gaps[1],gaps[2]
        new=(gm & ~(1<<g3))|(1<<m) if m<=F+1 else None
        new=(gm & ~(1<<g3))|(1<<m)
        semi=is_sgp_mask(new)
        isgap=lambda x:(x>0 and (gm>>x)&1)==1
        assert g2-g3<=m
        b=F-g3
        if b>m: assert F-g2==m; caseB+=1
        inS_not_m=lambda x: x>=0 and not isgap(x) and x!=m
        thm = inS_not_m(2*g3) and not inS_not_m(b)
        assert semi==thm,(gaps,semi,thm)
        thm2=(2*g3 not in (g2,F)) and 2*g3!=m and not(F-g2==m and not isgap(F-g3))
        assert semi==thm2,(gaps)
        if 2*g3==m: bad.append(gaps)
        if semi: ok+=1; img[new]+=1
    noninj=sum(1 for v in img.values() if v>1)
    print(g,len(level),ok,round(ok/len(level),4),"caseB",caseB,"noninj",noninj,"2g3=m",bad,flush=True)
