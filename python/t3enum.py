# t3enum.py -- Small helper module used by profundidad1_T3.py.
# Semigroups are stored by the bit mask of their gaps.
#   gen_level(G): all numerical semigroups of genus 1..G, as (gapmask, F, m)
#   is_sg(gm):    is the gap set gm the gap set of a numerical semigroup?
#   T3(gm, m):    gap mask of T_3(S) = (S \ {m}) U {F_3}
import sys
def gen_level(G):
    level=[(0b10,1,2)]
    out={1:level}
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
def gaps(gm): return [x for x in range(gm.bit_length()) if (gm>>x)&1]
def is_sg(gm):
    F=gm.bit_length()-1
    for a in range(1,F+1):
        if not (gm>>a)&1:
            for b in range(a,F+1-a):
                if not (gm>>b)&1 and (gm>>(a+b))&1: return False
    return True
def T3(gm,m):
    gp=sorted(gaps(gm),reverse=True)
    return (gm&~(1<<gp[2]))|(1<<m)
