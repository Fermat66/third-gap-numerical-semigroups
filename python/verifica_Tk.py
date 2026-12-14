# verifica_Tk.py -- Checks for the transforms T_k with arbitrary k
# Usage: python3 verifica_Tk.py GMAX      (GMAX=20 takes ~15 s, GMAX=22 ~1 min)
# Traverses the tree of numerical semigroups (gaps as a bit mask) and checks:
#  (1) Proposition 3.3 (criterion in Kunz coordinates) for every k with m <= g-k+1;
#  (2) Proposition 5.6 (the iteration of T_k breaks down) for 4 <= k <= 29;
#  (3) Table 1 (proportion of S for which T_k(S) is not a semigroup, k=3..6).
import sys
GMAX=int(sys.argv[1]) if len(sys.argv)>1 else 20
def gaps(gm): return [x for x in range(gm.bit_length()-1,0,-1) if (gm>>x)&1]
def mult(gm):
    x=1
    while (gm>>x)&1: x+=1
    return x
def issg(gm):
    F=gm.bit_length()-1
    for x in range(1,F+1):
        if (gm>>x)&1:
            for a in range(1,x//2+1):
                if not (gm>>a)&1 and not (gm>>(x-a))&1: return False
    return True
def Tk(gm,k):
    gs=gaps(gm); return (gm & ~(1<<gs[k-1]))|(1<<mult(gm))
def kunz_condition(gm,k):
    m=mult(gm); gs=gaps(gm); A=gs[:k-1]; Fk=gs[k-1]
    if 2*Fk in A: return False
    for f in A:
        if f-m in A:
            q,r=divmod(f-Fk,m)
            if r==0: return False
            w=r
            while (gm>>w)&1: w+=m
            if (w-r)//m <= q: return False
    return True
def children(gm,F,m):
    out=[]
    for x in range(F+1,F+m+1):
        if all((gm>>a)&1 or (gm>>(x-a))&1 for a in range(m,x//2+1)):
            nm=gm|(1<<x); nmult=m
            if x==m:
                nmult=x+1
                while (nm>>nmult)&1: nmult+=1
            out.append((nm,x,nmult))
    return out
level=[(0b10,1,2)]
for g in range(2,GMAX+1):
    level=[c for s in level for c in children(*s)]
    fails={k:0 for k in range(3,7)}
    for gm,F,m in level:
        for k in range(1,g+1):
            s=issg(Tk(gm,k))
            if m<=g-k+1: assert s==kunz_condition(gm,k),(gaps(gm),k)
            if 3<=k<=6 and not s: fails[k]+=1
    print(g,len(level)," ".join(f"k={k}: {fails[k]/len(level):.3f}" for k in range(3,7)),flush=True)
def mk(G):
    gm=0
    for x in G: gm|=1<<x
    return gm
for k in range(4,30):
    if k>=7: G=[1,2,3,4,5,7,9,10,11]+list(range(13,2*k+8,2))
    else: G={4:[1,2,3,4,5,8,9,10,11,17],5:[1,2,3,4,5,8,9,10,11,15,17],6:[1,2,3,4,5,6,9,10,11,12,13,17,19]}[k]
    S=mk(G); g=len(G); S1=Tk(S,k)
    assert issg(S) and mult(S)<=g-k+1 and issg(S1) and mult(S1)<=g-k+1 and not issg(Tk(S1,k))
print("Proposition 3.3 and Proposition 5.6 checked.")
